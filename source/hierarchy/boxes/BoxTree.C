//
// File:        $URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/BoxTree.C $
// Package:     SAMRAI hierarchy
// Copyright:   (c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:    $LastChangedRevision: 2141 $
// Modified:    $LastChangedDate: 2008-04-23 08:36:33 -0700 (Wed, 23 Apr 2008) $
// Description: Utility class to reduce complexity of box calculus operations.
//

#ifndef included_hier_BoxTree_C
#define included_hier_BoxTree_C

#include "BoxTree.h"
#include "BoxGraphUtilities.h"
#include "tbox/SAMRAI_MPI.h"
#include "tbox/Utilities.h"

#include <algorithm>
#include <array>
#include <iostream>
#include <iomanip>
#include <numeric>

// Ignore incorrect Intel warning
#ifdef __INTEL_COMPILER
#pragma warning (disable:177)
#endif

namespace SAMRAI {
   namespace hier {

/*
 * ************************************************************************
 *
 * ctors and dtor
 *
 * ************************************************************************
 */

template<int DIM>  BoxTree<DIM>::BoxTree(
   const BoxArray<DIM> & box_array,
   const tbox::Array< tbox::List< IntVector<DIM> > >& box_shifts,
   const ProcessorMapping & box_mapping,
   int min_length)
: d_boxes(box_array),
  d_have_mapping(true)
{
   tbox::Array<int> indices;
   BoxArray<DIM>  boxes;
   BoxGraphUtilities<DIM>::makeBoxesPlusPeriodicBoxes(
      boxes, indices, box_array, box_shifts);

   int len = boxes.getNumberOfBoxes();
   tbox::Array<typename BoxTreeNode<DIM>::Triple> box_triples(len);
   for (int i=0; i<len; ++i) {
      int idx = indices[i];
      box_triples[i].box = boxes[i];
      box_triples[i].idx = idx;
      box_triples[i].owner = box_mapping.getProcessorAssignment(idx);
   }

   buildIndex(box_triples, min_length);
}

template<int DIM>  BoxTree<DIM>::BoxTree(
   const BoxArray<DIM> & box_array,
   const tbox::Array< tbox::List< IntVector<DIM> > >& box_shifts,
   int min_length)
: d_boxes(box_array),
  d_have_mapping(false)
{
   tbox::Array<int> indices;
   BoxArray<DIM>  boxes;
   BoxGraphUtilities<DIM>::makeBoxesPlusPeriodicBoxes(
      boxes, indices, box_array, box_shifts);

   int len = boxes.getNumberOfBoxes();
   tbox::Array<typename BoxTreeNode<DIM>::Triple> box_triples(len);
   for (int i=0; i<len; ++i) {
      int idx = indices[i];
      box_triples[i].box = boxes[i];
      box_triples[i].idx = idx;
      box_triples[i].owner = -1;
   }

   buildIndex(box_triples, min_length);
}

template<int DIM>  BoxTree<DIM>::BoxTree(
   const BoxArray<DIM> & box_array,
   int min_length)
: d_boxes(box_array),
  d_have_mapping(false)
{
   int len = d_boxes.getNumberOfBoxes();
   tbox::Array<typename BoxTreeNode<DIM>::Triple> box_triples(len);
   for (int i=0; i<len; ++i) {
      box_triples[i].box = d_boxes[i];
      box_triples[i].idx = i;
      box_triples[i].owner = -1;
   }

   buildIndex(box_triples, min_length);
}


template<int DIM>  BoxTree<DIM>::~BoxTree()
{
}

/*
 *************************************************************************
 *
 * Routines to return an array of integer indices indicating elements
 * of the box array passed to the ctor that overlap with the specified box.  
 * Depending on which routine is called, the indices will either correspond 
 * to all boxes in the original box array or only those that are local to 
 * this processor. 
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::findOverlapIndices(
   tbox::Array<int>& indices,
   const Box<DIM>& box) const
{
   bool find_local_overlap_indices = false;
   privateFindOverlapIndices(indices, box, find_local_overlap_indices);
}

template<int DIM> void BoxTree<DIM>::findLocalOverlapIndices(
   tbox::Array<int>& indices,
   const Box<DIM>& box) const
{
   if (!d_have_mapping) {
      TBOX_ERROR("BoxTree<DIM>::findLocalOverlapIndices() error!!"
                 << "\n Processor mapping must be passed to class constructor"
                 << "to use this method. None was passed." << std::endl);
   }

   bool find_local_overlap_indices = true;
   privateFindOverlapIndices(indices, box, find_local_overlap_indices);
}

template<int DIM> void BoxTree<DIM>::privateFindOverlapIndices(
   tbox::Array<int>& indices,
   const Box<DIM>& box,
   bool find_local_overlaps) const
{
   std::vector<int> found = findIndices(box);
   if (find_local_overlaps) {
      found.erase(std::remove_if(found.begin(), found.end(),
                                 [this](int t) {
                                    return d_triples[t].owner != d_rank;
                                 }),
                  found.end());
   }

   /*
    * Replace each index in d_triples by the index of its box in d_boxes.
    * An index repeats when its box has periodic images.
    */
   for (int& t : found) {
      t = d_triples[t].idx;
   }
   sortDistinct(found);

   indices.setNull();
   indices.resizeArray(static_cast<int>(found.size()));
   for (int i = 0; i < indices.size(); ++i) {
      indices[i] = found[i];
   }
}

/*
 *************************************************************************
 *
 * Routine that returns a list of boxes that overlap with the argument box.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::findOverlapBoxes(
   BoxList<DIM>& overlap_boxes,
   const Box<DIM>& box) const
{
   overlap_boxes.clearItems();
   std::vector<int> found = findIndices(box);

   // Sorting the indices puts the boxes in query order.
   sortDistinct(found);
   for (int t : found) {
      overlap_boxes.appendItem(d_triples[t].box);
   }
}

/*
 * **************************************************************
 * CAUTION: the semantics of this call differ from that of
 * BoxList::removeIntersections(const BoxList<DIM> takeaway);
 * here, the list that is being modified is the list that is
 * passed as an argument; the "takeaway" list is the list that
 * was passed when the BoxTop object was constructed.
 * **************************************************************
 */

template<int DIM> void BoxTree<DIM>::removeIntersections(BoxList<DIM>& fragments) const
{
   //This will hold boxes in "list" minus the intersection with "takeaway"
   BoxArray<DIM> boxes_in(fragments);
   fragments.clearItems();

   /*
    * Compare each box in "list" against all boxes in "take_away"
    * Note: this is opposite the approach of the current implementation;
    * here, the "take_away" list is the list with which the tree was
    * instantiated.
    */
   int len = boxes_in.getNumberOfBoxes();
   for (int k=0; k<len; ++k) {
      Box<DIM> tryme = boxes_in[k];

      /*
       * Find a shorter list of boxes from "takeaway" that might intersect
       * with "tryme."  Recall that "takeaway" was the BoxList with which
       * this object was instantiated; the next call returns a list of
       * boxes that are in "takeaway," and are also nabors (i.e., overlap with)
       * the "tryme" box.
       */
      BoxList<DIM> nabors;
      findOverlapBoxes(nabors, tryme);
      int nabor_count = nabors.size();

      /*
       * if "tryme" doesn't intersect any boxes on takeaway
       * i.e., if "nabors" is empty" then keep "tryme."
       */
      if (nabor_count == 0) {
        fragments.appendItem(tryme);
      } 

      /*
       * Else, burst up tryme against the nabors.
       * Here, we call the BoxList<DIM> version of
       * removeIntersections.
       */
      else {

         //possibly todo: hand-code a removeIntersections arrays ...
         BoxList<DIM> tryme_burst(tryme);
         tryme_burst.removeIntersections(nabors);
         fragments.copyItems(tryme_burst);
      }
   }
}



/*
 *************************************************************************
 *
 * Build the bounding box hierarchy.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::buildIndex(
   const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
   int min_length)
{
   d_rank = tbox::SAMRAI_MPI::getRank();
   d_triples.reserve(box_triples.size());
   {
      const BoxTreeNode<DIM> tree(box_triples, d_have_mapping, min_length);
      tree.appendTriplesInQueryOrder(d_triples);
   }

   d_leaf_indices.reserve(d_triples.size());
   for (int t = 0; t < static_cast<int>(d_triples.size()); ++t) {
      if (!d_triples[t].box.empty()) {
         d_leaf_indices.push_back(t);
      }
   }
   const int number_boxes = static_cast<int>(d_leaf_indices.size());
   if (number_boxes == 0) {
      return;
   }

   d_nodes.push_back(Node());
   setNode(0, 0, number_boxes);
   splitNode(0);
   d_nodes.shrink_to_fit();
}

/*
 *************************************************************************
 *
 * Initialize a node of the bounding box hierarchy.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::setNode(
   int n,
   int begin,
   int end)
{
   Node& node = d_nodes[n];
   node.box = Box<DIM>();
   for (int i = begin; i < end; ++i) {
      node.box += d_triples[d_leaf_indices[i]].box;
   }
   node.begin = begin;
   node.end = end;
   node.first_child = 0;
   node.number_children = 0;
}

/*
 *************************************************************************
 *
 * Split a node of the bounding box hierarchy.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::splitNode(
   int n)
{
   /*
    * Partition the boxes of node n in two, and each side again,
    * s_split_levels times, but never a side of at most s_max_leaf_boxes
    * boxes.  Each side that results is a child of node n.
    */
   if (d_nodes[n].end - d_nodes[n].begin <= s_max_leaf_boxes) {
      return;
   }
   std::vector<int> cuts = {d_nodes[n].begin, d_nodes[n].end};
   for (int level = 0; level < s_split_levels; ++level) {
      std::vector<int> new_cuts;
      for (int c = 0; c + 1 < static_cast<int>(cuts.size()); ++c) {
         new_cuts.push_back(cuts[c]);
         if (cuts[c + 1] - cuts[c] > s_max_leaf_boxes) {
            new_cuts.push_back(partitionBoxes(cuts[c], cuts[c + 1]));
         }
      }
      new_cuts.push_back(cuts.back());
      cuts.swap(new_cuts);
   }

   const int first_child = static_cast<int>(d_nodes.size());
   const int number_children = static_cast<int>(cuts.size()) - 1;
   d_nodes[n].first_child = first_child;
   d_nodes[n].number_children = number_children;
   d_nodes.resize(first_child + number_children);
   for (int c = 0; c < number_children; ++c) {
      setNode(first_child + c, cuts[c], cuts[c + 1]);
   }
   for (int c = 0; c < number_children; ++c) {
      splitNode(first_child + c);
   }
}

/*
 *************************************************************************
 *
 * Centers of boxes.
 *
 *************************************************************************
 */

template<int DIM> std::int64_t BoxTree<DIM>::center(
   const Box<DIM>& box,
   int d)
{
   return static_cast<std::int64_t>(box.lower(d)) + box.upper(d);
}

/*
 *************************************************************************
 *
 * Partition the boxes of a node in two.
 *
 *************************************************************************
 */

template<int DIM> int BoxTree<DIM>::partitionBoxes(
   int begin,
   int end)
{
   /*
    * Partition at a center in the direction in which the centers spread
    * the most, or else in the next direction that allows it, so that
    * boxes with the same center are on the same side.  If no direction
    * allows it, partition by center in the direction of most spread, and
    * then by index in d_triples, so that the result does not depend on
    * the order of d_leaf_indices.
    */
   std::array<std::int64_t, DIM> lowest;
   std::array<std::int64_t, DIM> highest;
   for (int d = 0; d < DIM; ++d) {
      lowest[d] = highest[d] = center(d_triples[d_leaf_indices[begin]].box, d);
   }
   for (int i = begin + 1; i < end; ++i) {
      for (int d = 0; d < DIM; ++d) {
         const std::int64_t c = center(d_triples[d_leaf_indices[i]].box, d);
         lowest[d] = std::min(lowest[d], c);
         highest[d] = std::max(highest[d], c);
      }
   }

   std::array<int, DIM> directions;
   std::iota(directions.begin(), directions.end(), 0);
   std::stable_sort(directions.begin(), directions.end(),
                    [&lowest, &highest](int a, int b) {
                       return highest[a] - lowest[a] > highest[b] - lowest[b];
                    });
   for (int d : directions) {
      const std::optional<int> cut =
         partitionAtCenter(begin, end, d, lowest[d], highest[d]);
      if (cut) {
         return *cut;
      }
   }

   const int d = directions[0];
   const int middle = begin + (end - begin) / 2;
   std::nth_element(d_leaf_indices.begin() + begin,
                    d_leaf_indices.begin() + middle,
                    d_leaf_indices.begin() + end,
                    [this, d](int s, int t) {
                       const std::int64_t cs = center(d_triples[s].box, d);
                       const std::int64_t ct = center(d_triples[t].box, d);
                       return cs < ct || (cs == ct && s < t);
                    });
   return middle;
}

/*
 *************************************************************************
 *
 * Partition the boxes of a node at a center in one direction.
 *
 *************************************************************************
 */

template<int DIM> std::optional<int> BoxTree<DIM>::partitionAtCenter(
   int begin,
   int end,
   int d,
   std::int64_t lowest,
   std::int64_t highest)
{
   /*
    * The centers in direction d run from lowest to highest.  Each step
    * partitions the boxes at the middle of that range, and keeps the half
    * of the range in which the partition must lie, so it partitions again
    * only the boxes with centers in that half.
    */
   const int quarter = std::max((end - begin) / 4, 1);
   int first = begin;
   int last = end;
   while (lowest < highest) {
      const std::int64_t middle = lowest + (highest - lowest + 1) / 2;
      const int cut = static_cast<int>(
         std::partition(d_leaf_indices.begin() + first,
                        d_leaf_indices.begin() + last,
                        [this, d, middle](int t) {
                           return center(d_triples[t].box, d) < middle;
                        }) -
         d_leaf_indices.begin());
      if (cut < begin + quarter) {
         first = cut;
         lowest = middle;
      } else if (cut > end - quarter) {
         last = cut;
         highest = middle - 1;
      } else {
         return cut;
      }
   }
   return std::nullopt;
}

/*
 *************************************************************************
 *
 * Find the boxes that intersect a box.
 *
 *************************************************************************
 */

template<int DIM> std::vector<int> BoxTree<DIM>::findIndices(
   const Box<DIM>& box) const
{
   std::vector<int> indices;
   // Most queries find fewer boxes than this.
   indices.reserve(16);
   if (d_nodes.empty() || box.empty()) {
      return indices;
   }
   appendIndices(box, 0, indices);

#ifdef DEBUG_CHECK_ASSERTIONS
   /*
    * Check against a search of every box.  The leaves do not share boxes,
    * so the result has no repeats, and it is complete if it has as many
    * boxes as the search finds.
    */
   int number_intersecting = 0;
   for (const auto& triple : d_triples) {
      if (box.intersects(triple.box)) {
         ++number_intersecting;
      }
   }
   TBOX_ASSERT(number_intersecting == static_cast<int>(indices.size()));
   for (int t : indices) {
      TBOX_ASSERT(box.intersects(d_triples[t].box));
   }
#endif

   return indices;
}

/*
 *************************************************************************
 *
 * Search the bounding box hierarchy from one node down.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::appendIndices(
   const Box<DIM>& box,
   int n,
   std::vector<int>& indices) const
{
   const Node& node = d_nodes[n];
   if (!box.intersects(node.box)) {
      return;
   }
   if (box.contains(node.box)) {
      indices.insert(indices.end(),
                     d_leaf_indices.begin() + node.begin,
                     d_leaf_indices.begin() + node.end);
   } else if (node.number_children == 0) {
      for (int i = node.begin; i < node.end; ++i) {
         if (box.intersects(d_triples[d_leaf_indices[i]].box)) {
            indices.push_back(d_leaf_indices[i]);
         }
      }
   } else {
      for (int c = node.first_child;
           c < node.first_child + node.number_children; ++c) {
         appendIndices(box, c, indices);
      }
   }
}

/*
 *************************************************************************
 *
 * Sort query results.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::sortDistinct(
   std::vector<int>& values)
{
   /*
    * When there are many values close together, sort them by counting:
    * set a flag for each value in the range from the smallest value to the
    * largest, and read back the values whose flags are set, in order.  This
    * takes time proportional to the number of values and the size of the
    * range, rather than n log n.  Otherwise, use std::sort() and
    * std::unique().
    */
   constexpr int min_values_to_count = 32;
   constexpr int max_range_per_value = 16;
   if (static_cast<int>(values.size()) >= min_values_to_count) {
      const auto extremes = std::minmax_element(values.begin(), values.end());
      const int lowest = *extremes.first;
      const std::int64_t range =
         static_cast<std::int64_t>(*extremes.second) - lowest + 1;
      if (range <= static_cast<std::int64_t>(max_range_per_value) *
                      static_cast<std::int64_t>(values.size())) {
         std::vector<char> flags(range, 0);
         for (int v : values) {
            flags[v - lowest] = 1;
         }
         values.clear();
         for (int f = 0; f < range; ++f) {
            if (flags[f]) {
               values.push_back(lowest + f);
            }
         }
         return;
      }
   }
   std::sort(values.begin(), values.end());
   values.erase(std::unique(values.begin(), values.end()), values.end());
}

}
}

#endif
