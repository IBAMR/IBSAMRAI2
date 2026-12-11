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
#include "tbox/MathUtilities.h"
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
   std::sort(found.begin(), found.end());
   found.erase(std::unique(found.begin(), found.end()), found.end());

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
   std::sort(found.begin(), found.end());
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
   const int number_triples = box_triples.size();
   std::vector<int> order(number_triples);
   std::iota(order.begin(), order.end(), 0);
   std::vector<int> scratch(number_triples);
   orderAsBoxTreeNode(box_triples,
                      tbox::MathUtilities<int>::Max(min_length, 1),
                      DIM - 1, 0, number_triples, order, scratch);
   d_triples.reserve(number_triples);
   for (int i = 0; i < number_triples; ++i) {
      d_triples.push_back(box_triples[order[i]]);
   }

   d_leaf_indices.reserve(d_triples.size());
   d_twice_centers.resize(d_triples.size());
   for (int t = 0; t < static_cast<int>(d_triples.size()); ++t) {
      const Box<DIM>& box = d_triples[t].box;
      if (!box.empty()) {
         d_leaf_indices.push_back(t);
         for (int d = 0; d < DIM; ++d) {
            d_twice_centers[t][d] =
               static_cast<std::int64_t>(box.lower(d)) + box.upper(d);
         }
      }
   }
   const int number_boxes = static_cast<int>(d_leaf_indices.size());
   if (number_boxes > 0) {
      d_nodes.push_back(Node());
      setNode(0, 0, number_boxes);
      splitNode(0);
      d_nodes.shrink_to_fit();
   }
   // The centers are needed only to build the hierarchy.
   std::vector< std::array<std::int64_t, DIM> >().swap(d_twice_centers);
}

/*
 *************************************************************************
 *
 * Put the triples in the order in which a BoxTreeNode tree of them would
 * list them.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::orderAsBoxTreeNode(
   const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
   int min_length,
   int d,
   int begin,
   int end,
   std::vector<int>& order,
   std::vector<int>& scratch)
{
   /*
    * A BoxTreeNode with more than min_length boxes, cutting in direction
    * d > 0, lists first the boxes that straddle the middle of their
    * bounding box in direction d, then those below it, then those above
    * it, each group as a BoxTreeNode cutting in direction d - 1 would.
    * Otherwise it lists the boxes as they are.
    */
   if (end - begin <= min_length || d == 0) {
      return;
   }

   int lowest = tbox::MathUtilities<int>::getMax();
   int highest = tbox::MathUtilities<int>::getMin();
   for (int i = begin; i < end; ++i) {
      const Box<DIM>& box = box_triples[order[i]].box;
      if (!box.empty()) {
         lowest = tbox::MathUtilities<int>::Min(lowest, box.lower(d));
         highest = tbox::MathUtilities<int>::Max(highest, box.upper(d));
      }
   }
   const int mid = (lowest + highest) / 2;

   int number_straddling = 0;
   int number_below = 0;
   for (int i = begin; i < end; ++i) {
      const Box<DIM>& box = box_triples[order[i]].box;
      if (box.upper(d) <= mid) {
         ++number_below;
      } else if (box.lower(d) <= mid) {
         ++number_straddling;
      }
   }
   const int first_below = begin + number_straddling;
   const int first_above = first_below + number_below;
   int straddling = begin;
   int below = first_below;
   int above = first_above;
   for (int i = begin; i < end; ++i) {
      const Box<DIM>& box = box_triples[order[i]].box;
      if (box.upper(d) <= mid) {
         scratch[below++] = order[i];
      } else if (box.lower(d) <= mid) {
         scratch[straddling++] = order[i];
      } else {
         scratch[above++] = order[i];
      }
   }
   std::copy(scratch.begin() + begin, scratch.begin() + end,
             order.begin() + begin);

   orderAsBoxTreeNode(box_triples, min_length, d - 1, begin, first_below,
                      order, scratch);
   orderAsBoxTreeNode(box_triples, min_length, d - 1, first_below,
                      first_above, order, scratch);
   orderAsBoxTreeNode(box_triples, min_length, d - 1, first_above, end,
                      order, scratch);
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
      const int begin = d_nodes[n].begin;
      Box<DIM>& box = d_nodes[n].box;
      box = d_triples[d_leaf_indices[begin]].box;
      for (int i = begin + 1; i < d_nodes[n].end; ++i) {
         growToContain(box, d_triples[d_leaf_indices[i]].box);
      }
      return;
   }
   std::array<int, s_max_children + 1> cuts;
   cuts[0] = d_nodes[n].begin;
   cuts[1] = d_nodes[n].end;
   int number_cuts = 2;
   for (int level = 0; level < s_split_levels; ++level) {
      std::array<int, s_max_children + 1> new_cuts;
      int number_new_cuts = 0;
      for (int c = 0; c + 1 < number_cuts; ++c) {
         new_cuts[number_new_cuts++] = cuts[c];
         if (cuts[c + 1] - cuts[c] > s_max_leaf_boxes) {
            new_cuts[number_new_cuts++] = partitionBoxes(cuts[c], cuts[c + 1]);
         }
      }
      new_cuts[number_new_cuts++] = cuts[number_cuts - 1];
      cuts = new_cuts;
      number_cuts = number_new_cuts;
   }

   const int first_child = static_cast<int>(d_nodes.size());
   const int number_children = number_cuts - 1;
   d_nodes[n].first_child = first_child;
   d_nodes[n].number_children = number_children;
   d_nodes.resize(first_child + number_children);
   for (int c = 0; c < number_children; ++c) {
      setNode(first_child + c, cuts[c], cuts[c + 1]);
   }
   for (int c = 0; c < number_children; ++c) {
      splitNode(first_child + c);
   }
   Box<DIM>& box = d_nodes[n].box;
   box = d_nodes[first_child].box;
   for (int c = 1; c < number_children; ++c) {
      growToContain(box, d_nodes[first_child + c].box);
   }
}

/*
 *************************************************************************
 *
 * Grow a bounding box to contain a box.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::growToContain(
   Box<DIM>& bounding_box,
   const Box<DIM>& box)
{
   bounding_box.lower().min(box.lower());
   bounding_box.upper().max(box.upper());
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
    * Cut between two different centers, so that boxes with the same
    * center stay on one side, leaving at least a quarter of the boxes on
    * each side.  Try the directions in order of decreasing spread of the
    * centers, the lower direction first if two spreads are equal.  If no
    * direction has such a cut, split at the median center in the direction
    * of most spread, breaking ties by index in d_triples so that the
    * result does not depend on the order of d_leaf_indices.
    */
   std::array<std::int64_t, DIM> lowest;
   std::array<std::int64_t, DIM> highest;
   for (int d = 0; d < DIM; ++d) {
      lowest[d] = highest[d] = d_twice_centers[d_leaf_indices[begin]][d];
   }
   for (int i = begin + 1; i < end; ++i) {
      for (int d = 0; d < DIM; ++d) {
         const std::int64_t c = d_twice_centers[d_leaf_indices[i]][d];
         lowest[d] = std::min(lowest[d], c);
         highest[d] = std::max(highest[d], c);
      }
   }

   std::array<int, DIM> directions;
   std::iota(directions.begin(), directions.end(), 0);
   std::sort(directions.begin(), directions.end(),
             [&lowest, &highest](int a, int b) {
                const std::int64_t spread_a = highest[a] - lowest[a];
                const std::int64_t spread_b = highest[b] - lowest[b];
                return spread_a > spread_b || (spread_a == spread_b && a < b);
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
                       const std::int64_t cs = d_twice_centers[s][d];
                       const std::int64_t ct = d_twice_centers[t][d];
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
    * partitions the boxes at the middle of that range, and continues in the
    * half of the range in which the partition must lie, so it partitions
    * again only the boxes with centers in that half.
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
                           return d_twice_centers[t][d] < middle;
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
   if (d_nodes.empty() || box.empty()) {
      return indices;
   }
   // Most queries find fewer boxes than this.
   indices.reserve(16);
   if (meet(box, d_nodes[0].box)) {
      appendIndices(box, 0, indices);
   }

#ifdef DEBUG_CHECK_ASSERTIONS
   /*
    * When there are few boxes and periodic images, check against a search
    * of all of them.  The leaves do not share boxes, so the result has no
    * repeats, and it is complete if it has as many boxes as the search
    * finds.  When there are more, the search would cost more than the
    * query, so only the boxes found are checked.
    */
   if (static_cast<int>(d_triples.size()) <= s_max_boxes_searched_in_check) {
      int number_intersecting = 0;
      for (const auto& triple : d_triples) {
         if (box.intersects(triple.box)) {
            ++number_intersecting;
         }
      }
      TBOX_ASSERT(number_intersecting == static_cast<int>(indices.size()));
   }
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
   /*
    * Node n meets box.  Most children of a node miss a small box, so each
    * child is tested here rather than in a call of its own.
    */
   const Node& node = d_nodes[n];
   if (encloses(box, node.box)) {
      indices.insert(indices.end(),
                     d_leaf_indices.begin() + node.begin,
                     d_leaf_indices.begin() + node.end);
   } else if (node.number_children == 0) {
      for (int i = node.begin; i < node.end; ++i) {
         if (meet(box, d_triples[d_leaf_indices[i]].box)) {
            indices.push_back(d_leaf_indices[i]);
         }
      }
   } else {
      for (int c = node.first_child;
           c < node.first_child + node.number_children; ++c) {
         if (meet(box, d_nodes[c].box)) {
            appendIndices(box, c, indices);
         }
      }
   }
}

/*
 *************************************************************************
 *
 * Box tests for the search.  Box::intersects() and Box::contains() give
 * the same answers for nonempty boxes, but compile to slower code.
 *
 *************************************************************************
 */

template<int DIM> bool BoxTree<DIM>::meet(
   const Box<DIM>& a,
   const Box<DIM>& b)
{
   for (int d = 0; d < DIM; ++d) {
      if (a.upper(d) < b.lower(d) || b.upper(d) < a.lower(d)) {
         return false;
      }
   }
   return true;
}

template<int DIM> bool BoxTree<DIM>::encloses(
   const Box<DIM>& a,
   const Box<DIM>& b)
{
   for (int d = 0; d < DIM; ++d) {
      if (b.lower(d) < a.lower(d) || a.upper(d) < b.upper(d)) {
         return false;
      }
   }
   return true;
}

}
}

#endif
