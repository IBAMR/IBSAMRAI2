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
   /*
    * Each thread keeps its list between queries, so that a query usually
    * needs no new memory.
    */
   static thread_local std::vector<int> found;
   findPositions(box, found);

   // Replace the positions by the indices of their entries, in place.
   std::size_t number_found = 0;
   for (std::size_t f = 0; f < found.size(); ++f) {
      const int position = found[f];
      if (!find_local_overlaps || d_leaf_owners[position] == d_rank) {
         found[number_found++] = d_leaf_indices[position];
      }
   }
   found.resize(number_found);
   sortDistinct(found);

   indices.setNull();
   indices.resizeArray(static_cast<int>(found.size()));
   for (std::size_t i = 0; i < found.size(); ++i) {
      indices[static_cast<int>(i)] = found[i];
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
   // As in privateFindOverlapIndices(), each thread keeps its list.
   static thread_local std::vector<int> found;
   findPositions(box, found);

   /*
    * Replace the positions by their entries and sort those, unless the
    * index is a single leaf, whose entries are found in order.  Then build
    * each box from the bounds the search has just read.
    */
   for (std::size_t f = 0; f < found.size(); ++f) {
      found[f] = d_leaf_entries[found[f]];
   }
   if (d_nodes.size() > 1) {
      sortDistinct(found);
   }
   Box<DIM> overlap_box;
   for (std::size_t f = 0; f < found.size(); ++f) {
      const Bounds& bounds = d_leaf_bounds[d_entry_positions[found[f]]];
      for (int d = 0; d < DIM; ++d) {
         overlap_box.lower(d) = bounds.lower[d];
         overlap_box.upper(d) = bounds.upper[d];
      }
      overlap_boxes.appendItem(overlap_box);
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
 * Build the tree only to number the triples in the order of its queries,
 * and index them in a bounding box hierarchy.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::buildIndex(
   const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
   int min_length)
{
   d_rank = tbox::SAMRAI_MPI::getRank();
   std::vector<typename BoxTreeNode<DIM>::Triple> triples;
   triples.reserve(box_triples.size());
   {
      const BoxTreeNode<DIM> tree(box_triples, d_have_mapping, min_length);
      tree.appendTriplesInQueryOrder(triples);
   }

   /*
    * The build partitions d_leaf_entries in place, so that the entries of
    * each node are adjacent.
    */
   const int num_entries = static_cast<int>(triples.size());
   std::vector<Bounds> entry_bounds(num_entries);
   d_leaf_entries.reserve(num_entries);
   for (int i = 0; i < num_entries; ++i) {
      if (!triples[i].box.empty()) {
         setBounds(entry_bounds[i], triples[i].box);
         d_leaf_entries.push_back(i);
      }
   }
   const int num_indexed = static_cast<int>(d_leaf_entries.size());
   d_entry_positions.assign(num_entries, -1);
   if (num_indexed == 0) {
      return;
   }

   /*
    * A uniform layout needs about 0.4 nodes per entry, and many equal
    * boxes need up to 0.6.
    */
   d_nodes.reserve(num_indexed / 2 + 1);
   d_nodes.push_back(Node());
   setNode(0, entry_bounds, 0, num_indexed);
   if (num_indexed > s_max_single_leaf_entries) {
      splitNode(0, entry_bounds);
   }
   d_nodes.shrink_to_fit();

   /*
    * List the entries of each leaf in increasing order, so that a query
    * finds them nearly sorted, and fill in the other leaf arrays in the
    * same order.
    */
   for (std::size_t n = 0; n < d_nodes.size(); ++n) {
      if (d_nodes[n].number_children == 0) {
         std::sort(d_leaf_entries.begin() + d_nodes[n].begin,
                   d_leaf_entries.begin() + d_nodes[n].end);
      }
   }
   d_leaf_bounds.resize(num_indexed);
   d_leaf_indices.resize(num_indexed);
   if (d_have_mapping) {
      d_leaf_owners.resize(num_indexed);
   }
   for (int p = 0; p < num_indexed; ++p) {
      const int entry = d_leaf_entries[p];
      d_leaf_bounds[p] = entry_bounds[entry];
      d_leaf_indices[p] = triples[entry].idx;
      if (d_have_mapping) {
         d_leaf_owners[p] = triples[entry].owner;
      }
      d_entry_positions[entry] = p;
   }
}

/*
 * Set node n to hold the entries at positions [begin, end), with no
 * children.
 */
template<int DIM> void BoxTree<DIM>::setNode(
   int n,
   const std::vector<Bounds>& entry_bounds,
   int begin,
   int end)
{
   Node& node = d_nodes[n];
   node.begin = begin;
   node.end = end;
   node.first_child = 0;
   node.number_children = 0;
   node.bounds = entry_bounds[d_leaf_entries[begin]];
   for (int e = begin + 1; e < end; ++e) {
      const Bounds& bounds = entry_bounds[d_leaf_entries[e]];
      for (int d = 0; d < DIM; ++d) {
         node.bounds.lower[d] =
            std::min(node.bounds.lower[d], bounds.lower[d]);
         node.bounds.upper[d] =
            std::max(node.bounds.upper[d], bounds.upper[d]);
      }
   }
}

/*
 * Unless node n has at most s_max_leaf_entries, cut its entries in two
 * s_split_levels times, cutting only parts larger than a leaf, and give
 * node n a child for each part.  The children of a node are adjacent in
 * d_nodes, so a query tests their bounds in turn.
 */
template<int DIM> void BoxTree<DIM>::splitNode(
   int n,
   const std::vector<Bounds>& entry_bounds)
{
   if (d_nodes[n].end - d_nodes[n].begin <= s_max_leaf_entries) {
      return;
   }
   int cuts[(1 << s_split_levels) + 1];
   int number_cuts = 2;
   cuts[0] = d_nodes[n].begin;
   cuts[1] = d_nodes[n].end;
   for (int level = 0; level < s_split_levels; ++level) {
      int new_cuts[(1 << s_split_levels) + 1];
      int number_new_cuts = 0;
      for (int p = 0; p + 1 < number_cuts; ++p) {
         const int begin = cuts[p];
         const int end = cuts[p + 1];
         new_cuts[number_new_cuts++] = begin;
         if (end - begin > s_max_leaf_entries) {
            new_cuts[number_new_cuts++] =
               splitEntries(entry_bounds, begin, end);
         }
      }
      new_cuts[number_new_cuts++] = cuts[number_cuts - 1];
      std::copy(new_cuts, new_cuts + number_new_cuts, cuts);
      number_cuts = number_new_cuts;
   }

   const int first_child = static_cast<int>(d_nodes.size());
   const int number_children = number_cuts - 1;
   d_nodes[n].first_child = first_child;
   d_nodes[n].number_children = number_children;
   d_nodes.resize(first_child + number_children);
   for (int c = 0; c < number_children; ++c) {
      setNode(first_child + c, entry_bounds, cuts[c], cuts[c + 1]);
   }
   for (int c = 0; c < number_children; ++c) {
      splitNode(first_child + c, entry_bounds);
   }
}

/*
 * Partition d_leaf_entries[begin, end) in two by the centers of their
 * boxes and return the position of the cut, which leaves at least a
 * quarter of the entries, and at least one, on each side.  The cut lies
 * between two values of the centers in the direction in which they spread
 * the most, or else in the next direction that allows such a cut, so that
 * no center has entries on both sides, which would give the sides
 * overlapping bounds.
 */
template<int DIM> int BoxTree<DIM>::splitEntries(
   const std::vector<Bounds>& entry_bounds,
   int begin,
   int end)
{
   std::int64_t lowest[DIM], highest[DIM];
   for (int d = 0; d < DIM; ++d) {
      lowest[d] = highest[d] = center(entry_bounds[d_leaf_entries[begin]], d);
   }
   for (int e = begin + 1; e < end; ++e) {
      const Bounds& bounds = entry_bounds[d_leaf_entries[e]];
      for (int d = 0; d < DIM; ++d) {
         const std::int64_t c = center(bounds, d);
         lowest[d] = std::min(lowest[d], c);
         highest[d] = std::max(highest[d], c);
      }
   }

   // Order the directions by decreasing spread, ties by direction.
   int directions[DIM];
   for (int i = 0; i < DIM; ++i) {
      directions[i] = i;
      for (int j = i; j > 0; --j) {
         const int d = directions[j];
         const int e = directions[j - 1];
         if (highest[d] - lowest[d] <= highest[e] - lowest[e]) {
            break;
         }
         directions[j] = e;
         directions[j - 1] = d;
      }
   }

   int undecided_begin = begin;
   int undecided_end = end;
   for (int i = 0; i < DIM; ++i) {
      const int d = directions[i];
      const int cut = cutBetweenCenters(entry_bounds, begin, end, d,
                                        lowest[d], highest[d],
                                        undecided_begin, undecided_end);
      if (cut >= 0) {
         return cut;
      }
   }

   /*
    * No direction allows such a cut.  Find again, if another direction was
    * tried since, the entries that share one center in the direction of
    * most spread, at which a cut at either end of them leaves fewer than a
    * quarter on one side.  Cut through them by entry number: as the
    * numbers are distinct, the entries on each side do not depend on how
    * std::nth_element() orders them.
    */
   if (DIM > 1) {
      const int d = directions[0];
      cutBetweenCenters(entry_bounds, begin, end, d, lowest[d], highest[d],
                        undecided_begin, undecided_end);
   }
   const int middle = begin + (end - begin) / 2;
   std::nth_element(d_leaf_entries.begin() + undecided_begin,
                    d_leaf_entries.begin() + middle,
                    d_leaf_entries.begin() + undecided_end);
   return middle;
}

/*
 * Look for a cut of d_leaf_entries[begin, end) between two values of the
 * centers in direction d, whose values run from lowest to highest, that
 * leaves at least a quarter of the entries, and at least one, on each
 * side.  Return the position of the cut, or -1 if there is none; then
 * [undecided_begin, undecided_end) holds the entries that share the center
 * where the cut would have to fall.
 *
 * The entries of [undecided_begin, undecided_end) have centers from low
 * to high; those before have centers below low, and those after above
 * high.  Each pass partitions the undecided entries at the middle of
 * low..high and keeps the half in which the cut must lie, so there is at
 * most one pass per bit of high - low.  On a grid of patches the first
 * pass usually finds the cut, between two rows.
 */
template<int DIM> int BoxTree<DIM>::cutBetweenCenters(
   const std::vector<Bounds>& entry_bounds,
   int begin,
   int end,
   int d,
   std::int64_t lowest,
   std::int64_t highest,
   int& undecided_begin,
   int& undecided_end)
{
   const int quarter = std::max((end - begin) / 4, 1);
   const int fewest = begin + quarter;
   const int most = end - quarter;
   undecided_begin = begin;
   undecided_end = end;
   std::int64_t low = lowest;
   std::int64_t high = highest;
   while (low < high) {
      const std::int64_t middle_center = low + (high - low + 1) / 2;
      int cut = undecided_begin;
      for (int e = undecided_begin; e < undecided_end; ++e) {
         const int entry = d_leaf_entries[e];
         if (center(entry_bounds[entry], d) < middle_center) {
            d_leaf_entries[e] = d_leaf_entries[cut];
            d_leaf_entries[cut] = entry;
            ++cut;
         }
      }
      if (fewest <= cut && cut <= most) {
         return cut;
      }
      if (cut < fewest) {
         undecided_begin = cut;
         low = middle_center;
      } else {
         undecided_end = cut;
         high = middle_center - 1;
      }
   }
   return -1;
}

/*
 *************************************************************************
 *
 * Find the entries that intersect a region.
 *
 *************************************************************************
 */

template<int DIM> void BoxTree<DIM>::findPositions(
   const Box<DIM>& region,
   std::vector<int>& positions) const
{
   positions.clear();
   if (d_nodes.empty() || region.empty()) {
      return;
   }
   Bounds query;
   setBounds(query, region);

   /*
    * A node is pushed only after its bounds pass, and each pop pushes at
    * most 2^s_split_levels - 1 nodes more than it removes, so the stack
    * holds at most (2^s_split_levels - 1) * depth + 1 nodes.  A cut of m
    * entries leaves at most m - max(m / 4, 1) on a side, and a chain of
    * such cuts takes fewer than 2^31 entries down to a leaf of
    * s_max_leaf_entries = 4 in at most 72 cuts, so the index is at most
    * 72 / s_split_levels + 2 levels deep.  A smaller s_max_leaf_entries
    * needs a larger bound.
    */
   const int stack_size = (1 << s_split_levels) * (72 / s_split_levels + 2);
   int stack[stack_size];
   int top = 0;
   const Node* const nodes = &d_nodes[0];
   const Bounds* const leaf_bounds = &d_leaf_bounds[0];

   /*
    * To take every entry of a node, std::iota() writes its positions.  It
    * takes the first position by value, unlike a loop over the node's
    * range, which the compiler may read again after every write.
    */
   if (contains(query, nodes[0].bounds)) {
      positions.resize(nodes[0].end);
      std::iota(positions.begin(), positions.end(), 0);
      return;
   }
   if (intersects(nodes[0].bounds, query)) {
      stack[top++] = 0;
   }
   while (top > 0) {
      const Node& node = nodes[stack[--top]];
      if (node.number_children == 0) {
         for (int p = node.begin; p < node.end; ++p) {
            if (intersects(leaf_bounds[p], query)) {
               positions.push_back(p);
            }
         }
         continue;
      }
      const int last_child = node.first_child + node.number_children;
      for (int c = node.first_child; c < last_child; ++c) {
         const Bounds& bounds = nodes[c].bounds;
         if (!intersects(bounds, query)) {
            continue;
         }
         if (contains(query, bounds)) {
            const std::size_t number_found = positions.size();
            positions.resize(number_found + nodes[c].end - nodes[c].begin);
            std::iota(positions.begin() + number_found, positions.end(),
                      nodes[c].begin);
         } else {
#ifdef DEBUG_CHECK_ASSERTIONS
            TBOX_ASSERT(top < stack_size);
#endif
            stack[top++] = c;
         }
      }
   }
}

/*
 * Sort values, which are not negative, and remove repeats.  If there are
 * at least min_bitmap_values values and they span no more 64-bit words
 * than there are values, mark them in a bitmap and read them back in
 * order, at a cost that grows with the span / 64 and the number of values
 * rather than with n log n.  A bitmap of more than local_bitmap_words
 * words is allocated.
 */
template<int DIM> void BoxTree<DIM>::sortDistinct(std::vector<int>& values)
{
   const int min_bitmap_values = 8;
   const int local_bitmap_words = 64;
   const int number_values = static_cast<int>(values.size());
   if (number_values < 2) {
      return;
   }
   int lowest = values[0];
   int highest = values[0];
   for (int v = 1; v < number_values; ++v) {
      lowest = std::min(lowest, values[v]);
      highest = std::max(highest, values[v]);
   }
   const int number_words = (highest - lowest) / 64 + 1;
   if (number_values < min_bitmap_values || number_words > number_values) {
      std::sort(values.begin(), values.end());
      values.erase(std::unique(values.begin(), values.end()), values.end());
      return;
   }

   unsigned long long local_words[local_bitmap_words];
   std::vector<unsigned long long> allocated_words;
   unsigned long long* words = local_words;
   if (number_words > local_bitmap_words) {
      allocated_words.resize(number_words);
      words = &allocated_words[0];
   } else {
      std::fill(words, words + number_words, 0ULL);
   }
   for (int v = 0; v < number_values; ++v) {
      const int offset = values[v] - lowest;
      words[offset / 64] |= 1ULL << (offset % 64);
   }
   values.clear();
   for (int w = 0; w < number_words; ++w) {
      unsigned long long bits = words[w];
      while (bits != 0) {
         values.push_back(lowest + 64 * w + lowestBit(bits));
         bits &= bits - 1;
      }
   }
}

/*
 * Return the position of the lowest set bit of bits, which is not zero.
 */
template<int DIM> int BoxTree<DIM>::lowestBit(unsigned long long bits)
{
#if defined(__GNUC__)
   return __builtin_ctzll(bits);
#else
   int position = 0;
   while ((bits & 1ULL) == 0) {
      bits >>= 1;
      ++position;
   }
   return position;
#endif
}

/*
 *************************************************************************
 *
 * Operations on the bounds of boxes.
 *
 *************************************************************************
 */

/*
 * Set bounds to the bounds of box.
 */
template<int DIM> void BoxTree<DIM>::setBounds(
   Bounds& bounds,
   const Box<DIM>& box)
{
   for (int d = 0; d < DIM; ++d) {
      bounds.lower[d] = box.lower(d);
      bounds.upper[d] = box.upper(d);
   }
}

/*
 * Return twice the center of bounds in direction d, which is an integer.
 */
template<int DIM> std::int64_t BoxTree<DIM>::center(
   const Bounds& bounds,
   int d)
{
   return static_cast<std::int64_t>(bounds.lower[d]) + bounds.upper[d];
}

/*
 * Return whether a and b share a cell.  The tests are combined without
 * branches, which is faster when the outcome is hard to predict.
 */
template<int DIM> bool BoxTree<DIM>::intersects(
   const Bounds& a,
   const Bounds& b)
{
   bool apart = false;
   for (int d = 0; d < DIM; ++d) {
      apart = apart | (a.lower[d] > b.upper[d]) | (b.lower[d] > a.upper[d]);
   }
   return !apart;
}

/*
 * Return whether a holds every cell of b.
 */
template<int DIM> bool BoxTree<DIM>::contains(
   const Bounds& a,
   const Bounds& b)
{
   bool outside = false;
   for (int d = 0; d < DIM; ++d) {
      outside = outside | (b.lower[d] < a.lower[d]) |
                (b.upper[d] > a.upper[d]);
   }
   return !outside;
}

}
}

#endif
