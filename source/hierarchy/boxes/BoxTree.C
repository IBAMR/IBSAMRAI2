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
#include "tbox/MathUtilities.h"
#include "tbox/Utilities.h"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>

// Ignore incorrect Intel warning
#ifdef __INTEL_COMPILER
#pragma warning (disable:177)
#endif

namespace SAMRAI {
   namespace hier {

/*
 * BoxTreeNode finds the midpoint of a span by adding its two ends, and
 * BoxTree adds a bin size of up to the span to the span.  Either sum
 * could overflow without these limits.
 */
template<int DIM> bool BoxTree<DIM>::canHold(const Box<DIM>& box,
                                             const int width)
{
   for (int id = 0; id < DIM; id++) {
      const std::int64_t lower =
         static_cast<std::int64_t>(box.lower(id)) - width;
      const std::int64_t upper =
         static_cast<std::int64_t>(box.upper(id)) + width;
      if ( (lower < -(INT_MAX/2)) || (upper > INT_MAX/2) ||
           (upper - lower + 1 > INT_MAX/2) ) {
         return(false);
      }
   }
   return(true);
}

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
  d_have_mapping(true),
  d_min_length(min_length),
  d_growth(0),
  d_boxes_changed(false)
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
  d_have_mapping(false),
  d_min_length(min_length),
  d_growth(0),
  d_boxes_changed(false)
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
  d_have_mapping(false),
  d_min_length(min_length),
  d_growth(0),
  d_boxes_changed(false)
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
   if (d_boxes_changed) {
      findChangedOverlapIndices(d_found_indices, box);
      indices.setNull();
      indices.resizeArray(static_cast<int>(d_found_indices.size()));
      for (std::size_t i = 0; i < d_found_indices.size(); ++i) {
         indices[static_cast<int>(i)] = d_found_indices[i];
      }
      return;
   }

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
   std::vector<int> entries;
   findEntries(box, entries);

   std::vector<int> found;
   found.reserve(entries.size());
   for (std::size_t e = 0; e < entries.size(); ++e) {
      if (!find_local_overlaps || d_entry_owners[entries[e]] == d_rank) {
         found.push_back(d_entry_indices[entries[e]]);
      }
   }
   std::sort(found.begin(), found.end());
   found.erase(std::unique(found.begin(), found.end()), found.end());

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
   if (d_boxes_changed) {
      findChangedOverlapIndices(d_found_indices, box);
      for (std::size_t i = 0; i < d_found_indices.size(); ++i) {
         overlap_boxes.appendItem(d_current_boxes[d_found_indices[i]]);
      }
      return;
   }

   std::vector<int> entries;
   findEntries(box, entries);
   for (std::size_t e = 0; e < entries.size(); ++e) {
      overlap_boxes.appendItem(d_entry_boxes[entries[e]]);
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
 * Routines to change the boxes.  The class documentation describes how
 * the index and the list of changed boxes work together.
 *
 *************************************************************************
 */

template<int DIM> int BoxTree<DIM>::getNumberOfIndices() const
{
   if (d_boxes_changed) {
      return(static_cast<int>(d_current_boxes.size()));
   }
   return(d_boxes.getNumberOfBoxes());
}

template<int DIM> Box<DIM> BoxTree<DIM>::getBox(const int index) const
{
   TBOX_ASSERT(0 <= index && index < getNumberOfIndices());
   if (d_boxes_changed) {
      return(d_current_boxes[index]);
   }
   return(d_boxes[index]);
}

template<int DIM> bool BoxTree<DIM>::isRemoved(const int index) const
{
   TBOX_ASSERT(0 <= index && index < getNumberOfIndices());
   return(d_boxes_changed && d_removed[index]);
}

template<int DIM> BoxList<DIM> BoxTree<DIM>::getBoxes() const
{
   BoxList<DIM> result;
   for (int index = 0; index < getNumberOfIndices(); ++index) {
      if (!isRemoved(index)) {
         result.appendItem(getBox(index));
      }
   }
   return(result);
}

template<int DIM> void BoxTree<DIM>::setGrowth(const IntVector<DIM>& growth)
{
   TBOX_ASSERT(!d_boxes_changed);
   TBOX_ASSERT(growth >= IntVector<DIM>(0));
   d_growth = growth;
}

template<int DIM> int BoxTree<DIM>::addBox(const Box<DIM>& box)
{
   startChanges();
   const int index = getNumberOfIndices();
   d_current_boxes.push_back(box);
   d_removed.push_back(false);
   d_entry_of_box.push_back(-1);
   addToChangedList(index);
   return(index);
}

template<int DIM> void BoxTree<DIM>::replaceBox(
   const int index,
   const Box<DIM>& box)
{
   startChanges();
   TBOX_ASSERT(0 <= index && index < getNumberOfIndices());
   TBOX_ASSERT(!d_removed[index]);
   d_current_boxes[index] = box;
   const int e = d_entry_of_box[index];
   if (e >= 0 && !Box<DIM>::grow(d_entry_boxes[e], d_growth).contains(box)) {
      d_entry_of_box[index] = -1;
      addToChangedList(index);
   }
}

template<int DIM> void BoxTree<DIM>::removeBox(const int index)
{
   startChanges();
   TBOX_ASSERT(0 <= index && index < getNumberOfIndices());
   TBOX_ASSERT(!d_removed[index]);
   d_removed[index] = true;
}

/*
 * A box in the index lies within the growth of its box there, so the
 * index is searched with the grown box.  The boxes in the changed list
 * are tested one by one.
 */
template<int DIM> void BoxTree<DIM>::findChangedOverlapIndices(
   std::vector<int>& found,
   const Box<DIM>& box) const
{
   std::vector<int>& entries = d_found_entries;
   findEntries(Box<DIM>::grow(box, d_growth), entries);
   found.clear();
   for (std::size_t e = 0; e < entries.size(); ++e) {
      const int index = d_entry_indices[entries[e]];
      if (d_entry_of_box[index] >= 0 && !d_removed[index] &&
          d_current_boxes[index].intersects(box)) {
         found.push_back(index);
      }
   }
   for (std::size_t k = 0; k < d_changed_list.size(); ++k) {
      const int index = d_changed_list[k];
      if (!d_removed[index] && d_current_boxes[index].intersects(box)) {
         found.push_back(index);
      }
   }
   std::sort(found.begin(), found.end());
}

/*
 * Changes need one entry in the index for each box, with no owner: the
 * index could not place the periodic images of a changed box, and an
 * added box would have no processor.  The boxes are copied because
 * d_boxes shares its data with the array passed to the constructor.
 */
template<int DIM> void BoxTree<DIM>::startChanges()
{
   if (d_boxes_changed) {
      return;
   }
   const int len = d_boxes.getNumberOfBoxes();
   if (d_have_mapping ||
       static_cast<int>(d_entry_boxes.size()) != len) {
      TBOX_ERROR("BoxTree<DIM>::startChanges():  The boxes of a tree built "
         << "with periodic shifts or a processor mapping cannot be "
         << "changed." << std::endl);
   }
   d_current_boxes.reserve(len);
   for (int i = 0; i < len; ++i) {
      d_current_boxes.push_back(d_boxes[i]);
   }
   d_boxes_changed = true;
   d_removed.assign(len, false);
   d_entry_of_box.assign(len, -1);
   for (std::size_t e = 0; e < d_entry_indices.size(); ++e) {
      d_entry_of_box[d_entry_indices[e]] = static_cast<int>(e);
   }
}

/*
 * Rebuilding once the list has more than 32 + 8 sqrt(n) boxes, for the n
 * boxes in the index, balances the cost of testing the list in every
 * query against that of rebuilding the index.
 */
template<int DIM> void BoxTree<DIM>::addToChangedList(const int index)
{
   d_changed_list.push_back(index);
   const double n = static_cast<double>(d_entry_boxes.size());
   const double limit = 32.0 + 8.0 * std::sqrt(n);
   if (static_cast<double>(d_changed_list.size()) > limit) {
      rebuildIndex();
   }
}

template<int DIM> void BoxTree<DIM>::rebuildIndex()
{
   int len = 0;
   for (int index = 0; index < getNumberOfIndices(); ++index) {
      if (!d_removed[index]) {
         ++len;
      }
   }
   tbox::Array<typename BoxTreeNode<DIM>::Triple> box_triples(len);
   int i = 0;
   for (int index = 0; index < getNumberOfIndices(); ++index) {
      if (!d_removed[index]) {
         box_triples[i].box = d_current_boxes[index];
         box_triples[i].idx = index;
         box_triples[i].owner = -1;
         ++i;
      }
   }
   buildIndex(box_triples, d_min_length);

   d_entry_of_box.assign(d_current_boxes.size(), -1);
   for (std::size_t e = 0; e < d_entry_indices.size(); ++e) {
      d_entry_of_box[d_entry_indices[e]] = static_cast<int>(e);
   }
   d_changed_list.clear();
}


/*
 * Build the tree only to list the triples in the order of its queries, and
 * index them in that order.  Size class l holds the entries no larger than
 * base * 2^l in every direction and larger than base * 2^(l-1) in some;
 * base(d) is the smallest extent in d.
 */
template<int DIM> void BoxTree<DIM>::buildIndex(
   const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
   int min_length)
{
   d_rank = tbox::SAMRAI_MPI::getRank();
   d_use_bins = false;
   d_entry_boxes.clear();
   d_entry_indices.clear();
   d_entry_owners.clear();
   d_size_classes.clear();
   std::vector<typename BoxTreeNode<DIM>::Triple> triples;
   triples.reserve(box_triples.size());
   {
      const BoxTreeNode<DIM> tree(box_triples, d_have_mapping, min_length);
      tree.appendTriplesInQueryOrder(triples);
   }

   d_entry_boxes.reserve(triples.size());
   d_entry_indices.reserve(triples.size());
   d_entry_owners.reserve(triples.size());
   for (std::size_t i = 0; i < triples.size(); ++i) {
      d_entry_boxes.push_back(triples[i].box);
      d_entry_indices.push_back(triples[i].idx);
      d_entry_owners.push_back(triples[i].owner);
   }

   const int num_entries = static_cast<int>(d_entry_boxes.size());
   if (num_entries <= s_max_scanned_entries) {
      return;
   }

   IntVector<DIM> base(0);
   bool have_box = false;
   for (int i = 0; i < num_entries; ++i) {
      if (!d_entry_boxes[i].empty()) {
         if (!have_box) {
            base = d_entry_boxes[i].numberCells();
            have_box = true;
         } else {
            base.min(d_entry_boxes[i].numberCells());
         }
      }
   }
   if (!have_box) {
      return;
   }

   std::vector<int> class_of_entry(num_entries, -1);
   int number_classes = 0;
   for (int i = 0; i < num_entries; ++i) {
      if (d_entry_boxes[i].empty()) {
         continue;
      }
      int l = 0;
      for (int d = 0; d < DIM; ++d) {
         while ((static_cast<long>(base(d)) << l) <
                d_entry_boxes[i].numberCells(d)) {
            ++l;
         }
      }
      class_of_entry[i] = l;
      number_classes = tbox::MathUtilities<int>::Max(number_classes, l + 1);
   }

   std::vector< std::pair< IntVector<DIM>, int > > bin_entries;
   for (int l = 0; l < number_classes; ++l) {
      SizeClass size_class;
      for (int i = 0; i < num_entries; ++i) {
         if (class_of_entry[i] == l) {
            size_class.bounding_box += d_entry_boxes[i];
         }
      }
      if (size_class.bounding_box.empty()) {
         continue;
      }
      double total_bins = 1.0;
      for (int d = 0; d < DIM; ++d) {
         // A bin wider than the bounding box gives the same single bin.
         const int extent = size_class.bounding_box.numberCells(d);
         size_class.bin_size(d) = static_cast<int>(
            std::min(static_cast<long>(base(d)) << l,
                     static_cast<long>(extent)));
         size_class.number_bins(d) =
            (extent + size_class.bin_size(d) - 1) / size_class.bin_size(d);
         total_bins *= size_class.number_bins(d);
      }

      bin_entries.clear();
      IntVector<DIM> lower(0), upper(0);
      for (int i = 0; i < num_entries; ++i) {
         if (class_of_entry[i] == l) {
            getBinRange(size_class, d_entry_boxes[i], lower, upper);
            IntVector<DIM> bin(lower);
            do {
               bin_entries.push_back(std::make_pair(bin, i));
            } while (nextBin(bin, lower, upper));
         }
      }
      std::sort(bin_entries.begin(), bin_entries.end(), lessEntry);

      size_class.dense =
         total_bins <= 2.0 * static_cast<double>(bin_entries.size());
      size_class.bin_entries.resize(bin_entries.size());
      if (size_class.dense) {
         const int number_bins = static_cast<int>(total_bins);
         size_class.bin_start.assign(number_bins + 1, 0);
         for (std::size_t e = 0; e < bin_entries.size(); ++e) {
            ++size_class.bin_start[
               denseBinNumber(size_class, bin_entries[e].first) + 1];
         }
         for (int b = 0; b < number_bins; ++b) {
            size_class.bin_start[b + 1] += size_class.bin_start[b];
         }
      } else {
         for (std::size_t e = 0; e < bin_entries.size(); ++e) {
            if (e == 0 ||
                lessBin(bin_entries[e - 1].first, bin_entries[e].first)) {
               size_class.bins.push_back(bin_entries[e].first);
               size_class.bin_start.push_back(static_cast<int>(e));
            }
         }
         size_class.bin_start.push_back(static_cast<int>(bin_entries.size()));
      }
      for (std::size_t e = 0; e < bin_entries.size(); ++e) {
         size_class.bin_entries[e] = bin_entries[e].second;
      }
      d_size_classes.push_back(size_class);
   }
   d_use_bins = true;
}

template<int DIM> void BoxTree<DIM>::findEntries(
   const Box<DIM>& region,
   std::vector<int>& entries) const
{
   entries.clear();
   if (!d_use_bins) {
      const int num_entries = static_cast<int>(d_entry_boxes.size());
      for (int i = 0; i < num_entries; ++i) {
         if (d_entry_boxes[i].intersects(region)) {
            entries.push_back(i);
         }
      }
      return;
   }

   std::vector<int> candidates;
   int contributing_bins = 0;
   for (std::size_t l = 0; l < d_size_classes.size(); ++l) {
      contributing_bins += findCandidates(d_size_classes[l], region,
                                          candidates);
   }
   entries.reserve(candidates.size());
   for (std::size_t c = 0; c < candidates.size(); ++c) {
      if (d_entry_boxes[candidates[c]].intersects(region)) {
         entries.push_back(candidates[c]);
      }
   }
   if (contributing_bins > 1) {
      // An entry may meet several bins, and classes list theirs separately.
      std::sort(entries.begin(), entries.end());
      entries.erase(std::unique(entries.begin(), entries.end()),
                    entries.end());
   }
}

template<int DIM> int BoxTree<DIM>::findCandidates(
   const SizeClass& size_class,
   const Box<DIM>& region,
   std::vector<int>& candidates) const
{
   IntVector<DIM> lower(0), upper(0);
   if (!getBinRange(size_class, region, lower, upper)) {
      return 0;
   }
   const std::vector<int>& start = size_class.bin_start;
   const std::vector<int>::const_iterator entries =
      size_class.bin_entries.begin();
   int contributing_bins = 0;
   double range_bins = 1.0;
   for (int d = 0; d < DIM; ++d) {
      range_bins *= upper(d) - lower(d) + 1;
   }
   if (size_class.dense ||
       range_bins <= static_cast<double>(size_class.bins.size())) {
      IntVector<DIM> bin(lower);
      do {
         const int b = findBin(size_class, bin);
         if (b >= 0 && start[b] < start[b + 1]) {
            candidates.insert(candidates.end(), entries + start[b],
                              entries + start[b + 1]);
            ++contributing_bins;
         }
      } while (nextBin(bin, lower, upper));
   } else {
      // The region spans more bins than are occupied: test each occupied bin.
      for (std::size_t b = 0; b < size_class.bins.size(); ++b) {
         bool inside = true;
         for (int d = 0; d < DIM; ++d) {
            inside = inside && lower(d) <= size_class.bins[b](d) &&
                     size_class.bins[b](d) <= upper(d);
         }
         if (inside) {
            candidates.insert(candidates.end(), entries + start[b],
                              entries + start[b + 1]);
            ++contributing_bins;
         }
      }
   }
   return contributing_bins;
}

template<int DIM> int BoxTree<DIM>::findBin(
   const SizeClass& size_class,
   const IntVector<DIM>& bin)
{
   if (size_class.dense) {
      return denseBinNumber(size_class, bin);
   }
   typename std::vector< IntVector<DIM> >::const_iterator it =
      std::lower_bound(size_class.bins.begin(), size_class.bins.end(), bin,
                       lessBin);
   if (it == size_class.bins.end() || lessBin(bin, *it)) {
      return -1;
   }
   return static_cast<int>(it - size_class.bins.begin());
}

template<int DIM> int BoxTree<DIM>::denseBinNumber(
   const SizeClass& size_class,
   const IntVector<DIM>& bin)
{
   int b = bin(DIM - 1);
   for (int d = DIM - 2; d >= 0; --d) {
      b = b * size_class.number_bins(d) + bin(d);
   }
   return b;
}

/*
 * Set lower and upper to the range of bins of size_class that meet
 * region, and return false if region misses its bounding box.
 */
template<int DIM> bool BoxTree<DIM>::getBinRange(
   const SizeClass& size_class,
   const Box<DIM>& region,
   IntVector<DIM>& lower,
   IntVector<DIM>& upper)
{
   const Box<DIM> clipped = region * size_class.bounding_box;
   if (clipped.empty()) {
      return false;
   }
   for (int d = 0; d < DIM; ++d) {
      lower(d) = (clipped.lower(d) - size_class.bounding_box.lower(d)) /
                 size_class.bin_size(d);
      upper(d) = (clipped.upper(d) - size_class.bounding_box.lower(d)) /
                 size_class.bin_size(d);
   }
   return true;
}

/*
 * Order bins by their last index first, as dense bin numbers are ordered.
 */
template<int DIM> bool BoxTree<DIM>::lessBin(
   const IntVector<DIM>& a,
   const IntVector<DIM>& b)
{
   for (int d = DIM - 1; d >= 0; --d) {
      if (a(d) != b(d)) {
         return a(d) < b(d);
      }
   }
   return false;
}

template<int DIM> bool BoxTree<DIM>::lessEntry(
   const std::pair< IntVector<DIM>, int >& a,
   const std::pair< IntVector<DIM>, int >& b)
{
   if (lessBin(a.first, b.first)) {
      return true;
   }
   if (lessBin(b.first, a.first)) {
      return false;
   }
   return a.second < b.second;
}

/*
 * Advance bin through the range lower to upper, first index fastest, and
 * return false after the last bin.
 */
template<int DIM> bool BoxTree<DIM>::nextBin(
   IntVector<DIM>& bin,
   const IntVector<DIM>& lower,
   const IntVector<DIM>& upper)
{
   for (int d = 0; d < DIM; ++d) {
      if (bin(d) < upper(d)) {
         ++bin(d);
         return true;
      }
      bin(d) = lower(d);
   }
   return false;
}

}
}

#endif
