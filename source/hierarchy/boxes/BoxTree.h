//
// File:        $URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/BoxTree.h $
// Package:     SAMRAI hierarchy
// Copyright:   (c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:    $LastChangedRevision: 2172 $
// Modified:    $LastChangedDate: 2008-05-02 11:02:08 -0700 (Fri, 02 May 2008) $
// Description: Utility class to reduce complexity of box calculus operations.
//

#ifndef included_hier_BoxTree
#define included_hier_BoxTree

#include "SAMRAI_config.h"

#include <stdlib.h>
#include <utility>
#include <vector>

#include "Box.h"
#include "BoxArray.h"
#include "BoxList.h"
#include "BoxTreeNode.h"
#include "ProcessorMapping.h"
#include "tbox/DescribedClass.h"

namespace SAMRAI {
   namespace hier {


/*!
 * Class BoxTree is a utility class that provides functionality
 * that can be used to reduce the runtime complexity of certain box
 * calculus operations.
 * 
 * A BoxTree object is constructed by passing the ctor a BoxArray;
 * this array is used internally to setup private data structures that
 * will be used in subsequent methods, described below. If the
 * BoxArray contains \b n boxes, then the setup phase (which is
 * invoked by the constructor) has an expected runtime complexity 
 * of O(n log(n)).
 *
 * The constructor builds the tree only to fix the order in which queries
 * list boxes.  The queries use a bin index of the boxes and their periodic
 * images, so their cost usually grows with the number of boxes near the
 * query box rather than with n.  The queries return the same results, in
 * the same order, as a search of the tree.
 *
 * The index sorts the boxes by size into classes whose bins grow by
 * factors of two from the smallest box extent in each direction, so each
 * box meets at most 2^DIM bins of its class.  A class stores every bin of
 * its bounding box if there are at most twice as many bins as entries,
 * and otherwise only its B occupied bins, in a sorted list.  In each class
 * a query visits the bins its range covers, at most (query extent / bin
 * size + 1)^DIM, and in a sparse class never more than its occupied bins,
 * at a cost of log B per bin for a sorted list, and tests the boxes of
 * those bins.  Up to 32 boxes and images are scanned instead.
 * 
 * Following construction, two types of operations are supported by the 
 * member functions findOverlapIndices() and findLocalOverlapIndices().  
 * Each function takes an integer array and a box as input, and computes 
 * the indices of the subset of the boxes (in the array that was passed 
 * to the constructor) that overlap with the argument box.  On return from 
 * the function, the integer array holds the indices of the boxes in the 
 * array that overlap with the argument box.  The function findOverlapIndices()
 * returns indices of all boxes that overlap the argument box.  The function
 * findLocalOverlapIndices() returns only the indices of the boxes that are
 * assigned to this processor.
 * 
 * Second, the removeIntersections call takes a list of boxes as
 * input, and removes those portions that intersect with the boxes
 * in the BoxArray that was passed to the constructor.
 *
 * The boxes of a tree built without periodic shifts or a processor
 * mapping may be changed after construction: addBox() adds a box with the
 * next index, replaceBox() replaces the box with a given index, and
 * removeBox() removes one.  Indices do not change, and a removed box
 * keeps its index.  After a change, findOverlapIndices() returns the
 * indices of the current boxes that overlap the argument box, in
 * increasing order, findOverlapBoxes() lists those boxes in the same
 * order, and removeIntersections() removes them.  findLocalOverlapIndices()
 * needs a processor mapping, so it is not available.  A tree whose boxes
 * are never changed works exactly as before and keeps no copy of them; the
 * first change copies the boxes, which the tree otherwise shares with the
 * array passed to the constructor.
 *
 * A change does not rebuild the bin index.  The index keeps each box as
 * it was when the index was last built, and queries of the index use the
 * argument box grown by the growth set with setGrowth() (zero by default).
 * A replaced box stays in the index if it lies within its box in the
 * index grown by the growth.  Added boxes, and replaced boxes that do not,
 * are kept in a list that every query tests.  Once the list holds more
 * than 32 + 8 sqrt(n) boxes, where n is the number of boxes in the index,
 * the index is rebuilt from the current boxes, at the cost of building a
 * new tree.  This bounds the cost that the list adds to each query while
 * rebuilding only once per many changes; rebuilding after every change
 * would cost O(n log n) per change.
 *
 * This class provides functionality that is similar to that provided
 * by the BoxTop and BoxGraph classes.  However, it employs different
 * algorithms to do so, and is expected to have different runtime
 * characteristics.  Questions such as "which is faster for
 * removeIntersections(): BoxTop, BoxGraph, or BoxTree?" depends on many
 * factors for which analysis is difficult.  The answer is largely a
 * function of a particular problem and domain topology, and is best 
 * answered experimentally.
 *
 * 
 * @see hier::BoxTop
 * @see hier::BoxGraph
 * @see hier::Box
 * @see hier::BoxArray
 */
template<int DIM> class BoxTree : public tbox::DescribedClass
{
public:

   //! @{
   /*!
    * @name BoxTree constructors
    */

   /*!
    * @brief Constructor for BoxTree.
    *
    * The primary difference between the constructors is that the first takes
    * processor mapping information while the others do not.  This is because
    * processor mapping information is required in the method
    * findLocalOverlapIndices(), but is not required for the other 
    * methods.
    *
    * If you do not pass processor mappying information, and subsequently call
    * findLocalOverlapIndices(), an unrecoverable assertion will be thrown.
    *
    * @param boxes input array of boxes.
    * @param box_shifts the amount by which each box is shifted when there
    *               are periodic boundary conditions.  If there are no
    *               periodic boundary conditions you can pass an array
    *               of length zero; otherwise the array must contain
    *               an entry for each box in \b boxes. 
    * @param box_mapping maps each box in \b boxes to a processor.
    * @param min_length controls the partitioning of \b boxes amongst
    *                   child nodes in the tree, and so the order in which
    *                   findOverlapBoxes() lists boxes.  It does not affect
    *                   the cost of the queries.  Please use the default
    *                   value.
    */
   BoxTree(const BoxArray<DIM>& boxes,
                 const tbox::Array< tbox::List< IntVector<DIM> > >& box_shifts,
                 const ProcessorMapping& box_mapping,
                 int min_length = 10);

   BoxTree(const BoxArray<DIM>&  boxes,
                 const tbox::Array< tbox::List< IntVector<DIM> > >& box_shifts,
                 int min_length = 10);

   BoxTree(const BoxArray<DIM>& boxes,
                 int min_length = 10);
   //@}

   
   /*!
    * The dtor does nothing interesting.
    */
   ~BoxTree();

   /*!
    * @brief Return whether a BoxTree can hold boxes inside \b box and be
    * queried with them grown by \b width cells.
    *
    * BoxTree's arithmetic overflows for boxes that reach more than
    * INT_MAX/2 cells from the origin or span more than INT_MAX/2 cells.
    */
   static bool canHold(const Box<DIM>& box, const int width = 0);

   //! @{
   /*!
    * @name BoxTree findIndices
    */

   /*!
    * @brief Compute the indices of all boxes that overlap the specified \b box.
    *
    * The integer array will contain the indices of all boxes (in the BoxArray 
    * that was passed to the constructor) and that overlap the specified \b box.  
    * The indices are in increasing order, without duplicates.
    *
    * @param indices           integer array to hold the array indices of 
    *                          the overlapping boxes in the box array.
    * @param box               box whose overlaps are requested.
    */
   void findOverlapIndices(tbox::Array<int>& indices,
                           const Box<DIM>& box) const;

   /*!
    * @brief Compute the indices of the boxes local to this processor that 
    * overlap the specified \b box.
    *
    * The integer array will contain the indices of the boxes (in the BoxArray
    * that was passed to the constructor) and that overlap the specified \b box
    * and which are assigned to this processor.  The processor assignment is
    * determined from the mapping information passed to the constructor.  This
    * routine will result in an unrecoverable exception if a constructor that
    * does not accept the mapping information was used to create this object.
    * See the comments for the constructors.  The indices are in increasing
    * order, without duplicates, as for findOverlapIndices().
    *
    * @param indices           integer array to hold the array indices of
    *                          the overlapping boxes in the box array.
    * @param box               box whose overlaps are requested.
    */
   void findLocalOverlapIndices(tbox::Array<int>& indices,
                                const Box<DIM>& box) const;

   //! @}

   /*!
    * @brief Compute list of boxes that overlap the specified \b box.
    *
    * @param overlap_boxes boxes in BoxArray that was passed to the constructor
    *                      that overlap with argument box.
    * @param box           box whose overlaps are requested.
    */
   void findOverlapBoxes(BoxList<DIM>& overlap_boxes, 
                         const Box<DIM>& box) const;

  /*!
   * @brief Remove from \b list the portions that intersect the boxes
   * in the BoxArray that was passed to the constructor.
   *
   * CAUTION: the semantics of this call differ from that of
   * BoxList::removeIntersections(const BoxList<DIM> takeaway).
   * Here, the list that is being modified is the list that is
   * passed as an argument; the "takeaway" list is the list that
   * was passed when the BoxTop object was constructed.
   *
   * @param list the list of boxes from which intersections are to be removed.
   */
  void removeIntersections(BoxList<DIM>& list) const;

   //! @{
   /*!
    * @name Changing the boxes
    *
    * setGrowth(), addBox(), replaceBox(), and removeBox() need a tree built
    * without periodic shifts or a processor mapping; the first change
    * stops with an error otherwise.  See the class documentation.
    */

   /*!
    * @brief Return the number of box indices: those of the boxes passed to
    * the constructor and of those added since.  A removed box keeps its
    * index, so it is counted.
    */
   int getNumberOfIndices() const;

   /*!
    * @brief Return a copy of the box with the given index.
    */
   Box<DIM> getBox(const int index) const;

   /*!
    * @brief Return true if the box with the given index has been removed.
    */
   bool isRemoved(const int index) const;

   /*!
    * @brief Return the boxes that have not been removed, in index order.
    */
   BoxList<DIM> getBoxes() const;

   /*!
    * @brief Set how far, in each direction, a replaced box may extend
    * past its box in the index and still be found through the index.
    *
    * Queries of the index use the argument box grown by \b growth, so a
    * larger growth means fewer replaced boxes in the list that every query
    * tests, but more boxes for each query to test.  It must be set before
    * the first change.
    */
   void setGrowth(const IntVector<DIM>& growth);

   /*!
    * @brief Add \b box and return its index.
    */
   int addBox(const Box<DIM>& box);

   /*!
    * @brief Replace the box with the given index by \b box.
    */
   void replaceBox(const int index, const Box<DIM>& box);

   /*!
    * @brief Remove the box with the given index.
    */
   void removeBox(const int index);

   //! @}

private:
   /*!
    * The copy ctor is not implemented.
    */
   BoxTree(const BoxTree<DIM> &box);

   /*!
    * The assignment operator is not implemented.
    */
   BoxTree<DIM>& operator=(const BoxTree<DIM>& box);

   /*!
    * Private routine to construct overlap indices.
    */
   void privateFindOverlapIndices(tbox::Array<int>& indices,
                                  const Box<DIM>& box,
                                  bool find_local_overlaps) const;

   /*!
    * @brief The bins of one size class.  Bin i holds the entries
    * bin_entries[bin_start[i]..bin_start[i+1]).  A dense class has every
    * bin of its bounding box; a sparse one has only its occupied bins, in
    * bins, sorted by lessBin().
    */
   struct SizeClass
   {
      IntVector<DIM> bin_size;
      Box<DIM> bounding_box;
      IntVector<DIM> number_bins;
      bool dense;
      std::vector< IntVector<DIM> > bins;
      std::vector<int> bin_start;
      std::vector<int> bin_entries;
   };

   /*!
    * @brief Build a tree of box_triples to fix their order, and index them
    * in that order.
    */
   void buildIndex(
      const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
      int min_length);

   /*!
    * @brief Set entries to the entries that intersect region, in
    * increasing order.
    */
   void findEntries(const Box<DIM>& region, std::vector<int>& entries) const;

   /*!
    * @brief Append to candidates the entries of size_class's bins that
    * intersect region, and return the number of bins that contributed.
    */
   int findCandidates(const SizeClass& size_class, const Box<DIM>& region,
                      std::vector<int>& candidates) const;

   /*!
    * @brief Return the position of bin in size_class, or -1 if a sparse
    * class does not hold it.
    */
   static int findBin(const SizeClass& size_class, const IntVector<DIM>& bin);

   /*!
    * @brief Set lower and upper to the bins of size_class that region
    * intersects, and return false if region misses its bounding box.
    */
   static bool getBinRange(const SizeClass& size_class,
                           const Box<DIM>& region,
                           IntVector<DIM>& lower, IntVector<DIM>& upper);

   /*!
    * @brief Return the number of bin in a dense size class.
    */
   static int denseBinNumber(const SizeClass& size_class,
                             const IntVector<DIM>& bin);

   /*!
    * @brief Order bins by their last index first, as dense bin numbers are.
    */
   static bool lessBin(const IntVector<DIM>& a, const IntVector<DIM>& b);

   /*!
    * @brief Order (bin, entry) pairs by bin, then by entry.
    */
   static bool lessEntry(const std::pair< IntVector<DIM>, int >& a,
                         const std::pair< IntVector<DIM>, int >& b);

   /*!
    * @brief Advance bin through lower to upper, first index fastest, and
    * return false after the last bin.
    */
   static bool nextBin(IntVector<DIM>& bin, const IntVector<DIM>& lower,
                       const IntVector<DIM>& upper);

   /*!
    * @brief Set found to the indices, in increasing order, of the boxes
    * that overlap box and are not removed, for a tree whose boxes have
    * changed.
    */
   void findChangedOverlapIndices(std::vector<int>& found,
                                  const Box<DIM>& box) const;

   /*!
    * @brief Prepare for the first change of the boxes.
    */
   void startChanges();

   /*!
    * @brief Add index to the list of boxes outside the index, and rebuild
    * the index if the list is too long.
    */
   void addToChangedList(const int index);

   /*!
    * @brief Rebuild the index from the boxes that are not removed.
    */
   void rebuildIndex();


   /*!
    * @brief Up to this many entries are scanned instead of binned.
    */
   static const int s_max_scanned_entries = 32;

   /*!
    * @brief The entries: the boxes and periodic images of the tree, in
    * the order in which the tree lists them, and for each its index in
    * d_boxes and its owner.
    */
   std::vector< Box<DIM> > d_entry_boxes;
   std::vector<int> d_entry_indices;
   std::vector<int> d_entry_owners;

   /*!
    * @brief The bin index of the entries, used when there are more than
    * s_max_scanned_entries.
    */
   bool d_use_bins;
   std::vector<SizeClass> d_size_classes;

   BoxArray<DIM> d_boxes;

   bool d_have_mapping;

   /*!
    * This processor's rank.
    */
   int d_rank;

   /*!
    * @brief The arguments that build the index again after changes.
    */
   int d_min_length;
   IntVector<DIM> d_growth;

   /*!
    * @brief The state of changed boxes, set up by the first change.  The
    * current boxes are a copy of d_boxes with the changes applied, by
    * index; d_boxes shares its data with the array passed to the
    * constructor, so it is not changed.  The entry of each box is its
    * entry in the index, or -1 if the box is in d_changed_list instead.
    */
   bool d_boxes_changed;
   std::vector< Box<DIM> > d_current_boxes;
   std::vector<bool> d_removed;
   std::vector<int> d_entry_of_box;
   std::vector<int> d_changed_list;

   /*!
    * @brief Scratch space for the queries of a tree whose boxes have
    * changed, kept so that a query does not allocate.
    */
   mutable std::vector<int> d_found_entries;
   mutable std::vector<int> d_found_indices;
};


}
}

#endif

