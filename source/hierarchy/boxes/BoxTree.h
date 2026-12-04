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
#include <cstdint>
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
 * list boxes.  The queries search an index of the boxes and their periodic
 * images instead, and return the same results, in the same order, as a
 * search of the tree.
 *
 * The index is a bounding box hierarchy.  Each node holds the bounding box
 * of the boxes and images below it and has up to eight children, made by
 * cutting its entries in two three times.  Each cut lies between two
 * values of the box centers in one direction, with at least a quarter of
 * the entries on each side: the direction in which the centers spread the
 * most, or else the next one that allows such a cut.  If no direction
 * allows one, because too many entries share a center in every direction,
 * the cut divides the entries that share the center in the direction of
 * most spread by entry number.  A leaf holds at most four entries, and an
 * index of up to 32 boxes and images is a single leaf.  A query descends
 * into the nodes whose bounding boxes it intersects, takes every entry of
 * a node it contains, and tests the entries of the leaves it reaches, so
 * it needs no assumption about the sizes or aspect ratios of the boxes.
 * It then sorts what it found into the order of the tree.
 *
 * The cost of a query grows with the number of boxes it finds and with
 * the logarithm of n.  On a uniform grid, a bin index can find a single
 * box faster.  The hierarchy is faster when the boxes are long and thin or
 * leave much of the domain empty, which slow a bin index down.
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

   //! @{
   /*!
    * @name BoxTree findIndices
    */

   /*!
    * @brief Compute the indices of all boxes that overlap the specified \b box.
    *
    * The integer array will contain the indices of all boxes (in the BoxArray 
    * that was passed to the constructor) and that overlap the specified \b box.  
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
    * See the comments for the constructors. 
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
    * @brief The lower and upper cells of a box in each direction.
    */
   struct Bounds
   {
      int lower[DIM];
      int upper[DIM];
   };

   /*!
    * @brief A node of the index: the bounds of the entries at positions
    * [begin, end) of the leaf arrays, and its children, which are adjacent
    * in d_nodes.  A leaf has no children.
    */
   struct Node
   {
      Bounds bounds;
      int begin;
      int end;
      int first_child;
      int number_children;
   };

   /*!
    * @brief Build a tree of box_triples to fix their order, and index them
    * in that order.
    */
   void buildIndex(
      const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
      int min_length);

   /*!
    * @brief Set node n to hold the entries at positions [begin, end), with
    * no children.
    */
   void setNode(int n, const std::vector<Bounds>& entry_bounds, int begin,
                int end);

   /*!
    * @brief Unless node n is small enough to be a leaf, give it children,
    * and split each of them in the same way.
    */
   void splitNode(int n, const std::vector<Bounds>& entry_bounds);

   /*!
    * @brief Partition d_leaf_entries[begin, end) in two by the centers of
    * their boxes and return the position of the cut.
    */
   int splitEntries(const std::vector<Bounds>& entry_bounds, int begin,
                    int end);

   /*!
    * @brief Look for a cut of d_leaf_entries[begin, end) between two
    * values of the centers in direction d, and return its position, or -1
    * if there is none.
    */
   int cutBetweenCenters(const std::vector<Bounds>& entry_bounds, int begin,
                         int end, int d, std::int64_t lowest,
                         std::int64_t highest, int& undecided_begin,
                         int& undecided_end);

   /*!
    * @brief Set positions to the positions in the leaf arrays of the
    * entries that intersect region, in no particular order.
    */
   void findPositions(const Box<DIM>& region,
                      std::vector<int>& positions) const;

   /*!
    * @brief Sort values, which are not negative, and remove repeats.
    */
   static void sortDistinct(std::vector<int>& values);

   /*!
    * @brief Return the position of the lowest set bit of bits, which is
    * not zero.
    */
   static int lowestBit(unsigned long long bits);

   /*!
    * @brief Set bounds to the bounds of box.
    */
   static void setBounds(Bounds& bounds, const Box<DIM>& box);

   /*!
    * @brief Return twice the center of bounds in direction d.
    */
   static std::int64_t center(const Bounds& bounds, int d);

   /*!
    * @brief Return whether a and b share a cell.
    */
   static bool intersects(const Bounds& a, const Bounds& b);

   /*!
    * @brief Return whether a holds every cell of b.
    */
   static bool contains(const Bounds& a, const Bounds& b);

   /*!
    * @brief An index of up to this many entries is a single leaf.
    */
   static const int s_max_single_leaf_entries = 32;

   /*!
    * @brief Any other leaf of the index holds at most this many entries.
    */
   static const int s_max_leaf_entries = 4;

   /*!
    * @brief A node of the index cuts its entries in two this many times,
    * so it has up to 2^s_split_levels children.
    */
   static const int s_split_levels = 3;

   /*!
    * @brief The index, which holds the nonempty entries.  The entries are
    * the boxes and periodic images of the tree, numbered in the order in
    * which the tree lists them.  The nodes come root first.  The leaf
    * arrays hold, in the order of the leaves, each entry's number, bounds,
    * index in d_boxes, and owner (only when there is a processor mapping).
    * d_entry_positions holds each entry's position in the leaf arrays, or
    * -1 if its box is empty.
    */
   std::vector<Node> d_nodes;
   std::vector<int> d_leaf_entries;
   std::vector<Bounds> d_leaf_bounds;
   std::vector<int> d_leaf_indices;
   std::vector<int> d_leaf_owners;
   std::vector<int> d_entry_positions;

   BoxArray<DIM> d_boxes;

   bool d_have_mapping;

   /*!
    * This processor's rank.
    */
   int d_rank;
};


}
}

#ifdef INCLUDE_TEMPLATE_IMPLEMENTATION
#include "BoxTree.C"
#endif

#endif

