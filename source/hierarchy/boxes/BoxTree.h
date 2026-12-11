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
#include <array>
#include <cstdint>
#include <optional>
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
 * The queries search a bounding box hierarchy of the boxes and their
 * periodic images: a tree in which each node has the bounding box of the
 * boxes below it.  They return the same results, in the same order, as a
 * search of a BoxTreeNode tree of the boxes.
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
    * A node of the bounding box hierarchy.
    *
    * The node has the boxes of d_leaf_indices[begin] to
    * d_leaf_indices[end - 1], and box is their bounding box.  Its children
    * are d_nodes[first_child] to d_nodes[first_child + number_children - 1].
    */
   struct Node
   {
      Box<DIM> box;
      int begin;
      int end;
      int first_child;
      int number_children;
   };

   /*!
    * @brief Put box_triples in the order of a BoxTreeNode tree of them, and
    * index them in that order.
    */
   void buildIndex(
      const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
      int min_length);

   /*!
    * Reorder order[begin, end), indices in box_triples, as a BoxTreeNode
    * that cuts in direction d lists its triples.  The search of a
    * BoxTreeNode tree finds boxes in this order.  scratch has the size of
    * order.
    */
   static void orderAsBoxTreeNode(
      const tbox::Array<typename BoxTreeNode<DIM>::Triple>& box_triples,
      int min_length,
      int d,
      int begin,
      int end,
      std::vector<int>& order,
      std::vector<int>& scratch);

   /*!
    * Set node n to the boxes of d_leaf_indices[begin, end), with no
    * children.  splitNode() sets its bounding box.
    */
   void setNode(int n, int begin, int end);

   /*!
    * Give node n children, unless it is small enough to be a leaf, and
    * split each child the same way.  Set the bounding box of node n and
    * of the nodes below it.
    */
   void splitNode(int n);

   /*!
    * Return whether the nonempty boxes a and b have a cell in common.
    */
   static bool meet(const Box<DIM>& a, const Box<DIM>& b);

   /*!
    * Return whether the nonempty box a contains the nonempty box b.
    */
   static bool encloses(const Box<DIM>& a, const Box<DIM>& b);

   /*!
    * Grow the nonempty box bounding_box to contain the nonempty box box.
    */
   static void growToContain(Box<DIM>& bounding_box, const Box<DIM>& box);

   /*!
    * Partition d_leaf_indices[begin, end) in two by the centers of
    * the boxes, and return the index that separates the two sides.
    */
   int partitionBoxes(int begin, int end);

   /*!
    * Partition d_leaf_indices[begin, end) at a center in direction d
    * that leaves at least a quarter of the boxes on each side, if there is
    * one, and return the index that separates the two sides.  The
    * arguments lowest and highest are the extremes of d_twice_centers in
    * direction d over these boxes.  Return std::nullopt if there is no
    * such cut.
    */
   std::optional<int> partitionAtCenter(int begin, int end, int d,
                                        std::int64_t lowest,
                                        std::int64_t highest);

   /*!
    * Return the indices in d_triples of the boxes that intersect
    * box, in no particular order.
    */
   std::vector<int> findIndices(const Box<DIM>& box) const;

   /*!
    * Append to indices the indices in d_triples of the boxes of
    * node n that intersect box.  Node n must intersect box.
    */
   void appendIndices(const Box<DIM>& box, int n,
                      std::vector<int>& indices) const;

   /*!
    * A leaf has at most this many boxes.
    */
   static const int s_max_leaf_boxes = 8;

   /*!
    * A node partitions its boxes in two this many times, so it has
    * up to 2^s_split_levels children.
    */
   static const int s_split_levels = 3;

   /*!
    * A node has at most this many children.
    */
   static const int s_max_children = 1 << s_split_levels;

   /*!
    * In builds with DEBUG_CHECK_ASSERTIONS, each query is checked against
    * a search of every box when the boxes and their periodic images number
    * at most this many.
    */
   static const int s_max_boxes_searched_in_check = 1000;

   /*!
    * The boxes and their periodic images, in query order.
    */
   std::vector<typename BoxTreeNode<DIM>::Triple> d_triples;

   /*!
    * The nodes of the bounding box hierarchy, root first.
    */
   std::vector<Node> d_nodes;

   /*!
    * The indices in d_triples of the nonempty boxes, leaf by leaf.
    */
   std::vector<int> d_leaf_indices;

   /*!
    * While the hierarchy is built, twice the center of each nonempty box
    * in d_triples, which is an integer.
    */
   std::vector< std::array<std::int64_t, DIM> > d_twice_centers;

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

