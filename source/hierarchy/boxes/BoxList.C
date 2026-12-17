//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/BoxList.C $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2141 $
// Modified:	$LastChangedDate: 2008-04-23 08:36:33 -0700 (Wed, 23 Apr 2008) $
// Description:	A list of boxes with basic domain calculus operations
//

#ifndef included_hier_BoxList_C
#define included_hier_BoxList_C

#include "BoxList.h"

#include "BoxArray.h"
#include "BoxTree.h"
#include "Index.h"
#include "tbox/Pointer.h"
#include "tbox/Utilities.h"

#include <climits>
#include <cstdint>

#ifdef DEBUG_NO_INLINE
#include "BoxList.I"
#endif

namespace SAMRAI {
   namespace hier {


/*
*************************************************************************
*									*
* Implement the various constructors and the assignment operator for	*
* the list of boxes.  Note that none of these routines modify their	*
* arguments.								*
*									*
*************************************************************************
*/

template<int DIM>  BoxList<DIM>::BoxList(const Box<DIM>& box)
:  tbox::List< Box<DIM> >()
{
   this ->addItem(box);
}

template<int DIM>  BoxList<DIM>::BoxList(const BoxList<DIM>& list)
:  tbox::List< Box<DIM> >()
{
   this ->copyItems(list);
}
      
template<int DIM>  BoxList<DIM>::BoxList(const BoxArray<DIM>& array)
:  tbox::List< Box<DIM> >()
{
   const int n = array.getNumberOfBoxes();
   for (int i = 0; i < n; i++) {
      this ->appendItem(array[i]);
   }
}

template<int DIM> BoxList<DIM>& BoxList<DIM>::operator=(const BoxList<DIM>& list)
{
   if (this != &list) {
      this -> clearItems();
      this ->copyItems(list);
   }
   return(*this);
}

/*
*************************************************************************
*									*
* Function simplifyBoxes() takes the complicated list of boxes and	*
* coalesces regions together where possible.				*
*									*
* The canonical ordering for boxes is defined such that boxes which	*
* lie next to each other in higher dimensions are coalesced together	*
* before boxes which lie next to each other in lower dimensions.	*
* Thus, we try to coalesce two boxes together on the higher		*
* dimensions first.							*
*									*
* Assuming that two boxes a and b of dimension DIM are in canonical	*
* order for dimensions d+1, ..., D, we can coalesce them together on	*
* dimension d if:							*
*									*
*	(1) the lower and upper bounds for a and b agree for all	*
*	    dimensions greater than d					*
*	(2) boxes a and b overlap or are next to each other in		*
*	    dimension d							*
*	(3) boxes a and b overlap for all dimensions less than d	*
*									*
* If these conditions hold, then we break up the two boxes and put	*
* them onto the list of non-canonical boxes.				*
*									*
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::simplifyBoxes()
{
   // Start coalescing on the highest dimension of the lists and work down
   // While there are non-canonical boxes, pick somebody off of the list

   BoxList<DIM> notCanonical;
   for (int d = DIM-1; d >= 0; d--) {
      notCanonical.catenateItems(*this);
      while (!notCanonical.isEmpty()) {
         Box<DIM> tryMe = notCanonical.getFirstItem();
         notCanonical.removeFirstItem();

         // Pick somebody off of the canonical list and compare against tryMe

         if (!tryMe.empty()) {
            bool combineDaPuppies = false;
            typename BoxList<DIM>::Iterator l;
            for (l = this ->listStart(); l; l++) {
               const Box<DIM> andMe = l();

               const Index<DIM>& al = andMe.lower();
               const Index<DIM>& ah = andMe.upper();
               const Index<DIM>& bl = tryMe.lower();
               const Index<DIM>& bh = tryMe.upper();

               combineDaPuppies = true;
               for (int du = d+1; du < DIM; du++) {
                  if ((al(du) != bl(du)) || (ah(du) != bh(du))) {
                     combineDaPuppies = false;
                     break;
                  }
               }
               if (combineDaPuppies) {
                  if ((bl(d) > ah(d)+1) || (bh(d) < al(d)-1)) {
                     combineDaPuppies = false;
                  } else {
                     for (int dl = 0; dl < d; dl++) {
                        if ((bl(dl) > ah(dl)) || (bh(dl) < al(dl))) {
                           combineDaPuppies = false;
                           break;
                        }
                     }
                  }
               }
               if (combineDaPuppies) break;
            }

         // If we are at the end of the canonical list, then just add
         // Otherwise, burst tryMe and andMe and put on noncanonical

            if (!combineDaPuppies) {
               this ->appendItem(tryMe);
            } else {
               Box<DIM> andMe = l();
               this ->removeItem(l);
               const Index<DIM>& bl = tryMe.lower();
               const Index<DIM>& bh = tryMe.upper();
               Index<DIM> il = andMe.lower();
               Index<DIM> ih = andMe.upper();
               for (int dl = 0; dl < d; dl++) {
                  if (il(dl) < bl(dl)) il(dl) = bl(dl);
                  if (ih(dl) > bh(dl)) ih(dl) = bh(dl);
               }
               if (bl(d) < il(d)) il(d) = bl(d);
               if (bh(d) > ih(d)) ih(d) = bh(d);
               Box<DIM> intersection(il, ih);
               notCanonical.addItem(intersection);
               if (d > 0) {
                  notCanonical.burstBoxes(tryMe, intersection, d);
                  notCanonical.burstBoxes(andMe, intersection, d);
               }
            }
         }
      }
   }
}

/*
*************************************************************************
*									*
* Break up box bursty against box solid and adds the pieces to list.	*
* The bursting is done on dimensions 0 through dimension-1, starting	*
* with lowest dimensions first to try to maintain the canonical		*
* representation for the bursted domains.				*
*									*
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::burstBoxes(const Box<DIM>& bursty,
                               const Box<DIM>& solid,
                               const int dimension)
{
   // Set up the lower and upper bounds of the regions for ease of access

   Index<DIM> burstl = bursty.lower();
   Index<DIM> bursth = bursty.upper();
   const Index<DIM>& solidl = solid.lower();
   const Index<DIM>& solidh = solid.upper();

   // Break bursty region against solid region along low dimensions first

   for (int d = 0; d < dimension; d++) {
      if (bursth(d) > solidh(d)) {
         Index<DIM> newl = burstl;
         newl(d) = solidh(d) + 1;
         this ->appendItem(Box<DIM>(newl, bursth));
         bursth(d) = solidh(d);
      }
      if (burstl(d) < solidl(d)) {
         Index<DIM> newh = bursth;
         newh(d) = solidl(d) - 1;
         this ->appendItem(Box<DIM>(burstl, newh));
         burstl(d) = solidl(d);
      }
   }
}

/*
*************************************************************************
*									*
* Return the current list without the portions that intersect takeaway.	*
*									*
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::removeIntersections(const Box<DIM>& takeaway)
{
   /*
    * Boxes that do not intersect takeaway are left where they are, and
    * each of the others is replaced in place by its fragments.
    */
   typename BoxList<DIM>::Iterator tryme(*this);
   while (tryme) {
      if (tryme().intersects(takeaway)) {
         BoxList<DIM> fragments;
         fragments.burstBoxes(tryme(), takeaway, DIM);
         for (typename BoxList<DIM>::Iterator f(fragments); f; f++) {
            this ->addItemBefore(tryme, f());
         }
         typename BoxList<DIM>::Iterator intersected = tryme;
         tryme++;
         this ->removeItem(intersected);
      } else {
         tryme++;
      }
   }
}

template<int DIM> void BoxList<DIM>::removeIntersections(const Box<DIM>& box,
                                        const Box<DIM>& takeaway)
{
   /*
    * The boxlist MUST be empty to use this function (see comments
    * in header file for discussion of why). If the two boxes intersect,
    * form a boxlist that contains the boxes resulting from removing
    * the intersection of box with takeaway.  If the two boxes do not
    * intersect, simply add box to the box list (no intersection removed).
    */
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(this ->isEmpty());
#endif

   if (!(box * takeaway).empty()) {
      BoxList<DIM>::burstBoxes(box, takeaway, DIM);
   } else {
      this ->appendItem(box);
   }

}

template<int DIM> void BoxList<DIM>::removeIntersections(const BoxList<DIM>& takeaway)
{
   for (typename BoxList<DIM>::Iterator remove(takeaway); remove; remove++) {
      const Box<DIM>& byebye = remove();
      BoxList<DIM>::removeIntersections(byebye);
   }
}

/*
*************************************************************************
*									*
* Return the boxes in the current list that intersect the index space	*
* of the argument.							*
*									*
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::intersectBoxes(const Box<DIM>& box)
{
   BoxList<DIM> intersection;
   while (!this ->isEmpty()) {
      Box<DIM> tryme = this ->getFirstItem();
      this ->removeFirstItem();
      Box<DIM> overlap = tryme * box;
      if (!overlap.empty()) {
         intersection.appendItem(overlap);
      }
   }
   this ->catenateItems(intersection);
}

template<int DIM> void BoxList<DIM>::intersectBoxes(const BoxList<DIM>& boxes)
{
   BoxList<DIM> intersection;
   while (!this ->isEmpty()) {
      Box<DIM> tryme = this ->getFirstItem();
      this ->removeFirstItem();
      for (typename BoxList<DIM>::Iterator i(boxes); i; i++) {
         Box<DIM> overlap = tryme * i();
         if (!overlap.empty()) {
            intersection.appendItem(overlap);
         }
      }
   }
   this ->catenateItems(intersection);
}

/*
*************************************************************************
*                                                                       *
* Coalescer holds the state of one call of coalesceBoxes().  The boxes  *
* that have not been merged away are linked by d_next and d_prev in     *
* list order, starting from d_head.                                     *
*                                                                       *
*************************************************************************
*/

template<int DIM> class BoxList<DIM>::Coalescer
{
public:
   /*
    * Whether to search boxes with a BoxTree: not for fewer than 200
    * boxes, where building and querying the tree cost more than they
    * save on lists from gridding, nor for boxes too far apart for a
    * BoxTree.
    */
   static bool useTree(const BoxArray<DIM>& boxes);

   explicit Coalescer(BoxList<DIM>& list);

   /*
    * Coalesce the boxes and put the result in the list.
    */
   void coalesce();

private:
   int findOwner(int ib);
   bool canCoalesce(const int ib, const int jb) const;
   void buildTree();
   int findPartner(const int ib, const int lower, const int upper);
   void mergeInto(const int kb, const int jb);

   BoxList<DIM>& d_list;
   BoxArray<DIM> d_boxes;
   tbox::Array<int> d_next;
   tbox::Array<int> d_prev;
   tbox::Array<int> d_owner;
   int d_head;

   const bool d_use_tree;
   tbox::Pointer< BoxTree<DIM> > d_tree;
   tbox::Array<int> d_tree_ids;
   int d_merged_away_found;
   tbox::Array<int> d_indices;
};

template<int DIM> bool BoxList<DIM>::Coalescer::useTree(
   const BoxArray<DIM>& boxes)
{
   return( (boxes.getNumberOfBoxes() >= 200) &&
           BoxTree<DIM>::canHold(boxes.getBoundingBox(), 1) );
}

template<int DIM> BoxList<DIM>::Coalescer::Coalescer(BoxList<DIM>& list)
:  d_list(list),
   d_boxes(list),
   d_next(list.getNumberOfItems()),
   d_prev(list.getNumberOfItems()),
   d_owner(list.getNumberOfItems()),
   d_head(0),
   d_use_tree(useTree(d_boxes)),
   d_merged_away_found(0)
{
   const int nboxes = d_boxes.getNumberOfBoxes();
   for (int ib = 0; ib < nboxes; ib++) {
      d_next[ib] = ib+1;
      d_prev[ib] = ib-1;
      d_owner[ib] = ib;
   }
   d_next[nboxes-1] = -1;
   if (d_use_tree) {
      buildTree();
   }
}

/*
 * The result is the same as merging the first box that may be coalesced
 * with a later box into the first such later box, and then starting
 * again from the front of the list.  When box ib is merged into box jb,
 * no box before ib may be coalesced with a box other than jb.  So the
 * boxes before ib that now may be coalesced with jb are merged into it
 * in list order, and the search resumes after ib.
 */
template<int DIM> void BoxList<DIM>::Coalescer::coalesce()
{
   const int nboxes = d_boxes.getNumberOfBoxes();
   bool merged = false;
   int ib = 0;
   while (ib >= 0) {
      int jb = d_next[ib];
      if ( (jb >= 0) && !canCoalesce(ib, jb) ) {
         jb = findPartner(ib, jb, nboxes);
      }
      const int first = ib;
      ib = d_next[ib];
      if (jb < 0) {
         continue;
      }

      merged = true;
      mergeInto(first, jb);

      // Boxes before first remain only if d_head comes before it.
      int kb = (d_head < first) ? findPartner(jb, -1, first) : -1;
      while (kb >= 0) {
         mergeInto(kb, jb);
         kb = (d_head < first) ? findPartner(jb, -1, first) : -1;
      }
   }

   if (merged) {
      int kb = 0;
      typename BoxList<DIM>::Iterator lb(d_list);
      while (lb) {
         typename BoxList<DIM>::Iterator item = lb;
         lb++;
         if (d_owner[kb] == kb) {
            item() = d_boxes[kb];
         } else {
            d_list.removeItem(item);
         }
         kb++;
      }
   }
}

/*
 * Return the box that now contains box ib, or ib itself.  As in a
 * union-find structure, each box on the way is pointed at its
 * grandparent, which shortens the chains of merged boxes.
 */
template<int DIM> int BoxList<DIM>::Coalescer::findOwner(int ib)
{
   while (d_owner[ib] != ib) {
      d_owner[ib] = d_owner[d_owner[ib]];
      ib = d_owner[ib];
   }
   return(ib);
}

template<int DIM> bool BoxList<DIM>::Coalescer::canCoalesce(
   const int ib,
   const int jb) const
{
   Box<DIM> box(d_boxes[ib]);
   return(box.coalesceWith(d_boxes[jb]));
}

/*
 * A box merged away stays in the tree, so a box that keeps growing finds
 * more and more of the boxes merged into it.  findPartner() rebuilds the
 * tree from the remaining boxes once the searches have found four times
 * as many merged-away boxes as the tree has.
 */
template<int DIM> void BoxList<DIM>::Coalescer::buildTree()
{
   int ntree = 0;
   for (int kb = d_head; kb >= 0; kb = d_next[kb]) {
      ntree++;
   }
   BoxArray<DIM> tree_boxes(ntree);
   d_tree_ids.resizeArray(ntree);
   int i = 0;
   for (int kb = d_head; kb >= 0; kb = d_next[kb]) {
      tree_boxes[i] = d_boxes[kb];
      d_tree_ids[i] = kb;
      i++;
   }
   d_tree = new BoxTree<DIM>(tree_boxes);
   d_merged_away_found = 0;
}

/*
 * Return the first box after lower and before upper that may be
 * coalesced with box ib, or -1 if there is none.  lower is -1 or a box
 * that has not been merged away.
 */
template<int DIM> int BoxList<DIM>::Coalescer::findPartner(
   const int ib,
   const int lower,
   const int upper)
{
   if (!d_use_tree) {
      const int start = (lower < 0) ? d_head : d_next[lower];
      for (int jb = start; (jb >= 0) && (jb < upper); jb = d_next[jb]) {
         if (canCoalesce(ib, jb)) {
            return(jb);
         }
      }
      return(-1);
   }

   if (d_merged_away_found > 4*d_tree_ids.getSize()) {
      buildTree();
   }
   // Only boxes that overlap or touch box ib may be coalesced with it.
   Box<DIM> grown(d_boxes[ib]);
   grown.grow(IntVector<DIM>(1));
   d_tree->findOverlapIndices(d_indices, grown);
   int partner = upper;
   for (int i = 0; i < d_indices.getSize(); i++) {
      const int kb = d_tree_ids[d_indices[i]];
      const int jb = findOwner(kb);
      if (jb != kb) {
         d_merged_away_found++;
      }
      if ( (lower < jb) && (jb < partner) && (jb != ib)
           && canCoalesce(ib, jb) ) {
         partner = jb;
      }
   }
   return( (partner < upper) ? partner : -1 );
}

template<int DIM> void BoxList<DIM>::Coalescer::mergeInto(
   const int kb,
   const int jb)
{
   const bool coalesced = d_boxes[jb].coalesceWith(d_boxes[kb]);
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(coalesced);
#endif
   NULL_USE(coalesced);
   d_owner[kb] = jb;
   if (d_prev[kb] >= 0) {
      d_next[d_prev[kb]] = d_next[kb];
   }
   if (d_next[kb] >= 0) {
      d_prev[d_next[kb]] = d_prev[kb];
   }
   if (kb == d_head) {
      d_head = d_next[kb];
   }
}

/*
*************************************************************************
*                                                                       *
* Coalesce boxes on the list where possible.                            *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::coalesceBoxes()
{
   typename BoxList<DIM>::Iterator lb(*this);
   while (lb) {
      typename BoxList<DIM>::Iterator item = lb;
      lb++;
      if (item().empty()) {
         this ->removeItem(item);
      }
   }
   if (this ->getNumberOfItems() < 2) {
      return;
   }

   Coalescer(*this).coalesce();

#ifdef DEBUG_CHECK_ASSERTIONS
   /*
    * No two boxes in the result may be coalesced.  Only boxes that
    * overlap or touch may be, so where a BoxTree is used, each box is
    * compared only with the later boxes that it finds near it.
    */
   const BoxArray<DIM> result(*this);
   const int nresult = result.getNumberOfBoxes();
   if (Coalescer::useTree(result)) {
      const BoxTree<DIM> tree(result);
      tbox::Array<int> indices;
      for (int i = 0; i < nresult; i++) {
         Box<DIM> grown(result[i]);
         grown.grow(IntVector<DIM>(1));
         tree.findOverlapIndices(indices, grown);
         for (int k = 0; k < indices.getSize(); k++) {
            if (indices[k] > i) {
               Box<DIM> box(result[i]);
               TBOX_ASSERT(!box.coalesceWith(result[indices[k]]));
            }
         }
      }
   } else {
      for (int i = 0; i < nresult; i++) {
         for (int j = i+1; j < nresult; j++) {
            Box<DIM> box(result[i]);
            TBOX_ASSERT(!box.coalesceWith(result[j]));
         }
      }
   }
#endif
}

/*
*************************************************************************
*                                                                       *
* Sort boxes in list from largest to smallest in size with a heap sort. *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::heapify(Box<DIM>** heap, const int i, const int j)
{
   const int l = 2*i+1;
   const int r = l+1;
   int s = i;
   if ((l < j) && (heap[s]->size() > heap[l]->size())) s = l;
   if ((r < j) && (heap[s]->size() > heap[r]->size())) s = r;
   if (s != i) {
      Box<DIM>* tmp = heap[s];
      heap[s] = heap[i];
      heap[i] = tmp;
      heapify(heap, s, j);
   }
}

template<int DIM> void BoxList<DIM>::sortDescendingBoxSizes()
{
   if (!this ->isEmpty()) {
      const int nboxes = this ->getNumberOfItems();
      Box<DIM>** heap = new Box<DIM>*[nboxes];
      int ib = 0;
      for (typename BoxList<DIM>::Iterator lb(*this); lb; lb++) {
         heap[ib] = &(lb());
         ib++;
      }

      for (int j = nboxes/2 - 1; j >= 0; j--) heapify(heap, j, nboxes);

      for (int k = nboxes - 1; k >= 1; k--) {
         Box<DIM>* tmp = heap[0];
         heap[0] = heap[k];
         heap[k] = tmp;
         heapify(heap, 0, k);
      }

      BoxList<DIM> out_boxes;
      for (int l = 0; l < nboxes; l++) {
         out_boxes.appendItem(*(heap[l]));
      }
      delete [] heap;

      *this = out_boxes;

#ifdef DEBUG_CHECK_ASSERTIONS
      bool boxes_in_order = true;
      typename BoxList<DIM>::Iterator tlb(*this);
      int size = tlb().size();
      tlb++;
      while (boxes_in_order && tlb) {
         int next_size = tlb().size();
         boxes_in_order = (size >= next_size); 
         tlb++;
         size = next_size;
      }
#endif
   }
}

/*
*************************************************************************
*									*
* Count the total size of all of the boxes in the boxlist.		*
*									*
*************************************************************************
*/

template<int DIM> int BoxList<DIM>::getTotalSizeOfBoxes() const
{
   int size = 0;
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      size += i().size();
   }
   return(size);
}

/*
*************************************************************************
*									*
* Perform simple operations (contains, grow, shift, refine, coarsen)	*
* on all elements in the box list.  These functions simply iterate over	*
* all list boxes and apply the operation to each box.			*
*									*
*************************************************************************
*/

template<int DIM> bool BoxList<DIM>::contains(const Index<DIM>& p) const
{
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      if (i().contains(p)) return(true);
   }
   return(false);
}

template<int DIM> void BoxList<DIM>::grow(const IntVector<DIM>& ghosts)
{
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      i().grow(ghosts);
   }
}

template<int DIM> void BoxList<DIM>::shift(const IntVector<DIM>& offset)
{
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      i().shift(offset);
   }
}

template<int DIM> void BoxList<DIM>::refine(const IntVector<DIM>& ratio)
{
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      i().refine(ratio);
   }
}

template<int DIM> void BoxList<DIM>::coarsen(const IntVector<DIM>& ratio)
{
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      i().coarsen(ratio);
   }
}

/*
*************************************************************************
*                                                                       *
* Test the box list for intersections among its boxes.			*
*                                                                       *
*************************************************************************
*/

template<int DIM> bool BoxList<DIM>::boxesIntersect() const
{
   /*
    * An empty box intersects no box, so only the others are compared.
    */
   int nboxes = 0;
   Box<DIM> bounding_box;
   for (typename BoxList<DIM>::Iterator lb(*this); lb; lb++) {
      if (!lb().empty()) {
         nboxes++;
         bounding_box += lb();
      }
   }
   if (nboxes < 2) {
      return(false);
   }

   BoxArray<DIM> boxes(nboxes);
   int nfilled = 0;
   for (typename BoxList<DIM>::Iterator lb(*this); lb; lb++) {
      if (!lb().empty()) {
         boxes[nfilled] = lb();
         nfilled++;
      }
   }

   /*
    * The boxes are compared pair by pair if their bounding box reaches
    * more than INT_MAX/2 cells from the origin, or spans more than
    * INT_MAX/2 cells in some direction.  BoxTreeNode finds the midpoint
    * of a span by adding its two ends, and BoxTree adds a bin size of up
    * to the span to the span, so either sum could otherwise overflow.
    */
   bool use_tree = true;
   for (int id = 0; id < DIM; id++) {
      const std::int64_t lower = bounding_box.lower(id);
      const std::int64_t upper = bounding_box.upper(id);
      if ( (lower < -(INT_MAX/2)) || (upper > INT_MAX/2) ||
           (upper - lower + 1 > INT_MAX/2) ) {
         use_tree = false;
      }
   }

   if (!use_tree) {
      for (int ib = 0; ib < nboxes; ib++) {
         for (int jb = ib+1; jb < nboxes; jb++) {
            if (boxes[ib].intersects(boxes[jb])) {
               return(true);
            }
         }
      }
      return(false);
   }

   /*
    * A query with a box finds that box itself and any box that
    * intersects it.
    */
   const BoxTree<DIM> tree(boxes);
   tbox::Array<int> indices;
   for (int ib = 0; ib < nboxes; ib++) {
      tree.findOverlapIndices(indices, boxes[ib]);
      if (indices.getSize() > 1) {
         return(true);
      }
   }
   return(false);
}

/*
*************************************************************************
*									*
* Return the bounding box for all boxes in the box list.		*
*									*
*************************************************************************
*/

template<int DIM> Box<DIM> BoxList<DIM>::getBoundingBox() const
{
   Box<DIM> bbox;
   for (typename BoxList<DIM>::Iterator i(*this); i; i++) {
      bbox += i();
   }
   return(bbox);
}

/*
*************************************************************************
*                                                                       *
* Print boxes in list.                                                  *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::print(std::ostream& os) const
{
   int i = 0;
   for (typename BoxList<DIM>::Iterator b(*this); b; b++) {
      os << "Box # " << i << ":  " << b() << std::endl;
      i++;
   }
}


}
}


#endif
