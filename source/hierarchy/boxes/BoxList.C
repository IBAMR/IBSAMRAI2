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
#include "Index.h"
#include "tbox/Utilities.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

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
   BoxList<DIM> fragments;
   while (!this ->isEmpty()) {
      Box<DIM> tryme = this ->getFirstItem();
      this ->removeFirstItem();
      if ((tryme * takeaway).empty()) {
         fragments.appendItem(tryme);
      } else {
         fragments.burstBoxes(tryme, takeaway, DIM);
      }
   }
   this ->catenateItems(fragments);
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
* Coalesce boxes on the list where possible.  The resulting box list    *
* will cover the identical region of index space covered by the         *
* original list.  Two boxes may be coalesced if their union is a box    *
* (recall that union is not closed over boxes), and they have a         *
* non-empty intersection or they are adjacent to each other in index    *
* space.  Empty boxes on the list are removed during this process.      *
* Also, the boxes are coalesced in the order in which they appear on    *
* the list.  No attempt is made to coalesce boxes in any particular way *
* (e.g., to achieve the smallest number of boxes).                      *
*                                                                       *
* The result is defined by the direct search in                         *
* coalesceBoxesBySearch(): the first box on the list that may be        *
* coalesced with a later box is merged into the first such later box,   *
* which keeps its place on the list, and the search starts again from   *
* the front of the list.  The routine below gives the same list         *
* without restarting the search.  When box i is the first box that may  *
* be coalesced with a later box, and box j is the first such box, no    *
* box before i may be coalesced with any later box.  After box i is     *
* merged into box j, the only later box that a box before i may be      *
* coalesced with is the grown box j.  The first box before i that may   *
* be coalesced with box j is therefore merged into it next, and so on,  *
* until no box before i may be coalesced with box j.  The search then   *
* resumes at the box after i.  Each box is searched forward once, and   *
* each merge is followed by one search for the grown box, so there are  *
* fewer than 2N searches for a list of N boxes, and the work is O(N^2)  *
* in the worst case for lists processed with the index.                 *
*                                                                       *
* The first later box that may be coalesced with box i is often the     *
* next box on the list, so that box is tested first, and the index is   *
* searched only if the test fails.  The search for boxes before i is    *
* skipped when no box precedes i.  A list whose boxes are merged in     *
* list order, such as a row of boxes, is then processed without         *
* searching the index.  So is a chain of nested boxes, but finding the  *
* boxes that overlap another box costs O(N^2) for such a chain.         *
*                                                                       *
* The boxes that may be coalesced with a box are found from an index.   *
* They either agree with the box in all directions but one, and so      *
* share one of its face keys (the direction followed by the bounds of   *
* the box in the other directions), or they contain it or are           *
* contained in it, and so overlap it.  Merging two boxes does not       *
* change the region covered by the list, so the grown box overlaps      *
* only boxes that one of the two boxes overlapped.  The boxes that      *
* overlap another box are therefore found once, and a grown box is      *
* marked as overlapping if either of the two boxes was.  The marks may  *
* include boxes that no longer overlap another box, which costs only    *
* extra candidates.                                                     *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::coalesceBoxes()
{
   /*
    * For short lists, the direct search is faster than building the
    * index.
    */
   const int nboxes = this ->getNumberOfItems();
   const int max_boxes_for_search = 32;
   if (nboxes <= max_boxes_for_search) {
      coalesceBoxesBySearch();
      return;
   }

   CoalesceIndex index;
   index.boxes.reserve(nboxes);
   for (typename BoxList<DIM>::Iterator lb(*this); lb; lb++) {
      if (lb().empty()) {
         coalesceBoxesBySearch();
         return;
      }
      index.boxes.push_back(lb());
   }

   index.next.resize(nboxes);
   index.prev.resize(nboxes);
   for (int ib = 0; ib < nboxes; ib++) {
      index.next[ib] = ib+1;
      index.prev[ib] = ib-1;
   }
   index.next[nboxes-1] = -1;
   index.alive.assign(nboxes, true);

   findOverlappingBoxes(index);
   index.faces.reserve(DIM*nboxes);
   index.face_next.resize(DIM*nboxes);
   index.face_prev.resize(DIM*nboxes);
   for (int ib = 0; ib < nboxes; ib++) {
      for (int id = 0; id < DIM; id++) {
         insertFace(index, ib, id);
      }
   }

   /*
    * Box ib is the first box that may be coalesced with a later box,
    * and box jb is the first such box.  Box ib is merged into box jb.
    * Then, as long as a box before ib may be coalesced with the grown
    * box jb, the first such box is merged into it.  The search then
    * resumes after box ib.
    */
   bool merged = false;
   int ib = 0;
   while (ib >= 0) {
      int jb = index.next[ib];
      if ( (jb >= 0) && !canCoalesce(index.boxes[ib], index.boxes[jb]) ) {
         jb = findCoalescePartner(index, ib, ib, nboxes);
      }
      if (jb < 0) {
         ib = index.next[ib];
      } else {
         merged = true;
         const int first_box = ib;
         int kb = ib;
         while (kb >= 0) {
            for (int id = 0; id < DIM; id++) {
               eraseFace(index, kb, id, index.boxes[kb]);
            }
            const Box<DIM> old_box(index.boxes[jb]);
            const bool coalesced =
               index.boxes[jb].coalesceWith(index.boxes[kb]);
#ifdef DEBUG_CHECK_ASSERTIONS
            TBOX_ASSERT(coalesced);
#endif
            NULL_USE(coalesced);
            FaceKey old_key, new_key;
            for (int id = 0; id < DIM; id++) {
               makeFaceKey(old_key, old_box, id);
               makeFaceKey(new_key, index.boxes[jb], id);
               if (!(old_key == new_key)) {
                  eraseFace(index, jb, id, old_box);
                  insertFace(index, jb, id);
               }
            }

            if (index.overlapping[kb] && !index.overlapping[jb]) {
               index.overlapping[jb] = true;
               index.overlapping_boxes.push_back(jb);
            }

            const int next_box = index.next[kb];
            const int prev_box = index.prev[kb];
            if (prev_box >= 0) index.next[prev_box] = next_box;
            if (next_box >= 0) index.prev[next_box] = prev_box;
            index.alive[kb] = false;
            if (kb == first_box) ib = next_box;

            /*
             * Box ib follows the first box merged, so the boxes before
             * that box end at index.prev[ib].
             */
            if (index.prev[ib] >= 0) {
               kb = findCoalescePartner(index, jb, -1, first_box);
            } else {
               kb = -1;
            }
         }
      }
   }

   /*
    * Remove the merged boxes from the list and copy the grown boxes
    * into their places.
    */
   if (merged) {
      int kb = 0;
      typename BoxList<DIM>::Iterator lb(*this);
      while (lb) {
         typename BoxList<DIM>::Iterator item = lb;
         lb++;
         if (index.alive[kb]) {
            item() = index.boxes[kb];
         } else {
            this ->removeItem(item);
         }
         kb++;
      }
   }
}

/*
*************************************************************************
*                                                                       *
* The direct search that defines the result of coalesceBoxes().  It is  *
* used for short lists and for lists that contain empty boxes, which    *
* may be coalesced with any box.                                        *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::coalesceBoxesBySearch()
{
   typename BoxList<DIM>::Iterator tb = this ->listStart();
   while (tb) {

      bool found_match = false;

      typename BoxList<DIM>::Iterator tb2 = tb;
      tb2++;

      while (!found_match && tb2) {

         if ( tb2().coalesceWith(tb()) ) {
            found_match = true;
            this ->removeItem(tb);
         }

         tb2++;
      }

      if (found_match) {
         tb = this ->listStart();
      } else {
         tb++;
      }
   }
}

/*
*************************************************************************
*                                                                       *
* Types used by coalesceBoxes().  The face key of a box in direction d  *
* is d followed by the lower and upper bounds of the box in the other   *
* directions, so two boxes share it when they agree in all directions   *
* but d.                                                                *
*                                                                       *
* In the index, the boxes are stored in list order, and a box keeps its *
* position when it grows.  The live boxes are linked in list order      *
* through next and prev, and alive marks them.  overlapping marks the   *
* boxes that overlap another box, and overlapping_boxes lists them,     *
* including positions whose boxes have since been merged away.  Each    *
* box has one face entry for each direction, numbered position*DIM+d.   *
* The entries with the same face key are chained through face_next and  *
* face_prev, and faces maps each face key to the first entry of its     *
* chain.                                                                *
*                                                                       *
*************************************************************************
*/

template<int DIM> struct BoxList<DIM>::FaceKey
{
   int bounds[2*DIM-1];
   bool operator==(const FaceKey& key) const;
};

template<int DIM> struct BoxList<DIM>::CoalesceIndex
{
   struct FaceKeyHash
   {
      std::size_t operator()(const FaceKey& key) const;
   };
   typedef std::unordered_map<FaceKey, int, FaceKeyHash> FaceMap;

   std::vector< Box<DIM> > boxes;
   std::vector<int> next;
   std::vector<int> prev;
   std::vector<bool> alive;
   std::vector<bool> overlapping;
   std::vector<int> overlapping_boxes;
   FaceMap faces;
   std::vector<int> face_next;
   std::vector<int> face_prev;
};

template<int DIM> bool BoxList<DIM>::FaceKey::operator==(
   const FaceKey& key) const
{
   for (int ik = 0; ik < 2*DIM-1; ik++) {
      if (bounds[ik] != key.bounds[ik]) return(false);
   }
   return(true);
}

template<int DIM> std::size_t
BoxList<DIM>::CoalesceIndex::FaceKeyHash::operator()(
   const FaceKey& key) const
{
   std::size_t hash = 0;
   for (int ik = 0; ik < 2*DIM-1; ik++) {
      hash = hash*1000003 + static_cast<unsigned int>(key.bounds[ik]);
   }
   return(hash ^ (hash >> 29));
}

/*
*************************************************************************
*                                                                       *
* Routines that maintain the face entries of the index.  A face entry   *
* is added at the front of the chain for its face key.  The box passed  *
* to eraseFace() gives the face key under which the entry was added,    *
* which differs from the current box after the box has grown.           *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::makeFaceKey(
   FaceKey& key,
   const Box<DIM>& box,
   const int dimension)
{
   key.bounds[0] = dimension;
   int ik = 1;
   for (int id = 0; id < DIM; id++) {
      if (id != dimension) {
         key.bounds[ik++] = box.lower(id);
         key.bounds[ik++] = box.upper(id);
      }
   }
}

template<int DIM> void BoxList<DIM>::insertFace(
   CoalesceIndex& index,
   const int position,
   const int dimension)
{
   const int entry = position*DIM + dimension;
   FaceKey key;
   makeFaceKey(key, index.boxes[position], dimension);
   std::pair<typename CoalesceIndex::FaceMap::iterator, bool> face =
      index.faces.insert(std::make_pair(key, entry));
   index.face_prev[entry] = -1;
   if (face.second) {
      index.face_next[entry] = -1;
   } else {
      const int first = face.first->second;
      index.face_next[entry] = first;
      index.face_prev[first] = entry;
      face.first->second = entry;
   }
}

template<int DIM> void BoxList<DIM>::eraseFace(
   CoalesceIndex& index,
   const int position,
   const int dimension,
   const Box<DIM>& box)
{
   const int entry = position*DIM + dimension;
   const int next_entry = index.face_next[entry];
   const int prev_entry = index.face_prev[entry];
   if (next_entry >= 0) index.face_prev[next_entry] = prev_entry;
   if (prev_entry >= 0) {
      index.face_next[prev_entry] = next_entry;
   } else {
      FaceKey key;
      makeFaceKey(key, box, dimension);
      if (next_entry >= 0) {
         index.faces.find(key)->second = next_entry;
      } else {
         index.faces.erase(key);
      }
   }
}

/*
*************************************************************************
*                                                                       *
* Mark the boxes that overlap another box on the list.  The boxes are   *
* sorted by their lower bounds in the direction in which they are       *
* thinnest relative to the bounding box of the list, and each box is    *
* compared with the boxes that follow it until their lower bounds pass  *
* its upper bound.  The extents are computed in double precision from   *
* the bounds, because a box may have more than INT_MAX cells in a       *
* direction.  The direction affects only the cost, not the result.      *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxList<DIM>::findOverlappingBoxes(
   CoalesceIndex& index)
{
   const int nboxes = static_cast<int>(index.boxes.size());

   Box<DIM> bounding_box;
   for (int ib = 0; ib < nboxes; ib++) {
      bounding_box += index.boxes[ib];
   }
   int sweep = 0;
   double sweep_extent = 0.0;
   for (int id = 0; id < DIM; id++) {
      double extent = 0.0;
      for (int ib = 0; ib < nboxes; ib++) {
         extent += static_cast<double>(index.boxes[ib].upper(id))
                   - static_cast<double>(index.boxes[ib].lower(id)) + 1.0;
      }
      extent /= static_cast<double>(bounding_box.upper(id))
                - static_cast<double>(bounding_box.lower(id)) + 1.0;
      if (id == 0 || extent < sweep_extent) {
         sweep = id;
         sweep_extent = extent;
      }
   }

   std::vector< std::pair<int,int> > order(nboxes);
   for (int ib = 0; ib < nboxes; ib++) {
      order[ib] = std::make_pair(index.boxes[ib].lower(sweep), ib);
   }
   std::sort(order.begin(), order.end());

   index.overlapping.assign(nboxes, false);
   for (int io = 0; io < nboxes; io++) {
      const Box<DIM>& box = index.boxes[order[io].second];
      const int upper = box.upper(sweep);
      for (int jo = io+1; (jo < nboxes) && (order[jo].first <= upper); jo++) {
         if (box.intersects(index.boxes[order[jo].second])) {
            index.overlapping[order[io].second] = true;
            index.overlapping[order[jo].second] = true;
         }
      }
   }

   index.overlapping_boxes.clear();
   for (int ib = 0; ib < nboxes; ib++) {
      if (index.overlapping[ib]) index.overlapping_boxes.push_back(ib);
   }
}

/*
*************************************************************************
*                                                                       *
* Return true if the two non-empty boxes may be coalesced, that is, if  *
* their union is a box.  This is the case when the boxes are equal,     *
* when they differ in one direction only and their intervals in that    *
* direction overlap or touch, or when one box contains the other.       *
* These are the cases in which Box::coalesceWith() succeeds.  The       *
* bounds are compared as 64-bit integers so that adding one cannot      *
* overflow.                                                             *
*                                                                       *
*************************************************************************
*/

template<int DIM> bool BoxList<DIM>::canCoalesce(
   const Box<DIM>& box1,
   const Box<DIM>& box2)
{
   int differences = 0;
   int dimension = 0;
   for (int id = 0; id < DIM; id++) {
      if ( (box1.lower(id) != box2.lower(id))
           || (box1.upper(id) != box2.upper(id)) ) {
         differences++;
         dimension = id;
      }
   }
   if (differences == 0) return(true);
   if (differences == 1) {
      const std::int64_t lower1 = box1.lower(dimension);
      const std::int64_t upper1 = box1.upper(dimension);
      const std::int64_t lower2 = box2.lower(dimension);
      const std::int64_t upper2 = box2.upper(dimension);
      return( (lower1 <= upper2 + 1) && (lower2 <= upper1 + 1) );
   }
   return( box1.contains(box2) || box2.contains(box1) );
}

/*
*************************************************************************
*                                                                       *
* Return the first position strictly between lower and upper that holds *
* a box that may be coalesced with the box at the given position, or -1 *
* if there is none.  The candidates are the boxes that share a face key *
* with the box, found by walking the chain that holds the face entry of *
* the box in both directions from that entry, and, if the box overlaps  *
* another box, the boxes that overlap another box.  A box that shares   *
* the face key in direction d agrees with the box in all other          *
* directions, so their union is a box exactly when their intervals in   *
* direction d overlap or touch.  The bounds are compared as 64-bit      *
* integers so that adding one cannot overflow.  A box that may be       *
* coalesced with the box but does not share a face key with it contains *
* it or is contained in it, so only containment is tested for the other *
* candidates.                                                           *
*                                                                       *
*************************************************************************
*/

template<int DIM> int BoxList<DIM>::findCoalescePartner(
   const CoalesceIndex& index,
   const int position,
   const int lower,
   const int upper)
{
   int partner = upper;
   const Box<DIM>& box = index.boxes[position];
   for (int id = 0; id < DIM; id++) {
      const std::int64_t box_lower = box.lower(id);
      const std::int64_t box_upper = box.upper(id);
      const int own_entry = position*DIM + id;
      for (int pass = 0; pass < 2; pass++) {
         const std::vector<int>& link =
            (pass == 0) ? index.face_prev : index.face_next;
         for (int entry = link[own_entry]; entry >= 0; entry = link[entry]) {
            const int candidate = entry/DIM;
            if ( (lower < candidate) && (candidate < partner) ) {
               const std::int64_t other_lower =
                  index.boxes[candidate].lower(id);
               const std::int64_t other_upper =
                  index.boxes[candidate].upper(id);
               if ( (other_lower <= box_upper + 1)
                    && (box_lower <= other_upper + 1) ) {
                  partner = candidate;
               }
            }
         }
      }
   }
   if (index.overlapping[position]) {
      for (std::size_t ip = 0; ip < index.overlapping_boxes.size(); ip++) {
         const int candidate = index.overlapping_boxes[ip];
         if ( (lower < candidate) && (candidate < partner)
              && (candidate != position) && index.alive[candidate]
              && ( box.contains(index.boxes[candidate])
                   || index.boxes[candidate].contains(box) ) ) {
            partner = candidate;
         }
      }
   }
   return( (partner < upper) ? partner : -1 );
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
   bool intersections = false;

   BoxList<DIM> my_boxes(*this);
   while (!intersections && !my_boxes.isEmpty()) {
      Box<DIM> tryMe = my_boxes.getFirstItem();
      my_boxes.removeFirstItem();
 
      BoxList<DIM> test_boxes = my_boxes;

      while (!intersections && !test_boxes.isEmpty()) {
         Box<DIM> whatAboutMe = test_boxes.getFirstItem();
         test_boxes.removeFirstItem();
  
         if ( !(tryMe * whatAboutMe).empty() ) {
            intersections = true;
         }
      }
   }

   return(intersections);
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
