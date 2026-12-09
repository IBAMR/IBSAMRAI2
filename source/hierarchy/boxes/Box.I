//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/Box.I $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2249 $
// Modified:	$LastChangedDate: 2008-07-03 08:17:20 -0700 (Thu, 03 Jul 2008) $
// Description:	Box representing a portion of the AMR index space
//

#include "tbox/MathUtilities.h"
#include "tbox/Utilities.h"

#include <cstdint>

#ifndef NULL
#define NULL (0)
#endif

#ifdef DEBUG_NO_INLINE
#define inline
#endif

namespace SAMRAI {
   namespace hier {


template<int DIM> inline
Box<DIM>::Box() : 
d_lo(tbox::MathUtilities<int>::getMax()), 
d_hi(tbox::MathUtilities<int>::getMin())
{
}

template<int DIM> inline
Box<DIM>::Box(const Index<DIM>& lower, const Index<DIM>& upper)
:  d_lo(lower), d_hi(upper)
{
}

template<int DIM> inline
Box<DIM>::Box(const Box<DIM>& box) : d_lo(box.d_lo), d_hi(box.d_hi)
{
}

template<int DIM> inline
Box<DIM>::~Box()
{
}

template<int DIM> inline
Box<DIM>::Box(const tbox::DatabaseBox& box)
{
   set_Box_from_DatabaseBox(box);
}

template<int DIM> inline
Box<DIM>& Box<DIM>::Box_from_DatabaseBox(const tbox::DatabaseBox& box)
{
   set_Box_from_DatabaseBox(box);
   return (*this);
}

template<int DIM> inline
Box<DIM>& Box<DIM>::operator=(const Box<DIM>& box)
{
   d_lo = box.d_lo;
   d_hi = box.d_hi;
   return(*this);
}

template<int DIM> inline
Box<DIM>& Box<DIM>::operator=(const tbox::DatabaseBox& box)
{
   return Box_from_DatabaseBox(box);
}

template<int DIM> inline
Index<DIM>& Box<DIM>::lower()
{
   return(d_lo);
}

template<int DIM> inline
Index<DIM>& Box<DIM>::upper()
{
   return(d_hi);
}

template<int DIM> inline
const Index<DIM>& Box<DIM>::lower() const
{
   return(d_lo);
}

template<int DIM> inline
const Index<DIM>& Box<DIM>::upper() const
{
   return(d_hi);
}

template<int DIM> inline
int& Box<DIM>::lower(const int i)
{
   return(d_lo(i));
}

template<int DIM> inline
int& Box<DIM>::upper(const int i)
{
   return(d_hi(i));
}

template<int DIM> inline
const int& Box<DIM>::lower(const int i) const
{
   return(d_lo(i));
}

template<int DIM> inline
const int& Box<DIM>::upper(const int i) const
{
   return(d_hi(i));
}

template<int DIM> inline
bool Box<DIM>::empty() const
{
   for (int i = 0; i < DIM; i++) {
      if (d_hi(i) < d_lo(i)) return(true);
   }

   return(false);
}

template<int DIM> inline
void Box<DIM>::setEmpty()
{
   d_lo = Index<DIM>(tbox::MathUtilities<int>::getMax());
   d_hi = Index<DIM>(tbox::MathUtilities<int>::getMin());
}

template<int DIM> inline 
IntVector<DIM> Box<DIM>::numberCells() const
{
   if (empty()) {
      return(IntVector<DIM>(0));
   } else {
      return(d_hi-d_lo+1);
   }
}
 
template<int DIM> inline 
int Box<DIM>::numberCells(const int i) const
{
   if (empty()) {
      return(0);
   } else {
      return(d_hi(i)-d_lo(i)+1);
   }
}

template<int DIM> inline
std::int64_t Box<DIM>::size64() const
{
   std::int64_t mysize = 0;
   if (!empty()) {
      mysize = 1;
      for (int i = 0; i < DIM; i++) {
	 mysize *= static_cast<std::int64_t>(d_hi(i)) - d_lo(i) + 1;
      }
   }
   return mysize;
}

template<int DIM> inline
int Box<DIM>::size() const
{
   const std::int64_t mysize = size64();
   if (mysize > tbox::MathUtilities<int>::getMax()) {
      TBOX_ERROR("Box<DIM>::size():  the box " << *this
		 << " has more cells than an int holds; use size64()."
		 << std::endl);
   }
   return static_cast<int>(mysize);
}

template<int DIM> inline
int Box<DIM>::longestDimension() const
{
   int max = upper(0)-lower(0);
   int dim = 0;
   for (int i = 1; i < DIM; i++) {
      if ((upper(i)-lower(i)) > max) {
         max = upper(i)-lower(i);
         dim = i;
      }
   }
   return(dim);
}

/*
*************************************************************************
*                                                                       *
* Static member function called from coalesceWith().  It attempts to    *
* recursively coalesce intervals individual dimensions in index space.  *
* If it is possible to coalesce two intervals (defined by a proper      *
* overlap or adjacency relationship), the value true is returned.       *
* If this is impossible, false is returned.                             *
*                                                                       *
*************************************************************************
*/

template<int DIM> inline
bool Box<DIM>::coalesceIntervals(
   const int* lo1, const int* hi1,
   const int* lo2, const int* hi2,
   const int dim)
{
   bool retval = false;
   if (dim == 1) {
      // interval 1 to the right of interval 2.
      if ( (lo1[0] <= static_cast<std::int64_t>(hi2[0])+1) &&
           (hi2[0] <= hi1[0]) ) {
         retval = true; return(retval);
      }
      // interval 1 to the left of interval 2.
      if ( (lo1[0] <= lo2[0]) &&
           (lo2[0] <= static_cast<std::int64_t>(hi1[0])+1) ) {
         retval = true; return(retval);
      }
   } else {
      for (int id = 0; id < dim; id++) {
         if ( (lo1[id] == lo2[id]) && (hi1[id] == hi2[id]) ) {
            int id2;
            int low1[DIM], high1[DIM], low2[DIM], high2[DIM];
            for (id2 = 0; id2 < id; id2++) {
               low1[id2] = lo1[id2]; high1[id2] = hi1[id2];
               low2[id2] = lo2[id2]; high2[id2] = hi2[id2];
            }
            for (id2 = id+1; id2 < dim; id2++) {
               int id1 = id2-1;
               low1[id1] = lo1[id2]; high1[id1] = hi1[id2];
               low2[id1] = lo2[id2]; high2[id1] = hi2[id2];
            }
            if ( coalesceIntervals(low1, high1, low2, high2, dim-1) ) {
               retval = true; return(retval);
            }
         }
      }
   }

   return(retval);
}

/*
*************************************************************************
*                                                                       *
* Return true if this box can be coalesced with the argument box,       *
* and set this box to the union of the boxes.  Otherwise, return false  *
* and leave this box as is.  Two boxes may be coalesced if their union  *
* is a box.  This routine attempts to coalesce the boxes along          *
* each coordinate direction using the coalesceIntervals() function.     *
*                                                                       *
*************************************************************************
*/

template<int DIM> inline
bool Box<DIM>::coalesceWith(const Box<DIM>& box)
{
   bool retval = false;

   if (empty() || box.empty()) {
      retval = true;
      *this += box;
   } else {
      int id;
      const int* box_lo = box.lower();
      const int* box_hi = box.upper();
      int me_lo[DIM], me_hi[DIM];
      for (id = 0; id < DIM; id++) {
         me_lo[id] = d_lo(id); me_hi[id] = d_hi(id);
      }
      if ( coalesceIntervals(box_lo, box_hi, me_lo, me_hi, DIM) ) {
         retval = true;
      } else { // test for one box containing the other...
         // test whether me contains box.
         retval = true; id = 0;
         while (retval && (id < DIM)) {
            retval = ((me_lo[id] <= box_lo[id]) && (me_hi[id] >= box_hi[id]));
            id++;
         }
         if (!retval) { // me doesn't contain box; check other way around...
            retval = true; id = 0;
            while (retval && (id < DIM)) {
               retval = (    (box_lo[id] <= me_lo[id])
                          && (box_hi[id] >= me_hi[id]) );
               id++;
            }
         }
      }
   }

   if (retval) *this += box;

   return(retval);
}


template<int DIM> inline
int Box<DIM>::offset(const Index<DIM>& p) const
{
   int myoffset = 0;

   for (int i = DIM-1; i > 0; i--) {
      myoffset = (d_hi(i-1)-d_lo(i-1)+1)*(p(i)-d_lo(i) + myoffset);
   }
   myoffset += p(0)-d_lo(0);

   return(myoffset);
}

template<int DIM> inline
Index<DIM> Box<DIM>::index(const int offset) const
{
   TBOX_CHECK_ASSERT(offset >= 0);
   TBOX_CHECK_ASSERT(offset <= size());

   hier::IntVector<DIM> n;
   hier::IntVector<DIM> index;

   n = numberCells();

   int remainder = offset;

   for(int dim = DIM -1; dim > -1; dim--) {
      /* Compute the stride for indexing */
      int stride = 1;
      for(int stride_dim = 0; stride_dim < dim; stride_dim++) {
	 stride *= n[stride_dim];
      }      

      /* Compute the local index */
      index[dim] = remainder / stride;
      remainder -= index[dim] * stride;

      /* Compute the global index */
      index[dim] += lower(dim);
   }

   hier::Index<DIM> idx(index);

   return idx;
}


template<int DIM> inline
bool Box<DIM>::contains(const Index<DIM>& p) const
{
   for (int i = 0; i < DIM; i++) {
      if ( (p(i) < d_lo(i)) || (p(i) > d_hi(i)) ) return(false);
   }
   return(true);
}

template<int DIM> inline
bool Box<DIM>::contains(const Box<DIM>& b) const
{
   if ( ! contains( b.lower() ) ) return false;
   if ( ! contains( b.upper() ) ) return false;
   return(true);
}

template<int DIM> inline
Box<DIM>::operator tbox::DatabaseBox()
{
   return DatabaseBox_from_Box();
}

template<int DIM> inline
Box<DIM>::operator tbox::DatabaseBox() const
{
   return DatabaseBox_from_Box();
}

template<int DIM> inline
int Box<DIM>::operator==(const Box<DIM>& box) const
{
   return(((d_lo==box.d_lo) && (d_hi==box.d_hi)) || (empty() && box.empty()));
}

template<int DIM> inline
int Box<DIM>::operator!=(const Box<DIM>& box) const
{
   return(!(*this == box));
}

template<int DIM> inline
Box<DIM> Box<DIM>::operator*(const Box<DIM>& box) const
{
   Box<DIM> both(*this);
   both.d_lo.max(box.d_lo);
   both.d_hi.min(box.d_hi);
   return(both);
}

template<int DIM> inline
bool Box<DIM>::intersects(const Box<DIM>& box) const
{
   for (int i = 0; i < DIM; i++) {
      if (  tbox::MathUtilities<int>::Max(d_lo(i), box.d_lo(i)) > 
            tbox::MathUtilities<int>::Min(d_hi(i), box.d_hi(i)) ) {
         return(false);
      }
   }
   return(true);
}

template<int DIM> inline
Box<DIM> Box<DIM>::operator+(const Box<DIM>& box) const
{
   Box<DIM> bbox(*this);
   bbox += box;
   return(bbox);
}

template<int DIM> inline
Box<DIM>& Box<DIM>::operator+=(const Box<DIM>& box)
{
   if (!box.empty()) {
      if (empty()) {
         *this = box;
      } else {
         d_lo.min(box.d_lo);
         d_hi.max(box.d_hi);
      }
   }
   return(*this);
}

template<int DIM> inline
void Box<DIM>::grow(const IntVector<DIM>& ghosts)
{
   if (!empty()) {
      d_lo -= ghosts;
      d_hi += ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::grow(const int direction, const int ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   if (!empty()) {
      d_lo(direction) -= ghosts;
      d_hi(direction) += ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::growLower(const IntVector<DIM>& ghosts)
{
   if (!empty()) {
      d_lo -= ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::growLower(const int direction, const int ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   if (!empty()) {
      d_lo(direction) -= ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::growUpper(const IntVector<DIM>& ghosts)
{
   if (!empty()) {
      d_hi += ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::growUpper(const int direction, const int ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   if (!empty()) {
      d_hi(direction) += ghosts;
   }
}

template<int DIM> inline
void Box<DIM>::lengthen(const int direction, const int ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   if (!empty()) {
      if ( ghosts > 0 ) {
         d_hi(direction) += ghosts;
      }
      else {
         d_lo(direction) += ghosts;
      }
   }
}

template<int DIM> inline
void Box<DIM>::shorten(const int direction, const int ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   if (!empty()) {
      if ( ghosts > 0 ) {
         d_hi(direction) -= ghosts;
      }
      else {
         d_lo(direction) -= ghosts;
      }
   }
}

template<int DIM> inline
void Box<DIM>::shift(const IntVector<DIM>& offset)
{
   d_lo += offset;
   d_hi += offset;
}

template<int DIM> inline
void Box<DIM>::shift(const int direction, const int offset)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT( (direction >= 0) && (direction < DIM) );
#endif
   d_lo(direction) += offset;
   d_hi(direction) += offset;
}

template<int DIM> inline
void Box<DIM>::refine(const IntVector<DIM>& ratio)
{
   bool negative_ratio = false;
   for (int d = 0; d < DIM; d++) {
      if (ratio(d) < 0) {
         negative_ratio = true;
         break;
      }
   } 

   if (!negative_ratio) {
      d_lo *= ratio;
      d_hi = d_hi*ratio + (ratio-1);
   } else {
      for (int i = 0; i < DIM; i++) {
         if (ratio(i) > 0) {
            d_lo(i) *= ratio(i);
            d_hi(i) = d_hi(i)*ratio(i) + (ratio(i)-1);
         } else {
            d_lo(i) = coarsen(d_lo(i), -ratio(i));
            d_hi(i) = coarsen(d_hi(i), -ratio(i));
         }
      }
   }
}

template<int DIM> inline
int Box<DIM>::coarsen(const int index, const int ratio)
{
   return(index < 0 ? (index+1)/ratio-1 : index/ratio);
}

template<int DIM> inline
void Box<DIM>::coarsen(const IntVector<DIM>& ratio)
{
   for (int i = 0; i < DIM; i++) {
      d_lo(i) = coarsen(d_lo(i), ratio(i));
      d_hi(i) = coarsen(d_hi(i), ratio(i));
   }
}

template<int DIM> inline
Box<DIM> Box<DIM>::grow(const Box<DIM>& box, const IntVector<DIM>& ghosts)
{
   Box<DIM> tmp = box;
   tmp.grow(ghosts);
   return(tmp);
}

template<int DIM> inline
Box<DIM> Box<DIM>::shift(const Box<DIM>& box, const IntVector<DIM>& ghosts)
{
   return(Box<DIM>(box.lower()+ghosts, box.upper()+ghosts));
}

template<int DIM> inline
Box<DIM> Box<DIM>::refine(const Box<DIM>& box, const IntVector<DIM>& ratio)
{
   Box<DIM> tmp = box;
   tmp.refine(ratio);
   return(tmp);
}

template<int DIM> inline
Box<DIM> Box<DIM>::coarsen(const Box<DIM>& box, const IntVector<DIM>& ratio)
{
   Box<DIM> tmp = box;
   tmp.coarsen(ratio);
   return(tmp);
}

template<int DIM> inline
BoxIterator<DIM>::BoxIterator()
{
}

template<int DIM> inline
BoxIterator<DIM>::BoxIterator(const Box<DIM>& box)
:  d_index(box.lower()), d_box(box)
{
}

template<int DIM> inline
BoxIterator<DIM>::BoxIterator(const BoxIterator<DIM>& iter)
:  d_index(iter.d_index), d_box(iter.d_box)
{
}

template<int DIM> inline
void BoxIterator<DIM>::initialize(const Box<DIM>& box)
{
   d_index = box.lower();
   d_box = box;
   return;
}

template<int DIM> inline
BoxIterator<DIM>&
BoxIterator<DIM>::operator=(const BoxIterator<DIM>& iter)
{
   d_index = iter.d_index;
   d_box   = iter.d_box;
   return(*this);
}

template<int DIM> inline
BoxIterator<DIM>::~BoxIterator()
{
}

template<int DIM> inline
const Index<DIM>& BoxIterator<DIM>::operator*() const
{
   return(d_index);
}

template<int DIM> inline
const Index<DIM>& BoxIterator<DIM>::operator()() const
{
   return(d_index);
}

template<int DIM> inline
BoxIterator<DIM>::operator bool() const
{
   for (int i = 0; i < DIM; i++) {
      if (d_index(i) > d_box.upper(i)) return(false);
   }
   return(true);
}

#ifndef LACKS_BOOL_VOID_RESOLUTION 
template<int DIM> inline
BoxIterator<DIM>::operator const void*() const
{
   return(BoxIterator<DIM>::operator bool() ? this : NULL);
}
#endif

template<int DIM> inline
bool BoxIterator<DIM>::operator!() const
{
   return(!BoxIterator<DIM>::operator bool());
}

template<int DIM> inline
void BoxIterator<DIM>::operator++(int)
{
   d_index(0)++;
   for (int i = 0; i < (DIM-1); i++) {
      if (d_index(i) > d_box.upper(i)) {
         d_index(i) = d_box.lower(i);
         d_index(i+1)++;
      } else 
         break;
   }
}

template<int DIM> inline
bool BoxIterator<DIM>::operator==(const BoxIterator<DIM>& iter) const
{
   return(d_index == iter.d_index);
}

template<int DIM> inline
bool BoxIterator<DIM>::operator!=(const BoxIterator<DIM>& iter) const
{
   return(d_index != iter.d_index);
}

#ifdef DEBUG_NO_INLINE
#undef inline
#endif

}
}

