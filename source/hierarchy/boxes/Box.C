//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/Box.C $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 1917 $
// Modified:	$LastChangedDate: 2008-01-25 13:28:01 -0800 (Fri, 25 Jan 2008) $
// Description:	Box representing a portion of the AMR index space
//

#ifndef included_hier_Box_C
#define included_hier_Box_C

#include "Box.h"
#include "tbox/Utilities.h"

#ifdef DEBUG_NO_INLINE
#include "Box.I"
#endif

namespace SAMRAI {
   namespace hier {

/*
*************************************************************************
*									*
* Type Conversions							*
*									*
*************************************************************************
*/

template<int DIM>
tbox::DatabaseBox Box<DIM>::DatabaseBox_from_Box() const
{
   tbox::DatabaseBox new_Box;

   new_Box.setDimension(DIM);

   for (int i = 0; i < DIM; i++) {
      new_Box.lower(i) = d_lo(i);
      new_Box.upper(i) = d_hi(i);
   }

   return new_Box;
}

template<int DIM>
void Box<DIM>::set_Box_from_DatabaseBox(const tbox::DatabaseBox& box)
{
   for (int i = 0; i < box.getDimension(); i++) {
      d_lo(i) = box.lower(i);
      d_hi(i) = box.upper(i);
   }
}

/*
*************************************************************************
*									*
* Stream input/output operators: [(l0,...,ln),(u0,...,un)].		*
*									*
*************************************************************************
*/
template<int DIM>
std::istream& operator>>(std::istream& s, Box<DIM>& box)
{
   while (s.get() != '[');
   s >> box.lower();
   while (s.get() != ',');
   s >> box.upper();
   while (s.get() != ']');
   return(s);
}

template<int DIM>
std::ostream& operator<<(std::ostream& s, const Box<DIM>& box)
{
   if (box.empty()) {
      s << "[(),()]";
   } else {
      s << '[' << box.lower() << ',' << box.upper() << ']';
   }
   return(s);
}

/*
*************************************************************************
*                                                                       *
* Rotates a 3-Dimensional box 45*num_rotations degrees around the given *
* and set this box to the union of the boxes.                           *
*                                                                       *
*************************************************************************
*/

template<int DIM>
void Box<DIM>::rotateAboutAxis(const int axis, const int num_rotations)
{
                                                                                
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(axis < DIM);
   TBOX_ASSERT(DIM == 3);
#endif
                                                                                
   const int a = (axis+1)% DIM;
   const int b = (axis+2)% DIM;
                                                                                
   Index<DIM> tmp_lo;
   Index<DIM> tmp_hi;
   for (int j = 0; j < num_rotations; j++) {
      tmp_lo = d_lo;
      tmp_hi = d_hi;
      d_lo(a) = tmp_lo(b);
      d_lo(b) = -tmp_hi(a)-1;
      d_hi(a) = tmp_hi(b);
      d_hi(b) = -tmp_lo(a)-1;
   }
}

/*
*************************************************************************
*                                                                       *
* Rotate a box in the manner determined by the rotation number          *
*                                                                       *
*************************************************************************
*/

template<int DIM>
void Box<DIM>::rotate(const int rotation_number)
{

   if (DIM == 2) {
      for (int j = 0; j < rotation_number; j++) {
         Index<DIM> tmp_lo(d_lo);
         Index<DIM> tmp_hi(d_hi);

         d_lo(0) = tmp_lo(1);
         d_lo(1) = -tmp_hi(0)-1;
         d_hi(0) = tmp_hi(1);
         d_hi(1) = -tmp_lo(0)-1;
      }
   }

   if (DIM == 3) {
      if (rotation_number == 0) {
         return;
      } else if (rotation_number == 1) {
         rotateAboutAxis(0,3);
         rotateAboutAxis(2,3);
      } else if (rotation_number == 2) {
         rotateAboutAxis(1,1);
         rotateAboutAxis(2,1);
      } else if (rotation_number == 3) {
         rotateAboutAxis(1,2);
         rotateAboutAxis(0,3);
      } else if (rotation_number == 4) {
         rotateAboutAxis(1,3);
      } else if (rotation_number == 5) {
         rotateAboutAxis(2,1);
      } else if (rotation_number == 6) {
         rotateAboutAxis(1,1);
      } else if (rotation_number == 7) {
         rotateAboutAxis(0,3);
      } else if (rotation_number == 8) {
         rotateAboutAxis(0,2);
         rotateAboutAxis(2,3);
      } else if (rotation_number == 9) {
         rotateAboutAxis(0,3);
         rotateAboutAxis(2,1);
      } else if (rotation_number == 10) {
         rotateAboutAxis(1,2);
      } else if (rotation_number == 11) {
         rotateAboutAxis(0,3);
         rotateAboutAxis(1,3);
      } else if (rotation_number == 12) {
         rotateAboutAxis(2,3);
      } else if (rotation_number == 13) {
         rotateAboutAxis(0,1);
      } else if (rotation_number == 14) {
         rotateAboutAxis(0,2);
         rotateAboutAxis(1,1);
      } else if (rotation_number == 15) {
         rotateAboutAxis(0,1);
         rotateAboutAxis(1,3);
      } else if (rotation_number == 16) {
         rotateAboutAxis(0,2);
         rotateAboutAxis(1,2);
      } else if (rotation_number == 17) {
         rotateAboutAxis(0,1);
         rotateAboutAxis(2,1);
      } else if (rotation_number == 18) {
         rotateAboutAxis(0,3);
         rotateAboutAxis(1,1);
      } else if (rotation_number == 19) {
         rotateAboutAxis(0,1);
         rotateAboutAxis(2,3);
      } else if (rotation_number == 20) {
         rotateAboutAxis(0,2);
      } else if (rotation_number == 21) {
         rotateAboutAxis(0,2);
         rotateAboutAxis(2,1);
      } else if (rotation_number == 22) {
         rotateAboutAxis(0,2);
         rotateAboutAxis(1,3);
      } else if (rotation_number == 23) {
         rotateAboutAxis(1,2);
         rotateAboutAxis(0,1);
      }
   }
}


}
}

#endif
