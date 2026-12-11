//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/variables/BoxGeometry.C $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 1917 $
// Modified:	$LastChangedDate: 2008-01-25 13:28:01 -0800 (Fri, 25 Jan 2008) $
// Description:	Box geometry description for overlap computations
//

#ifndef included_hier_BoxGeometry_C
#define included_hier_BoxGeometry_C

#include "BoxGeometry.h"
#include "tbox/Utilities.h"

#include <vector>

#ifdef DEBUG_NO_INLINE
#include "BoxGeometry.I"
#endif

namespace SAMRAI {
   namespace hier {


template<int DIM>  BoxGeometry<DIM>::~BoxGeometry()
{
}

/*
*************************************************************************
*                                                                       *
* Base version: stop with an error.                                     *
*                                                                       *
*************************************************************************
*/

template<int DIM> void
BoxGeometry<DIM>::computeOwnedBorderData(
   tbox::Array< BoxList<DIM> >& owned_border_data,
   const BoxList<DIM>& src_cells) const
{
   NULL_USE(owned_border_data);
   NULL_USE(src_cells);
   TBOX_ERROR("BoxGeometry<DIM>::computeOwnedBorderData():  not implemented "
              << "by this geometry; the subclass must override it."
              << std::endl);
}

/*
*************************************************************************
*                                                                       *
* Base version: stop with an error.                                     *
*                                                                       *
*************************************************************************
*/

template<int DIM> tbox::Pointer< BoxOverlap<DIM> >
BoxGeometry<DIM>::restrictOverlapToOwnedData(
   const tbox::Pointer< BoxOverlap<DIM> >& overlap,
   const Box<DIM>& src_box,
   const tbox::Array< BoxList<DIM> >& owned_border_data) const
{
   NULL_USE(overlap);
   NULL_USE(src_box);
   NULL_USE(owned_border_data);
   TBOX_ERROR("BoxGeometry<DIM>::restrictOverlapToOwnedData():  not "
              << "implemented by this geometry; the subclass must override "
              << "it." << std::endl);
   return(tbox::Pointer< BoxOverlap<DIM> >(NULL));
}

/*
*************************************************************************
*                                                                       *
* Offsets of the data that a cell touches.                              *
*                                                                       *
*************************************************************************
*/

template<int DIM> std::vector< IntVector<DIM> >
BoxGeometry<DIM>::getBorderOffsets(const IntVector<DIM>& directions)
{
   /*
    * Start from the zero offset.  For each given direction, append a copy
    * of every offset found so far with a 1 in that direction.
    */
   std::vector< IntVector<DIM> > offsets(1, IntVector<DIM>(0));
   for (int d = 0; d < DIM; d++) {
      if (directions(d) == 0) {
         continue;
      }
      const int num_offsets = static_cast<int>(offsets.size());
      for (int i = 0; i < num_offsets; i++) {
         IntVector<DIM> offset(offsets[i]);
         offset(d) = 1;
         offsets.push_back(offset);
      }
   }
   return(offsets);
}

/*
*************************************************************************
*                                                                       *
* Offsets normal to one axis.                                           *
*                                                                       *
*************************************************************************
*/

template<int DIM> std::vector< IntVector<DIM> >
BoxGeometry<DIM>::getNormalBorderOffsets(const int axis)
{
   IntVector<DIM> normal(0);
   normal(axis) = 1;
   return(getBorderOffsets(normal));
}

/*
*************************************************************************
*                                                                       *
* Owned border boxes for each offset.                                   *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxGeometry<DIM>::computeOwnedBorderBoxes(
   tbox::Array< BoxList<DIM> >& owned_border_boxes,
   const int first,
   const BoxList<DIM>& src_cells,
   const std::vector< IntVector<DIM> >& offsets)
{
   const int num_offsets = static_cast<int>(offsets.size());
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(num_offsets > 0 && offsets[0] == IntVector<DIM>(0));
   TBOX_ASSERT(owned_border_boxes.getSize() >= first + num_offsets - 1);
#endif

   /*
    * The datum at an offset from a source cell is owned by that cell
    * unless another source cell touches it at an earlier offset.  Every
    * cell owns the datum with its own index (offset zero), so the other
    * owned data lie on the upper border of the source cells.
    */
   std::vector< BoxList<DIM> > shifted_src_cells(num_offsets);
   for (int k = 1; k < num_offsets; k++) {
      shifted_src_cells[k] = src_cells;
      shifted_src_cells[k].shift(offsets[k]);
   }
   for (int k = 1; k < num_offsets; k++) {
      BoxList<DIM>& boxes = owned_border_boxes[first + k - 1];
      boxes = shifted_src_cells[k];
      boxes.removeIntersections(src_cells);
      for (int j = 1; j < k && !boxes.isEmpty(); j++) {
         boxes.removeIntersections(shifted_src_cells[j]);
      }
   }
}

/*
*************************************************************************
*                                                                       *
* Owned parts of a list of overlap boxes.                               *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BoxGeometry<DIM>::intersectOverlapBoxes(
   BoxList<DIM>& result_boxes,
   const BoxList<DIM>& overlap_boxes,
   const Box<DIM>& src_box,
   const tbox::Array< BoxList<DIM> >& owned_border_boxes,
   const int first,
   const std::vector< IntVector<DIM> >& offsets)
{
   for (typename BoxList<DIM>::Iterator b(overlap_boxes); b; b++) {
      const Box<DIM>& overlap_box = b();

      /*
       * The data with the index of a source cell are owned by that cell.
       * Add the owned data at the other offsets.
       */
      BoxList<DIM> owned_boxes;
      const Box<DIM> own_index_box(overlap_box * src_box);
      if (!own_index_box.empty()) {
         owned_boxes.appendItem(own_index_box);
      }
      for (int k = 1; k < static_cast<int>(offsets.size()); k++) {
         const Box<DIM> border_box(
            overlap_box * Box<DIM>::shift(src_box, offsets[k]));
         if (border_box.empty()) {
            continue;
         }
         const BoxList<DIM>& border_boxes = owned_border_boxes[first + k - 1];
         for (typename BoxList<DIM>::Iterator o(border_boxes); o; o++) {
            const Box<DIM> owned_box(border_box * o());
            if (!owned_box.empty()) {
               owned_boxes.appendItem(owned_box);
            }
         }
      }
      owned_boxes.coalesceBoxes();
      result_boxes.catenateItems(owned_boxes);
   }
}

/*
*************************************************************************
*                                                                       *
* Base version: stop with an error.                                     *
*                                                                       *
*************************************************************************
*/

template<int DIM> tbox::Pointer< BoxOverlap<DIM> >
BoxGeometry<DIM>::removeOverlapOnBoxes(
   const tbox::Pointer< BoxOverlap<DIM> >& overlap,
   const BoxList<DIM>& boxes) const
{
   NULL_USE(overlap);
   NULL_USE(boxes);
   TBOX_ERROR("BoxGeometry<DIM>::removeOverlapOnBoxes():  not implemented "
              << "by this geometry; the subclass must override it."
              << std::endl);
   return(tbox::Pointer< BoxOverlap<DIM> >(NULL));
}

}
}
#endif
