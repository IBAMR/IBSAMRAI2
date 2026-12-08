//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/patchdata/boxgeometry/EdgeGeometry.C $
// Package:	SAMRAI patch data geometry
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 1917 $
// Modified:	$LastChangedDate: 2008-01-25 13:28:01 -0800 (Fri, 25 Jan 2008) $
// Description:	hier::Box geometry information for edge centered objects
//

#ifndef included_pdat_EdgeGeometry_C
#define included_pdat_EdgeGeometry_C

#include "EdgeGeometry.h"
#include "BoxList.h"
#include "EdgeOverlap.h"

#include "tbox/Utilities.h"

#ifdef DEBUG_NO_INLINE
#include "EdgeGeometry.I"
#endif
namespace SAMRAI {
    namespace pdat {

/*
*************************************************************************
*									*
* Create a edge geometry object given the box and ghost cell width.	*
*									*
*************************************************************************
*/

template<int DIM>  
EdgeGeometry<DIM>::EdgeGeometry(
   const hier::Box<DIM>& box, 
   const hier::IntVector<DIM>& ghosts)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(ghosts.min() >= 0);
#endif
   d_box    = box;
   d_ghosts = ghosts;
}

template<int DIM>  EdgeGeometry<DIM>::~EdgeGeometry()
{
}

/*
*************************************************************************
*									*
* Attempt to calculate the intersection between two edge centered box	*
* geometries.  The calculateOverlap() checks whether both arguments are	*
* edge geometries; if so, it compuates the intersection.  If not, then	*
* it calls calculateOverlap() on the source object (if retry is true)	*
* to allow the source a chance to calculate the intersection.  See the	*
* hier::BoxGeometry<DIM> base class for more information about the protocol.	*
* A pointer to null is returned if the intersection cannot be computed.	*
* 									*
*************************************************************************
*/

template<int DIM> 
tbox::Pointer< hier::BoxOverlap<DIM> > EdgeGeometry<DIM>::calculateOverlap(
   const hier::BoxGeometry<DIM>& dst_geometry,
   const hier::BoxGeometry<DIM>& src_geometry,
   const hier::Box<DIM>& src_mask,
   const bool overwrite_interior,
   const hier::IntVector<DIM>& src_offset,
   const bool retry) const
{
   const EdgeGeometry<DIM> *t_dst = 
      dynamic_cast<const EdgeGeometry<DIM> *>(&dst_geometry);
   const EdgeGeometry<DIM> *t_src =
      dynamic_cast<const EdgeGeometry<DIM> *>(&src_geometry);

   tbox::Pointer< hier::BoxOverlap<DIM> > over = NULL;

   if ((t_src != NULL) && (t_dst != NULL)) {
      over = doOverlap(*t_dst, *t_src, src_mask, overwrite_interior, 
		       src_offset);
   } else if (retry) {
      over = src_geometry.calculateOverlap(dst_geometry, src_geometry,
                                           src_mask, overwrite_interior,
                                           src_offset, false);
   }
   return(over);
}

/*
*************************************************************************
*									*
* Convert an AMR-index space hier::Box into a edge-index space box by a	*
* cyclic shift of indices.						*
*									*
*************************************************************************
*/

template<int DIM> 
hier::Box<DIM> EdgeGeometry<DIM>::toEdgeBox(
   const hier::Box<DIM>& box, 
   int axis)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(0 <= axis && axis < DIM);
#endif

   hier::Box<DIM> edge_box;

   if (!box.empty()) {
      edge_box = box;
      for (int i = 0; i < DIM; i++) {
         if (axis != i) {
            edge_box.upper(i) += 1;
         }
      }
   }

   return(edge_box);
}

/*
*************************************************************************
*									*
* Compute the overlap between two edge centered boxes.  The algorithm	*
* is fairly straight-forward.  First, we perform a quick-and-dirty	*
* intersection to see if the boxes might overlap.  If that intersection	*
* is not empty, then we need to do a better job calculating the overlap	*
* for each dimension.  Note that the AMR index space boxes must be	*
* shifted into the edge centered space before we calculate the proper	*
* intersections.							*
*									*
*************************************************************************
*/

template<int DIM> 
tbox::Pointer< hier::BoxOverlap<DIM> > EdgeGeometry<DIM>::doOverlap(
   const EdgeGeometry<DIM>& dst_geometry,
   const EdgeGeometry<DIM>& src_geometry,
   const hier::Box<DIM>& src_mask,
   const bool overwrite_interior,
   const hier::IntVector<DIM>& src_offset)
{
   hier::BoxList<DIM> dst_boxes[DIM];

   // Perform a quick-and-dirty intersection to see if the boxes might overlap

   const hier::Box<DIM> src_box =
      hier::Box<DIM>::grow(src_geometry.d_box, src_geometry.d_ghosts) * src_mask;
   const hier::Box<DIM> src_shift =
      hier::Box<DIM>::shift(src_box, src_offset);
   const hier::Box<DIM> dst_ghost =
      hier::Box<DIM>::grow(dst_geometry.d_box, dst_geometry.d_ghosts);

   // Compute the intersection (if any) for each of the edge directions

   const hier::Box<DIM> quick_check =
      hier::Box<DIM>::grow(src_shift, 1) * hier::Box<DIM>::grow(dst_ghost, 1);

   if (!quick_check.empty()) {

      for (int d = 0; d < DIM; d++) {

         const hier::Box<DIM> dst_edge = toEdgeBox(dst_ghost, d);
         const hier::Box<DIM> src_edge = toEdgeBox(src_shift, d);
         const hier::Box<DIM> together = dst_edge * src_edge;

         if (!together.empty()) {

            if (!overwrite_interior) {
               const hier::Box<DIM> int_edge = toEdgeBox(dst_geometry.d_box, d);
               dst_boxes[d].removeIntersections(together,int_edge);
            } else {
               dst_boxes[d].appendItem(together);
            }

         }  // if (!together.empty())

      }  // loop over dim

   }  // if (!quick_check.empty())

   // Create the edge overlap data object using the boxes and source shift

   hier::BoxOverlap<DIM> *overlap = new EdgeOverlap<DIM>(dst_boxes, src_offset);
   return(tbox::Pointer< hier::BoxOverlap<DIM> >(overlap));
}

/*
*************************************************************************
*                                                                       *
* Remove the data in or on the boundary of the cells of some boxes.     *
*                                                                       *
*************************************************************************
*/

template<int DIM> tbox::Pointer< hier::BoxOverlap<DIM> >
EdgeGeometry<DIM>::removeOverlapOnBoxes(
   const tbox::Pointer< hier::BoxOverlap<DIM> >& overlap,
   const hier::BoxList<DIM>& boxes) const
{
   const EdgeOverlap<DIM>* t_overlap =
      dynamic_cast<const EdgeOverlap<DIM>*>(overlap.getPointer());
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(t_overlap != NULL);
#endif

   hier::BoxList<DIM> dst_boxes[DIM];
   for (int d = 0; d < DIM; d++) {
      dst_boxes[d] = t_overlap->getDestinationBoxList(d);
      for (typename hier::BoxList<DIM>::Iterator b(boxes); b; b++) {
         dst_boxes[d].removeIntersections(toEdgeBox(b(), d));
      }
   }

   return(new EdgeOverlap<DIM>(dst_boxes, t_overlap->getSourceOffset()));
}

/*
*************************************************************************
*                                                                       *
* Border data owned by each source cell.  An edge in direction d is     *
* touched by the cell with the same index and by the cells below it in  *
* any combination of the other directions.                              *
*                                                                       *
*************************************************************************
*/

template<int DIM> void
EdgeGeometry<DIM>::computeOwnedBorderData(
   tbox::Array< hier::BoxList<DIM> >& owned_border_data,
   const hier::BoxList<DIM>& src_cells) const
{
   hier::BoxList<DIM> boxes(src_cells);
   boxes.coalesceBoxes();

   const int num_boxes_per_axis =
      static_cast<int>(getEdgeBorderOffsets(0).size()) - 1;
   owned_border_data.resizeArray(DIM * num_boxes_per_axis);
   for (int d = 0; d < DIM; d++) {
      const std::vector< hier::IntVector<DIM> > offsets =
         getEdgeBorderOffsets(d);
      hier::BoxGeometry<DIM>::computeOwnedBorderBoxes(
         owned_border_data, d * num_boxes_per_axis, boxes, offsets);
   }
}

/*
*************************************************************************
*                                                                       *
* Restrict an edge overlap to owned data.                               *
*                                                                       *
*************************************************************************
*/

template<int DIM> tbox::Pointer< hier::BoxOverlap<DIM> >
EdgeGeometry<DIM>::restrictOverlapToOwnedData(
   const tbox::Pointer< hier::BoxOverlap<DIM> >& overlap,
   const hier::Box<DIM>& src_box,
   const tbox::Array< hier::BoxList<DIM> >& owned_border_data) const
{
   const EdgeOverlap<DIM>* t_overlap =
      dynamic_cast<const EdgeOverlap<DIM>*>(overlap.getPointer());
   if (t_overlap == NULL) {
      TBOX_ERROR("EdgeGeometry<DIM>::restrictOverlapToOwnedData():  "
                 << "the overlap is not an EdgeOverlap.\nA fill "
                 << "pattern whose overlaps have another class must "
                 << "return false\nfrom restrictOverlapsToOwnedData()."
                 << std::endl);
   }
   const int num_boxes_per_axis =
      static_cast<int>(getEdgeBorderOffsets(0).size()) - 1;
   TBOX_ASSERT(owned_border_data.getSize() == DIM * num_boxes_per_axis);

   hier::BoxList<DIM> dst_boxes[DIM];
   for (int d = 0; d < DIM; d++) {
      const std::vector< hier::IntVector<DIM> > offsets =
         getEdgeBorderOffsets(d);
      hier::BoxGeometry<DIM>::intersectOverlapBoxes(
         dst_boxes[d], t_overlap->getDestinationBoxList(d), src_box,
         owned_border_data, d * num_boxes_per_axis, offsets);
   }

   return(new EdgeOverlap<DIM>(dst_boxes, t_overlap->getSourceOffset()));
}

/*
*************************************************************************
*                                                                       *
* Border offsets of the edges in one direction.                         *
*                                                                       *
*************************************************************************
*/

template<int DIM> std::vector< hier::IntVector<DIM> >
EdgeGeometry<DIM>::getEdgeBorderOffsets(const int axis)
{
   hier::IntVector<DIM> directions(1);
   directions(axis) = 0;
   return(hier::BoxGeometry<DIM>::getBorderOffsets(directions));
}

}
}
#endif
