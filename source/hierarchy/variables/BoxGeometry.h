//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/variables/BoxGeometry.h $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2132 $
// Modified:	$LastChangedDate: 2008-04-14 14:51:47 -0700 (Mon, 14 Apr 2008) $
// Description:	Box geometry description for overlap computations
//

#ifndef included_hier_BoxGeometry
#define included_hier_BoxGeometry

#include "SAMRAI_config.h"
#include "Box.h"
#include "BoxList.h"
#include "BoxOverlap.h"
#include "IntVector.h"
#include "tbox/Array.h"
#include "tbox/Pointer.h"
#include "tbox/DescribedClass.h"

#include <vector>

namespace SAMRAI {
   namespace hier {

/**
 * Class BoxGeometry<DIM> encapsulates the geometry information associated
 * with data defined over a box region, such as its ghost cell width and the 
 * centering or geometry of the data index space.  The intersection (or overlap) 
 * of two box geometries is generated via member function calculateOverlap().  The
 * form of this overlap depends on the particular geometry represented by the
 * subclass.
 *
 * Box geometry objects are created by the patch data factories since patch
 * data objects may not be available for patches that are distributed across
 * processor memories (patch data factories are always replicated).
 *
 * The concept of ``overlap'' or data dependency is more complex for generic
 * box geometry objects than for just cell-centered box indices in the abstract
 * AMR index space.  Problems arise in cases where data lies on the outside
 * corners, faces, or edges of a box.  For these data types, it is likely 
 * that there will exist duplicate data values on different patches.
 *
 * The solution implemented here introduces the concept of ``priority''
 * between patches.  Data of patches with higher priority can overwrite
 * the interiors (face, node, or edge values associated with cells that
 * constitute the interior of the patch) of patches with lower priorities,
 * but lower priority patches can never overwrite the interiors of higher
 * priority patches.  This scheme introduces a total ordering of data and
 * therefore eliminates the duplicate information problem.
 *
 * In practice, this protocol means two things: (1) the communication
 * routines must always process copies from low priority sources to high
 * priority sources, and (2) patches must be given special permission to
 * overwrite their interior values during a write.  All destinations are
 * therefore represented by three quantities: (1) the box geometry of the
 * destination (which encodes the box, ghost cells, and geometry), (2) the
 * box geometry of the source, and (3) a flag indicating whether the source
 * has a higher priority than the destination (that is, whether the source
 * can overwrite the interior of the destination).  If the overwrite flag is
 * set, then data will be copied over the specified box domain and may write
 * into the interior of the destination.  If the overwrite flag is not set,
 * then data will be copied only into the ghost cell values and not the
 * interior values of the patch.
 *
 * Data on the border of a box are shared by every box that touches them.
 * A shared datum is owned by the cell with the largest index among the
 * cells that touch it, comparing the last coordinate first.  When the fill
 * pattern of a refine item restricts overlaps to owned data, as
 * xfer::BoxGeometryFillPattern does, the refine schedule copies each shared
 * datum only from the box that contains its owner.  A coarsen schedule does so
 * for every item that coarsens no source ghost cells; the overlaps of an item
 * with a nonzero gcw_to_coarsen are not restricted at all.  Outer data
 * are the exception: each outer patch data object has its own copy of the
 * data on its border, so the outer geometries leave overlaps unchanged, and
 * a shared datum of an outer destination can still be copied from several
 * boxes.
 *
 * @see hier::BoxOverlap
 * @see hier::PatchDataFactory
 * @see hier::PatchData
 */

template<int DIM> class BoxGeometry : public tbox::DescribedClass
{
public:
   /**
    * The default constructor for BoxGeometry<DIM> does nothing interesting.
    */
   BoxGeometry();

   /**
    * The virtual destructor does nothing interesting.
    */
   virtual ~BoxGeometry();

   /**
    * Calculate the overlap between two box geometry objects given the
    * source and destination (given by this) geometries, a source mask,
    * the priority overwrite flag, and an offset between source and
    * destination index spaces.  The box overlap description returned by
    * this function will be used in later copy and pack/unpack calls on
    * the patch data object.  The offset is from the source space 
    * into the destination index space.  That is, if p is in the source
    * index space, then p + sourceOffset is the corresponding point in the
    * destination index space.  The overwrite flag is used to represent
    * priority between patches.  If it is set, then the copy is allowed
    * to modify the interior of the destination region.  Note that the
    * source and destination box geometries encode the geometry of the box
    * that they represent; thus, it is possible to calculate intersections
    * between different geometries.  This will be necessary when copying
    * data from flux sum counters into a face centered array in the AMR
    * flux synchronization algorithm.
    */
   tbox::Pointer< BoxOverlap<DIM> >
   calculateOverlap(const BoxGeometry<DIM>& src_geometry,
                    const Box<DIM>& src_mask,
                    const bool overwrite_interior,
                    const IntVector<DIM>& src_offset) const;
 
   /**
    * Calculate the overlap between two box geometry objects given the
    * source and destination geometries.  This form calculateOverlap() is
    * redefined by the subclasses of BoxGeometry<DIM> for the appropriate
    * intersection algorithms.  If calculateOverlap() cannot compute the
    * intersection between the two given geometries and retry is true, then
    * calculateOverlap() is called on the destination geometry object with
    * retry set to false (to avoid infinite recursion).  This protocol
    * makes it possible to add new box geometry types and still calculate
    * intersections with existing box geometry types.
    */
   virtual tbox::Pointer< BoxOverlap<DIM> >
   calculateOverlap(const BoxGeometry<DIM>& dst_geometry,
                    const BoxGeometry<DIM>& src_geometry,
                    const Box<DIM>& src_mask,
                    const bool overwrite_interior,
                    const IntVector<DIM>& src_offset,
                    const bool retry) const = 0;

   /**
    * Compute the border data that each of the given source cells owns
    * among those cells.  The cells are in the destination index space.
    * The default implementation stops with an error.
    */
   virtual void
   computeOwnedBorderData(tbox::Array< BoxList<DIM> >& owned_border_data,
                          const BoxList<DIM>& src_cells) const;

   /**
    * Return the part of the given overlap whose destination data are owned
    * by cells of the given source box.  The owned border data must come
    * from computeOwnedBorderData() with source cells that include the
    * source box.  The default implementation stops with an error.
    */
   virtual tbox::Pointer< BoxOverlap<DIM> >
   restrictOverlapToOwnedData(
      const tbox::Pointer< BoxOverlap<DIM> >& overlap,
      const Box<DIM>& src_box,
      const tbox::Array< BoxList<DIM> >& owned_border_data) const;

   /**
    * Return the part of the given overlap whose destination data do not
    * lie in or on the boundary of any cell of the given boxes.  The default
    * implementation stops with an error, so a geometry whose data may lie
    * on patch borders must override it.
    */
   virtual tbox::Pointer< BoxOverlap<DIM> >
   removeOverlapOnBoxes(const tbox::Pointer< BoxOverlap<DIM> >& overlap,
                        const BoxList<DIM>& boxes) const;

protected:
   /**
    * Return the offsets from a cell index to the data that the cell
    * touches: the vectors whose entries are 0 or 1 in the given directions
    * and 0 in the others, sorted with the last entry compared first.
    */
   static std::vector< IntVector<DIM> >
   getBorderOffsets(const IntVector<DIM>& directions);

   /**
    * Return getBorderOffsets() for the direction normal to the given axis.
    */
   static std::vector< IntVector<DIM> > getNormalBorderOffsets(const int axis);

   /**
    * Compute the border data that the source cells own, one box list for
    * each offset after the first, and store them in the given array
    * starting at index first.
    */
   static void computeOwnedBorderBoxes(
      tbox::Array< BoxList<DIM> >& owned_border_boxes,
      const int first,
      const BoxList<DIM>& src_cells,
      const std::vector< IntVector<DIM> >& offsets);

   /**
    * Append to the result the parts of the overlap boxes that cells of the
    * source box own.  The owned border boxes start at index first and come
    * from computeOwnedBorderBoxes() with the same offsets.
    */
   static void intersectOverlapBoxes(
      BoxList<DIM>& result_boxes,
      const BoxList<DIM>& overlap_boxes,
      const Box<DIM>& src_box,
      const tbox::Array< BoxList<DIM> >& owned_border_boxes,
      const int first,
      const std::vector< IntVector<DIM> >& offsets);

private:
   BoxGeometry(const BoxGeometry<DIM>&);	// not implemented
   void operator=(const BoxGeometry<DIM>&);	// not implemented

};

}
}

#ifndef DEBUG_NO_INLINE
#include "BoxGeometry.I"
#endif
#endif

#ifdef INCLUDE_TEMPLATE_IMPLEMENTATION
#include "BoxGeometry.C"
#endif
