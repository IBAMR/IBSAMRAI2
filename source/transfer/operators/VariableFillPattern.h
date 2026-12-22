//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/trunk/source/SAMRAI/xfer/VariableFillPattern.h $
// Package:	SAMRAI data transfer
// Copyright:	(c) 1997-2009 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2861 $
// Modified:	$LastChangedDate: 2009-02-02 15:22:36 -0800 (Mon, 02 Feb 2009) $
// Description:	Abstract fill pattern class to provide interface for stencils
//
 
#ifndef included_xfer_VariableFillPattern
#define included_xfer_VariableFillPattern

#include "SAMRAI_config.h"

#include "BoxGeometry.h"
#include "BoxOverlap.h"
#include "tbox/DescribedClass.h"
#include "tbox/Pointer.h"

#include <string>

namespace SAMRAI {
    namespace xfer {


/*!
 * Class VariableFillPattern is an abstract base class that provides an 
 * interface to create objects that can calculate overlaps which correspond
 * to a specific stencil.
 *
 * A refine schedule applies a fill pattern only to transfers into the
 * destination level of a fill, not to the data that it gathers on
 * temporary coarser levels.
 */
template<int DIM>
class VariableFillPattern : public tbox::DescribedClass
{
public:

   /*!
    * Default constructor 
    */
   VariableFillPattern();

   /*!
    * Destructor
    */
   virtual ~VariableFillPattern();

   /*!
    * This pure virtual method provides an interface to calculate overlaps
    * between the destination and source geometries.
    *
    * @param dst_geometry    geometry object for destination box
    * @param src_geometry    geometry object for source box
    * @param dst_patch_box   box for the destination patch
    * @param src_mask        the source mask, the box resulting from shifting
    *                        the source box
    * @param overwrite_interior  controls whether or not to include the
    *                            destination box interior in the overlap
    * @param src_offset      the offset between source and destination
    *                        index space.  src + src_offset = dst
    *
    * @return                Pointer to the calculated overlap object
    */
   virtual tbox::Pointer< hier::BoxOverlap<DIM> >
   calculateOverlap(const hier::BoxGeometry<DIM>& dst_geometry,
                    const hier::BoxGeometry<DIM>& src_geometry,
                    const hier::Box<DIM>& dst_patch_box,
                    const hier::Box<DIM>& src_mask,
                    const bool overwrite_interior,
                    const hier::IntVector<DIM>& src_offset) const = 0;

   /*!
    * This virtual method provides an interface to calculate overlaps between
    * the destination and source geometries on a specified level of the patch
    * hierarchy.
    *
    * @note A default implementation is provided that simply calls the pure
    * virtual method calculateOverlap() for implementations that are level
    * independent.
    *
    * @param dst_geometry    geometry object for destination box
    * @param src_geometry    geometry object for source box
    * @param dst_patch_box   box for the destination patch
    * @param src_mask        the source mask, the box resulting from shifting
    *                        the source box
    * @param overwrite_interior  controls whether or not to include the
    *                            destination box interior in the overlap
    * @param src_offset      the offset between source and destination
    *                        index space.  src + src_offset = dst
    * @param dst_level_num   the level of the patch hierarchy on which the
    *                        dst boxes are located
    * @param src_level_num   the level of the patch hierarchy on which the
    *                        src boxes are located
    *
    * @return                Pointer to the calculated overlap object
    */
   virtual tbox::Pointer< hier::BoxOverlap<DIM> >
   calculateOverlapOnLevel(const hier::BoxGeometry<DIM>& dst_geometry,
                           const hier::BoxGeometry<DIM>& src_geometry,
                           const hier::Box<DIM>& dst_patch_box,
                           const hier::Box<DIM>& src_mask,
                           const bool overwrite_interior,
                           const hier::IntVector<DIM>& src_offset,
                           const int dst_level_num,
                           const int src_level_num) const;

   /*!
    * Set the target patch level number for the variable fill pattern.  The
    * default implementation is empty.
    */
   virtual void setTargetPatchLevelNumber(const int level_num);

   /*!
    * Return true if other is the same type of fill pattern as this one and
    * has the same parameters; otherwise, return false.  Refine schedules
    * use this to decide which items can share overlaps.  RefineClasses
    * calls it on the pattern of a newly registered item, with the pattern
    * of a class representative as other.
    *
    * The default implementation stops with an error, so each concrete
    * fill pattern class must override this function.  An override must:
    *
    * - Return false unless other has the same class as this pattern,
    *   checked with typeid before anything else.  A dynamic_cast to the
    *   overriding class also accepts classes derived from it, so a derived
    *   pattern would match its base.
    * - Give the same result as other.isSamePatternAs(*this).  Otherwise
    *   the equivalence classes depend on the order in which items are
    *   registered.
    * - Compare every parameter that changes the overlaps, such as a
    *   stencil width or a direction.  A class derived from a concrete
    *   pattern that adds such parameters must override this function
    *   again.
    * - Ignore the level number set by setTargetPatchLevelNumber().  A
    *   refine schedule sets it only on the pattern of a class
    *   representative, and only while it computes overlaps.
    */
   virtual bool isSamePatternAs(
      const VariableFillPattern<DIM>& other) const;

   /*!
    * Return true if a refine schedule should restrict the overlaps of this
    * pattern to the data on patch borders that each source patch owns (see
    * hier::BoxGeometry); otherwise, return false.  The default returns
    * false, since a pattern that computes its own overlaps may select the
    * sources of such data itself.
    */
   virtual bool restrictOverlapsToOwnedData() const;

   /*!
    * Return true if a refine schedule fills the cells of items with this
    * pattern from coarser levels where same-level sources do not cover
    * them; otherwise, return false.  The default returns true.
    *
    * An item whose pattern returns false is filled only from the source
    * level, at the resolution of the destination, and by the physical
    * boundary conditions, out to the ghost width of its own data.  Its
    * refine operator is never applied.  It does not enlarge the region
    * that the schedule fills from coarser levels, and it is not part of
    * the schedules for the coarser levels.
    *
    * Where the ghost region of a patch reaches past a part of the physical
    * boundary that the patch does not touch, the cells of such an item
    * outside the domain beyond the ghost width of the items that are
    * filled from coarser levels keep their values, and no error is
    * raised.
    *
    * The scratch component of such an item must be its destination
    * component, which is an error otherwise.  A cell that no source
    * covers, including an interior cell when the source level is not the
    * destination level, then keeps its value.
    *
    * Data of an item that is not filled from coarser levels do not exist
    * on the temporary coarser levels of the schedule, but a
    * RefinePatchStrategy still runs there.  It must not access such data.
    *
    * The function must return the same value every time it is called on
    * a pattern from its registration until the schedules made with it are
    * gone, and the value must not depend on the target patch level
    * number.  All items of a class must agree, so the pattern is part of
    * the class identity: two items whose patterns have the same type but
    * return different values are in different classes.
    */
   virtual bool fillsFromCoarserLevels() const;

   /*!
    * Return the maximum ghost width of the boundary stencil.  The default
    * implementation throws an error.
    */
   virtual hier::IntVector<DIM>& getStencilWidth() = 0;

   /*!
    * Return a string name identifying the concrete subclass.
    */
   virtual const std::string& getPatternName() const = 0;

private:
   VariableFillPattern(const VariableFillPattern<DIM>&);    // not implemented
   void operator=(const VariableFillPattern<DIM>&);         // not implemented

};

}
}
#endif

#ifdef INCLUDE_TEMPLATE_IMPLEMENTATION
#include "VariableFillPattern.C"
#endif
