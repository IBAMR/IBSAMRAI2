//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/variables/PatchDataFactory.C $
// Package:	SAMRAI hierarchy
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 1917 $
// Modified:	$LastChangedDate: 2008-01-25 13:28:01 -0800 (Fri, 25 Jan 2008) $
// Description:	Factory abstract base class for creating patch data objects
//

#ifndef included_hier_PatchDataFactory_C
#define included_hier_PatchDataFactory_C

#include "PatchDataFactory.h"

#include "tbox/Utilities.h"

#ifdef DEBUG_NO_INLINE
#include "PatchDataFactory.I"
#endif
namespace SAMRAI {
    namespace hier {

template<int DIM>  PatchDataFactory<DIM>::~PatchDataFactory()
{
}

template<int DIM>
const hier::IntVector<DIM>&
PatchDataFactory<DIM>::getGhostCellWidth() const
{
   return(d_ghosts);
}

/**********************************************************************
 * Default implementation                                             *
 **********************************************************************/
template<int DIM>
MultiblockDataTranslator<DIM>*
PatchDataFactory<DIM>::getMultiblockDataTranslator()
{
   return (MultiblockDataTranslator<DIM>*) NULL;
}

/*
*************************************************************************
*                                                                       *
* A concrete factory class must override this function.                 *
*                                                                       *
*************************************************************************
*/

template<int DIM>
bool PatchDataFactory<DIM>::hasSameDataTypeAndCentering(
   const PatchDataFactory<DIM>& other) const
{
   NULL_USE(other);
   TBOX_ERROR("PatchDataFactory<DIM>::hasSameDataTypeAndCentering():  "
              << "the concrete\npatch data factory class must override"
              << " this function." << std::endl);
   return(false);
}


}
}
#endif
