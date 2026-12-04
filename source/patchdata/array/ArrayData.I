//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/patchdata/array/ArrayData.I $
// Package:	SAMRAI patch data
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2037 $
// Modified:	$LastChangedDate: 2008-03-05 15:54:45 -0800 (Wed, 05 Mar 2008) $
// Description:	Templated array data structure supporting patch data types
//


#ifdef DEBUG_NO_INLINE
#define inline
#endif
namespace SAMRAI {
    namespace pdat {

template<int DIM, class TYPE> inline 
const hier::Box<DIM>& ArrayData<DIM,TYPE>::getBox() const
{
   return(d_box);
}

template<int DIM, class TYPE> inline
bool ArrayData<DIM,TYPE>::isInitialized() const
{
   return(d_depth > 0);
}

template<int DIM, class TYPE> inline
int ArrayData<DIM,TYPE>::getDepth() const
{
   return(d_depth);
}

template<int DIM, class TYPE> inline
int ArrayData<DIM,TYPE>::getOffset() const
{
   return(d_offset);
}

template<int DIM, class TYPE> inline
TYPE *ArrayData<DIM,TYPE>::getPointer(int d)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((d >= 0) && (d < d_depth));
#endif
   return(d_array.getPointer(d * d_offset));
}

template<int DIM, class TYPE> inline
const TYPE *ArrayData<DIM,TYPE>::getPointer(int d) const
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((d >= 0) && (d < d_depth));
#endif
   return(d_array.getPointer(d * d_offset));
}

template<int DIM, class TYPE> inline
TYPE& ArrayData<DIM,TYPE>::operator()(const hier::Index<DIM>& i, 
                                      int d)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((d >= 0) && (d < d_depth));
#endif
   const int index = d_box.offset(i) + d*d_offset;
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((index >= 0) && (index < d_depth*d_offset));
#endif
   return(d_array[index]);
}

template<int DIM, class TYPE> inline
const TYPE&
ArrayData<DIM,TYPE>::operator()(const hier::Index<DIM>& i, 
                                int d) const
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((d >= 0) && (d < d_depth));
#endif
   const int index = d_box.offset(i) + d*d_offset;
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT((index >= 0) && (index < d_depth*d_offset));
#endif
   return(d_array[index]);
}


template<int DIM, class TYPE>  inline
size_t ArrayData<DIM,TYPE>::getSizeOfData(
   const hier::Box<DIM>& box, 
   int depth)
{
   return(tbox::Arena::align(box.size() * depth * sizeof(TYPE)));
}

template<int DIM, class TYPE> inline
int ArrayData<DIM,TYPE>::getDataStreamSize(
   const hier::BoxList<DIM>& boxes,
   const hier::IntVector<DIM>& source_shift) const
{
   (void) source_shift;

   const int nelements = boxes.getTotalSizeOfBoxes();

   // MessageStream rounds the bytes of each box up to a multiple of four,
   // so its cursor stays a multiple of four, and it aligns each box to
   // alignof(TYPE), which skips at most alignof(TYPE) - 4 bytes.
   const int pad =
      (alignof(TYPE) > 4) ? static_cast<int>(alignof(TYPE)) - 4 : 0;
   int bytes = 0;
   if (typeid(TYPE) == typeid(bool)) {
      for (typename hier::BoxList<DIM>::Iterator b(boxes); b; b++) {
         bytes += tbox::AbstractStream::sizeofBool(d_depth * b().size());
      }
      return(bytes);
   } else if (typeid(TYPE) == typeid(char)) {
      for (typename hier::BoxList<DIM>::Iterator b(boxes); b; b++) {
         bytes += tbox::AbstractStream::sizeofChar(d_depth * b().size());
      }
      return(bytes);
   } else if (typeid(TYPE) == typeid(dcomplex)) {
      for (typename hier::BoxList<DIM>::Iterator b(boxes); b; b++) {
         bytes += pad +
            tbox::AbstractStream::sizeofDoubleComplex(d_depth * b().size());
      }
      return(bytes);
   } else if (typeid(TYPE) == typeid(double)) {
      for (typename hier::BoxList<DIM>::Iterator b(boxes); b; b++) {
         bytes += pad +
            tbox::AbstractStream::sizeofDouble(d_depth * b().size());
      }
      return(bytes);
   } else if (typeid(TYPE) == typeid(float)) {
      return(tbox::AbstractStream::sizeofFloat(d_depth * nelements));
   } else if (typeid(TYPE) == typeid(int)) {
      return(tbox::AbstractStream::sizeofInt(d_depth * nelements));
   } 

   TBOX_ERROR("ArrayData::getDataStreamSize() -- Invalid type" << std::endl);
   return 0;
}

template<int DIM, class TYPE> inline
bool ArrayData<DIM,TYPE>::canEstimateStreamSizeFromBox()
{
  if ( ( typeid(TYPE) == typeid(bool) ) ||
       ( typeid(TYPE) == typeid(char) ) ||
       ( typeid(TYPE) == typeid(double) ) ||
       ( typeid(TYPE) == typeid(float) ) ||
       ( typeid(TYPE) == typeid(int) ) ||
       ( typeid(TYPE) == typeid(dcomplex) ) ) {
      return true;
   } else {
      return false;
   }
}


#ifdef DEBUG_NO_INLINE
#undef inline
#endif
}
}
