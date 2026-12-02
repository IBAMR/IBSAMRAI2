//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/toolbox/stream/MessageStream.h $
// Package:	SAMRAI toolbox
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2132 $
// Modified:	$LastChangedDate: 2008-04-14 14:51:47 -0700 (Mon, 14 Apr 2008) $
// Description:	Fixed-size message buffer used in interprocessor communication
//

#ifndef included_tbox_MessageStream
#define included_tbox_MessageStream

#include "SAMRAI_config.h"

#ifndef included_iostream
#define included_iostream
#include <iostream>
#endif

#include "tbox/AbstractStream.h"
#include "tbox/Array.h"
#include "tbox/XDRStream.h"

namespace SAMRAI {
    namespace hier {
template<int DIM> class Box;
template<int DIM> class IntVector;
   }
    namespace pdat {
template<int DIM, class TYPE> class ArrayData;
   }
}

namespace SAMRAI {
   namespace tbox {

/**
 * Class MessageStream implements a message buffer of fixed size used by
 * the communication routines.  It is a subclass of AbstractStream.
 * Class MessageStream defines two mechanisms can be used to pack
 * or unpack a message stream: (1) XDR and (2) a straight-forward byte
 * copy.  XDR has the advantage of machine independence for heterogenous
 * networks but is much slower than a simple copy.
 *
 * @see tbox::AbstractStream
 * @see tbox::XDRStream
 */

class MessageStream : public AbstractStream
{
public:
   enum StreamMode { Read, Write };

   /**
    * Default constructor. Sets up an empty message.
    */
   MessageStream();

   /**
    * Create a message stream of the specified size in bytes
    * and the stream mode (one of MessageStream::Read or
    * MessageStream::Write).  The choice of XDR translation
    * is based on the current value of the class-wide useXDR() flag.
    */
   MessageStream(const int bytes, const StreamMode mode);

   /**
    * Create a message stream of the specified size in bytes
    * and the stream mode (either MessageStream::Read or
    * MessageStream::Write).  The choice of XDR translation
    * is based on the argument to the constructor, which is
    * independent of the class-wide XDR flag.
    */
   MessageStream(const int bytes,
                 const StreamMode mode,
                 const bool use_xdr);

   /**
    * Copy constructor.
    */
   MessageStream(const MessageStream &) = default;

   /**
    * Copy assignment operator.
    */
   MessageStream &
   operator=(const MessageStream &) = default;

   /**
    * Move constructor.
    */
   MessageStream(MessageStream &&) = default;

   /**
    * Move assignment operator.
    */
   MessageStream &
   operator=(MessageStream &&) = default;

   /**
    * Virtual destructor for a message stream.
    */
   virtual ~MessageStream();

   /**
    * Whether to use XDR translation when communicating via message streams.
    * XDR translation is slower but provides portability across heterogenous
    * machine networks.  By default, XDR translation is turned on.
    */
   static void useXDR(const bool flag);

   /**
    * Return a pointer to the start of the message buffer.
    */
   void *getBufferStart();

   /**
    * Return the current size of the buffer in bytes.
    */
   int getCurrentSize() const;

   /**
    * Return the current index into the buffer.
    */
   int getCurrentIndex() const;

   /**
    * Set the current index into the buffer.  Further packing/unpacking
    * will begin at this new location.
    */
   void setCurrentIndex(const int index);

   /**
    * Reset the index to the beginning of the buffer.  This is the same as
    * setting the buffer index to zero via setCurrentIndex().
    */
   void resetIndex();

   /**
    * @name Boolean Stream Primitives
    * Pack and unpack booleans into and out of the message stream.
    */
   //@{
   /// Pack a single bool into the message stream.
   virtual AbstractStream& operator<<(const bool& data);
   /// Remove a single bool from the message stream.
   virtual AbstractStream& operator>>(bool& data);
   /// Pack an array of bools into the message stream.
   virtual void pack(const bool *data, const int n = 1);
   /// Remove an array of bools from the message stream.
   virtual void unpack(bool *data, const int n = 1);
   //@}

   /**
    * @name Character Stream Primitives
    * Pack and unpack chars into and out of the message stream.
    */
   //@{
   /// Pack a single char into the message stream.
   virtual AbstractStream& operator<<(const char& data);
   /// Remove a single char from the message stream.
   virtual AbstractStream& operator>>(char& data);
   /// Pack an array of chars into the message stream.
   virtual void pack(const char *data, const int n = 1);
   /// Remove an array of chars from the message stream.
   virtual void unpack(char *data, const int n = 1);
   //@}

   /**
    * @name Double Complex Stream Primitives
    * Pack and unpack double complex into and out of the message stream.
    */
   //@{
   /// Pack a single double complex into the message stream.
   virtual AbstractStream& operator<<(const dcomplex& data);
   /// Remove a single double complex from the message stream.
   virtual AbstractStream& operator>>(dcomplex& data);
   /// Pack an array of double complex into the message stream.
   virtual void pack(const dcomplex *data, const int n = 1);
   /// Remove an array of double complex from the message stream.
   virtual void unpack(dcomplex *data, const int n = 1);
   //@}

   /**
    * @name Double Stream Primitives
    * Pack and unpack doubles into and out of the message stream.
    */
   //@{
   /// Pack a single double into the message stream.
   virtual AbstractStream& operator<<(const double& data);
   /// Remove a single double from the message stream.
   virtual AbstractStream& operator>>(double& data);
   /// Pack an array of doubles into the message stream.
   virtual void pack(const double *data, const int n = 1);
   /// Remove an array of doubles from the message stream.
   virtual void unpack(double *data, const int n = 1);
   //@}

   /**
    * @name Float Stream Primitives
    * Pack and unpack floats into and out of the message stream.
    */
   //@{
   /// Pack a single float into the message stream.
   virtual AbstractStream& operator<<(const float& data);
   /// Remove a single float from the message stream.
   virtual AbstractStream& operator>>(float& data);
   /// Pack an array of floats into the message stream.
   virtual void pack(const float *data, const int n = 1);
   /// Remove an array of floats from the message stream.
   virtual void unpack(float *data, const int n = 1);
   //@}

   /**
    * @name Integer Stream Primitives
    * Pack and unpack integers into and out of the message stream.
    */
   //@{
   /// Pack a single integer into the message stream.
   virtual AbstractStream& operator<<(const int& data);
   /// Remove a single integer from the message stream.
   virtual AbstractStream& operator>>(int& data);
   /// Pack an array of integers into the message stream.
   virtual void pack(const int *data, const int n = 1);
   /// Remove an array of integers from the message stream.
   virtual void unpack(int *data, const int n = 1);
   //@}

   /**
    * @name ArrayData Primitives
    * Pack and unpack ArrayData into and out of the message stream.
    */
   //@{
   template<int DIM, class TYPE>
   void packArrayData(const pdat::ArrayData<DIM,TYPE>& arraydata,
                      const hier::Box<DIM>& dest_box,
                      const hier::IntVector<DIM>& src_shift);
   template<int DIM, class TYPE>
   void unpackArrayData(pdat::ArrayData<DIM,TYPE>& arraydata,
                        const hier::Box<DIM>& dest_box,
                        const hier::IntVector<DIM>& src_shift);
   template<int DIM, class TYPE>
   void unpackAndSumArrayData(pdat::ArrayData<DIM,TYPE>& arraydata,
                              const hier::Box<DIM>& dest_box,
                              const hier::IntVector<DIM>& src_shift);
   //@}

   /**
    * Print out internal class data for debugging.
    */
   virtual void printClassData(std::ostream& os) const;

private:
   void *getPointerAndAdvanceCursor(const int bytes);

   /*
    * Advance the cursor to the next multiple of alignment bytes, zeroing
    * the bytes skipped.  Packing and unpacking advance alike, so both ends
    * skip the same bytes.
    */
   void alignCursor(const int alignment);

   int d_current_size;
   int d_buffer_index;
   int d_use_xdr;
   tbox::Array<char> d_buffer;
#ifdef HAVE_XDR
   XDR d_xdr_stream;
   XDRStream d_xdr_manager;
#endif

   static bool s_use_xdr_translation;

};

}
}

#ifndef DEBUG_NO_INLINE
#include "tbox/MessageStream.I"
#endif
#endif
