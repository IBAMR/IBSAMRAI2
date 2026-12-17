//
// File:	$URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/hierarchy/boxes/BinaryTree.C $
// Package:	SAMRAI toolbox
// Copyright:	(c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:	$LastChangedRevision: 2141 $
// Modified:	$LastChangedDate: 2008-04-23 08:36:33 -0700 (Wed, 23 Apr 2008) $
// Description: Utility class that provides standard binary tree functions.
//

#ifndef included_hier_BinaryTree_C
#define included_hier_BinaryTree_C

#include "BinaryTree.h"
#include "ProcessorMapping.h"
#include "tbox/SAMRAI_MPI.h"
#include "BoxComm.h"
#include "tbox/Utilities.h"

#include <algorithm>

#ifdef DEBUG_NO_INLINE
#include "BinaryTree.I"
#endif

namespace SAMRAI {
   namespace hier {


/*
*********************************************************************
*
* Constructor and Destructor.  The constructor builds the
* binary tree, which is stored in d_tree.
*
*********************************************************************
*/

template<int DIM>  BinaryTree<DIM>::BinaryTree(const ProcessorMapping &mapping, 
                                   const BoxArray<DIM> &boxes)
: d_mapping(mapping),
  d_box_tree(boxes)
{
   d_root = 0;

   int number_of_nodes = tbox::SAMRAI_MPI::getNodes();
   d_myid = tbox::SAMRAI_MPI::getRank();

   /*
    * build the binary tree
    */

   //d_tree.resizeArray(number_of_nodes);
   d_tree.resizeArray(number_of_nodes);

   for (int i=0; i<number_of_nodes; ++i) {
      d_tree[i].id = i;
      d_tree[i].parent = -1;
      d_tree[i].lft_child = -1;
      d_tree[i].rgt_child = -1;
   }

   //possibly todo: perform a random initialization
   for (int id=0; id<number_of_nodes; ++id) {
      if (id != 0) {
        d_tree[id].parent = (id-1)/2;
      }

      int lft_child = id*2+1;
      if (lft_child < number_of_nodes) {
         d_tree[id].lft_child = lft_child;
      }

      int rgt_child = lft_child + 1;
      if (rgt_child < number_of_nodes) {
         d_tree[id].rgt_child = rgt_child;
      }
   }
}

template<int DIM>  BinaryTree<DIM>::~BinaryTree()
{
}


/*
**********************************************************************
* Returns, in id_out,  the processor id of the nearest anscestor in
* the tree that has a local patch this intersects with box.  If no
* such processor exists, returns the id of the root node.
* (This a highly specialized call, designed for use with
* Berger-Rigoutsous research.)
*
**********************************************************************
*/
template<int DIM> int BinaryTree<DIM>::findParticipatingAnscestor(const Box<DIM> &box)
{
   return findParticipatingAnscestor(findParticipants(box));
}

template<int DIM> int BinaryTree<DIM>::findParticipatingAnscestor(
   const std::vector<int> &participants) const
{
   checkParticipants(participants);
   int node = d_myid;
   do {
      node = findParent(node);
   } while (! isParticipant(node, participants) );
  return node;
}


template<int DIM> void BinaryTree<DIM>::findParticipatingDescendants(const Box<DIM> &box,
                                                    tbox::Array<int> &id_out)
{
   const std::vector<int> descendants =
      findParticipatingDescendants(findParticipants(box));
   id_out.resizeArray(static_cast<int>(descendants.size()));
   for (int j=0; j<id_out.getSize(); ++j) {
      id_out[j] = descendants[j];
   }
}

template<int DIM> std::vector<int>
BinaryTree<DIM>::findParticipatingDescendants(
   const std::vector<int> &participants) const
{
   checkParticipants(participants);
   std::vector<int> descendants;

   //perform recursive pre-order computation on left child, if s/he exists
   int left_child = findLeftChild(d_myid);
   if (left_child != -1) {
      preorderComputation(left_child, participants, descendants);
   }

   //perform recursive pre-order computation on right child, if s/he exists
   int right_child = findRightChild(d_myid);
   if (right_child != -1) {
      preorderComputation(right_child, participants, descendants);
   }

   return descendants;
}

/*
**********************************************************************
*
* Pre-order search for participating descendants, skipping subtrees
* without participants.
*
**********************************************************************
*/


template<int DIM> void BinaryTree<DIM>::preorderComputation(
   int node_id,
   const std::vector<int> &participants,
   std::vector<int> &descendants) const
{
   if (isParticipant(node_id, participants)) {
      descendants.push_back(node_id);
      return;
   }

   if (!subtreeHasParticipant(node_id, participants)) {
      return;
   }

   //perform recursive pre-order computation on left child, if s/he exists
   int left_child = findLeftChild(node_id);
   if (left_child != -1) {
      preorderComputation(left_child, participants, descendants);
   }

   //perform recursive pre-order computation on right child, if s/he exists
   int right_child = findRightChild(node_id);
   if (right_child != -1) {
      preorderComputation(right_child, participants, descendants);
   }
}

/*
**********************************************************************
*
* The constructor numbers the nodes as a binary heap: the children of
* node n are 2n+1 and 2n+2.  So the nodes that lie j levels below n are
* the 2^j consecutive nodes that start at (n+1)*2^j - 1, and each level
* of the subtree can be checked with one binary search of participants.
* first, count, and first + count stay below twice the number of nodes,
* so none of them overflows.
*
**********************************************************************
*/

template<int DIM> bool BinaryTree<DIM>::subtreeHasParticipant(
   int node_id,
   const std::vector<int> &participants) const
{
   const int number_of_nodes = d_tree.getSize();
   int first = node_id;
   int count = 1;
   while (first < number_of_nodes) {
      std::vector<int>::const_iterator p =
         std::lower_bound(participants.begin(), participants.end(), first);
      if (p != participants.end() && *p < first + count) {
         return true;
      }
      first = 2*first + 1;
      count = 2*count;
   }
   return false;
}

/*
**********************************************************************
*
*
**********************************************************************
*/


template<int DIM> bool BinaryTree<DIM>::participates(int node_id, const Box<DIM> &box)
{
   if (node_id == findRoot()) {
     return true;
   }

   return participates(node_id, findParticipants(box));
}

template<int DIM> bool BinaryTree<DIM>::participates(
   int node_id,
   const std::vector<int> &participants) const
{
   checkParticipants(participants);
   return isParticipant(node_id, participants);
}

template<int DIM> bool BinaryTree<DIM>::isParticipant(
   int node_id,
   const std::vector<int> &participants) const
{
   if (node_id == findRoot()) {
     return true;
   }

   return std::binary_search(participants.begin(), participants.end(),
                             node_id);
}

template<int DIM> void BinaryTree<DIM>::checkParticipants(
   const std::vector<int> &participants)
{
   for (std::size_t i=1; i<participants.size(); ++i) {
      if (participants[i-1] >= participants[i]) {
         TBOX_ERROR("BinaryTree<DIM>: the participants must be in "
                    << "increasing order without repeats, as\n"
                    << "findParticipants() returns them." << std::endl);
      }
   }
}

/*
**********************************************************************
*
* Find the processors that own a box of the level that intersects
* box, sorted.
*
**********************************************************************
*/

template<int DIM> std::vector<int> BinaryTree<DIM>::findParticipants(
   const Box<DIM> &box) const
{
   tbox::Array<int> indices;
   d_box_tree.findOverlapIndices(indices, box);
   std::vector<int> participants;
   for (int i=0; i<indices.getSize(); ++i) {
      /*
       * Nearby boxes usually have the same owner, so skipping a repeat
       * of the last processor keeps the list to sort short.
       */
      const int processor = d_mapping.getProcessorAssignment(indices[i]);
      if (participants.empty() || participants.back() != processor) {
         participants.push_back(processor);
      }
   }
   std::sort(participants.begin(), participants.end());
   participants.erase(std::unique(participants.begin(), participants.end()),
                      participants.end());
   return participants;
}

/*
**********************************************************************
*
* Performs an all-to-one sum reduction on data;
* root ends up with the summation; a processor participates
* in the reduction only if it has a local patch that intersects
* with box.
*
**********************************************************************
*/

template<int DIM> void BinaryTree<DIM>::reduce(const Box<DIM> &box, int *data, int len)
{
   reduce(findParticipants(box), data, len);
}

template<int DIM> void BinaryTree<DIM>::reduce(
   const std::vector<int> &participants,
   int *data,
   int len) const
{
   checkParticipants(participants);

#ifdef HAVE_MPI
   if (! isParticipant(d_myid, participants)) {
      return;
   }

   const std::vector<int> descendants =
      findParticipatingDescendants(participants);

   int rcv_ct = static_cast<int>(descendants.size());

   //if no descendants are sending us data, skip this
   //block.  Otherwise, receive the data from each sender,
   //then sum it with out own data.
   if (rcv_ct) {
      MPI_Request *request = new MPI_Request[rcv_ct];
      MPI_Status *status = new MPI_Status[rcv_ct];
      int *buf_in = new int[rcv_ct*len];
  
      //start non-blocking receive from each descendant
      for (int j=0; j<rcv_ct; ++j) {
         int source = descendants[j];
         MPI_Irecv(buf_in+j*len, len, MPI_INT, source, 
                  0, MPI_COMM_WORLD, request+j);
      }

      //wait for all recvs to finish
      MPI_Waitall(rcv_ct, request, status);
      delete [] request;
      delete [] status;

      //sum the data with our own
      for (int j=0; j<rcv_ct; ++j) {
         int offset = len*j;
         for (int k=0; k<len; ++k) {
            data[k] += buf_in[offset+k];
         }
      }
      delete [] buf_in;
   } //if (rcv_ct) 


   //send the result (i.e., the partially reduced data) to an ancestor
   if (d_myid != findRoot()) {
      int anscestor = findParticipatingAnscestor(participants);
      MPI_Send(data, len, MPI_INT, anscestor, 0, MPI_COMM_WORLD);
   }
#endif
}


/*
**********************************************************************
*
* The box_to_bcast is sent from findRoot() to all processors
* for which participates(participants_box) == true;
* The first function is for broadcasting a box; the second
* is for broadcasting a single integer.
*
**********************************************************************
*/
template<int DIM> void BinaryTree<DIM>::partialBcast(const Box<DIM> &participants_box, 
                                    Box<DIM> &box_to_bcast)
{
   partialBcast(findParticipants(participants_box), box_to_bcast);
}

template<int DIM> void BinaryTree<DIM>::partialBcast(
   const std::vector<int> &participants,
   Box<DIM> &box_to_bcast) const
{
   checkParticipants(participants);
   if (! isParticipant(d_myid, participants)) {
      return;
   }
   
   /*
    * receive the box being broadcast
    */
   if (d_myid != findRoot()) {
     int anscestor = findParticipatingAnscestor(participants);
     BoxComm<DIM>::recvBox(box_to_bcast, anscestor);
   }

   /*
    * send the box being broadcast to descendants in the tree
    */
   const std::vector<int> descendants =
      findParticipatingDescendants(participants);
   int rcv_ct = static_cast<int>(descendants.size());
  
   if (rcv_ct) {
      tbox::Array<int> receivers(rcv_ct);
      for (int j=0; j<rcv_ct; ++j) {
         receivers[j] = descendants[j];
      }
      BoxComm<DIM>::sendBox(box_to_bcast, receivers);
   }
}

template<int DIM> void BinaryTree<DIM>::partialBcast(const Box<DIM> &participants_box, 
                                    int &value)
{
   partialBcast(findParticipants(participants_box), value);
}

template<int DIM> void BinaryTree<DIM>::partialBcast(
   const std::vector<int> &participants,
   int &value) const
{
   checkParticipants(participants);

#ifdef HAVE_MPI
   if (! isParticipant(d_myid, participants)) {
      return;
   }
   
   /*
    * receive the value being broadcast
    */
   if (d_myid != findRoot()) {
     int anscestor = findParticipatingAnscestor(participants);
     MPI_Status status;
     MPI_Recv(&value, 1, MPI_INT, anscestor, 0, MPI_COMM_WORLD, &status);
   }

   /*
    * send the box being broadcast to descendants in the tree
    */
   const std::vector<int> descendants =
      findParticipatingDescendants(participants);
   int send_ct = static_cast<int>(descendants.size());
  
   if (send_ct) {
  
      //start non-blocking send to each descendant
      MPI_Request *request = new MPI_Request[send_ct];
      MPI_Status *status = new MPI_Status[send_ct];
      for (int j=0; j<send_ct; ++j) {
         int dest = descendants[j];
         MPI_Isend(&value, 1, MPI_INT, dest, 
                   0, MPI_COMM_WORLD, request+j);
      }
      //wait for all sends to finish
      MPI_Waitall(send_ct, request, status);
      delete [] request;
      delete [] status;
   }
#endif
}

/*
**********************************************************************
*
* Returns a new group and communicator that contains a subset
* of the processors that are members of the old group and
* communicator.  A processor from the old group will be included
* in the new group if the processor has a local patch that
* intersects with the box.
*
**********************************************************************
*/

template<int DIM> void BinaryTree<DIM>::buildParticipatingCommunicator(
   const Box<DIM> &box, 
   tbox::SAMRAI_MPI::comm old_comm,
   tbox::SAMRAI_MPI::group &new_group,
   tbox::SAMRAI_MPI::comm &new_comm)
{

#ifdef HAVE_MPI
   /*
    * Get a handle to the old group of processors.  
    * Also get the number of processors in the group.
    */
   int old_np;
   MPI_Group old_group, world_group;
   MPI_Comm_size(old_comm, &old_np);
   MPI_Comm_group(old_comm, &old_group);
   MPI_Comm_group(MPI_COMM_WORLD, &world_group);

   /*
    * translate (map) the ranks of the processors in the old_group 
    * to their respective ranks in the world group.
    */
   tbox::Array<int> world_ranks_array(old_np);
   tbox::Array<int> old_ranks_array(old_np);
   int *world_ranks = world_ranks_array.getPointer();
   int *old_ranks = old_ranks_array.getPointer();
   for (int k=0; k<old_np; ++k) {
      old_ranks[k] = k;
   }
   MPI_Group_translate_ranks(old_group, old_np, old_ranks,
                             world_group, world_ranks);

   /*
    * for each processor in the old group, determine if
    * if should be in the new group.
    */
   const std::vector<int> participants = findParticipants(box);
   tbox::Array<bool> in_new_group(old_np);
   int new_np = 0;
   for (int i=0; i<old_np; ++i) {
      int world_id = world_ranks[i];

      if (isParticipant(world_id, participants)) {

         in_new_group[i] = true;
         ++new_np;
      } else {
         in_new_group[i] = false;
      } 
   }

   /*
    * The old group must contain the root processor.  participates()
    * is true for the root, so the loop above has put it in the new
    * group.
    */
   int root = findRoot();
   int new_root = -1;
   for (int m=0; m<old_np; ++m) {
      if (world_ranks[m] == root) {
         new_root = m;
      }
   }
   if (new_root == -1) {
      TBOX_ERROR("BinaryTree<DIM>::buildParticipatingCommunicator() error"
                 << "\n The root processor " << root
                 << " is not in old_comm." << std::endl);
   }
   TBOX_ASSERT(in_new_group[new_root]);

   /*
    * form the new group and communicator
    */
   tbox::Array<int> new_ranks_array(new_np);
   int *new_ranks = new_ranks_array.getPointer();
   int idx = 0;
   for (int j=0; j<old_np; ++j) {
      if (in_new_group[j]) {
         new_ranks[idx++] = j;
      }
   }

   MPI_Group_incl(old_group, new_np, new_ranks, &new_group);
   MPI_Comm_create(old_comm, new_group, &new_comm);
#endif
}

}
}

#endif
