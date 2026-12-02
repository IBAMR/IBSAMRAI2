//
// File:        $URL: file:///usr/casc/samrai/repository/SAMRAI/tags/v-2-4-4/source/mesh/load_balance/BalanceUtilities.C $
// Package:     SAMRAI mesh generation
// Copyright:   (c) 1997-2008 Lawrence Livermore National Security, LLC
// Revision:    $LastChangedRevision: 2141 $
// Modified:    $LastChangedDate: 2008-04-23 08:36:33 -0700 (Wed, 23 Apr 2008) $
// Description: utility routines useful for load balancing operations
//

#ifndef included_mesh_BalanceUtilities_C
#define included_mesh_BalanceUtilities_C

#include "BalanceUtilities.h"

#include "BoxUtilities.h" 
#include "VariableDatabase.h"
#include "CellData.h"
#include "tbox/SAMRAI_MPI.h"
#include "tbox/Utilities.h"
#include "tbox/MathUtilities.h"

#include <limits>
#include <set>
#include <utility>

namespace SAMRAI {
    namespace mesh {

template<int DIM> 
math::PatchCellDataNormOpsReal<DIM,double> BalanceUtilities<DIM>::s_norm_ops;

/*
*************************************************************************
*									*
* Two internal functions for heap sorting an array of doubles           *
* and an array of spatial key information.  See any standard sorting    *
* references for more information about heapsort.                       *
*									*
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privateHeapify(
   tbox::Array<int>& permutation,
   tbox::Array<double>& workload,
   const int index,
   const int heap_size)
{
   const int l = 2*index+1;
   const int r = l+1;
   int s = index;
   if ((l < heap_size) && 
       (workload[permutation[s]] > workload[permutation[l]])) s = l;
   if ((r < heap_size) && 
       (workload[permutation[s]] > workload[permutation[r]])) s = r;
   if (s != index) {
      const int tmp = permutation[s];
      permutation[s] = permutation[index];
      permutation[index] = tmp;
      privateHeapify(permutation, workload, s, heap_size);
   }
}

template<int DIM> void BalanceUtilities<DIM>::privateHeapify(
   tbox::Array<int>& permutation,
   tbox::Array<SpatialKey>& spatial_keys,
   const int index,
   const int heap_size)
{
   const int l = 2*index+1;
   const int r = l+1;
   int s = index;
   if ((l < heap_size) && 
       (spatial_keys[permutation[s]] < spatial_keys[permutation[l]])) s = l;
   if ((r < heap_size) && 
       (spatial_keys[permutation[s]] < spatial_keys[permutation[r]])) s = r;
   if (s != index) {
      const int tmp = permutation[s];
      permutation[s] = permutation[index];
      permutation[index] = tmp;
      privateHeapify(permutation, spatial_keys, s, heap_size);
   }
}

/*
*************************************************************************
*									*
* Internal functions that recursively assigns weights to                *
* processors (used in the spatial bin packing procedure).               *
*									*
*************************************************************************
*/
template<int DIM> void BalanceUtilities<DIM>::privateRecursiveProcAssign(
   const int wt_index_lo,
   const int wt_index_hi,
   tbox::Array<double>& weights,
   const int proc_index_lo,
   const int proc_index_hi,
   hier::ProcessorMapping& mapping,
   const double avg_weight)
{

#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(wt_index_hi >= wt_index_lo);
   TBOX_ASSERT(proc_index_hi >= proc_index_lo);
   TBOX_ASSERT( (wt_index_hi - wt_index_lo) >= (proc_index_hi - proc_index_lo) );
#endif 

   int i;

   /* 
    * if there is only one processor in range, then assign all boxes
    * in the weight index range to the processor 
    */
   if (proc_index_hi == proc_index_lo) {
      for (i = wt_index_lo; i <= wt_index_hi; i++) {
         mapping.setProcessorAssignment(i,proc_index_lo);
      }
   } else {  // otherwise recurse

      int nproc = proc_index_hi - proc_index_lo + 1;
      int left = nproc / 2;

      double cut_weight = left * avg_weight;

      int cut_index = wt_index_lo;
      double acc_weight = 0.0;

      /* 
       * the loop ends with (cut_index-1) referring to the last 
       * index that contributed to acc_weight (this is the convention   
       * that is used for box cut points throughout the library)
       */
      while ( (cut_index <= wt_index_hi) && (acc_weight < cut_weight) ) {
         acc_weight += weights[cut_index];
         cut_index++;
      }

      /* 
       * move cut_index back if cumulative weight without last weight 
       * added is closer to cut_weight, but only if cut_index is strictly
       * greater than (wt_index_lo + 1) so that we don't accidentally
       * get a cut_index of wt_index_lo which makes no sense.
       */
      double prev_weight = acc_weight - weights[cut_index - 1];
      if ( (cut_index > wt_index_lo + 1) &&
           ((acc_weight - cut_weight) > (cut_weight- prev_weight)) ) {
         cut_index--;
      }

      /* 
       * shift processors around to make sure that there are more procs
       * than weights for each of the smaller pieces
       */
      if (cut_index - wt_index_lo < left) {
         cut_index = left + wt_index_lo;
      } else if (wt_index_hi - cut_index + 1 < nproc - left) {
         cut_index = wt_index_hi + 1 - nproc + left;
      }

      /*
       * recurse on smaller segments of the processor mapping and weights
       * array.
       */
      privateRecursiveProcAssign(wt_index_lo, (cut_index - 1), weights,
         proc_index_lo, (proc_index_lo + left - 1), mapping, avg_weight);
      privateRecursiveProcAssign(cut_index,wt_index_hi, weights,
         (proc_index_lo + left), proc_index_hi, mapping, avg_weight);
   }

}

/*
*************************************************************************
*									*
* Two internal functions for computing arrays of prime numbers.         *
*									*
* The first computes a prime factorization of N and stores the primes   *
* in the array p.  The factorization algorithm uses trial division      *
* described by Donald E. Knuth, The Art of Computer Programming,        *
* 3rd edition, volume 2 Seminumerical Algorithms (Addison-Wesley,       *
* 1998), section 4.5.4 (Factoring Into Primes), pp. 380-381.            *
*									*
* The second resets an array of primes by removing all instances of "1".*
*									*
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privatePrimeFactorization(
   const int N, 
   tbox::Array<int>& p)
{
   /*   
    * Input: N
    * Output: p[] - array of prime factors of N
    */
   
    // Step 1 - Initialization

    int k = 0;
    int t = 0;
    int n = N;
    int q;
    int r;
    if (p.getSize() < 1) p.resizeArray(1);
    p[0] = 1;

    //  NOTE: d must hold the list of prime numbers up to sqrt(n).  We 
    //  store prime numbers up to 101 which assures this method will work
    //  for up to 10201 processors.
    int d[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,
              71,73,79,83,89,97,101};
   
    
    // Step 2 - once n is 1, terminate the algorithm

    while (n > 1) {

      // Step 3 - divide to form quotient, remainder:  
      //          q = n/d[k],  r = n mod d[k]

      q = n/d[k];
      r = n % d[k];
      
      // Step 4 - zero remainder?

      if (r == 0) {

        // Step 5 - factor found. Increase t by 1, set p[t] = d[k], n = q.

        t++;
        p.resizeArray(t+1);
        p[t] = d[k];
        n = q;

      } else {

        // Step 6 - low quotient? Increment k to try next prime.

        if (q > d[k]) {

          k++;

        } else {

          // Step 7 - n is prime.  Increment t by 1, set p[t] = n, and terminate.

          t++;
          p.resizeArray(t+1);
          p[t] = n;
          break;
        }

      }

    }

}

template<int DIM> void BalanceUtilities<DIM>::privateResetPrimesArray(
   tbox::Array<int>& p)
{
      // keep a copy of the original p in array "temp"
   tbox::Array<int> temp;
   temp.resizeArray(p.getSize());
   int i;
   for (i = 0; i < p.getSize(); i++) temp[i] = p[i];

   // resize p to only keep values > 1
   int newsize = 0;
   for (i = 0; i < p.getSize(); i++) {
      if (p[i] > 1) newsize++;
   }

   p.resizeArray(newsize);
   newsize = 0;

   // set values in the new p array
   for (i = 0; i < temp.getSize(); i++) {
      if (temp[i] > 1) {
         p[newsize] = temp[i];
         newsize++;
      }
   }
}

/*
*************************************************************************
*                                                                       *
* Internal function to determine whether bad cut points exist for       *
* domain.  Note that no error checking is done.                         *
*                                                                       *
*************************************************************************
*/

template<int DIM> bool BalanceUtilities<DIM>::privateBadCutPointsExist(
   const hier::BoxArray<DIM>& physical_domain)
{
   hier::BoxList<DIM> tmp_domain(physical_domain);
   hier::BoxList<DIM> bounding_box(tmp_domain.getBoundingBox());
   bounding_box.removeIntersections(tmp_domain);

   return( (bounding_box.getNumberOfItems() > 0) );
}

/*
*************************************************************************
*                                                                       *
* Internal function to initialize bad cut points along each coordinate  *
* direction of given box based on relation to domain boundary.          *
* Note that no error checking is done.                                  *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privateInitializeBadCutPointsForBox(
   tbox::Array< tbox::Array<bool> >& bad_cut_points,
   hier::Box<DIM>& box,
   bool bad_domain_boundaries_exist,
   const hier::IntVector<DIM>& bad_interval,
   const hier::BoxArray<DIM>& physical_domain)
{

   int ic, id;

   bool set_dummy_cut_points = true;

   if (bad_domain_boundaries_exist) {

      hier::IntVector<DIM> tmp_max_gcw =
         hier::VariableDatabase<DIM>::getDatabase()->
            getPatchDescriptor()->getMaxGhostWidth();

      hier::BoxList<DIM> tmp_domain(physical_domain);
      hier::BoxList<DIM> bdry_list(hier::Box<DIM>::grow(box, tmp_max_gcw));
      bdry_list.removeIntersections(tmp_domain);
      if (bdry_list.getNumberOfItems() > 0) {
         set_dummy_cut_points = false;
      }

   }

   if (set_dummy_cut_points) {

      for (id = 0; id < DIM; id++) {
         const int ncells = box.numberCells(id);
         bad_cut_points[id].resizeArray(ncells);
         tbox::Array<bool>& arr_ref = bad_cut_points[id];
         for (ic = 0; ic < ncells; ic++) {
            arr_ref[ic] = false;
         }
      }

   } else {

      for (id = 0; id < DIM; id++) {
         hier::BoxUtilities<DIM>::
            findBadCutPointsForDirection(id,
                                         bad_cut_points[id],
                                         box,
                                         physical_domain,
                                         bad_interval);
      }

   }

}

/*
*************************************************************************
*                                                                       *
* Internal function to determine best cut dimension for a box based     *
* on constraints and adjust bad cut points as needed.  Return           *
* value is true if some dimension can be cut; false, otherwise.         *
* If the box can be cut along some dimension, then cut_dim_out is       *
* set to the longest box dimension that can be cut; otherwise,          *
* cut_dim_out is set to -1 (an invalid box dimension.                   *
* Note no error checking is done.                                       *
*                                                                       *
*************************************************************************
*/

template<int DIM> bool BalanceUtilities<DIM>::privateFindBestCutDimension(
   int& cut_dim_out,
   const hier::Box<DIM>& in_box,
   const hier::IntVector<DIM>& min_size,
   const hier::IntVector<DIM>& cut_factor,
   tbox::Array< tbox::Array<bool> >& bad_cut_points)
{
   bool can_cut_box = false;
   cut_dim_out = -1;

   hier::Box<DIM> size_test_box(in_box);

   for (int id = 0; id < DIM; id++) {
      int ncells = in_box.numberCells(id);
      if ( (ncells < 2*min_size(id)) ||
           (ncells % cut_factor(id)) ) {
         size_test_box.lower(id) = size_test_box.upper(id);
      }
   }

   if (size_test_box.size() > 1) {

      /*
       * Find good cut points along some box dimension, starting with longest
       * dimension, then trying next longest, etc., until good cut points found.
       */

      hier::Box<DIM> test_box(size_test_box);
      int cutdim = test_box.longestDimension();
      int numcells = test_box.numberCells(cutdim);
      int cutfact = cut_factor(cutdim);
      int mincut = tbox::MathUtilities<int>::Max(min_size(cutdim), cutfact);

      int i;
      bool found_cut_point = false;
      while ( !found_cut_point && (test_box.numberCells(cutdim) > 1) ) {

         /*
          * Make potential cut points bad if they are sufficiently near the
          * box boundary or if they are are not divisible by cut factor.
          * Then, determine whether any good cut points exist along chosen
          * coordinate direction.
          */

         tbox::Array<bool>& bad_cuts_for_dir = bad_cut_points[cutdim];

         for (i = 0; i < mincut; i++) {
            bad_cuts_for_dir[i] = true;
         }
         for (i = (numcells-mincut+1); i < numcells; i++) {
            bad_cuts_for_dir[i] = true;
         }
         for (i = 0; i < numcells; i++) {
            if (i % cutfact) {
               bad_cuts_for_dir[i] = true;
            }
            found_cut_point = found_cut_point || !bad_cuts_for_dir[i];
         }

         if (!found_cut_point) {
            test_box.lower(cutdim) = test_box.upper(cutdim);
         }

         cutdim = test_box.longestDimension();
         numcells = test_box.numberCells(cutdim);
         cutfact = cut_factor(cutdim);
         mincut = tbox::MathUtilities<int>::Max(min_size(cutdim), cutfact);

      }

      if (found_cut_point) {
         can_cut_box = true;
         cut_dim_out = cutdim; 
      }

   }

   return(can_cut_box); 

}

/*
*************************************************************************
*                                                                       *
* Internal function to determine cut point for a single dimension       *
* given min cut, ideal workload, bad cut point constraints.             *
* Note no error checking is done.                                       *
*                                                                       *
*************************************************************************
*/

template<int DIM> int BalanceUtilities<DIM>::privateFindCutPoint(
   double total_work,
   double ideal_workload,
   int mincut,
   int numcells,
   const tbox::Array<double>& work_in_slice,
   const tbox::Array<bool>& bad_cut_points)
{

   int cut_index = 0;

   int half_num_pieces = (int)(total_work / ideal_workload + 1) / 2;
   double work_cutpt = half_num_pieces * ideal_workload;

   /*
    * Search for cutpoint closest to "work cutpoint"; i.e.,
    * point where work to "left" is closest to ideal workload.
    */

   double acc_work = 0.0;

   while (cut_index < mincut) {
      acc_work += work_in_slice[cut_index];
      cut_index++;
   } 

   int last = numcells - mincut;
   while ( (acc_work < work_cutpt) && (cut_index < last) ) {
      acc_work += work_in_slice[cut_index];
      cut_index++;
   }

   /*
    * If estimated cutpoint is bad, search to left and right for a
    * good cut point.  Choose the one that will split box closer to the
    * work cut point.
    */

   if (bad_cut_points[cut_index]) {

      int l_index = cut_index;
      double l_work = acc_work;
      while ( (bad_cut_points[l_index]) && (l_index > 2) ) {
         l_work -= work_in_slice[l_index-1];
         l_index--;
      }

      int r_index = cut_index;
      double r_work = acc_work;
      while ( (bad_cut_points[r_index]) && (r_index < numcells - 1) ) {
         r_work += work_in_slice[r_index];
         r_index++;
      }

      if ( (work_cutpt - l_work) < (r_work - work_cutpt) ) {
         if (bad_cut_points[l_index]) {
            cut_index = r_index;
         } else {
            cut_index = l_index;
         }
      } else {
         if (bad_cut_points[r_index]) {
            cut_index = l_index;
         } else {
            cut_index = r_index;
         }
      }

   }

   return(cut_index);

}

/*
*************************************************************************
*                                                                       *
* Internal function to cut box in two at given cut point along given    *
* dimension.  box_lo, box_hi will be new disjoint boxes whose union     *
* is the box to be cut (in_box).  bad_cut_points_for_boxlo, and         *
* bad_cut_points_for_boxhi are associated arrays of bad cut points      *
* defined by given bad cut point arrays for in_box.                     *
* Note no error checking is done.                                       *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privateCutBoxesAndSetBadCutPoints(
   hier::Box<DIM>& box_lo,
   tbox::Array< tbox::Array<bool> >& bad_cut_points_for_boxlo,
   hier::Box<DIM>& box_hi,
   tbox::Array< tbox::Array<bool> >& bad_cut_points_for_boxhi,
   const hier::Box<DIM>& in_box,
   int cutdim,
   int cut_index,
   const tbox::Array< tbox::Array<bool> >& bad_cut_points)
{
   
   box_lo = in_box;
   box_lo.upper(cutdim) = cut_index - 1;

   box_hi = in_box;
   box_hi.lower(cutdim) = cut_index;

   int i;
   for (int id = 0; id < DIM; id++) {

      const tbox::Array<bool>& arr_ref_in = bad_cut_points[id];

      const int ncellslo = box_lo.numberCells(id);
      const int ncellshi = box_hi.numberCells(id);

      bad_cut_points_for_boxlo[id].resizeArray(ncellslo);
      bad_cut_points_for_boxhi[id].resizeArray(ncellshi);

      tbox::Array<bool>& arr_ref_cutlo = bad_cut_points_for_boxlo[id];
      for (i = 0; i < ncellslo; i++) {
         arr_ref_cutlo[i] = arr_ref_in[i];
      }

      tbox::Array<bool>& arr_ref_cuthi = bad_cut_points_for_boxhi[id];

      if (id == cutdim) {
         int mark = box_lo.numberCells(cutdim);
         for (i = 0; i < ncellshi; i++) {
            arr_ref_cuthi[i] = arr_ref_in[i+mark];
         }
      } else {
         for (i = 0; i < ncellshi; i++) {
            arr_ref_cuthi[i] = arr_ref_in[i];
         }
      }

   }

}

/*
*************************************************************************
*                                                                       *
* Internal recursive function to chop a single box into two             *
* boxes, if possible, based on uniform workload estimates.  It is       *
* assumed that the bad-cut-point arrays are set properly according      *
* to the physical domain constraints.  Note no error checking is done.  *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privateRecursiveBisectionUniformSingleBox(
   hier::BoxList<DIM>& out_boxes,
   tbox::List<double>& out_workloads,
   const hier::Box<DIM>& in_box,
   double in_box_workload,
   double ideal_workload,
   const double workload_tolerance,
   const hier::IntVector<DIM>& min_size,
   const hier::IntVector<DIM>& cut_factor,
   tbox::Array< tbox::Array<bool> >& bad_cut_points)
{

   if (in_box_workload <= ( (1. + workload_tolerance) * ideal_workload )) {

      out_boxes.addItem(in_box);
      out_workloads.addItem(in_box_workload);

   } else {

      /*
       * Determine best dimension to chop box.
       */
      int cut_dim;
      bool can_cut_box = privateFindBestCutDimension(cut_dim,
                                                     in_box,
                                                     min_size,
                                                     cut_factor,
                                                     bad_cut_points); 

      if (can_cut_box) {

         int i;

         const int numcells = in_box.numberCells(cut_dim);
         int mincut = 
            tbox::MathUtilities<int>::Max(min_size(cut_dim), cut_factor(cut_dim));

         /*
          * Search for chop point along chosen dimension.
          */

         double work_in_single_slice = 1.0;
         for (int id = 0; id < DIM; id++) {
            if (id != cut_dim) {
               work_in_single_slice *= (double)in_box.numberCells(id);
            }
         }
   
         tbox::Array<double> work_in_slices(numcells);
         for (i = 0; i < numcells; i++) {
            work_in_slices[i] = work_in_single_slice;
         }

         int cut_index = privateFindCutPoint(in_box_workload,
                                             ideal_workload,
                                             mincut,
                                             numcells,
                                             work_in_slices, 
                                             bad_cut_points[cut_dim]);
         cut_index += in_box.lower(cut_dim);

         /*
          * Create two new boxes based on cut index and define new 
          * bad cut point arrays.  Then apply recursive bisection 
          * to each new box.
          */

         hier::Box<DIM> box_lo;
         hier::Box<DIM> box_hi;

         tbox::Array< tbox::Array<bool> > bad_cut_points_for_boxlo(DIM);
         tbox::Array< tbox::Array<bool> > bad_cut_points_for_boxhi(DIM);

         privateCutBoxesAndSetBadCutPoints(box_lo,
                                           bad_cut_points_for_boxlo,
                                           box_hi,
                                           bad_cut_points_for_boxhi,
                                           in_box,
                                           cut_dim,
                                           cut_index,
                                           bad_cut_points);

         double box_lo_workload = (double)box_lo.size();
         privateRecursiveBisectionUniformSingleBox(out_boxes,
                                                   out_workloads,
                                                   box_lo,
                                                   box_lo_workload,
                                                   ideal_workload,
						   workload_tolerance,
                                                   min_size,
                                                   cut_factor,
                                                   bad_cut_points_for_boxlo);

         hier::BoxList<DIM> boxes_hi;
         tbox::List<double> work_hi;

         double box_hi_workload = (double)box_hi.size();
         privateRecursiveBisectionUniformSingleBox(boxes_hi,
                                                   work_hi,
                                                   box_hi,
                                                   box_hi_workload, 
                                                   ideal_workload,
						   workload_tolerance,
                                                   min_size,
                                                   cut_factor,
                                                   bad_cut_points_for_boxhi);

         out_boxes.catenateItems(boxes_hi);
         out_workloads.catenateItems(work_hi);

      } else {  // !can_cut_box

         out_boxes.addItem(in_box);
         out_workloads.addItem(in_box_workload);

      }

   } // in_box_workload > ideal_workload
 
}

/*
*************************************************************************
*                                                                       *
* Internal recursive function to chop a single box into two             *
* boxes, if possible, based on nonuniform workload estimates.  It is    *
* assumed that the bad-cut-point arrays are set properly according      *
* to the physical domain constraints.  Note no error checking is done.  *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::privateRecursiveBisectionNonuniformSingleBox(
   hier::BoxList<DIM>& out_boxes,
   tbox::List<double>& out_workloads,
   const tbox::Pointer< hier::Patch<DIM> >& patch,
   const hier::Box<DIM>& in_box, 
   double in_box_workload,
   int work_data_index,
   double ideal_workload,
   const double workload_tolerance,
   const hier::IntVector<DIM>& min_size,
   const hier::IntVector<DIM>& cut_factor,
   tbox::Array< tbox::Array<bool> >& bad_cut_points)
{

   if (in_box_workload <= ( (1. + workload_tolerance) * ideal_workload ) ) {

      out_boxes.addItem(in_box);
      out_workloads.addItem(in_box_workload);

   } else {

      /*
       * Determine best dimension to chop box.
       */
      int cut_dim;
      bool can_cut_box = privateFindBestCutDimension(cut_dim,
                                                     in_box,
                                                     min_size,
                                                     cut_factor,
                                                     bad_cut_points);

      if (can_cut_box) {

         int i;

         const int numcells = in_box.numberCells(cut_dim);
         int mincut =
            tbox::MathUtilities<int>::Max(min_size(cut_dim), cut_factor(cut_dim));

         /*
          * Search for chop point along chosen dimension.
          */

         hier::Box<DIM> slice_box = in_box;
         slice_box.upper(cut_dim) = slice_box.lower(cut_dim);

         tbox::Array<double> work_in_slices(numcells);
         for (i = 0; i < numcells; i++) {
            work_in_slices[i] = 
               BalanceUtilities<DIM>::computeNonUniformWorkload(patch,
                                                                 work_data_index,
                                                                 slice_box);
            slice_box.lower(cut_dim) += 1;
            slice_box.upper(cut_dim) = slice_box.lower(cut_dim);
            
         }

         int cut_index = privateFindCutPoint(in_box_workload,
                                             ideal_workload,
                                             mincut,
                                             numcells,
                                             work_in_slices,
                                             bad_cut_points[cut_dim]);
         cut_index += in_box.lower(cut_dim);

         /*
          * Create two new boxes based on cut index and define new
          * bad cut point arrays.  Then apply recursive bisection
          * to each new box.
          */

         hier::Box<DIM> box_lo;
         hier::Box<DIM> box_hi;

         tbox::Array< tbox::Array<bool> > bad_cut_points_for_boxlo(DIM);
         tbox::Array< tbox::Array<bool> > bad_cut_points_for_boxhi(DIM);

         privateCutBoxesAndSetBadCutPoints(box_lo,
                                           bad_cut_points_for_boxlo,
                                           box_hi,
                                           bad_cut_points_for_boxhi,
                                           in_box,
                                           cut_dim,
                                           cut_index,
                                           bad_cut_points);

         const int box_lo_ncells = box_lo.numberCells(cut_dim);
         double box_lo_workload = 0.0;
         for (i = 0; i < box_lo_ncells; i++) {
            box_lo_workload += work_in_slices[i];
         }
         privateRecursiveBisectionNonuniformSingleBox(out_boxes,
                                                      out_workloads,
                                                      patch,
                                                      box_lo,
                                                      box_lo_workload,
                                                      work_data_index,
                                                      ideal_workload,
						      workload_tolerance,
                                                      min_size,
                                                      cut_factor,
                                                      bad_cut_points_for_boxlo);

         hier::BoxList<DIM> boxes_hi;
         tbox::List<double> work_hi;

         double box_hi_workload = in_box_workload - box_lo_workload; 
         privateRecursiveBisectionNonuniformSingleBox(boxes_hi,
                                                      work_hi,
                                                      patch,
                                                      box_hi,
                                                      box_hi_workload,
                                                      work_data_index,
                                                      ideal_workload,
						      workload_tolerance,
                                                      min_size,
                                                      cut_factor,
                                                      bad_cut_points_for_boxhi);

         out_boxes.catenateItems(boxes_hi);
         out_workloads.catenateItems(work_hi);

      } else {  // !can_cut_box

         out_boxes.addItem(in_box);
         out_workloads.addItem(in_box_workload);

      }

   } // in_box_workload > ideal_workload

}

/*
*************************************************************************
*                                                                       *
* Compute workload in box region of patch.                              *
*                                                                       *
*************************************************************************
*/

template<int DIM> double BalanceUtilities<DIM>::computeNonUniformWorkload(
   tbox::Pointer< hier::Patch<DIM> > patch,
   int wrk_indx,
   const hier::Box<DIM>& box)
{
   const tbox::Pointer< pdat::CellData<DIM,double> > work_data =
         patch->getPatchData(wrk_indx);

   double workload = s_norm_ops.L1Norm(work_data, box);

   return(workload);
}

/*
*************************************************************************
*                                                                       *
* Assign each box to a processor as binPack()'s scan does, but find the *
* processor through an ordered set of (work, processor number) in       *
* O(log nproc) per box in the usual case.  d = avg_work - (work +       *
* weight) does not increase with the work, so in that order the         *
* processors where the box fits (d >= 0) come first.                    *
*                                                                       *
*************************************************************************
*/
template<int DIM> void BalanceUtilities<DIM>::privateBinPackWithOrderedSet(
   hier::ProcessorMapping& mapping,
   const tbox::Array<double>& weights,
   tbox::Array<double>& work,
   const double avg_work)
{
   const int nboxes = weights.getSize();
   const int nproc = work.getSize();

   std::set< std::pair<double,int> > procs;
   for (int p = 0; p < nproc; p++) {
      procs.insert(std::make_pair(work[p], p));
   }

   for (int b = 0; b < nboxes; b++) {
      const double weight = weights[b];

      // First processor, in order, where the box does not fit.
      auto it =
         procs.upper_bound(std::make_pair(avg_work - weight, nproc));
      while (it != procs.end() && avg_work-(it->first+weight) >= 0.0) {
         ++it;
      }
      while (it != procs.begin()) {
         auto prev = it;
         --prev;
         if (avg_work-(prev->first+weight) >= 0.0) break;
         it = prev;
      }

      int proc;
      if (it != procs.begin()) {
         // Largest fitting work; other work values can round to the same d.
         auto last = it;
         --last;
         const double best = avg_work-(last->first+weight);
         auto first =
            procs.lower_bound(std::make_pair(last->first, -1));
         proc = first->second;
         while (first != procs.begin()) {
            auto prev = first;
            --prev;
            if (avg_work-(prev->first+weight) != best) break;
            first = procs.lower_bound(std::make_pair(prev->first, -1));
            proc = tbox::MathUtilities<int>::Min(proc, first->second);
         }
      } else {
         // Smallest work; other work values can round to the same d.
         const double best = avg_work-(procs.begin()->first+weight);
         proc = procs.begin()->second;
         auto next =
            procs.upper_bound(std::make_pair(procs.begin()->first, nproc));
         while (next != procs.end() &&
                avg_work-(next->first+weight) == best) {
            proc = tbox::MathUtilities<int>::Min(proc, next->second);
            next = procs.upper_bound(std::make_pair(next->first, nproc));
         }
      }

      // Reuse the node: no allocation per box.
#ifdef DEBUG_CHECK_ASSERTIONS
      // The scan's choice, which the set must reproduce.
      int scan_proc = 0;
      double scan_diff = avg_work-(work[0]+weight);
      for (int p = 1; p < nproc; p++) {
         const double d = avg_work-(work[p]+weight);
         if (((scan_diff>0.0)&&(d>=0.0)&&(d<scan_diff)) ||
             ((scan_diff<0.0)&&(d>scan_diff))) {
            scan_diff = d;
            scan_proc = p;
         }
      }
      TBOX_ASSERT(proc == scan_proc);
#endif

      auto node = procs.extract(std::make_pair(work[proc], proc));
#ifdef DEBUG_CHECK_ASSERTIONS
      TBOX_ASSERT(!node.empty());
#endif
      work[proc] += weight;
      node.value() = std::make_pair(work[proc], proc);
      procs.insert(std::move(node));
      mapping.setProcessorAssignment(b, proc);
   }
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(static_cast<int>(procs.size()) == nproc);
#endif
}

/*
*************************************************************************
*									*
* Construct a processor mapping using the collection of weights and	*
* the number of processors.  The return value provides an estimate of	*
* the load balance efficiency from zero through one hundred.		*
*									*
*************************************************************************
*/

template<int DIM> double BalanceUtilities<DIM>::binPack(
   hier::ProcessorMapping& mapping,
   tbox::Array<double>& weights,
   const int nproc)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(nproc > 0);
#endif

   /*
    * Create the mapping array, find the average workload, and zero weights
    */

   const int nboxes = weights.getSize();
   mapping.setMappingSize(nboxes);

   double avg_work = 0.0;
   for (int w = 0; w < nboxes; w++) {
      // Also false for NaN.
      if (!(weights[w] >= 0.0 &&
            weights[w] <= std::numeric_limits<double>::max())) {
         TBOX_ERROR("BalanceUtilities::binPack():  weight " << w << " is "
                    << weights[w] << ".\n"
                    << "Weights must be finite and nonnegative." << std::endl);
      }
      avg_work += weights[w];
   }
   avg_work /= nproc;

   tbox::Array<double> work(nproc);
   for (int p = 0; p < nproc; p++) {
      work[p] = 0.0;
   }

   /*
    * Assign each box to the processor where it fits most tightly under the
    * average workload: the smallest d = avg_work - (work + weight) with
    * d >= 0, or, if it fits nowhere, the largest d; equal values of d go to
    * the lowest processor number.  A scan of all processors costs O(nproc)
    * per box.  For more than s_max_scanned_processors processors, an
    * ordered set gives the same choice in O(log nproc) per box in the usual
    * case; many work values that round to the same d make the walk longer.
    * Below that the scan costs less.
    */
   if (nproc <= s_max_scanned_processors) {
      for (int b = 0; b < nboxes; b++) {
         const double weight = weights[b];

         int proc = 0;
         double diff = avg_work-(work[0]+weight);
         for (int p = 1; p < nproc; p++) {
            const double d = avg_work-(work[p]+weight);
            if (((diff>0.0)&&(d>=0.0)&&(d<diff)) || ((diff<0.0)&&(d>diff))) {
               diff = d;
               proc = p;
            }
         }

         work[proc] += weight;
         mapping.setProcessorAssignment(b, proc);
      }
   } else {
      privateBinPackWithOrderedSet(mapping, weights, work, avg_work);
   }

   /*
    * Estimate load balance efficiency
    */

   double max_work = 0.0;
   for (int iw = 0; iw < nproc; iw++) {
     if (work[iw] > max_work) max_work = work[iw];
   }

// Disable Intel warning on real comparison
#ifdef __INTEL_COMPILER
#pragma warning (disable:1572)
#endif
   return(max_work == 0.0 ? 100.0 : 100.0*avg_work/max_work);

}

/*
*************************************************************************
*									*
* Construct a processor mapping using the collection of weights,        *
* the number of processors, and the spatial distribution of the boxes.  *
* The algorithm has two steps: (1) order the boxes based on the         *
* location of the center of the box and (2) partition the boxes in      *
* order so that the workload is fairly evenly distributed over the      *
* processors.                                                           *
* The return value provides an estimate of the load balance efficiency  *
* from zero through one hundred percent.                                *
*									*
*************************************************************************
*/

template<int DIM> double BalanceUtilities<DIM>::spatialBinPack(
   hier::ProcessorMapping& mapping,
   tbox::Array<double>& weights,
   hier::BoxArray<DIM>& boxes,
   const int nproc)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(nproc > 0);
   TBOX_ASSERT(weights.getSize() == boxes.getNumberOfBoxes());
#endif

   const int nboxes = boxes.getNumberOfBoxes();

   /* 
    * compute offset which guarantees that the index space for all boxes
    * is positive.  
    */
   int i;
   hier::IntVector<DIM> offset(boxes[0].lower());
   for (i = 1; i < nboxes; i++) {
      offset.min(boxes[i].lower());
   }

   /* construct array of spatialKeys */
   tbox::Array<SpatialKey> spatial_keys(nboxes);
   for (i = 0; i < nboxes; i++) {

      /* compute center of box */
      hier::IntVector<DIM> center = (boxes[i].upper() + boxes[i].lower())/2;

      if (DIM == 1) {
	 spatial_keys[i].setKey(center(0) - offset(0));
      } else if (DIM == 2) {
	 spatial_keys[i].setKey(center(0) - offset(0), center(1) - offset(1));
      } else if (DIM == 3) {
	 spatial_keys[i].setKey(center(0) - offset(0), center(1) - offset(1),
				center(2) - offset(2));
      } else {
	 TBOX_ERROR("BalanceUtilities<DIM>::spatialBinPack error ..."
		 << "\n not implemented for DIM>3" << std::endl);
      }

   } 

   /*
    * Sort boxes according to their spatial keys using a heapsort. 
    */

   tbox::Array<int> permutation(nboxes);

   for (i = 0; i < nboxes; i++) {
      permutation[i] = i;
   }

   for (i = nboxes/2-1; i >= 0; i--) {
      privateHeapify(permutation, spatial_keys, i, nboxes);
   }
   for (i = nboxes-1; i >= 1; i--) {
      const int tmp = permutation[0];
      permutation[0] = permutation[i];
      permutation[i] = tmp;
      privateHeapify(permutation, spatial_keys, 0, i);
   }

   /*
    * Copy unsorted data into temporaries and permute into sorted order
    */

   hier::BoxArray<DIM> unsorted_boxes(nboxes);
   tbox::Array<double> unsorted_weights(nboxes);

   for (i = 0; i < nboxes; i++) {
      unsorted_boxes[i] = boxes[i];
      unsorted_weights[i] = weights[i];
   }

   for (i = 0; i < nboxes; i++) {
      boxes[i] = unsorted_boxes[permutation[i]];
      weights[i] = unsorted_weights[permutation[i]];
   }

#ifdef DEBUG_CHECK_ASSERTIONS
   /*
    * Verify that the spatial keys are sorted in non-decreasing order
    */

   tbox::Array<SpatialKey> unsorted_keys(nboxes);
   for (i = 0; i < nboxes; i++) {
      unsorted_keys[i] = spatial_keys[i];
   }

   for (i = 0; i < nboxes; i++) {
      spatial_keys[i] = unsorted_keys[permutation[i]];
   }

   for (i = 0; i < nboxes-1; i++) {
      TBOX_ASSERT(spatial_keys[i] <= spatial_keys[i+1]);
   }
#endif
  
   /* Find average workload */

   double avg_work = 0.0;
   for (i = 0; i < nboxes; i++) {
#ifdef DEBUG_CHECK_ASSERTIONS
      TBOX_ASSERT(weights[i] >= 0.0);
#endif
      avg_work += weights[i];
   }
   avg_work /= nproc;

   /* 
    * Generate processor mapping.  (nboxes-1) as the maximum 
    * processor number assignable if the number of processors 
    * exceeds the number of boxes.
    */
   mapping.setMappingSize(nboxes);
   if (nproc <= nboxes) {
      privateRecursiveProcAssign(0 , nboxes-1 , weights , 
                                 0 , nproc-1, mapping, avg_work);
   } else {
      privateRecursiveProcAssign(0 , nboxes-1 , weights , 
                                 0 , nboxes-1, mapping, avg_work);
   }

   /* compute work load for each processor */
   tbox::Array<double> work(nproc);
   for (i = 0; i < nproc; i++) {
      work[i] = 0.0;
   }
   for (i = 0; i < nboxes; i++) {
      work[mapping.getProcessorAssignment(i)] += weights[i];
   }

   /*
    * Estimate load balance efficiency
    */

   double max_work = 0.0;
   for (i = 0; i < nproc; i++) {
     if (work[i] > max_work) max_work = work[i];
   }


// Disable Intel warning on real comparison
#ifdef __INTEL_COMPILER
#pragma warning (disable:1572)
#endif
   return(max_work == 0.0 ? 100.0 : 100.0*avg_work/max_work);

}

/*
**************************************************************************
*                                                                        *
* Recursively chops boxes in input list until all pieces have workload   *
* less than the prescribed ideal workload or no more chopping is allowed *
* by the given constraints.   A spatially-uniform workload is assumed;   *
* i.e., all cells are weighted equally.                                  *
*                                                                        *
**************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::recursiveBisectionUniform(
   hier::BoxList<DIM>& out_boxes,
   tbox::List<double>& out_workloads,
   const hier::BoxList<DIM>& in_boxes,
   const double ideal_workload,
   const double workload_tolerance,
   const hier::IntVector<DIM>& min_size,
   const hier::IntVector<DIM>& cut_factor,
   const hier::IntVector<DIM>& bad_interval,
   const hier::BoxArray<DIM>& physical_domain)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(ideal_workload > 0);
   TBOX_ASSERT((workload_tolerance  >= 0) && (workload_tolerance  < 1.0));
   TBOX_ASSERT(min_size > hier::IntVector<DIM>(0));
   TBOX_ASSERT(cut_factor > hier::IntVector<DIM>(0));
   TBOX_ASSERT(bad_interval >= hier::IntVector<DIM>(0));
   TBOX_ASSERT(physical_domain.getNumberOfBoxes() > 0);
#endif

   out_boxes.clearItems();
   out_workloads.clearItems();

   bool bad_domain_boundaries_exist = 
       privateBadCutPointsExist(physical_domain);

   for (typename hier::BoxList<DIM>::Iterator ib(in_boxes); ib; ib++) {

      hier::Box<DIM> box2chop = ib();
#ifdef DEBUG_CHECK_ASSERTIONS
      TBOX_ASSERT(!box2chop.empty());
#endif
      double boxwork = (double)box2chop.size();

      if (boxwork <= ( (1.0 + workload_tolerance) * ideal_workload )) {

         out_boxes.addItem(box2chop);
         out_workloads.addItem(boxwork);

      } else {

         tbox::Array< tbox::Array<bool> > bad_cut_points(DIM);

         privateInitializeBadCutPointsForBox(bad_cut_points,
                                             box2chop,
                                             bad_domain_boundaries_exist,
                                             bad_interval,
                                             physical_domain);

         hier::BoxList<DIM> tempboxes;
         tbox::List<double> temploads;
         privateRecursiveBisectionUniformSingleBox(
            tempboxes,
            temploads,
            box2chop,
            boxwork,
            ideal_workload,
	    workload_tolerance,
            min_size,
            cut_factor,
            bad_cut_points);

         out_boxes.catenateItems(tempboxes);
         out_workloads.catenateItems(temploads);


      }
   }

}

/*
**************************************************************************
*                                                                        *
* Recursively chops boxes described by patches in input patch level      *
* until all pieces have workload less than the prescribed ideal workload *
* or no more chopping is allowed by the given constraints.  A spatially- *
* nonuniform workload is assumed; i.e., cell weights are given by the    *
* patch data defined by the weight patch data id.                        *
*                                                                        *
**************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::recursiveBisectionNonuniform(
   hier::BoxList<DIM>& out_boxes,
   tbox::List<double>& out_workloads,
   const tbox::Pointer< hier::PatchLevel<DIM> >& in_level,
   int work_id,
   double ideal_workload,
   const double workload_tolerance,
   const hier::IntVector<DIM>& min_size,
   const hier::IntVector<DIM>& cut_factor,
   const hier::IntVector<DIM>& bad_interval,
   const hier::BoxArray<DIM>& physical_domain)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(ideal_workload > 0);
   TBOX_ASSERT((workload_tolerance  >= 0) && (workload_tolerance  < 1.0));
   TBOX_ASSERT(min_size > hier::IntVector<DIM>(0));
   TBOX_ASSERT(cut_factor > hier::IntVector<DIM>(0));
   TBOX_ASSERT(bad_interval >= hier::IntVector<DIM>(0));
   TBOX_ASSERT(physical_domain.getNumberOfBoxes() > 0);
#endif

   out_boxes.clearItems();
   out_workloads.clearItems();

   bool bad_domain_boundaries_exist =
       privateBadCutPointsExist(physical_domain);

   for (typename hier::PatchLevel<DIM>::Iterator ip(in_level); ip; ip++) {
      tbox::Pointer< hier::Patch<DIM> > patch = in_level->getPatch(ip());

      hier::Box<DIM> box2chop = patch->getBox();

      double boxwork = computeNonUniformWorkload(patch,
                                                 work_id, 
                                                 box2chop);

      if (boxwork <= ( (1. + workload_tolerance) * ideal_workload ) ) {

         out_boxes.addItem(box2chop);
         out_workloads.addItem(boxwork);

      } else {

         tbox::Array< tbox::Array<bool> > bad_cut_points(DIM);

         privateInitializeBadCutPointsForBox(bad_cut_points,
                                             box2chop,
                                             bad_domain_boundaries_exist,
                                             bad_interval,
                                             physical_domain);

         hier::BoxList<DIM> tempboxes;
         tbox::List<double> temploads;
         privateRecursiveBisectionNonuniformSingleBox(
            tempboxes,
            temploads,
            patch,
            box2chop,
            boxwork,
            work_id,
            ideal_workload,
	    workload_tolerance,
            min_size,
            cut_factor,
            bad_cut_points);

         out_boxes.catenateItems(tempboxes);
         out_workloads.catenateItems(temploads);
      }


   }

}

/*
*************************************************************************
*
* Computes processor layout that corresponds, as closely as possible,
* to the dimensions of the supplied box.
*
* Inputs:
*   num_procs - number of processors
*   box - box which is to be layed out on processors
* Output:
*   proc_dist - vector describing processor layout
*
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::computeDomainDependentProcessorLayout(
   hier::IntVector<DIM>& proc_dist,
   int num_procs,
   const hier::Box<DIM>& box)
{
   int i;
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(num_procs > 0);
   for (i = 0; i < DIM; i++) {
      TBOX_ASSERT(box.numberCells(i) > 0);
   }
#endif
   
   /* 
    * Initialize:
    *  - compute p[] - array of prime factors of tot_procs
    *  - set d[] initially set to box dims in each direction.
    *  - set proc_dist[] = 1 in each direction
    *  - set pnew[] (recomputed set of primes) initially to p
    */
   tbox::Array<int> p;
   privatePrimeFactorization(num_procs, p);

   hier::IntVector<DIM> d = box.numberCells();
   for (i = 0; i < DIM; i++) proc_dist(i) = 1;

   tbox::Array<int> pnew;
   pnew.resizeArray(p.getSize());
   for (i = 0; i < p.getSize(); i++) pnew[i] = p[i];
   privateResetPrimesArray(pnew);

   /*
    *  main loop:  build up processor count with prime
    *              factors until # processors is reached
    *              or we have run out of prime factors.
    *  NOTE:  infinite loop conditions occur if no 
    *         box dimensions can be divided by any of the prime factors
    *         of num_procs.  Adding a counter prevents this condition.
    */
   int counter = 0;
   while ( (proc_dist.getProduct() < num_procs) && 
           (pnew.getSize() > 0) && (counter < num_procs) ) {

      //  Loop over prime factors - largest to smallest
      for (int k = pnew.getSize()-1; k >=0; k--) {

         //  determine i - direction in which d is largest
         i = 0;
         int nx = d[i];
         for (int j = 0; j < DIM; j++) {
            if (d[j] > nx) i = j;
         }

         // Divide the dimension by the largest possible prime 
         // factor and update processors accordingly. Remove the 
         // chosen prime factor from the prime factors array.
         if (d[i] % pnew[k] == 0) {
            d[i] = d[i]/pnew[k];
            proc_dist[i] = proc_dist[i]*pnew[k];


            // Once a prime factor is used, remove it from the array of 
            // primes by setting to one and calling the privateResetPrimesArray
            // (which removes any prime = 1).
            pnew[k] = 1;
            privateResetPrimesArray(pnew);
         }
   
         // Check if our iteration to build processor counts has
         // reach total_procs count.  If so, break out of loop.
         if (proc_dist.getProduct() == num_procs) break;

      } // loop over prime factors

      counter++;
   } // while loop

   
   /*
    * This routine can fail under certain circumstances, such as
    * when no box dimension exactly divides by any of the prime factors.
    * In this case, revert to the less stringent routine which simply
    * breaks up the domain into prime factors.
    */
   if (proc_dist.getProduct() != num_procs) {
      TBOX_WARNING("computeDomainDependentProcessorLayout(): could not \n"
                << "construct valid processor array - calling \n" 
                << "computeDomainIndependentProcessorLayout() " << std::endl);
      computeDomainIndependentProcessorLayout(proc_dist, num_procs, box);
   }

}

/*
*************************************************************************
*
* Computes processor layout that simply uses largest prime factors in 
* the decomposition.  The box is only used to determine the largest
* dimensions in each direction.  The processor decomposition will NOT 
* necessarily correspond to box dimensions.
*
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::computeDomainIndependentProcessorLayout(
   hier::IntVector<DIM>& proc_dist,
   int num_procs,
   const hier::Box<DIM>& box)
{
   int i;

#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(num_procs > 0);
   for (i = 0; i < DIM; i++) {
      TBOX_ASSERT(box.numberCells(i) > 0);
   }
#endif

   /* 
    * Input:
    *   box - box which is to be layed out on processors
    * Returned:
    *   proc_dist - processors in each direction
    *
    *
    * Initialize:
    *  - compute p[] - array of prime factors of num_procs
    *  - set d[] initially set to box dims in each direction.
    *  - set proc_dist[] = 1 in each direction
    *  - set pnew[] (recomputed set of primes) initially to p
    */

   tbox::Array<int> p;
   privatePrimeFactorization(num_procs,p);

   hier::IntVector<DIM> d = box.numberCells();
   for (i = 0; i < DIM; i++) proc_dist(i) = 1;

   tbox::Array<int> pnew;
   pnew.resizeArray(p.getSize());
   for (i = 0; i < p.getSize(); i++) pnew[i] = p[i];
   privateResetPrimesArray(pnew);

   /*
    *  main loop:  build up processor count with prime
    *              factors until # processors is reached
    *              or we have run out of prime factors.
    */
   while ( (proc_dist.getProduct() < num_procs) && 
           (pnew.getSize() > 0) ) {

         //  determine i - direction in which d is largest
         i = 0;
         int nx = d[i];
         for (int j = 0; j < DIM; j++) {
            if (d[j] > nx) i = j;
         }


         // Set proc_dist(i) to the largest prime factor
         int k = pnew.getSize()-1;
         d[i] = d[i]/pnew[k];
         proc_dist[i] = proc_dist[i]*pnew[k];

         // Once a prime factor is used, remove it from the array of 
         // primes by setting to one and calling the privateResetPrimesArray
         // (which removes any prime = 1).
         pnew[k] = 1;
         privateResetPrimesArray(pnew);

         // Check if our iteration to build processor count has
         // reach total_procs count.  If so, break out of loop.
         if (proc_dist.getProduct() == num_procs) break;

   } // while loop

   // error check - in case any cases pop up where we have
   // run out of prime factors but have not yet built a valid
   // processor array.
   if (proc_dist.getProduct() != num_procs) {
      TBOX_ERROR(
         "BalanceUtilities<DIM>::computeDomainIndependentProcessorLayout() error"
         << "\n  invalid processor array computed" << std::endl);
   }

}

/*
*************************************************************************
*                                                                       *
* Sort box work loads in decreasing order using a heapsort.  Both       *
* the box array and the work array will be returned in sorted order.    *
*                                                                       *
*************************************************************************
*/

template<int DIM> void BalanceUtilities<DIM>::sortDescendingBoxWorkloads(
   hier::BoxArray<DIM>& boxes,
   tbox::Array<double>& workload)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(boxes.getNumberOfBoxes() == workload.getSize());
#endif

   /*
    * Create the permutation array that represents indices in sorted order
    */

   const int nboxes = workload.getSize();
   tbox::Array<int> permutation(nboxes);

   for (int i = 0; i < nboxes; i++) {
      permutation[i] = i;
   }

   /*
    * Execute the heapsort using static member function privateHeapify()
    */

   for (int j = nboxes/2-1; j >= 0; j--) {
      privateHeapify(permutation, workload, j, nboxes);
   }
   for (int k = nboxes-1; k >= 1; k--) {
      const int tmp = permutation[0];
      permutation[0] = permutation[k];
      permutation[k] = tmp;
      privateHeapify(permutation, workload, 0, k);
   }

   /*
    * Copy unsorted data into temporaries and permute into sorted order
    */

   hier::BoxArray<DIM> unsorted_boxes(nboxes);
   tbox::Array<double> unsorted_workload(nboxes);

   for (int l = 0; l < nboxes; l++) {
      unsorted_boxes[l] = boxes[l];
      unsorted_workload[l] = workload[l];
   }

   for (int m = 0; m < nboxes; m++) {
      boxes[m] = unsorted_boxes[permutation[m]];
      workload[m] = unsorted_workload[permutation[m]];
   }

#ifdef DEBUG_CHECK_ASSERTIONS
   /*
    * Verify that the workload is sorted in nonincreasing order
    */

   for (int n = 0; n < nboxes-1; n++) {
      TBOX_ASSERT(workload[n] >= workload[n+1]);
   }
#endif
}

/*
**************************************************************************
*                                                                        *
* Compute and return load balance efficiency for a level.                *
*                                                                        *
**************************************************************************
*/

template<int DIM> double BalanceUtilities<DIM>::computeLoadBalanceEfficiency(
   const tbox::Pointer< hier::PatchLevel<DIM> >& level,
   std::ostream& os,
   int workload_data_id)
{
#ifdef DEBUG_CHECK_ASSERTIONS
   TBOX_ASSERT(!level.isNull());
#endif 

   NULL_USE(os);

   int i;

   const hier::ProcessorMapping& mapping = level->getProcessorMapping();

   const int nprocs = tbox::SAMRAI_MPI::getNodes();
   tbox::Array<double> work(nprocs);

   for (i = 0; i < nprocs; i++) {
      work[i] = 0.0;
   }

   if (workload_data_id < 0) {

      for (typename hier::PatchLevel<DIM>::Iterator ip(level); ip; ip++) {
         work[mapping.getProcessorAssignment(ip())] += 
            level->getPatch(ip())->getBox().size();
      }

   } else {

      for (typename hier::PatchLevel<DIM>::Iterator ip(level); ip; ip++) {
         tbox::Pointer< hier::Patch<DIM> > patch = level->getPatch(ip());
         tbox::Pointer< pdat::CellData<DIM,double> > weight = 
            patch->getPatchData(workload_data_id);

         work[mapping.getProcessorAssignment(ip())] += 
             s_norm_ops.L1Norm(weight, patch->getBox());
      }

   }

   tbox::SAMRAI_MPI::sumReduction(work.getPointer(), nprocs);

   double max_work = 0.0;
   double total_work = 0.0;
   for (i = 0; i < nprocs; i++) {
      total_work += work[i];
      if (work[i] > max_work) max_work = work[i];
   }

   double efficiency = 100.0 * total_work/(max_work * nprocs);

   return (efficiency);

}

}
}
#endif
