/*
 * Copyright (C) 2016, Matthias Rottmann, Artur Strebel, Gustavo Ramirez, Simon Heybrock, Simone Bacchio, Bjoern Leder, Issaku Kanamori, Tilmann Matthaei, Ke-Long Zhang.
 * 
 * This file is part of the DDalphaAMG solver library.
 * 
 * The DDalphaAMG solver library is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 * 
 * The DDalphaAMG solver library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * 
 * 
 * You should have received a copy of the GNU General Public License
 * along with the DDalphaAMG solver library. If not, see http://www.gnu.org/licenses/.
 * 
 */
 
#include "main.h"

#include "profiling.h"
#include "proxies/dirac_proxy.h"

#ifdef HAVE_HDF5
Hdf5_fileinfo h5info;
#endif
struct common_thread_data *commonthreaddata;

int main( int argc, char **argv ) {

  RangeHandleType profilingRangeMain = startProfilingRange("main");
    
#ifdef HAVE_HDF5
  h5info.filename=NULL;
  h5info.file_id=-1; 
  h5info.rootgroup_id=-1; 
  h5info.configgroup_id=-1;
  h5info.eigenmodegroup_id=-1;
  h5info.thiseigenmodegroup_id=-1;
  h5info.isOpen=0;
  h5info.mode=-1;
#endif
  level_struct l;
  config_double hopp = NULL, clov = NULL;
  
  MPI_Init( &argc, &argv );
  
  predefine_rank();
  if ( g.my_rank == 0 ) {
    printf("\n\n+------------------------------------------------------------------------+\n");
    printf("| The DDalphaAMG solver library.                                         |\n");
    printf("| Copyright (C) 2016, Matthias Rottmann, Artur Strebel, Gustavo Ramirez, |\n");
    printf("|       Simon Heybrock, Simone Bacchio, Bjoern Leder, Issaku Kanamori, Tilmann Matthaei, Ke-Long Zhang.   |\n");
    printf("|                                                                        |\n");
    printf("| This program comes with ABSOLUTELY NO WARRANTY.                        |\n");
    printf("+------------------------------------------------------------------------+\n\n");
  }

  method_init( &argc, &argv, &l );

  no_threading = (struct Thread *)malloc(sizeof(struct Thread));
  setup_no_threading(no_threading, &l);
  
  MALLOC( hopp, complex_double, 3*l.inner_vector_size );
  if ( g.two_cnfgs ) {
    MALLOC( clov, complex_double, 3*l.inner_vector_size );
    printf0("clover term configuration: %s", g.in_clov ); 

    if(g.in_format == _LIME)
      lime_read_conf( (double*)(clov), g.in_clov, &(g.plaq_clov) );
    else if(g.in_format == _MULTI)
      read_conf_multi( (double*)(clov), g.in, &(g.plaq_hopp), &l );
    else
      read_conf( (double*)(clov), g.in_clov, &(g.plaq_clov), &l );

    printf0("hopping term ");
  }

  if(g.in_format == _LIME)
    lime_read_conf( (double*)(hopp), g.in, &(g.plaq_hopp) );
  else if(g.in_format == _MULTI)
    read_conf_multi( (double*)(hopp), g.in, &(g.plaq_hopp), &l );
  else
    read_conf( (double*)(hopp), g.in, &(g.plaq_hopp), &l );

  if ( !g.two_cnfgs ) {
    g.plaq_clov = g.plaq_clov;
  }

  // store configuration, compute clover term
  dirac_setup( hopp, clov, &l );
  FREE( hopp, complex_double, 3*l.inner_vector_size );
  if ( g.two_cnfgs ) {
    FREE( clov, complex_double, 3*l.inner_vector_size );
  }

  commonthreaddata = (struct common_thread_data *)malloc(sizeof(struct common_thread_data));
  init_common_thread_data(commonthreaddata);

#pragma omp parallel num_threads(g.num_openmp_processes)
  {
    g.on_solve=0;

    struct Thread threading;
    l.threading = &threading;
    setup_threading(&threading, commonthreaddata, &l);
    setup_no_threading(no_threading, &l);

    // TODO: move this line to a better place !
    g.nr_threads = threading.n_core;
    RangeHandleType rangeHandle;
    
    rangeHandle = startProfilingRange("Setup");
    // setup up initial MG hierarchy
    method_setup( NULL, &l, &threading );
    endProfilingRange(rangeHandle);

    set_some_coarsest_level_improvs_params_for_setup( &l, &threading );

    rangeHandle = startProfilingRange("Update");
    // iterative phase
    method_update( l.setup_iter, &l, &threading );
    endProfilingRange(rangeHandle);

    set_some_coarsest_level_improvs_params_for_solve( &l, &threading );

    rangeHandle = startProfilingRange("Solve");
    g.on_solve=1;

    allocate_variances();

    //solve_driver( &l, &threading );
    // pre-setting some values for the Hutchinson struct
    struct Thread *threadingx = &threading;  
    complex_double trace;
    // deterministic and collision-free seed: distinct for every (rank, seed offset) pair.
    // Use a different "trace seed offset" in each job whose samples will be pooled.
    {
      unsigned int trace_seed = 1u + (unsigned int)g.my_rank
                              + (unsigned int)g.num_processes * (unsigned int)g.trace_seed_offset;
      srand( trace_seed );
      if(g.my_rank==0 && omp_get_thread_num()==0) printf("\nTrace RNG: seed offset = %d (rank 0 seed = %u)\n", g.trace_seed_offset, trace_seed);
    }
    
    {  
      hutchinson_diver_double_init( &l, &threading );  
      hutchinson_diver_double_alloc( &l, &threading ); 
    }

    int coloring_flag = 0; //Prevents the coloring to be done at every timeslice in 4D coloring case

    // timeslices to compute:
    // - connected (types 6, 7, 8): all timeslices
    // - 3D disconnected per timeslice (types 1, 2 with "trace all timeslices: 0"):
    //   the timeslices of "trace time slices:" (all, or a list; default 0)
    // - otherwise (4D traces, all timeslices from one 4D computation): one pass
    int T_global = g.global_lattice[0][0];
    int per_timeslice_3D = ( g.trace_op_type == 1 || g.trace_op_type == 2 ) && !g.trace_all_timeslices;
    int num_ts = 1, *ts_list = NULL;
    if( g.trace_op_type == 6 || g.trace_op_type == 7 || g.trace_op_type == 8 ||
        ( per_timeslice_3D && g.trace_time_slices_all ) ){
      num_ts = T_global;
      ts_list = (int*) malloc( num_ts*sizeof(int) );
      for( int t=0; t<num_ts; t++ ) ts_list[t] = t;
    } else if( per_timeslice_3D ){
      num_ts = g.num_trace_time_slices;
      ts_list = (int*) malloc( num_ts*sizeof(int) );
      for( int k=0; k<num_ts; k++ ){
        ts_list[k] = g.trace_time_slices[k];
        if( ts_list[k] < 0 || ts_list[k] >= T_global )
          error0("trace time slices: timeslice %d out of range 0..%d\n", ts_list[k], T_global-1);
      }
    } else {
      ts_list = (int*) malloc( sizeof(int) );
      ts_list[0] = 0;
    }
    if( per_timeslice_3D && g.my_rank==0 ){
      printf("\nTimeslices to compute (%d):", num_ts);
      for( int k=0; k<num_ts; k++ ) printf(" %d", ts_list[k]);
      printf("\n");
    }
    START_MASTER(threadingx)
    if(g.my_rank==0) trace_report_overview_reset();
    END_MASTER(threadingx)

    //for(g.time_slice = 0; g.time_slice < g.global_lattice[0][0]; g.time_slice++){
    for( int its = 0; its < num_ts; its++ ){
      g.time_slice = ts_list[its];
      
      if(g.my_rank==0) printf("\n\n Timeslice %d\n\n",  g.time_slice);

      
      if(coloring_flag == 0){
        graph_coloring( &l );
        setup_site_time( &l );
        if(g.probing == 2) hp_loc_setup( &l );   // needs g.global_k, set by graph_coloring
        coloring_flag = 1;
      }
      
      set_probing_variances_to_zero();   
      START_MASTER(threadingx)
      if(g.my_rank==0) trace_report_reset();
      END_MASTER(threadingx)
      
      if( g.trace_op_type == 12 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\nCalling Plain for G%dD 4D trace\n", g.gamma_idx); 
        END_MASTER(threadingx)

        trace = g5_hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling Plain for G%dD 4D trace = %f+i%f\n", g.gamma_idx, CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }
      
      if( g.trace_op_type == 11 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\nCalling SPLIT MLMC for 4D trace\n"); 
        END_MASTER(threadingx)

        trace = split_mlmc_hutchinson_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling SPLIT MLMC for 4D trace = %f+i%f\n", CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }
      
      
      if( g.trace_op_type == 10 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\nCalling MLMC for 4D trace\n"); 
        END_MASTER(threadingx)

        trace = mlmc_hutchinson_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling MLMC for 4D trace = %f+i%f\n", CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }
      
      if( g.trace_op_type == 9 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nCalling Plain for 4D trace\n"); 
        END_MASTER(threadingx)

        trace = hutchinson_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );
	//
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling Plain for 4D trace = %f+i%f\n", CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }

       // this third case is the connected diagram operator, with Split
      if( g.trace_op_type == 8 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nCalling SPLIT for connected diagram operator\n"); 
        END_MASTER(threadingx)

        trace = g5_3D_connected_split_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling SPLIT for connected diagram operator = %f+i%f\n", CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }
      
      // this third case is the connected diagram operator, with MLMC
      if( g.trace_op_type == 7 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nCalling MLMC for connected diagram operator\n"); 
        END_MASTER(threadingx)

        trace = g5_3D_connected_mlmc_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nResulting trace from calling MLMC for connected diagram operator = %f+i%f\n", CSPLIT(trace)); 
        fflush(0);
        mlmc_connected_print_variances();
        END_MASTER(threadingx)
      }

      // this third case is the connected diagram operator, with plain
      if( g.trace_op_type == 6 ){
        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nCalling Hutchinson for connected diagram operator\n");
        END_MASTER(threadingx)

        trace = g5_3D_connected_hutchinson_driver_double( &l, &threading );
        //trace = hutchinson_driver_double( &l, &threading );

        START_MASTER(threadingx)
        if(g.my_rank==0) { printf("\nResulting trace from calling Hutchinson for connected diagram operator = %f+i%f\n", CSPLIT(trace)); } fflush(0);
        END_MASTER(threadingx)
      }

      if( g.trace_op_type == 2){
          START_MASTER(threadingx)
          if(g.my_rank==0) printf("\n\nUsing plain Hutchinson for computing the trace\n");
          END_MASTER(threadingx)

          trace = gamma_3D_hutchinson_driver_double( &l, &threading );
          //trace = hutchinson_driver_double( &l, &threading );

          START_MASTER(threadingx)
          if(g.my_rank==0) printf("\nResulting trace from Gamma_%d plain Hutchinson = %f+i%f\n", g.gamma_idx, CSPLIT(trace)); 
          fflush(0);
          END_MASTER(threadingx)
      }
      
      if( g.trace_op_type == 1){

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\n\nUsing MLMC for computing the trace\n");
        END_MASTER(threadingx)

        trace = gamma_3D_mlmc_hutchinson_driver_double(&l, &threading);

        START_MASTER(threadingx)
        if(g.my_rank==0) printf("\nResulting trace from Gamma_%d MLMC  = %f+i%f\n", g.gamma_idx, CSPLIT(trace)); 
        fflush(0);
        END_MASTER(threadingx)
      }

      // summary of every computed piece of the trace, with variances, and the total
      START_MASTER(threadingx)
      if(g.my_rank==0){
        char title[160];
        const char *name =
          (g.trace_op_type ==  1) ? "3D MGMLMC" :
          (g.trace_op_type ==  2) ? "3D plain Hutchinson" :
          (g.trace_op_type ==  6) ? "connected, plain Hutchinson" :
          (g.trace_op_type ==  7) ? "connected, MGMLMC" :
          (g.trace_op_type ==  8) ? "connected, split MGMLMC" :
          (g.trace_op_type ==  9) ? "4D plain Hutchinson" :
          (g.trace_op_type == 10) ? "4D MGMLMC" :
          (g.trace_op_type == 11) ? "4D split MGMLMC" :
          (g.trace_op_type == 12) ? "4D plain Hutchinson, gamma" : "trace";
        if( g.trace_all_timeslices && ( g.trace_op_type == 1 || g.trace_op_type == 2 ) )
          snprintf( title, 160, "%s (trace op type %d, gamma %d, all timeslices from one 4D computation)",
                    name, g.trace_op_type, g.gamma_idx );
        else
          snprintf( title, 160, "%s (trace op type %d, gamma %d, time slice %d)",
                    name, g.trace_op_type, g.gamma_idx, g.time_slice );
        trace_report_print( title );
        if( per_timeslice_3D ) trace_report_overview_add( g.time_slice );
      }
      END_MASTER(threadingx)

    }

    // overview of all computed timeslices (per-timeslice 3D disconnected traces)
    START_MASTER(threadingx)
    if( g.my_rank==0 && per_timeslice_3D ){
      char title[160];
      snprintf( title, 160, "%s (trace op type %d, gamma %d)",
                (g.trace_op_type == 1) ? "3D MGMLMC" : "3D plain Hutchinson", g.trace_op_type, g.gamma_idx );
      trace_report_overview_print( title );
    }
    END_MASTER(threadingx)
    free( ts_list );
    
    hutchinson_diver_double_free( &l, &threading );  
    
    endProfilingRange(rangeHandle);
  }

  finalize_common_thread_data(commonthreaddata);
  finalize_no_threading(no_threading);

  method_free( &l );
  method_finalize( &l );

  MPI_Finalize();
  
  endProfilingRange(profilingRangeMain);
  return 0;
}
