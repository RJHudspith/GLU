/*
Copyright 2013-2025 Renwick James Hudspith

    This file (wflow.c) is part of GLU.

    GLU is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    GLU is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with GLU.  If not, see <http://www.gnu.org/licenses/>.
*/
/**
   @file wflow.c
   @brief this includes the new code for the wilson flow routines.

   These have been checked against BMW's code.

   I offer two codes, like the HYP it
   includes memory wasteful and a memory
   cheaper version. The adaptive version, which I recommend you use
   can be found in adaptive_flow.c
 */
#include "Mainfile.h"

#include "plaqs_links.h" // for the clover
#include "projectors.h"
#include "staples.h"
#include "wflowfuncs.h"

// fixed stepsize wilson flow algorithm ...
int
flow_RK3( struct site *__restrict lat , 
	  const size_t smiters ,
	  const int SIGN ,
	  const smearing_types SM_TYPE ,
	  const GLU_bool memcheap_in )
{
  /////// Initial information //////////
  print_GG_info( ) ;
  //////////////////////////////////////

  // the Zeuthen force is non-local in the LW force so it can only use
  // the full-volume temporaries
  GLU_bool memcheap = memcheap_in ;
  if( get_wflow_force() == WFLOW_FORCE_ZEUTHEN ) {
    memcheap = GLU_FALSE ;
  }

  // Set up the temporary fields ...
  struct wflow_temps WF ;
  if( allocate_WF( &WF , memcheap , GLU_FALSE ) == GLU_FAILURE ) goto memfree ;

  void (*f) ( struct site *__restrict lat ,
	      struct wflow_temps WF ,
	      const double delta_t ,
	      const smearing_types SM_TYPE ,
	      void (*project)( GLU_complex log[ NCNC ] , 
			       GLU_complex *__restrict staple , 
			       const GLU_complex link[ NCNC ] , 
			       const double smear_alpha ) ) ;
  if( memcheap == GLU_TRUE ) {
    f = step_distance_memcheap ;
  } else {
    f = step_distance ;
  }

  const double delta_t = SIGN * Latt.sm_alpha[0] ;
  const double err_est = delta_t*delta_t*delta_t ;

  void (*project) ( GLU_complex log[ NCNC ] , 
		    GLU_complex *__restrict staple , 
		    const GLU_complex link[ NCNC ] , 
		    const double smear_alpha ) ;

  // stout is the usual
  project = project_STOUT_wflow_short ;
  switch( SM_TYPE ) {
  case SM_STOUT : break ;
  case SM_LOG :
    project = project_LOG_wflow_short ;
    break ;
  default :
    fprintf( stderr , "[SMEARING] unrecognised smearing projection \n" ) ;
    return GLU_FAILURE ;
  }

  const double inplaq = av_plaquette( lat ) ;

#pragma omp parallel
  {
    // counters for the derivative ...
    double flow = 0. , flow_next = 0. , t = 0.0 , wapprox = 0.0 , new_plaq = inplaq ;
    size_t count = 0 , meas_count = 0 ;
    
    struct wfmeas *head = NULL , *curr ;
    curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
    update_meas_list( head , curr , WF.red ,
		      new_plaq , t , delta_t ,
		      err_est , lat , WF.force ) ;
    flow_next = curr -> Gt ;
    head = curr ;

    // perform the loop over smearing iterations ... We break at the stopping 
    // point anyway.
  top :
    {
       #pragma omp barrier
    }
    
    count++ ;
    
    t = count * delta_t ;
    
    // flow forwards using the RK3
    f( lat , WF , delta_t , SM_TYPE , project ) ;
    
    // update the linked list
    if( t >= WFLOW_MEAS_START ) {
      curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
      // compute plaquette
      av_plaquette_th( WF.red , lat ) ;
      size_t k ;
      new_plaq = 0.0 ;
      for( k = 0 ; k < Latt.Nthreads ; k++ ) {
	new_plaq += WF.red[ 3 + CLINE*k ] ;
      }
      new_plaq /= ( NC * ( ND-1 ) * ( ND - 2 ) * LVOLUME ) ;
      update_meas_list( head , curr , WF.red ,
			new_plaq , t , delta_t ,
			err_est , lat , WF.force ) ;
      flow_next = curr -> Gt ;
      #ifndef WFLOW_TIME_ONLY
      wapprox = ( flow_next - flow ) * curr -> time / delta_t ;
      #endif
      flow = flow_next ;
      head = curr ;
      meas_count++ ;
    }

    if( wflow_keep_going( wapprox , flow , 1.5 ) == GLU_TRUE &&
	( count < smiters ) &&
	( t < WFLOW_TIME_STOP ) ) goto top ; 
    
    // If we are wilson-flowing to a specific time, we compute a negative 
    // flow-time correction
    if( t > WFLOW_TIME_STOP ) {
      const double delta_tcorr = WFLOW_TIME_STOP - count * delta_t ; 
      f( lat , WF , delta_tcorr , SM_TYPE , project ) ;
      // update the linked list
      curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
      update_meas_list( head , curr , WF.red ,
			new_plaq , t , delta_t ,
			err_est , lat , WF.force ) ;
      head = curr ;
      count++ ;
      meas_count++ ;
    }
    
    // end of the integration step(s) ...
    curr = head ;

#ifndef WFLOW_TIME_ONLY
    if( ( fabs( curr -> time - WFLOW_TIME_STOP ) > PREC_TOL ) &&
	count <= smiters &&
	meas_count > 0 ) {
      // set the scale at various t_0 and w_0
      size_t NT0 , NW0 ;
      const double *t0s = wflow_t0s( &NT0 ) , *w0s = wflow_w0s( &NW0 ) ;
      scaleset( curr , NT0 , t0s , NW0 , w0s , meas_count , GLU_TRUE , WF.force ) ;
      scaleset( curr , NT0 , t0s , NW0 , w0s , meas_count , GLU_FALSE , WF.force ) ;
    }
#endif

    // free the list
    while( ( curr = head ) != NULL ) {
      head = head -> next ; 
      free( curr ) ;
    }
  }

 memfree : 
  
  free_WF( &WF , memcheap , GLU_FALSE ) ;
   
  return GLU_SUCCESS ;
}

// per-flow state for the lockstep integration
struct lockstep_fixed {
  struct site *lat ;
  struct wflow_temps WF ;
  struct wfmeas *head ;
  double flow , wapprox , new_plaq , t ;
  size_t count , meas_count ;
  GLU_bool active ;
} ;

// measure plaquette, clover and Q for one of the lockstep flows, mirrors the
// measurement in flow_RK3()
static void
lockstep_fixed_meas( struct lockstep_fixed *F ,
		     const double t ,
		     const double delta_t ,
		     const double err_est )
{
  struct wfmeas *curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
  av_plaquette_th( F -> WF.red , F -> lat ) ;
  size_t k ;
  F -> new_plaq = 0.0 ;
  for( k = 0 ; k < Latt.Nthreads ; k++ ) {
    F -> new_plaq += F -> WF.red[ 3 + CLINE*k ] ;
  }
  F -> new_plaq /= ( NC * ( ND-1 ) * ( ND - 2 ) * LVOLUME ) ;
  update_meas_list_quiet( F -> head , curr , F -> WF.red ,
			  F -> new_plaq , t , F -> lat ) ;
  const double flow_next = curr -> Gt ;
  #ifndef WFLOW_TIME_ONLY
  F -> wapprox = ( flow_next - F -> flow ) * curr -> time / delta_t ;
  #endif
  F -> flow = flow_next ;
  F -> head = curr ;
  F -> meas_count++ ;
}

// fixed stepsize lockstep Wilson(STOUT) + Zeuthen flow
//
// both fields are stepped with the same delta_t inside the same loop and
// their measurements are printed on one line at each flow time, the Zeuthen
// ones labelled {p_z} {q_z} {Gt_z} {GtP_z}.
// Each flow stops under exactly the same conditions as flow_RK3() would
// stop it, so the output of each flow is that of the sequential run
int
flow_RK3_lockstep( struct site *__restrict latW ,
		   struct site *__restrict latZ ,
		   const size_t smiters ,
		   const int SIGN )
{
  const wflow_force old_force = get_wflow_force() ;
  
  fprintf( stdout , "[WFLOW] Lockstep integration of the Wilson [WFLOW] "
	   "and Zeuthen [ZFLOW] flows\n" ) ;
  
  struct wflow_temps WFW , WFZ ;
  int FLAG = GLU_SUCCESS ;
  
  // temporaries for each flow, allocate_WF picks up the force
  set_wflow_force( WFLOW_FORCE_STANDARD ) ;
  print_GG_info( ) ;
  const int fW = allocate_WF( &WFW , GLU_FALSE , GLU_FALSE ) ;
  set_wflow_force( WFLOW_FORCE_ZEUTHEN ) ;
  print_GG_info( ) ;
  const int fZ = allocate_WF( &WFZ , GLU_FALSE , GLU_FALSE ) ;
  set_wflow_force( old_force ) ;
  if( fW == GLU_FAILURE || fZ == GLU_FAILURE ) {
    FLAG = GLU_FAILURE ;
    goto memfree ;
  }

  const double delta_t = SIGN * Latt.sm_alpha[0] ;
  const double err_est = delta_t*delta_t*delta_t ;

  void (*project) ( GLU_complex log[ NCNC ] , 
		    GLU_complex *__restrict staple , 
		    const GLU_complex link[ NCNC ] , 
		    const double smear_alpha ) = project_STOUT_wflow_short ;

  const double inplaqW = av_plaquette( latW ) ;
  const double inplaqZ = av_plaquette( latZ ) ;

#pragma omp parallel
  {
    struct lockstep_fixed F[2] = {
      { latW , WFW , NULL , 0.0 , 0.0 , inplaqW , 0.0 , 0 , 0 , GLU_TRUE } ,
      { latZ , WFZ , NULL , 0.0 , 0.0 , inplaqZ , 0.0 , 0 , 0 , GLU_TRUE } } ;
    struct wfmeas *curr ;
    size_t n , count = 0 ;
    double t = 0.0 ;

    for( n = 0 ; n < 2 ; n++ ) {
      curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
      update_meas_list_quiet( F[n].head , curr , F[n].WF.red ,
			      F[n].new_plaq , 0.0 , F[n].lat ) ;
      F[n].head = curr ;
    }
    print_flow_lockstep( F[0].head , GLU_TRUE , F[1].head , GLU_TRUE ,
			 err_est , delta_t ) ;

  top :
    {
       #pragma omp barrier
    }
    count++ ;
    t = count * delta_t ;

    // step every flow that is still going
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_FALSE ) continue ;
      F[n].count = count ;
      F[n].t = t ;
      step_distance( F[n].lat , F[n].WF , delta_t , SM_STOUT , project ) ;
    }
    // and measure
    if( t >= WFLOW_MEAS_START ) {
      for( n = 0 ; n < 2 ; n++ ) {
	if( F[n].active == GLU_FALSE ) continue ;
	lockstep_fixed_meas( &F[n] , t , delta_t , err_est ) ;
      }
      print_flow_lockstep( F[0].head , F[0].active , F[1].head , F[1].active ,
			   err_est , delta_t ) ;
    }
    // a flow stops once it is past w_0, as it does in flow_RK3
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_TRUE &&
	  wflow_keep_going( F[n].wapprox , F[n].flow , 1.5 ) == GLU_FALSE ) {
	F[n].active = GLU_FALSE ;
      }
    }

    if( ( F[0].active == GLU_TRUE || F[1].active == GLU_TRUE ) &&
	( count < smiters ) &&
	( t < WFLOW_TIME_STOP ) ) goto top ;

    // negative flow-time correction for the flows that reached the time stop
    GLU_bool corr[2] = { GLU_FALSE , GLU_FALSE } ;
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_TRUE && F[n].t > WFLOW_TIME_STOP ) {
	corr[n] = GLU_TRUE ;
	const double delta_tcorr = WFLOW_TIME_STOP - F[n].count * delta_t ; 
	step_distance( F[n].lat , F[n].WF , delta_tcorr , SM_STOUT , project ) ;
	curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
	update_meas_list_quiet( F[n].head , curr , F[n].WF.red ,
				F[n].new_plaq , F[n].t , F[n].lat ) ;
	F[n].head = curr ;
	F[n].count++ ;
	F[n].meas_count++ ;
      }
    }
    print_flow_lockstep( F[0].head , corr[0] , F[1].head , corr[1] ,
			 err_est , delta_t ) ;

#ifndef WFLOW_TIME_ONLY
    for( n = 0 ; n < 2 ; n++ ) {
      curr = F[n].head ;
      if( ( fabs( curr -> time - WFLOW_TIME_STOP ) > PREC_TOL ) &&
	  F[n].count <= smiters &&
	  F[n].meas_count > 0 ) {
	size_t NT0 , NW0 ;
	const double *t0s = wflow_t0s( &NT0 ) , *w0s = wflow_w0s( &NW0 ) ;
	scaleset( curr , NT0 , t0s , NW0 , w0s , F[n].meas_count , GLU_TRUE , F[n].WF.force ) ;
	scaleset( curr , NT0 , t0s , NW0 , w0s , F[n].meas_count , GLU_FALSE , F[n].WF.force ) ;
      }
    }
#endif

    // free the lists
    for( n = 0 ; n < 2 ; n++ ) {
      while( ( curr = F[n].head ) != NULL ) {
	F[n].head = F[n].head -> next ; 
	free( curr ) ;
      }
    }
  }

 memfree :
  
  free_WF( &WFW , GLU_FALSE , GLU_FALSE ) ;
  free_WF( &WFZ , GLU_FALSE , GLU_FALSE ) ;
   
  return FLAG ;
}
