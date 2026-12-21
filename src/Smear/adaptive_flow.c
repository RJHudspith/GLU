/*
  Copyright 2013-2025 Renwick James Hudspith

    This file (adaptive_flow.c) is part of GLU.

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
   @file adaptive_flow.c
   @brief the (two step) adaptive rk3 wilson flow routine

   Slows down, performing fine measurements at ~t_0 and ~w_0
   W0_STOP and T0_STOP are defined in wflowfuncs.h
 */
#include "Mainfile.h"

#include "init.h"         // init_navig is called for the temporary
#include "plaqs_links.h"  // av_plaquette()
#include "projectors.h"   // smearing projections
#include "wflowfuncs.h"   // wilson flow general routines

#include "GLU_timer.h"

/**
   @fn static inline double adaptfmax( const double a , const double b )
   @brief the maximum of two numbers
   Is probably unsafe because Infs and Nans are not considered, although
   what would you do with them?
 */
static inline double
adaptfmax( const double a , const double b )
{
  return ( b < a ? a : b ) ;
}

/**
   @fn static inline double adaptfmin( const double a , const double b )
   @brief the minimum of two numbers
   Again probably unsafe
 */
static inline double
adaptfmin( const double a , const double b )
{
  return ( a < b ? a : b ) ;
}

/**
   @enum adaptive_control
   @brief when to break our adaptive algorithm if we have done this many halvings and still have no result
 */
enum adaptive_control{ ADAPTIVE_BIG_NUMBER = 20 } ;

// the error between the two plaquettes
static const double ADAPTIVE_EPS = 2E-7 ;

// cutoff in adaptive stepsize where we just do normal gradient flow with this value
// I have reason to suspect that around 0.14 is the turning point so 0.125 should be safe enough
#define MAX_DT (0.125)

// adaptive parameters have been tuned to be reasonably well behaved
#define ADAPTIVE_SHRINK (-0.33)
#define ADAPTIVE_GROWTH (-0.25)
#define ADAPTIVE_SAFE (0.9)

static inline void
setred( struct wflow_temps *WF )
{
  size_t i ;
#pragma omp for private(i)
  for( i = 0 ; i < CLINE*Latt.Nthreads ; i++ ) {
    WF -> red[i] = 0.0 ;
  }
}

// copy lattices could be a pointer swap
static inline void
copy_lats( struct site *lat2 ,
	   const struct site *lat )
{
  size_t i ;
#pragma omp for private(i) collapse(2)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( size_t mu = 0 ; mu < ND ; mu++ ) {
      equiv( lat2[i].O[mu] , lat[i].O[mu] ) ;
    }
  }
}

// little plaquett utility
static inline double
get_plaq_th( struct site *lat ,
	     struct wflow_temps WF )
{
  av_plaquette_th( WF.red , lat ) ;
  double new_plaq = 0.0 ;
  for( size_t k = 0 ; k < Latt.Nthreads ; k++ ) {
    new_plaq += WF.red[ 3 + CLINE*k ] ;
  }
  return new_plaq/( NC * ( ND-1 ) * ( ND - 2 ) * LVOLUME ) ;
}

// two step adaptive routine
static int
twostep_adaptive( const struct site *lat ,
		  struct wflow_temps WF ,
		  double *dt ,
		  double *errmax ,
		  double *new_plaq ,
		  const double t ,
		  const double yscal ,
		  const smearing_types SM_TYPE  , 
		  void (*project)( GLU_complex log[ NCNC ] , 
				   GLU_complex *__restrict staple , 
				   const GLU_complex link[ NCNC ] , 
				   const double smear_alpha )  )
{
  *errmax = 10. ;
  size_t counter = 0 ;

  // if we hit dt = 0.125 set that as the normal step
  if( *dt >= MAX_DT && t > 1.0 ) {
    *dt = MAX_DT ;
    copy_lats( WF.lat_two , lat ) ;
    setred( &WF ) ;
    step_distance( WF.lat_two , WF , *dt , SM_TYPE , project ) ;
    *new_plaq = get_plaq_th( WF.lat_two , WF ) ;
    return GLU_SUCCESS ;
  }
  
  // adaptive loop, shrinking or growing the stepsize accordingly
 top :
  
  {
    #pragma omp barrier
  }

  copy_lats( WF.lat_two , lat ) ;
  setred( &WF ) ;
  
  // step forward once and write into lat_two
  step_distance( WF.lat_two , WF , *dt , SM_TYPE , project ) ;
  
  // compute the one-step first comparison
  const double old_plaq = get_plaq_th( WF.lat_two , WF ) ;

  copy_lats( WF.lat_two , lat ) ;
  setred( &WF ) ;
    
  // and step forward twice and write into lat_two
  step_distance( WF.lat_two , WF , 0.5*(*dt) , SM_TYPE , project ) ;
  step_distance( WF.lat_two , WF , 0.5*(*dt) , SM_TYPE , project ) ;
    
  // compute the error I will use the average plaquette ...
  *new_plaq = get_plaq_th( WF.lat_two , WF ) ;
    
  // so the problem is that at large t the plaquettes become very close so the 
  // step gets pretty wild. My way of compensating this is just to multiply by t^2
  // this is in some sense tuning the stepsize for the quantity t^2 E^2
  *errmax = fabsl( (t+*dt)*(t+*dt) * ( *new_plaq - old_plaq ) / ( yscal ) ) ;
  *errmax /= ADAPTIVE_EPS ;
  
  // Break the while loop if conditions are satisfied
  if( *errmax > 1.0 && counter < 20 ) {
    // shorten the delta_t ...
    const double del_temp =  ADAPTIVE_SAFE * (*dt) * pow( *errmax , ADAPTIVE_SHRINK ) ; 
    // set up a tolerance s.t del_temp doesn't go too crazy, only really used when starting guess is bad
    const double tol = 0.1 * ( *dt );
    
    *dt = ( 0. < del_temp ?				\
	    adaptfmax( del_temp , tol ) :		\
	    adaptfmin( del_temp , tol ) ) ;
            
    // Increment our counter ...
    counter ++ ;
      
    goto top ;
  }

  if( counter >= 20 ) return GLU_FAILURE ;

  return GLU_SUCCESS ;
}

// dirty macro
#define stept()							\
  setred( &WF );						\
  step_distance( lat , WF , delta_t , SM_TYPE , project ) ;	\
  new_plaq = get_plaq_th( lat , WF ) ;				\
  curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;	\
  update_meas_list( head , curr , WF.red ,			\
		    new_plaq , t = t+delta_t , delta_t ,	\
		    errmax*ADAPTIVE_EPS , lat , WF.force ) ;		\
  flow_next = curr -> Gt ;					\
  wapprox = ( flow_next - flow ) * curr -> time / delta_t ;	\
  flow = flow_next ; head = curr ; count++ ; meas_count++ ;

// Adaptive stepsize version 
int 
flow_adaptive_RK3( struct site *__restrict lat , 
		   const size_t smiters ,
		   const int SIGN ,
		   const smearing_types SM_TYPE )
{
  // various t0 and w0 measurements here
  size_t NT0 , NW0 ;
  const double *t0s = wflow_t0s( &NT0 ) , *w0s = wflow_w0s( &NW0 ) ;
  print_wflow_scales( wflow_tag() ) ;
  fprintf( stdout , "\n" ) ;
  
  ////// USUAL STARTUP INFORMATION /////////
  print_GG_info( ) ;

  // adaptive error conserving
  const double ADAPTIVE_ERRCON = powl( 5./ADAPTIVE_SAFE , 1./ADAPTIVE_GROWTH ) ;
  // percentage to value we want for performing fine measurements
  const double FINETWIDDLE = 0.05 ;

  // adaptive factors for RK4, we are RK3 could be more lenient?
  fprintf( stdout , "[%s] Adaptive Error :: %e \n" , wflow_tag() , ADAPTIVE_EPS ) ;
  fprintf( stdout , "[%s] Adaptive ErrCon :: %f \n" , wflow_tag() , ADAPTIVE_ERRCON ) ;
  fprintf( stdout , "[%s] Safety Factor :: %g \n" , wflow_tag() , ADAPTIVE_SAFE ) ;
  fprintf( stdout , "[%s] Growth factor :: %g \n" , wflow_tag() , ADAPTIVE_GROWTH ) ;
  fprintf( stdout , "[%s] Shrink factor :: %g \n\n" , wflow_tag() , ADAPTIVE_SHRINK ) ; 
  fprintf( stdout , "[%s] Fine measurement %% :: %g \n" , wflow_tag() , FINETWIDDLE ) ;
  fprintf( stdout , "[%s] Fine step is 0.01 of current flow time\n\n" , wflow_tag() ) ;

  //////////////////////////////////////////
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
  
  // allocate temps
  struct wflow_temps WF ;
  if( allocate_WF( &WF , GLU_FALSE , GLU_TRUE ) == GLU_FAILURE ) {
    goto memfree ;
  }

  const double inplaq = av_plaquette( lat ) ;
  int FLAG = GLU_SUCCESS ;
  
#pragma omp parallel
  {    
    struct wfmeas *head = NULL , *curr ;

    double new_plaq = inplaq ;
    double t = 0.0 ;
    double delta_t = SIGN * Latt.sm_alpha[0] ;

    curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
    update_meas_list( head , curr , WF.red , new_plaq , t , delta_t , 0.0 , lat , WF.force ) ;
    head = curr ;
    double flow = 0.0 , flow_next = curr -> Gt ;
    double yscal = curr -> avplaq , wapprox = 0.0 ;
    double errmax = 10. ;
    size_t count = 0 , meas_count = 0 ;
    
    // loop up to smiters
  top :
    {
       #pragma omp barrier
    }
    errmax = 10. ;
 
    // perform two-step adaptive if delta_t is small and at some point we just switch to stout smearing at maximal rho?
    if( twostep_adaptive( lat , WF , &delta_t , &errmax , &new_plaq ,
			  t , yscal , SM_TYPE , project ) == GLU_FAILURE ) {
      FLAG = GLU_FAILURE ;
      count = smiters ;
    }
    
    // set up a scaling parameter to control the adaptation uses a first order finite difference def ...
    const double yscal_new = new_plaq ;
    yscal = 2.0 * yscal_new - yscal ;
    
    // overwrite lat ..
    copy_lats( lat , WF.lat_two ) ;

    // add one time step to the overall time
    t += delta_t ;
    
    // If we get stuck in a rut of updating by zero we leave
    if( fabs( delta_t ) < DBL_MIN ) {
      #pragma omp master
      {
	fprintf( stderr , "[%s] No update made delta_t :: %1.5e \n"
		 "Leaving ... \n" , wflow_tag() , delta_t ) ;
      }
      FLAG = GLU_FAILURE ;
    }
    
    if( t > WFLOW_MEAS_START ) {
      curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
      update_meas_list( head , curr , WF.red ,
			new_plaq , t , delta_t ,
			errmax*ADAPTIVE_EPS , lat , WF.force ) ;
      flow_next = curr -> Gt ;
      head = curr ;
      #ifndef WFLOW_TIME_ONLY
      wapprox = flow != 0.0 ? ( flow_next - flow ) * curr -> time / delta_t : 0.0 ;
      #endif
      flow = flow_next ;
      meas_count++ ;
    }

    // perform fine measurements around T0_STOP for t_0 and W0_STOP for w_0
    #ifndef WFLOW_TIME_ONLY
    for( size_t tm = 0 ; tm < NT0 ; tm++ ) {
      if( fabs( t0s[tm] - flow ) <= ( t0s[tm]* FINETWIDDLE ) ) {   
	int past_the_post = 0 ;
	delta_t = t/100. ;
        t0_top :
	{
           #pragma omp barrier
	}
	stept() ;      
	if( flow > t0s[tm] ) { past_the_post++ ; }
	if( fabs( t0s[tm] - flow ) <= ( t0s[tm] * FINETWIDDLE ) && past_the_post < 3 ) goto t0_top ;
      }
    }
    // perform some fine measurements around W0_STOP or whatever is in the w0s list
    for( size_t wm = 0 ; wm < NW0 ; wm++ ) {
      if( fabs( w0s[wm] - wapprox ) <= ( w0s[wm]* FINETWIDDLE ) ) {   
	int past_the_post = 0 ;
	delta_t = t/100. ;
        w0_top :
	{
           #pragma omp barrier
	}
	stept() ;      
	if( wapprox > w0s[wm] ) { past_the_post++ ; }
	if( fabs( w0s[wm] - wapprox ) <= ( w0s[wm] * FINETWIDDLE ) && past_the_post < 3 ) goto w0_top ;
      }
    }
    #endif
    
    // Increase the step size ...
    if( delta_t < MAX_DT ) {
      if( errmax > ADAPTIVE_ERRCON ) {
	delta_t = ADAPTIVE_SAFE * delta_t * pow( errmax , ADAPTIVE_GROWTH ) ;
      } else {
	delta_t = ADAPTIVE_SAFE * 4.0 * delta_t ;
      }
    }
    count++ ;

    // while loop
    if( wflow_keep_going( wapprox , flow , 1.3 ) == GLU_TRUE &&
	( count < smiters ) &&
	( t < WFLOW_TIME_STOP ) &&
	FLAG == GLU_SUCCESS ) goto top ; 

    // if we have flowed past the place that we are meant to stop at we
    // step back a little way
    if( t > WFLOW_TIME_STOP ) {
      delta_t = WFLOW_TIME_STOP - t ;
      #pragma omp barrier
      stept() ;
    }

    // finally point to the right place in the list again
    curr = head ; 
    
    // compute the t_0 and w_0 scales from the measurements
#ifndef WFLOW_TIME_ONLY
    if( ( fabs( curr -> time - WFLOW_TIME_STOP ) > PREC_TOL ) && meas_count > 0 ) {
      scaleset( curr , NT0 , t0s , NW0 , w0s , meas_count , GLU_TRUE , WF.force ) ;
      scaleset( curr , NT0 , t0s , NW0 , w0s , meas_count , GLU_FALSE , WF.force ) ;
    }
#endif
    
    // and free the list
    while( ( curr = head ) != NULL ) {
      head = head -> next ; 
      free( curr ) ;
    }
  }
  
 memfree :

  free_WF( &WF , GLU_FALSE , GLU_TRUE ) ;

  return FLAG ;
}

// per-flow state for the lockstep adaptive integration
struct lockstep_adapt {
  struct site *lat ;
  struct wflow_temps WF ;
  struct wfmeas *head ;
  double new_plaq , flow , wapprox , yscal ;
  size_t meas_count ;
  int past ;
  GLU_bool active ;
} ;

// trial step of the two-step adaptive scheme for one flow, writes the two
// half-step result into WF.lat_two and returns the error estimate
static double
lockstep_trial( struct lockstep_adapt *F ,
		const double dt ,
		const double t ,
		void (*project)( GLU_complex log[ NCNC ] , 
				 GLU_complex *__restrict staple , 
				 const GLU_complex link[ NCNC ] , 
				 const double smear_alpha ) )
{
  copy_lats( F -> WF.lat_two , F -> lat ) ;
  setred( &F -> WF ) ;
  step_distance( F -> WF.lat_two , F -> WF , dt , SM_STOUT , project ) ;
  const double old_plaq = get_plaq_th( F -> WF.lat_two , F -> WF ) ;
  
  copy_lats( F -> WF.lat_two , F -> lat ) ;
  setred( &F -> WF ) ;
  step_distance( F -> WF.lat_two , F -> WF , 0.5*dt , SM_STOUT , project ) ;
  step_distance( F -> WF.lat_two , F -> WF , 0.5*dt , SM_STOUT , project ) ;
  F -> new_plaq = get_plaq_th( F -> WF.lat_two , F -> WF ) ;
  
  return fabsl( (t+dt)*(t+dt) * ( F -> new_plaq - old_plaq ) / ( F -> yscal ) ) / ADAPTIVE_EPS ;
}

// two step adaptive for both flows with a common step size, the error
// is the larger of the two flows' error estimates
static int
twostep_adaptive_lockstep( struct lockstep_adapt F[2] ,
			   double *dt ,
			   double *errmax ,
			   const double t ,
			   void (*project)( GLU_complex log[ NCNC ] , 
					    GLU_complex *__restrict staple , 
					    const GLU_complex link[ NCNC ] , 
					    const double smear_alpha ) )
{
  *errmax = 10. ;
  size_t counter = 0 , n ;

  // if we hit dt = 0.125 set that as the normal step
  if( *dt >= MAX_DT && t > 1.0 ) {
    *dt = MAX_DT ;
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_FALSE ) continue ;
      copy_lats( F[n].WF.lat_two , F[n].lat ) ;
      setred( &F[n].WF ) ;
      step_distance( F[n].WF.lat_two , F[n].WF , *dt , SM_STOUT , project ) ;
      F[n].new_plaq = get_plaq_th( F[n].WF.lat_two , F[n].WF ) ;
    }
    return GLU_SUCCESS ;
  }
  
 top :
  {
    #pragma omp barrier
  }
  *errmax = 0.0 ;
  for( n = 0 ; n < 2 ; n++ ) {
    if( F[n].active == GLU_FALSE ) continue ;
    *errmax = adaptfmax( *errmax , lockstep_trial( &F[n] , *dt , t , project ) ) ;
  }
  
  if( *errmax > 1.0 && counter < 20 ) {
    const double del_temp =  ADAPTIVE_SAFE * (*dt) * pow( *errmax , ADAPTIVE_SHRINK ) ; 
    const double tol = 0.1 * ( *dt );
    *dt = ( 0. < del_temp ?			\
	    adaptfmax( del_temp , tol ) :	\
	    adaptfmin( del_temp , tol ) ) ;
    counter ++ ;
    goto top ;
  }
  if( counter >= 20 ) return GLU_FAILURE ;

  return GLU_SUCCESS ;
}

// a plain (non-adaptive) step of every active flow followed by a measurement
// at t + delta_t, this is the stept() macro for the lockstep flows
static void
stept_lockstep( struct lockstep_adapt F[2] ,
		const double t ,
		const double delta_t ,
		const double errmax ,
		void (*project)( GLU_complex log[ NCNC ] , 
				 GLU_complex *__restrict staple , 
				 const GLU_complex link[ NCNC ] , 
				 const double smear_alpha ) )
{
  size_t n ;
  for( n = 0 ; n < 2 ; n++ ) {
    if( F[n].active == GLU_FALSE ) continue ;
    setred( &F[n].WF ) ;
    step_distance( F[n].lat , F[n].WF , delta_t , SM_STOUT , project ) ;
    F[n].new_plaq = get_plaq_th( F[n].lat , F[n].WF ) ;
    struct wfmeas *curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
    update_meas_list_quiet( F[n].head , curr , F[n].WF.red ,
			    F[n].new_plaq , t+delta_t , F[n].lat ) ;
    const double flow_next = curr -> Gt ;
    F[n].wapprox = ( flow_next - F[n].flow ) * curr -> time / delta_t ;
    F[n].flow = flow_next ;
    F[n].head = curr ;
    F[n].meas_count++ ;
  }
  print_flow_lockstep( F[0].head , F[0].active , F[1].head , F[1].active ,
		       errmax*ADAPTIVE_EPS , delta_t ) ;
}

// is this active flow within the fine-measurement window of "target"?
static GLU_bool
lockstep_near( const struct lockstep_adapt *F ,
	       const double target ,
	       const double meas ,
	       const double FINETWIDDLE )
{
  return ( F -> active == GLU_TRUE && F -> past < 3 &&
	   fabs( target - meas ) <= ( target * FINETWIDDLE ) ) ? GLU_TRUE : GLU_FALSE ;
}

// Adaptive stepsize Wilson(STOUT) and Zeuthen flows integrated together
//
// Both fields share one step size, chosen from the larger of the two error
// estimates, and are measured at the same flow times. Fine measurements are
// taken around t_0 and w_0 of either flow. Each flow stops on its own
// w_0 criterion as in flow_adaptive_RK3(), the other then carries on alone
int 
flow_adaptive_RK3_lockstep( struct site *__restrict latW , 
			    struct site *__restrict latZ , 
			    const size_t smiters ,
			    const int SIGN )
{
  const wflow_force old_force = get_wflow_force() ;
  size_t NT0 , NW0 ;
  const double *t0s = wflow_t0s( &NT0 ) , *w0s = wflow_w0s( &NW0 ) ;
  const double ADAPTIVE_ERRCON = powl( 5./ADAPTIVE_SAFE , 1./ADAPTIVE_GROWTH ) ;
  const double FINETWIDDLE = 0.05 ;

  fprintf( stdout , "[WFLOW] Lockstep adaptive integration of the Wilson [WFLOW] "
	   "and Zeuthen [ZFLOW] flows\n" ) ;
  fprintf( stdout , "[WFLOW] common step size from the larger of the two error estimates\n" ) ;
  print_wflow_scales( "WFLOW" ) ;
  fprintf( stdout , "\n" ) ;
  fprintf( stdout , "[WFLOW] Adaptive Error :: %e \n" , ADAPTIVE_EPS ) ;
  fprintf( stdout , "[WFLOW] Adaptive ErrCon :: %f \n" , ADAPTIVE_ERRCON ) ;
  fprintf( stdout , "[WFLOW] Safety Factor :: %g \n" , ADAPTIVE_SAFE ) ;
  fprintf( stdout , "[WFLOW] Growth factor :: %g \n" , ADAPTIVE_GROWTH ) ;
  fprintf( stdout , "[WFLOW] Shrink factor :: %g \n\n" , ADAPTIVE_SHRINK ) ; 
  fprintf( stdout , "[WFLOW] Fine measurement %% :: %g \n" , FINETWIDDLE ) ;
  fprintf( stdout , "[WFLOW] Fine step is 0.01 of current flow time\n\n" ) ;

  struct wflow_temps WFW , WFZ ;
  int FLAG = GLU_SUCCESS ;

  set_wflow_force( WFLOW_FORCE_STANDARD ) ;
  print_GG_info( ) ;
  const int fW = allocate_WF( &WFW , GLU_FALSE , GLU_TRUE ) ;
  set_wflow_force( WFLOW_FORCE_ZEUTHEN ) ;
  print_GG_info( ) ;
  const int fZ = allocate_WF( &WFZ , GLU_FALSE , GLU_TRUE ) ;
  set_wflow_force( old_force ) ;
  if( fW == GLU_FAILURE || fZ == GLU_FAILURE ) {
    FLAG = GLU_FAILURE ;
    goto memfree ;
  }

  void (*project) ( GLU_complex log[ NCNC ] , 
		    GLU_complex *__restrict staple , 
		    const GLU_complex link[ NCNC ] , 
		    const double smear_alpha ) = project_STOUT_wflow_short ;

  const double inplaqW = av_plaquette( latW ) ;
  const double inplaqZ = av_plaquette( latZ ) ;
  
#pragma omp parallel
  {
    struct lockstep_adapt F[2] = {
      { latW , WFW , NULL , inplaqW , 0.0 , 0.0 , 0.0 , 0 , 0 , GLU_TRUE } ,
      { latZ , WFZ , NULL , inplaqZ , 0.0 , 0.0 , 0.0 , 0 , 0 , GLU_TRUE } } ;
    struct wfmeas *curr ;
    size_t n , count = 0 ;
    double t = 0.0 ;
    double delta_t = SIGN * Latt.sm_alpha[0] ;
    double errmax = 10. ;

    for( n = 0 ; n < 2 ; n++ ) {
      curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
      update_meas_list_quiet( F[n].head , curr , F[n].WF.red , F[n].new_plaq ,
			      t , F[n].lat ) ;
      F[n].head = curr ;
      F[n].flow = 0.0 ;
      F[n].yscal = curr -> avplaq ;
    }
    print_flow_lockstep( F[0].head , GLU_TRUE , F[1].head , GLU_TRUE ,
			 0.0 , delta_t ) ;
    
  top :
    {
       #pragma omp barrier
    }
    errmax = 10. ;
 
    if( twostep_adaptive_lockstep( F , &delta_t , &errmax , t , project ) == GLU_FAILURE ) {
      FLAG = GLU_FAILURE ;
      count = smiters ;
    }
    
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_FALSE ) continue ;
      const double yscal_new = F[n].new_plaq ;
      F[n].yscal = 2.0 * yscal_new - F[n].yscal ;
      copy_lats( F[n].lat , F[n].WF.lat_two ) ;
    }
    t += delta_t ;
    
    if( fabs( delta_t ) < DBL_MIN ) {
      #pragma omp master
      {
	fprintf( stderr , "[WFLOW] No update made delta_t :: %1.5e \n"
		 "Leaving ... \n" , delta_t ) ;
      }
      FLAG = GLU_FAILURE ;
    }
    
    if( t > WFLOW_MEAS_START ) {
      for( n = 0 ; n < 2 ; n++ ) {
	if( F[n].active == GLU_FALSE ) continue ;
	curr = (struct wfmeas*)malloc( sizeof( struct wfmeas ) ) ;
	update_meas_list_quiet( F[n].head , curr , F[n].WF.red ,
				F[n].new_plaq , t , F[n].lat ) ;
	const double flow_next = curr -> Gt ;
	F[n].head = curr ;
        #ifndef WFLOW_TIME_ONLY
	F[n].wapprox = F[n].flow != 0.0 ? ( flow_next - F[n].flow ) * curr -> time / delta_t : 0.0 ;
        #endif
	F[n].flow = flow_next ;
	F[n].meas_count++ ;
      }
      print_flow_lockstep( F[0].head , F[0].active , F[1].head , F[1].active ,
			   errmax*ADAPTIVE_EPS , delta_t ) ;
    }

    // fine measurements around t_0 and w_0 of either flow, both flows step
    #ifndef WFLOW_TIME_ONLY
    for( size_t tm = 0 ; tm < NT0 ; tm++ ) {
      F[0].past = F[1].past = 0 ;
      if( lockstep_near( &F[0] , t0s[tm] , F[0].flow , FINETWIDDLE ) == GLU_TRUE ||
	  lockstep_near( &F[1] , t0s[tm] , F[1].flow , FINETWIDDLE ) == GLU_TRUE ) {
	delta_t = t/100. ;
        t0_top :
	{
           #pragma omp barrier
	}
	stept_lockstep( F , t , delta_t , errmax , project ) ;
	t += delta_t ; count++ ;
	for( n = 0 ; n < 2 ; n++ ) {
	  if( F[n].active == GLU_TRUE && F[n].flow > t0s[tm] ) { F[n].past++ ; }
	}
	if( lockstep_near( &F[0] , t0s[tm] , F[0].flow , FINETWIDDLE ) == GLU_TRUE ||
	    lockstep_near( &F[1] , t0s[tm] , F[1].flow , FINETWIDDLE ) == GLU_TRUE ) goto t0_top ;
      }
    }
    for( size_t wm = 0 ; wm < NW0 ; wm++ ) {
      F[0].past = F[1].past = 0 ;
      if( lockstep_near( &F[0] , w0s[wm] , F[0].wapprox , FINETWIDDLE ) == GLU_TRUE ||
	  lockstep_near( &F[1] , w0s[wm] , F[1].wapprox , FINETWIDDLE ) == GLU_TRUE ) {
	delta_t = t/100. ;
        w0_top :
	{
           #pragma omp barrier
	}
	stept_lockstep( F , t , delta_t , errmax , project ) ;
	t += delta_t ; count++ ;
	for( n = 0 ; n < 2 ; n++ ) {
	  if( F[n].active == GLU_TRUE && F[n].wapprox > w0s[wm] ) { F[n].past++ ; }
	}
	if( lockstep_near( &F[0] , w0s[wm] , F[0].wapprox , FINETWIDDLE ) == GLU_TRUE ||
	    lockstep_near( &F[1] , w0s[wm] , F[1].wapprox , FINETWIDDLE ) == GLU_TRUE ) goto w0_top ;
      }
    }
    #endif
    
    if( delta_t < MAX_DT ) {
      if( errmax > ADAPTIVE_ERRCON ) {
	delta_t = ADAPTIVE_SAFE * delta_t * pow( errmax , ADAPTIVE_GROWTH ) ;
      } else {
	delta_t = ADAPTIVE_SAFE * 4.0 * delta_t ;
      }
    }
    count++ ;

    // a flow is finished once it is past its w_0 criterion
    for( n = 0 ; n < 2 ; n++ ) {
      if( F[n].active == GLU_TRUE &&
	  wflow_keep_going( F[n].wapprox , F[n].flow , 1.3 ) == GLU_FALSE ) {
	F[n].active = GLU_FALSE ;
      }
    }

    if( ( F[0].active == GLU_TRUE || F[1].active == GLU_TRUE ) &&
	( count < smiters ) &&
	( t < WFLOW_TIME_STOP ) &&
	FLAG == GLU_SUCCESS ) goto top ; 

    // step back to the stopping time for the flows still going
    if( t > WFLOW_TIME_STOP ) {
      delta_t = WFLOW_TIME_STOP - t ;
      #pragma omp barrier
      stept_lockstep( F , t , delta_t , errmax , project ) ;
      t += delta_t ;
    }

#ifndef WFLOW_TIME_ONLY
    for( n = 0 ; n < 2 ; n++ ) {
      curr = F[n].head ;
      if( ( fabs( curr -> time - WFLOW_TIME_STOP ) > PREC_TOL ) && F[n].meas_count > 0 ) {
	scaleset( curr , NT0 , t0s , NW0 , w0s , F[n].meas_count , GLU_TRUE , F[n].WF.force ) ;
	scaleset( curr , NT0 , t0s , NW0 , w0s , F[n].meas_count , GLU_FALSE , F[n].WF.force ) ;
      }
    }
#endif

    for( n = 0 ; n < 2 ; n++ ) {
      while( ( curr = F[n].head ) != NULL ) {
	F[n].head = F[n].head -> next ; 
	free( curr ) ;
      }
    }
  }
  
 memfree :

  free_WF( &WFW , GLU_FALSE , GLU_TRUE ) ;
  free_WF( &WFZ , GLU_FALSE , GLU_TRUE ) ;

  return FLAG ;
}

#undef MAX_DT
#undef ADAPTIVE_SHRINK
#undef ADAPTIVE_GROWTH
#undef ADAPTIVE_SAFE

