/*
Copyright 2013-2025 Renwick James Hudspith

    This file (SM_wrap.c) is part of GLU.

    GLU is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    GLU is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more depsilonils.

    You should have received a copy of the GNU General Public License
    along with GLU.  If not, see <http://www.gnu.org/licenses/>.
*/
/**
   @file SM_wrap.c
   @brief wrapper for the smearing methods available

  Wrapper for the smearing methods available,
  APE , STOUT , LOG , HYP , HEX , HYL and the
  Wilson flow routines ...

   Which are enumerated in #smearing_types
 */
#include "Mainfile.h"

#include "4D_fast.h"        // excessively uses temporaries for precomuputation
#include "adaptive_flow.h"  // adaptive wilson flow routine
#include "GLU_memcheck.h"   // memory checking
#include "GLU_timer.h"      // timing functions
#include "HYP.h"            // 3D (spatial) smearing functions
#include "ND_generic_HYP.h" // recursive ND-dimensional blocked smearing
#include "smear.h"          // standard smearing
#include "wflow.h"          // fixed-epsilon wilson flow
#include "wflowfuncs.h"     // set_wflow_force()

// Selects the correct code to run ...
static void
hyp_chooser( struct site *__restrict lat ,
	     const struct sm_info SMINFO ,
	     const int meminfo )
{
  // ADAPTIVE RK4 method of integrating the flow equation
  if( SMINFO.type == SM_ADAPTWFLOW_LOG || 
      SMINFO.type == SM_ADAPTWFLOW_STOUT ) {
    smearing_types GENTYPE = SM_STOUT ;
    if( SMINFO.type == SM_ADAPTWFLOW_LOG ) {
      GENTYPE = SM_LOG ;
    }
    flow_adaptive_RK3( lat , SMINFO.smiters , 
		      GLU_FORWARD , GENTYPE ) ;
    return ;
  }
  // RK4 method of integrating the flow equation
  if( SMINFO.type == SM_WFLOW_LOG || 
      SMINFO.type == SM_WFLOW_STOUT ) {
    smearing_types GENTYPE = SM_STOUT ;
    if( SMINFO.type == SM_WFLOW_LOG ) {
      GENTYPE = SM_LOG ;
    }
    switch( meminfo ){
    case FAST :
      flow_RK3( lat , SMINFO.smiters , 
		GLU_FORWARD , GENTYPE , GLU_FALSE ) ;
      return ;
    case MODERATE :
      flow_RK3( lat , SMINFO.smiters , 
		GLU_FORWARD , GENTYPE , GLU_TRUE ) ;
      return ;
    }
  }
  // The original decision for the smearing methods
  const smearing_types GENTYPE = (smearing_types)(( SMINFO.type - 1 ) % 3 + 1 );

  if( SMINFO.type == SM_APE || SMINFO.type == SM_STOUT 
      || SMINFO.type == SM_LOG ) {
    if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
      smear3D( lat , SMINFO.smiters , GENTYPE ) ;
    } else {
      smear4D( lat , SMINFO.smiters , GENTYPE ) ;
    }
  } else {
    #if ND != 4
    HYsmearND( lat , SMINFO.smiters , GENTYPE , SMINFO.dir ) ;
    #else
    if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
      HYPSLsmear3D( lat , SMINFO.smiters , GENTYPE ) ; 
      return ;
    } else {
      switch( meminfo ) {
      case FAST :
	HYPSLsmear4D_expensive( lat , SMINFO.smiters , GENTYPE ) ;
	return ;
      case MODERATE :
      case SLOW :
	HYsmearND( lat , SMINFO.smiters , GENTYPE , SMINFO.dir ) ;
	return ;
      }
    }
    #endif
  }
  return ;
}

// WFLOW_ZEUTHEN and ADAPTWFLOW_ZEUTHEN
//
// performs exactly what WFLOW_STOUT ( ADAPTWFLOW_STOUT ) does on lat and then
// additionally flows a copy of the input configuration with the Zeuthen flow,
// printing the same measurements with the [ZFLOW] tag and the scales as
// [GT-scale Zeuthen-Plaq] , [GT-scale Zeuthen-Clover] etc
// lat is left as the Wilson(STOUT)-flowed field, as for WFLOW_STOUT
//
// the _LOCKSTEP variants integrate the two flows together in the same loop,
// measuring them at the same flow times
static int
zeuthen_chooser( struct site *__restrict lat ,
		 const struct sm_info SMINFO ,
		 const int meminfo )
{
  // keep a copy of the unflowed configuration for the Zeuthen flow
  struct site *zlat = allocate_lat( ) ;
  if( zlat == NULL ) {
    fprintf( stderr , "[ZFLOW] failed to allocate the gauge field copy\n" ) ;
    return GLU_FAILURE ;
  }
  size_t i ;
#pragma omp parallel for private(i)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    size_t mu ;
    for( mu = 0 ; mu < ND ; mu++ ) {
      equiv( zlat[i].O[mu] , lat[i].O[mu] ) ;
    }
  }

  // lockstep, both flows integrated together, lat gets the Wilson flow
  if( SMINFO.type == SM_WFLOW_ZEUTHEN_LOCKSTEP ||
      SMINFO.type == SM_ADAPTWFLOW_ZEUTHEN_LOCKSTEP ) {
    int FLAG ;
    if( SMINFO.type == SM_ADAPTWFLOW_ZEUTHEN_LOCKSTEP ) {
      FLAG = flow_adaptive_RK3_lockstep( lat , zlat , SMINFO.smiters , GLU_FORWARD ) ;
    } else {
      FLAG = flow_RK3_lockstep( lat , zlat , SMINFO.smiters , GLU_FORWARD ) ;
    }
    set_wflow_force( WFLOW_FORCE_STANDARD ) ;
    free_lat( zlat ) ;
    return FLAG ;
  }

  struct sm_info WSMINFO = SMINFO ;
  WSMINFO.type = ( SMINFO.type == SM_ADAPTWFLOW_ZEUTHEN ) ?	\
    SM_ADAPTWFLOW_STOUT : SM_WFLOW_STOUT ;

  // the usual flow
  set_wflow_force( WFLOW_FORCE_STANDARD ) ;
  hyp_chooser( lat , WSMINFO , meminfo ) ;

  // and the Zeuthen flow of the original configuration
  fprintf( stdout , "\n[ZFLOW] Zeuthen flow of the input configuration\n" ) ;
  set_wflow_force( WFLOW_FORCE_ZEUTHEN ) ;
  int FLAG = GLU_SUCCESS ;
  if( WSMINFO.type == SM_ADAPTWFLOW_STOUT ) {
    FLAG = flow_adaptive_RK3( zlat , SMINFO.smiters , 
			      GLU_FORWARD , SM_STOUT ) ;
  } else {
    // Zeuthen flow always uses the full-volume temporaries
    FLAG = flow_RK3( zlat , SMINFO.smiters , 
		     GLU_FORWARD , SM_STOUT , GLU_FALSE ) ;
  }
  set_wflow_force( WFLOW_FORCE_STANDARD ) ;

  free_lat( zlat ) ;
  return FLAG ;
}

// is it one of the gradient flow types?
static GLU_bool
is_wflow( const smearing_types type )
{
  return ( type == SM_WFLOW_LOG || 
	   type == SM_ADAPTWFLOW_LOG ||
	   type == SM_WFLOW_STOUT || 
	   type == SM_ADAPTWFLOW_STOUT ||
	   type == SM_WFLOW_ZEUTHEN || 
	   type == SM_ADAPTWFLOW_ZEUTHEN ||
	   type == SM_WFLOW_ZEUTHEN_LOCKSTEP || 
	   type == SM_ADAPTWFLOW_ZEUTHEN_LOCKSTEP ) ? GLU_TRUE : GLU_FALSE ;
}

// is it smear or wilson flow?
static GLU_bool
smear_or_wflow( const smearing_types type )
{
  if( is_wflow( type ) == GLU_TRUE )  {
    fprintf( stdout , "[WFLOW] " ) ;
    return GLU_FALSE ;
  } else { 
    fprintf( stdout , "[SMEAR] " ) ; 
    return GLU_TRUE ;
  }
}

// write to stdout the smearing information
static void
print_smearinfo( const struct sm_info SMINFO ) 
{
  smear_or_wflow( SMINFO.type ) ;
  if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
    fprintf( stdout , "Spatial SU(%d) smearing\n" , NC ) ;
  } else {
    fprintf( stdout , "All directional SU(%d) smearing\n" , NC ) ;
  }
  smear_or_wflow( SMINFO.type ) ;
  switch( SMINFO.type ) {
  case SM_APE : 
#ifdef N_APE
    fprintf( stdout , "APE smearing (n-APE det-rescaled projection)\n" ) ; 
#else
    fprintf( stdout , "APE smearing (Cabbibo-Marinari updates) \n" ) ; 
#endif
    break ;
  case SM_LOG : fprintf( stdout , "Log smearing\n" ) ; break ;
  case SM_STOUT : fprintf( stdout , "STOUT smearing\n" ) ; break ;
  case SM_HYP : 
#ifdef N_APE
    fprintf( stdout , "HYP smearing (n-APE det rescaled projection)\n" ) ; 
#else
    fprintf( stdout , "HYP smearing (Cabbibo-Marinari updates) \n" ) ; 
#endif
    break ;
  case SM_HEX : fprintf( stdout , "HEX smearing\n" ) ; break ;
  case SM_HYL : fprintf( stdout , "HYL smearing\n" ) ; break ;
  case SM_WFLOW_LOG : fprintf( stdout , "RK3-Wilson flow Log\n" ) ; break ;
  case SM_WFLOW_STOUT : fprintf( stdout , "RK3-Wilson flow STOUT\n" ) ; break ;
  case SM_ADAPTWFLOW_LOG : 
    fprintf( stdout , "Adaptive RK3-Wilson flow Log\n" ) ; break ;
  case SM_ADAPTWFLOW_STOUT : 
    fprintf( stdout , "Adaptive RK3-Wilson flow STOUT\n" ) ; break ;
  case SM_WFLOW_ZEUTHEN :
    fprintf( stdout , "RK3-Wilson flow STOUT followed by RK3-Zeuthen flow\n" ) ; break ;
  case SM_ADAPTWFLOW_ZEUTHEN :
    fprintf( stdout , "Adaptive RK3-Wilson flow STOUT followed by "
	     "Adaptive RK3-Zeuthen flow\n" ) ; break ;
  case SM_WFLOW_ZEUTHEN_LOCKSTEP :
    fprintf( stdout , "RK3-Wilson flow STOUT and RK3-Zeuthen flow in lockstep\n" ) ; break ;
  case SM_ADAPTWFLOW_ZEUTHEN_LOCKSTEP :
    fprintf( stdout , "Adaptive RK3-Wilson flow STOUT and Adaptive RK3-Zeuthen "
	     "flow in lockstep\n" ) ; break ;
  default : fprintf( stdout , "No smearing\n" ) ;
  }
  // wilson flow information about the clover terms and what have you
  if( smear_or_wflow( SMINFO.type ) == GLU_FALSE ) {
  #ifdef CLOVER_IMPROVE
    fprintf( stdout , "O(a^4) Clover Term being used ... \n" ) ;
    #ifndef NK5
    fprintf( stdout , "k5 value :: %f \n" , k5 ) ; 
    #endif
  #else
    fprintf( stdout , "O(a^2) Clover Term being used ... \n" ) ;
  #endif
    smear_or_wflow( SMINFO.type ) ;
  #ifdef ANTIHERMITIAN
    fprintf( stdout , "Traced, Antihermitian field strength tensor ... \n" ) ;
  #elif defined CLOVER_LOG_DEF
    fprintf( stdout , "Exact Logarithm used in field strength tensor ... \n" ) ;
  #else
    fprintf( stdout , "Traceless hermitian field strength tensor def ... \n" ) ;
  #endif
  } else {
    fprintf( stdout , "Smearing Alpha(s) used:\n" ) ;
    if( SMINFO.type == SM_HYP || SMINFO.type == SM_HEX || SMINFO.type == SM_HYL ) {
      size_t i ;
      for( i = 0 ; i < ND-1 ; i++ ) {
	fprintf( stdout , "             (alpha%zu) %f\n" , i+1 , 
		 Latt.sm_alpha[i]/( ( ND-i-1 ) * ( ND-2 ) ) ) ;
      }
    } else { 
      fprintf( stdout , "             (alpha) %f \n" , 
	       Latt.sm_alpha[0]/(2.*(ND-1)) ) ; 
    }
  }
  // rectangle improvement is not implemented for hypercubic smearing ...
#ifdef IMPROVED_SMEARING
  smear_or_wflow( SMINFO.type ) ;
  #ifdef SYMANZIK
  fprintf( stdout , "SYMANZIK Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined IWASAKI
  fprintf( stdout , "IWASAKI Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined DBW2
  fprintf( stdout , "DBW2 Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined SYMANZIK_ONE_LOOP
  fprintf( stdout , "SYMANZIK ONE LOOP Over-improvement factor :: %f \n" , 
	   epsilon ) ;
  #else
  fprintf( stdout , "Rectangle coefficients ( %f , %f ) ::"
	   "Over improvement %f\n" ,
	   IWA_WEIGHT1 , IWA_WEIGHT2 , epsilon ) ;
  #endif
#endif
  smear_or_wflow( SMINFO.type ) ;
  fprintf( stdout , "With a MAXIMUM of %zu iterations \n\n" , SMINFO.smiters ) ;
  return ;
}

// the wrapper that decides the routine 5to be called ...
int
SM_wrap_struct( struct site *__restrict lat ,
		const struct sm_info SMINFO )
{
  if( SMINFO.smiters == 0 ) { return GLU_SUCCESS ; }
  if( SMINFO.type == SM_NOSMEARING ) { return GLU_SUCCESS ; }
  // are we looking for an integer value for the topological charge?
#ifdef TOP_VALUE
  fprintf( stdout , "[SMEAR] Iterating a search for the topological"
	   " charge commencing after %d iterations\n" , TOP_VALUE ) ;
  // tell us about the clover definition
  #ifdef CLOVER_IMPROVE
  fprintf( stdout , "[SMEAR] O(a^4) Clover Term being used ... \n" ) ;
    #ifndef NK5
    fprintf( stdout , "[SMEAR] k5 value :: %f \n" , k5 ) ; 
    #endif
  #else
  fprintf( stdout , "[SMEAR] O(a^2) Clover Term being used ... \n" ) ;
  #endif
#endif
  start_timer( ) ;
  print_smearinfo( SMINFO ) ;
  if( SMINFO.type == SM_HYP || 
      SMINFO.type == SM_HEX || 
      SMINFO.type == SM_HYL )  {
    const int meminfo = have_memory_hyp( SMINFO ) ;
    hyp_chooser( lat , SMINFO , meminfo ) ;
  } else if( SMINFO.type == SM_WFLOW_ZEUTHEN || 
	     SMINFO.type == SM_ADAPTWFLOW_ZEUTHEN ||
	     SMINFO.type == SM_WFLOW_ZEUTHEN_LOCKSTEP || 
	     SMINFO.type == SM_ADAPTWFLOW_ZEUTHEN_LOCKSTEP )  {
    const int meminfo = have_memory_wf( SMINFO ) ;
    if( meminfo == GLU_FAILURE ) { return GLU_FAILURE ; }
    if( zeuthen_chooser( lat , SMINFO , meminfo ) == GLU_FAILURE ) {
      return GLU_FAILURE ;
    }
  } else if( is_wflow( SMINFO.type ) == GLU_TRUE )  {
    const int meminfo = have_memory_wf( SMINFO ) ;
    if( meminfo == GLU_FAILURE ) { return GLU_FAILURE ; }
    hyp_chooser( lat , SMINFO , meminfo ) ;
  } else {
    const int meminfo = 0 ;
    hyp_chooser( lat , SMINFO , meminfo ) ;
  }
  print_time( ) ;
  return GLU_SUCCESS ;
}
