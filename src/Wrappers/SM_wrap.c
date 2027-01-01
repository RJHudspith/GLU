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
static int
hyp_chooser( struct site *__restrict lat ,
	     const struct sm_info SMINFO )
{
  // buffer char
  if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
    fprintf( stdout , "[SMEAR] Spatial SU(%d) smearing\n" , NC ) ;
  } else {
    fprintf( stdout , "[SMEAR] All directional SU(%d) smearing\n" , NC ) ;
  }
#ifdef TOP_VALUE
  fprintf( stdout , "[SMEAR] Iterating a search for the topological"
	   " charge commencing after %d iterations\n" , TOP_VALUE ) ;
#endif
#ifdef CLOVER_IMPROVE
  fprintf( stdout , "[FIELD] O(a^4) Clover Term being used ... \n" ) ;
  #ifndef NK5
  fprintf( stdout , "[FIELD] k5 value :: %f \n" , k5 ) ; 
  #endif
#else
  fprintf( stdout , "[FIELD] O(a^2) Clover Term being used ... \n" ) ;
#endif
  // rectangle improvement is NOT implemented for hypercubic smearing ...
#ifdef IMPROVED_SMEARING
  #ifdef SYMANZIK
  fprintf( stdout , "[SMEAR] SYMANZIK Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined IWASAKI
  fprintf( stdout , "[SMEAR] IWASAKI Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined DBW2
  fprintf( stdout , "[SMEAR] DBW2 Over-improvement factor :: %f \n" , epsilon ) ;
  #elif defined SYMANZIK_ONE_LOOP
  fprintf( stdout , "[SMEAR] SYMANZIK ONE LOOP Over-improvement factor :: %f \n" , 
	   epsilon ) ;
  #else
  fprintf( stdout , "[SMEAR] Rectangle coefficients ( %f , %f ) :: Over improvement %f\n" ,
	   IWA_WEIGHT1 , IWA_WEIGHT2 , epsilon ) ;
  #endif
#endif
  fprintf( stdout , "[SMEAR] With a MAXIMUM of %zu iterations \n\n" , SMINFO.smiters ) ;
  switch( SMINFO.type ) {
  case SM_APE : case SM_HYP :
#ifdef N_APE
    fprintf( stdout , "[SMEAR] APE links (n-APE det-rescaled projection)\n" ) ; 
#else
    fprintf( stdout , "[SMEAR] APE links (Cabbibo-Marinari updates) \n" ) ; 
#endif
    break ;
  case SM_STOUT : case SM_HEX : case SM_WFLOW_STOUT : case SM_ZFLOW_STOUT :
  case SM_ADAPTWFLOW_STOUT : case SM_ADAPTZFLOW_STOUT :
    fprintf( stdout , "[SMEAR] STOUT links \n" ) ; 
    break ;
  case SM_LOG : case SM_HYL : case SM_WFLOW_LOG : case SM_ADAPTWFLOW_LOG :
    fprintf( stdout , "[SMEAR] LOG links \n" ) ; 
    break ;
  default : break ;
  }
  int meminfo = 0 ;
  // The original decision for the smearing methods
  const smearing_types GENTYPE = (smearing_types)(( SMINFO.type - 1 ) % 3 + 1 );  
  switch( SMINFO.type ) {
  case SM_ADAPTZFLOW_STOUT :
    fprintf( stdout , "[ZFLOW] Adaptive RK3-Zeuthem flow STOUT\n" ) ;
    set_wflow_force( WFLOW_FORCE_ZEUTHEN ) ;
    flow_adaptive_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_STOUT  ) ;
    set_wflow_force( WFLOW_FORCE_STANDARD ) ;
    break ;
  case SM_ZFLOW_STOUT :
    fprintf( stdout , "[ZFLOW] RK3-Zeuthem flow STOUT\n" ) ;
    set_wflow_force( WFLOW_FORCE_ZEUTHEN ) ;
    flow_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_STOUT , GLU_FALSE ) ;
    set_wflow_force( WFLOW_FORCE_STANDARD ) ;
    break ;
  case  SM_ADAPTWFLOW_LOG :
    fprintf( stdout , "[WFLOW] RK3-Wilson flow LOG\n" ) ;
    flow_adaptive_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_LOG ) ;
    break ;
  case  SM_ADAPTWFLOW_STOUT :
    fprintf( stdout , "[WFLOW] RK3-Wilson flow STOUT\n" ) ;
    flow_adaptive_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_STOUT ) ;
    break ;
  case SM_WFLOW_LOG :
    meminfo = have_memory_wf( SMINFO ) ;
    if( meminfo == GLU_FAILURE ) { return GLU_FAILURE ; }
    switch( meminfo ){
    case FAST :
      flow_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_LOG , GLU_FALSE ) ; break ;
    case SLOW :
      flow_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_LOG , GLU_TRUE ) ; break ;
    }
    break ;
  case SM_WFLOW_STOUT :
    switch( meminfo ){
    case FAST :
      flow_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_STOUT , GLU_FALSE ) ; break ;
    case SLOW :
      flow_RK3( lat , SMINFO.smiters , GLU_FORWARD , SM_STOUT , GLU_TRUE ) ; break ;
    }
    break ;
  case SM_APE : case SM_STOUT : case SM_LOG : 
    fprintf( stdout , "Smearing Alpha(s) used:\n" ) ;
    fprintf( stdout , "             (alpha) %f \n" , 
	     Latt.sm_alpha[0]/(2.*(ND-1)) ) ; 
    if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
      smear3D( lat , SMINFO.smiters , GENTYPE ) ;
    } else {
      smear4D( lat , SMINFO.smiters , GENTYPE ) ;
    }
    break ;
  case SM_HYP : case SM_HEX : case SM_HYL : 
    fprintf( stdout , "[SMEAR] (Hypercubic-blocking) Smearing Alpha(s) used:\n" ) ;
    for( size_t i = 0 ; i < ND-1 ; i++ ) {
      fprintf( stdout , "             (alpha%zu) %f\n" , i+1 , 
	       Latt.sm_alpha[i]/( ( ND-i-1 ) * ( ND-2 ) ) ) ;
    }
    meminfo = have_memory_hyp( SMINFO ) ;
    #if (ND!=4)
    HYsmearND( lat , SMINFO.smiters , GENTYPE , SMINFO.dir ) ;
    #else
    if( SMINFO.dir == SPATIAL_LINKS_ONLY ) {
      HYPSLsmear3D( lat , SMINFO.smiters , GENTYPE ) ; 
      break ;
    } else {
      switch( meminfo ) {
      case FAST :
	HYPSLsmear4D_expensive( lat , SMINFO.smiters , GENTYPE ) ;
	break ;
      case MODERATE :
      case SLOW :
	HYsmearND( lat , SMINFO.smiters , GENTYPE , SMINFO.dir ) ;
	break ;
      }
    }
    #endif
    break ;
  default : fprintf( stdout , "[Smear] No smearing\n" ) ;
  }
  return GLU_SUCCESS ;
}

// the wrapper that decides the routine 5to be called ...
int
SM_wrap_struct( struct site *__restrict lat ,
		const struct sm_info SMINFO )
{
  if( SMINFO.smiters == 0 ) { return GLU_SUCCESS ; }
  if( SMINFO.type == SM_NOSMEARING ) { return GLU_SUCCESS ; }
  start_timer( ) ;
  const int FLAG = hyp_chooser( lat , SMINFO ) ;
  print_time( ) ;
  return FLAG ;
}
