/*
Copyright 2013-2025 Renwick James Hudspith

    This file (wflowfuncs.c) is part of GLU.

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
   @file wflowfuncs.c
   @brief helper functions for the wilson flow
 */
#include "Mainfile.h"

#include "clover.h"      // compute_Gmumu_th
#include "GLU_splines.h" // spline evaluations
#include "plaqs_links.h" // clover discretisation
#include "projectors.h"  // stout projection
#include "staples.h"     // computes staples

// must agree with Headers/wflowfuncs.h (not included here, its older
// prototypes of evaluate_scale and scaleset differ from this file)
#ifndef WFLOW_MAX_SCALES
  #define WFLOW_MAX_SCALES (32)
#endif

// controls for the wilson flow these get externed!
const double W0_STOP = 0.1125*(NCNC-1)/(double)NC ; // BMW's choice for the W_0 parameter
const double T0_STOP = 0.1125*(NCNC-1)/(double)NC ; // Martin Luescher's choice for the t_0 scale

// the values of t^2<E> (t_0) and t d/dt t^2<E> (w_0) at which the scales are
// determined, set from the input file (T0_SCALES and W0_SCALES), both
// default to the single value T0_STOP (W0_STOP), which is 0.3 for SU(3)
static double T0S[ WFLOW_MAX_SCALES ] , W0S[ WFLOW_MAX_SCALES ] ;
static size_t NT0S = 0 , NW0S = 0 ;

// set the scale lists, nt0 or nw0 of zero gives the default
void
set_wflow_scales( const double *t0s , const size_t nt0 ,
		  const double *w0s , const size_t nw0 )
{
  size_t i ;
  NT0S = nt0 < WFLOW_MAX_SCALES ? nt0 : WFLOW_MAX_SCALES ;
  for( i = 0 ; i < NT0S ; i++ ) { T0S[i] = t0s[i] ; }
  NW0S = nw0 < WFLOW_MAX_SCALES ? nw0 : WFLOW_MAX_SCALES ;
  for( i = 0 ; i < NW0S ; i++ ) { W0S[i] = w0s[i] ; }
  return ;
}

// the list of t_0 reference values and its length
const double *
wflow_t0s( size_t *n )
{
  if( NT0S == 0 ) { T0S[0] = T0_STOP ; *n = 1 ; return T0S ; }
  *n = NT0S ;
  return T0S ;
}

// the list of w_0 reference values and its length
const double *
wflow_w0s( size_t *n )
{
  if( NW0S == 0 ) { W0S[0] = W0_STOP ; *n = 1 ; return W0S ; }
  *n = NW0S ;
  return W0S ;
}

// largest value in a list
static double
list_max( const double *l , const size_t n )
{
  double m = l[0] ;
  size_t i ;
  for( i = 1 ; i < n ; i++ ) { if( l[i] > m ) m = l[i] ; }
  return m ;
}

// keep flowing until w(t) is wfac times past the largest w_0 value and
// t^2<E> is past the largest t_0 value (with a little room for the fit)
GLU_bool
wflow_keep_going( const double wapprox ,
		  const double flow ,
		  const double wfac )
{
  size_t nt , nw ;
  const double tmax = list_max( wflow_t0s( &nt ) , nt ) ;
  const double wmax = list_max( wflow_w0s( &nw ) , nw ) ;
  return ( wapprox < wmax*wfac || flow < tmax*1.05 ) ? GLU_TRUE : GLU_FALSE ;
}

// print the scale lists
void
print_wflow_scales( const char *tag )
{
  size_t n , i ;
  const double *t0s = wflow_t0s( &n ) ;
  fprintf( stdout , "[%s] performing %zu t0-scale measurement(s) at : " , tag , n ) ;
  for( i = 0 ; i < n ; i++ ) { fprintf( stdout , "%g " , t0s[i] ) ; }
  const double *w0s = wflow_w0s( &n ) ;
  fprintf( stdout , "\n[%s] performing %zu w0-scale measurement(s) at : " , tag , n ) ;
  for( i = 0 ; i < n ; i++ ) { fprintf( stdout , "%g " , w0s[i] ) ; }
  fprintf( stdout , "\n" ) ;
  return ;
}

// which force the flow routines integrate, standard or Zeuthen
static wflow_force FLOW_FORCE = WFLOW_FORCE_STANDARD ;

// set the flow force
void
set_wflow_force( const wflow_force force )
{
  FLOW_FORCE = force ;
}

// get the flow force
wflow_force
get_wflow_force( void )
{
  return FLOW_FORCE ;
}

// output tag for the flow measurements so that they are grep-able
const char *
wflow_force_tag( const wflow_force force )
{
  return ( force == WFLOW_FORCE_ZEUTHEN ) ? "ZFLOW" : "WFLOW" ;
}

// output tag of the currently set flow force
const char *
wflow_tag( void )
{
  return wflow_force_tag( FLOW_FORCE ) ;
}

// shortening function needs to be out of alphabetical order because
// it is called by flow directions
static inline void
make_short_log( GLU_complex short_staple[ HERMSIZE ] , 
		const GLU_complex staple[ NCNC ] )
{
#if NC == 3
  short_staple[0] = staple[ 0 ] ;
  short_staple[1] = staple[ 1 ] ;
  short_staple[2] = staple[ 2 ] ;
  short_staple[3] = staple[ 4 ] ;
  short_staple[4] = staple[ 5 ] ;
#elif NC == 2
  short_staple[0] = staple[ 0 ] ;
  short_staple[1] = staple[ 1 ] ;
#else
  size_t i, j , idx = 0 ;
  for( i = 0 ; i < NC-1 ; i++ ) {
    for( j = i ; j < NC ; j++ ) {
      short_staple[ idx ] = staple[ j + i*NC ] ;
      idx ++ ;
    }
  }
#endif
  return ;
}

// accumulate the Z-matrix 
static inline void
set_zmatrix( struct s_site *__restrict Z ,
	     const GLU_complex short_staple[ HERMSIZE ] ,
	     const double multiplier ,
	     const size_t i ,
	     const size_t mu ) 
{
#if NC == 3
  Z[i].O[mu][0] += multiplier * creal( short_staple[0] ) +\
    I * multiplier * creal( short_staple[3] ) ;
  Z[i].O[mu][1] += multiplier * short_staple[1] ;
  Z[i].O[mu][2] += multiplier * short_staple[2] ;
  Z[i].O[mu][3] += multiplier * short_staple[4] ;
#elif NC == 2
  Z[i].O[mu][0] += multiplier * creal( short_staple[0] ) ;
  Z[i].O[mu][1] += multiplier * short_staple[1] ;
#else
  size_t elements ;
  for( elements = 0 ; elements < TRUE_HERM ; elements++ ) {
    Z[i].O[mu][ elements ] += multiplier * short_staple[elements] ;
  }
#endif
}

// wilson flow in all ND directions ...
static void
flow_directions( struct s_site *__restrict lat2 ,
		 struct s_site *__restrict Z ,
		 const struct site *__restrict lat ,
		 const double multiplier ,
		 const double delta_t ,
		 const size_t i ,
		 const size_t it ,
		 const size_t mu ,
		 const smearing_types SM_TYPE ,
		 void (*project)( GLU_complex log[ NCNC ] , 
				  GLU_complex *__restrict staple , 
				  const GLU_complex link[ NCNC ] , 
				  const double smear_alpha ) )
{
  GLU_complex staple[ NCNC ] GLUalign = {} , temp[ NCNC ] GLUalign ;
  GLU_complex short_staple[ HERMSIZE ] GLUalign ; // does not need to be inited
  // first element
  #ifdef IMPROVED_SMEARING
  all_staples_improve( staple , lat , it , mu , ND , SM_TYPE ) ;
  #else
  all_staples( staple , lat , it , mu , ND , SM_TYPE ) ;
  #endif
  // default to STOUT ...
  switch( SM_TYPE ) {
  case SM_LOG :
    make_short_log( short_staple , staple ) ;
    break ;
  default :
    multab_dag( temp , staple , lat[it].O[mu] ) ; 
    Hermitian_proj_short( short_staple , temp ) ;
    break ;
  }
  // poke back into the accumulated Z-matrix
  set_zmatrix( Z , short_staple , multiplier , it , mu ) ;
  // perform the stout projection on the hermitian-shortened links
  project( lat2[i].O[mu] , Z[it].O[mu] , lat[it].O[mu] , delta_t ) ; 
  return ;
}

// memory-expensive runge-kutta step
static void
RK3step( struct wflow_temps WF ,
	 struct site *__restrict lat ,
	 const double multiplier , 
	 const double delta_t ,
	 const smearing_types SM_TYPE ,
	 void (*project)( GLU_complex log[ NCNC ] , 
			  GLU_complex *__restrict staple , 
			  const GLU_complex link[ NCNC ] , 
			  const double smear_alpha ) )
{
  size_t i , mu ;
#pragma omp for private(i) collapse(2) SCHED 
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      GLU_complex staple[ NCNC ] GLUalign = {} , temp[ NCNC ] GLUalign = {} ;
      GLU_complex short_staple[ HERMSIZE ] GLUalign = {} ;
      switch( SM_TYPE ) {
      case SM_LOG :
        #ifdef IMPROVED_SMEARING
	all_staples_improve( staple , lat , i , mu , ND , SM_TYPE ) ;
        #else
	all_staples( staple , lat , i , mu , ND , SM_TYPE ) ;
        #endif
	// log smearing just requires an set the log
	make_short_log( short_staple , staple ) ;
	set_zmatrix( WF.Z , short_staple , multiplier , i , mu ) ;
	project( WF.lat2[i].O[mu] , WF.Z[i].O[mu] , lat[i].O[mu] , delta_t ) ; 
	break ;
      default :
        #ifdef IMPROVED_SMEARING
	all_staples_improve( staple , lat , i , mu , ND , SM_TYPE ) ;
        #else
	all_staples( staple , lat , i , mu , ND , SM_TYPE ) ;
        #endif
	// hermitian projection
	multab_dag( temp , staple , lat[i].O[mu] ) ; 
	Hermitian_proj_short( short_staple , temp ) ;
	set_zmatrix( WF.Z , short_staple , multiplier , i , mu ) ;
	project( WF.lat2[i].O[mu] , WF.Z[i].O[mu] , lat[i].O[mu] , delta_t ) ;
	break ;
      }
    }
  }
  // copy into lat
#pragma omp for private(i) collapse(2)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      equiv( lat[i].O[mu] , WF.lat2[i].O[mu] ) ;
    }
  }
  return ;
}

// full NCxNC traceless hermitian matrix -i/2( M - M^dagger ) - trace
// in the same convention as Hermitian_proj_short()
static void
Hermitian_proj_full( GLU_complex H[ NCNC ] ,
		     const GLU_complex M[ NCNC ] )
{
  size_t a , b ;
  double tr = 0.0 ;
  for( a = 0 ; a < NC ; a++ ) {
    tr += cimag( M[ a*(NC+1) ] ) ;
  }
  tr /= (double)NC ;
  for( a = 0 ; a < NC ; a++ ) {
    H[ a*(NC+1) ] = cimag( M[ a*(NC+1) ] ) - tr ;
    for( b = a+1 ; b < NC ; b++ ) {
      H[ b + a*NC ] = -I * 0.5 * ( M[ b + a*NC ] - conj( M[ a + b*NC ] ) ) ;
      H[ a + b*NC ] = conj( H[ b + a*NC ] ) ;
    }
  }
  return ;
}

#ifdef ZEUTHEN_STAPLE_CACHE
#ifndef LWSCHED
  #define LWSCHED schedule(static)
#endif

// LW (c0 = 5/3 , c1 = -1/12) staple sum for every link, written into WF.F
//
// For the mu-links and each nu != mu the 1x1 staples
//   S+(y) = U_nu(y) U_mu(y+nu) U_nu(y+mu)^+
//   S-(y) = U_nu(y-nu)^+ U_mu(y-nu) U_nu(y-nu+mu)
// are computed once and stored, then all six 2x1 rectangles of the link
// (x,mu) in the (mu,nu) plane are built out of them
//   long in mu  :: P(x) U_mu(x+mu)^+ + U_mu(x-mu)^+ P(x-mu) ,
//                  P(y) = S+(y) S+(y+mu) + S-(y) S-(y+mu)
//   long in nu  :: U_nu(x) S+(x+nu) U_nu(x+mu)^+ + U_nu(x-nu)^+ S-(x-nu) U_nu(x+mu-nu)
// which is 12 multiplies per link and plane instead of the 28 of
// all_staples_LW(). The three nu != mu are done together so each direction
// mu needs only three sweeps over the lattice. Equal to all_staples_LW() up
// to rounding. WF.S holds S+,S-,P for the three nu (9 matrices per site)
static void
LW_staple_field( struct wflow_temps WF ,
		 const struct site *__restrict lat )
{
  const double c0 = 5.0/3.0 , c1 = -1.0/12.0 ;
  size_t i , mu ;
  for( mu = 0 ; mu < ND ; mu++ ) {
    size_t nus[ ND-1 ] , j , nn = 0 ;
    for( j = 0 ; j < ND ; j++ ) { if( j != mu ) nus[ nn++ ] = j ; }
    // 1x1 staples S+ -> S[3j] and S- -> S[3j+1]
#pragma omp for private(i) LWSCHED
    for( i = 0 ; i < LVOLUME ; i++ ) {
      const size_t ypm = lat[i].neighbor[mu] ;
      size_t j ;
      for( j = 0 ; j < ND-1 ; j++ ) {
	const size_t nu = nus[j] ;
	const size_t ypn = lat[i].neighbor[nu] ;
	const size_t ymn = lat[i].back[nu] ;
	const size_t ymnpm = lat[ymn].neighbor[mu] ;
	multabcdag_suNC( WF.S[i].O[3*j] , lat[i].O[nu] , lat[ypn].O[mu] , lat[ypm].O[nu] ) ;
	multadagbc_suNC( WF.S[i].O[3*j+1] , lat[ymn].O[nu] , lat[ymn].O[mu] , lat[ymnpm].O[nu] ) ;
      }
    }
    // P(y) = S+(y) S+(y+mu) + S-(y) S-(y+mu) -> S[3j+2]
#pragma omp for private(i) LWSCHED
    for( i = 0 ; i < LVOLUME ; i++ ) {
      GLU_complex a[ NCNC ] GLUalign ;
      const size_t ypm = lat[i].neighbor[mu] ;
      size_t j ;
      for( j = 0 ; j < ND-1 ; j++ ) {
	multab_suNC( WF.S[i].O[3*j+2] , WF.S[i].O[3*j] , WF.S[ypm].O[3*j] ) ;
	multab_suNC( a , WF.S[i].O[3*j+1] , WF.S[ypm].O[3*j+1] ) ;
	a_plus_b( WF.S[i].O[3*j+2] , a ) ;
      }
    }
    // c0 * plaquettes + c1 * rectangles for the mu-link staple
#pragma omp for private(i) LWSCHED
    for( i = 0 ; i < LVOLUME ; i++ ) {
      GLU_complex a[ NCNC ] GLUalign , b[ NCNC ] GLUalign , rect[ NCNC ] GLUalign ;
      const size_t xpm = lat[i].neighbor[mu] ;
      const size_t xmm = lat[i].back[mu] ;
      size_t j , k ;
      zero_mat( WF.F[i].O[mu] ) ;
      for( j = 0 ; j < ND-1 ; j++ ) {
	const size_t nu = nus[j] ;
	const size_t xpn = lat[i].neighbor[nu] ;
	const size_t xmn = lat[i].back[nu] ;
	const size_t xpmmn = lat[xmn].neighbor[mu] ;
	// long in mu, forwards and backwards
	multab_dag( rect , WF.S[i].O[3*j+2] , lat[xpm].O[mu] ) ;
	multabdag( a , lat[xmm].O[mu] , WF.S[xmm].O[3*j+2] ) ;
	a_plus_b( rect , a ) ;
	// long in nu, up and down
	multab_suNC( a , lat[i].O[nu] , WF.S[xpn].O[3*j] ) ;
	multab_dag_suNC( b , a , lat[xpm].O[nu] ) ;
	a_plus_b( rect , b ) ;
	multabdag_suNC( a , lat[xmn].O[nu] , WF.S[xmn].O[3*j+1] ) ;
	multab_suNC( b , a , lat[xpmmn].O[nu] ) ;
	a_plus_b( rect , b ) ;
	for( k = 0 ; k < NCNC ; k++ ) {
	  WF.F[i].O[mu][k] += c0 * ( WF.S[i].O[3*j][k] + WF.S[i].O[3*j+1][k] ) + c1 * rect[k] ;
	}
      }
    }
  }
  return ;
}
#endif

// Zeuthen flow RK3 step, eq. (5)/(6) of the notes and arXiv:1508.05552
//
// F^{ZTH}_mu(x) = 5/6 F^{LW}_mu(x) 
//                 + 1/12 U_mu(x-mu)^dagger F^{LW}_mu(x-mu) U_mu(x-mu)
//                 + 1/12 U_mu(x) F^{LW}_mu(x+mu) U_mu(x)^dagger
//
// the force is a non-local combination of the LW force, so we need the LW
// force everywhere before forming the Zeuthen one -> stored in WF.F
// periodic boundary conditions are assumed
static void
RK3step_zeuthen( struct wflow_temps WF ,
		 struct site *__restrict lat ,
		 const double multiplier , 
		 const double delta_t ,
		 void (*project)( GLU_complex log[ NCNC ] , 
				  GLU_complex *__restrict staple , 
				  const GLU_complex link[ NCNC ] , 
				  const double smear_alpha ) )
{
  size_t i , mu ;
  // LW force F^{LW}_mu(x) as a traceless Hermitian NCxNC matrix
#ifndef ZEUTHEN_STAPLE_CACHE
  // per-link LW staple, reads only the gauge field. By default the factored
  // form (61 multiplies per link), -DZEUTHEN_STAPLE_DIRECT gives the plain
  // sum of all paths (84 multiplies)
#pragma omp for private(i) collapse(2) SCHED 
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      GLU_complex staple[ NCNC ] GLUalign , temp[ NCNC ] GLUalign ;
      #ifdef ZEUTHEN_STAPLE_DIRECT
      all_staples_LW( staple , lat , i , mu , ND ) ;
      #else
      all_staples_LW_fact( staple , lat , i , mu , ND ) ;
      #endif
      multab_dag( temp , staple , lat[i].O[mu] ) ; 
      Hermitian_proj_full( WF.F[i].O[mu] , temp ) ;
    }
  }
#else
  LW_staple_field( WF , lat ) ;
#pragma omp for private(i) collapse(2) SCHED 
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      GLU_complex temp[ NCNC ] GLUalign ;
      multab_dag( temp , WF.F[i].O[mu] , lat[i].O[mu] ) ; 
      Hermitian_proj_full( WF.F[i].O[mu] , temp ) ;
    }
  }
#endif
  // form the Zeuthen force, accumulate into Z and step the links
#pragma omp for private(i) collapse(2) SCHED 
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      GLU_complex G[ NCNC ] GLUalign , a[ NCNC ] GLUalign , b[ NCNC ] GLUalign ;
      GLU_complex short_staple[ HERMSIZE ] GLUalign ;
      const size_t fwd = lat[i].neighbor[mu] ;
      const size_t bck = lat[i].back[mu] ;
      size_t k ;
      // U_mu(x) F_mu(x+mu) U_mu(x)^dagger
      multab( a , lat[i].O[mu] , WF.F[fwd].O[mu] ) ;
      multab_dag( G , a , lat[i].O[mu] ) ;
      // U_mu(x-mu)^dagger F_mu(x-mu) U_mu(x-mu)
      multabdag( a , lat[bck].O[mu] , WF.F[bck].O[mu] ) ;
      multab( b , a , lat[bck].O[mu] ) ;
      for( k = 0 ; k < NCNC ; k++ ) {
	G[k] = ( 5.0/6.0 ) * WF.F[i].O[mu][k] + ( 1.0/12.0 ) * ( G[k] + b[k] ) ;
      }
      make_short_log( short_staple , G ) ;
      set_zmatrix( WF.Z , short_staple , multiplier , i , mu ) ;
      project( WF.lat2[i].O[mu] , WF.Z[i].O[mu] , lat[i].O[mu] , delta_t ) ;
    }
  }
  // copy into lat
#pragma omp for private(i) collapse(2)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      equiv( lat[i].O[mu] , WF.lat2[i].O[mu] ) ;
    }
  }
  return ;
}

// computes one of the RK steps, doesn't matter which one
static void
RK3step_memcheap( struct wflow_temps WF ,
		  struct site *__restrict lat ,
		  const double multiplier ,
		  const double step ,
		  const smearing_types SM_TYPE ,
		  void (*project)( GLU_complex log[ NCNC ] , 
				   GLU_complex *__restrict staple , 
				   const GLU_complex link[ NCNC ] , 
				   const double smear_alpha ) )
{
  size_t i ;
#ifdef IMPROVED_SMEARING
  const size_t back = lat[ lat[0].back[ ND-1 ] ].back[ ND-1 ] ;
#else
  const size_t back = lat[0].back[ ND - 1 ] ;
#endif
  // split volume - wise
  #pragma omp for private(i) SCHED
  #ifdef IMPROVED_SMEARING
  for( i = 0 ; i < 2*LCU ; i++ ) {
  #else
  for( i = 0 ; i < LCU ; i++ ) {
  #endif
    const size_t bck = back + i ;
    size_t mu ;
    for( mu = 0 ; mu < ND ; mu++ ) {
      flow_directions( WF.lat4 , WF.Z , lat , multiplier , 
		       step , i , bck , mu , SM_TYPE , project ) ; 
    }
  }
  size_t t ;
  #ifdef IMPROVED_SMEARING
  for( t = 0 ; t < Latt.dims[ ND - 1 ] - 2 ; t++ ) {
  #else
  for( t = 0 ; t < Latt.dims[ ND - 1 ] - 1 ; t++ ) {
  #endif
    const size_t slice = LCU * t ;
    // perform the wilson flow for a point on the slice
    #pragma omp for private(i) SCHED
    for( i = 0 ; i < LCU ; i++ ) {
      const size_t it = slice + i ;
      size_t mu ;
      for( mu = 0 ; mu < ND ; mu++ ) {
	flow_directions( WF.lat2 , WF.Z , lat , multiplier , 
			 step , i , it , mu , SM_TYPE , project ) ;
      }
    }
    // swap over the temporary lattice fields
#ifdef IMPROVED_SMEARING
    const size_t bck = lat[ lat[ slice ].back[ ND-1 ] ].back[ ND-1 ] ;
#else
    const size_t bck = lat[ slice ].back[ ND -1 ] ;
#endif
#pragma omp for private(i)
    for( i = 0 ; i < LCU ; i++ ) {
      //put temp into the previous time-slice
      register size_t mu ;
      for( mu = 0 ; mu < ND ; mu++ ) {
        #ifdef IMPROVED_SMEARING
	if( t > 1 ) { 
	  register const size_t back = bck + i ;
	  equiv( lat[back].O[mu] , WF.lat3[i].O[mu] ) ;
	}
	// put the evaluation two time slices before into the front half of lat3
	// and the evaluation one time slice before into the lower half
	equiv( WF.lat3[i].O[mu] , WF.lat3[i+LCU].O[mu] ) ;
	equiv( WF.lat3[i+LCU].O[mu] , WF.lat2[i].O[mu] ) ;
        #else
	if( t != 0 ) { 
	  register const size_t back = bck + i ;
	  equiv( lat[back].O[mu] , WF.lat3[i].O[mu] ) ;
	}
	//make temporary lat3 lat2 again and repeat
	equiv( WF.lat3[i].O[mu] , WF.lat2[i].O[mu] ) ;
        #endif
      }
      //
    }
  }
  // put the last couple back in ....
  const size_t slice = LCU * t ;
  const size_t behind = lat[ slice ].back[ ND - 1 ] ;
#ifdef IMPROVED_SMEARING
  const size_t behind2 = lat[ behind ].back[ ND-1 ] ;
#endif
#pragma omp for private(i)
  for( i = 0 ; i < LCU ; i++ ) {
    register const size_t back = behind + i ;
    register const size_t it = slice + i ; 
    register size_t mu ;
    for( mu = 0 ; mu < ND ; mu++ ) {
      #ifdef IMPROVED_SMEARING
      equiv( lat[behind2+i].O[mu] , WF.lat3[i].O[mu] ) ; 
      equiv( lat[back].O[mu]      , WF.lat3[i+LCU].O[mu] ) ; 
      equiv( lat[it].O[mu]        , WF.lat4[i].O[mu] ) ; 
      equiv( lat[it+LCU].O[mu]    , WF.lat4[i+LCU].O[mu] ) ; 
      #else
      equiv( lat[back].O[mu] , WF.lat3[i].O[mu] ) ; 
      equiv( lat[it].O[mu]   , WF.lat4[i].O[mu] ) ; 
      #endif
    }
  }
  return ;
}

// evaluate the flow using splines, evaluate a a particular scale
static double
evaluate_scale( double *der , 
		const double *x ,
		const double *meas ,
		const size_t Nmeas ,
		const double scale )
{
  // compute spline for observable meas, x must be sorted smallest to largest
  size_t i , change_up = 0 ;
  for( i = 0 ; i < Nmeas ; i++ ) {
    spline_derivative( der , x , meas , Nmeas ) ;
    // W_0 scale
    if( i > 0 && ( meas[ i ] > scale ) && ( meas[ i - 1 ] < scale ) ) {
      change_up = i ;
    }
    #ifdef verbose
    fprintf( stdout , "%g %g \n" , x[ i ] , meas[ i ] ) ;
    #endif
  }
  #ifdef verbose
  // print out the spline evaluation?
  if( Nmeas > 0 ) {
    double t = 0.0 ;
    for( t = 0.0 ; t < x[ Nmeas - 1 ] ; t+= 0.005 ) {
      fprintf( stdout , "[spline] %g %g \n" , t , 
	       cubic_eval( x , meas , der , t , Nmeas ) ) ;
    }
  }
  #endif
  // evaluate at "scale" error flag is -1
  return solve_spline( x , meas , der , scale , change_up ) ;
}

// allocate WF temporaries
int
allocate_WF( struct wflow_temps *WF ,
	     const GLU_bool memcheap ,
	     const GLU_bool adaptive )
{
  WF->lat2 = NULL ; WF->lat3 = NULL ; WF->lat4 = NULL ; WF->Z = NULL ;
  WF->F = NULL ; WF->lat_two = NULL ; WF->red = NULL ;
#ifdef ZEUTHEN_STAPLE_CACHE
  WF->S = NULL ;
#endif
  // the temporaries integrate whichever force is currently set
  WF->force = FLOW_FORCE ;
  int FLAG = GLU_SUCCESS ;
  // the Zeuthen flow needs the full LW force field and the full-volume temps
  if( FLOW_FORCE == WFLOW_FORCE_ZEUTHEN ) {
    if( memcheap == GLU_TRUE ) {
      fprintf( stderr , "[ZFLOW] Zeuthen flow requires the full-volume "
	       "(non memory-cheap) temporaries\n" ) ;
      return GLU_FAILURE ;
    }
    if( ( WF->F = allocate_s_site( LVOLUME , ND , NCNC ) ) == NULL
#ifdef ZEUTHEN_STAPLE_CACHE
	|| ( WF->S = allocate_s_site( LVOLUME , 3*(ND-1) , NCNC ) ) == NULL
#endif
	) {
      fprintf( stderr , "[ZFLOW] Zeuthen force allocation failure \n" ) ;
      FLAG = GLU_FAILURE ;
    }
  }
  if( adaptive == GLU_TRUE ) {
    if( ( WF->lat_two = allocate_lat( ) ) == NULL ) {
      fprintf( stderr , "[WFLOW] adaptive allocation failure \n" ) ;
      FLAG = GLU_FAILURE ;
    }
  }
  if( memcheap == GLU_TRUE ) {
    if( ( WF->lat2 = allocate_s_site( LCU , ND , NCNC ) ) == NULL ||
	( WF->Z    = allocate_s_site( LVOLUME , ND , TRUE_HERM ) ) == NULL ||
        #ifdef IMPROVED_SMEARING
	( WF->lat3 = allocate_s_site( 2*LCU , ND , NCNC ) ) == NULL ||
	( WF->lat4 = allocate_s_site( 2*LCU , ND , NCNC ) ) == NULL ||
        #else
	( WF->lat3 = allocate_s_site( LCU , ND , NCNC ) ) == NULL ||
	( WF->lat4 = allocate_s_site( LCU , ND , NCNC ) ) == NULL ||
        #endif
	( WF->red = malloc( CLINE*Latt.Nthreads*sizeof(double)) ) == NULL ) {
      fprintf( stderr , "[WFLOW] allocation failure \n" ) ;
      FLAG = GLU_FAILURE ;
    }
  } else {
    if( ( WF->lat2 = allocate_s_site( LVOLUME , ND , NCNC ) ) == NULL ||
	( WF->Z    = allocate_s_site( LVOLUME , ND , TRUE_HERM ) ) == NULL ||
	( WF->red  = malloc( CLINE*Latt.Nthreads*sizeof(double)) ) == NULL ) {
      fprintf( stderr , "[WFLOW] temporary field allocation failure\n" ) ;
      FLAG = GLU_FAILURE ;
    }
  }
  return FLAG ;
}

// free the WF temporaries
void
free_WF( struct wflow_temps *WF ,
         const GLU_bool memcheap ,
	 const GLU_bool adaptive )
{
  if( adaptive == GLU_TRUE ) {
    free_lat( WF->lat_two ) ;
  }
  if( WF -> F != NULL ) {
    free_s_site( WF->F , LVOLUME , ND ) ;
    WF -> F = NULL ;
  }
#ifdef ZEUTHEN_STAPLE_CACHE
  if( WF -> S != NULL ) {
    free_s_site( WF->S , LVOLUME , 3*(ND-1) ) ;
    WF -> S = NULL ;
  }
#endif
  if( WF -> red != NULL ) {
    free( WF->red ) ;
  }
  if( memcheap == GLU_TRUE ) {
    // free our fields
    free_s_site( WF->Z , LVOLUME , ND ) ;
#ifdef IMPROVED_SMEARING
    free_s_site( WF->lat2 , 2*LCU , ND ) ;
    free_s_site( WF->lat3 , 2*LCU , ND ) ;
    free_s_site( WF->lat4 , 2*LCU , ND ) ;
#else
    free_s_site( WF->lat2 , LCU , ND ) ;
    free_s_site( WF->lat3 , LCU , ND ) ;
    free_s_site( WF->lat4 , LCU , ND ) ;
#endif
  } else {
    // free our fields
    free_s_site( WF->lat2 , LVOLUME , ND ) ;
    free_s_site( WF->Z , LVOLUME , ND ) ;
  }
  return ;
}

// print out the general flow measurements
void
print_flow( const struct wfmeas *curr ,
	    const double err ,
	    const double delta_t ,
	    const wflow_force force )
{
  if( delta_t < 0 ) {
    fprintf( stdout , "[%s-TSTOP] {err} %1.3e {t} %f {dt} %g " ,
	     wflow_force_tag( force ) , err , curr -> time , delta_t ) ;
  } else {
    fprintf( stdout , "[%s] {err} %1.3e {t} %f {dt} %g " ,
	     wflow_force_tag( force ) , err , curr -> time , delta_t ) ;
  }
  fprintf( stdout , "{p} %g {q} %g {Gt} %g {GtP} %g\n" ,
	   curr -> avplaq , curr -> qtop , curr -> Gt ,
	   curr->time*curr->time*32*(1-curr -> avplaq) 
	   ) ;
  return ;
}

// print out the general beginning information
void
print_GG_info( void ) 
{
  const char *tag = wflow_tag() ;
  if( FLOW_FORCE == WFLOW_FORCE_ZEUTHEN ) {
    fprintf( stdout , "[%s] Zeuthen flow :: LW force with the "
	     "( 1 + a^2/12 D*_mu D_mu ) correction\n" , tag ) ;
  }
  fprintf( stdout , "[%s] Taking ({W},{GG} and {Qtop}) measurements"
	   "from t >= %g \n" , tag , (double)WFLOW_MEAS_START ) ;
#ifndef WFLOW_TIME_ONLY
  {
    size_t nt , nw , i ;
    const double *t0s = wflow_t0s( &nt ) , *w0s = wflow_w0s( &nw ) ;
    fprintf( stdout , "[%s] fine measurements at t_0 >= " , tag ) ;
    for( i = 0 ; i < nt ; i++ ) { fprintf( stdout , "%g " , t0s[i] ) ; }
    fprintf( stdout , "\n[%s] fine measurements at w_0 >= " , tag ) ;
    for( i = 0 ; i < nw ; i++ ) { fprintf( stdout , "%g " , w0s[i] ) ; }
    fprintf( stdout , "\n" ) ;
  }
#endif
  fprintf( stdout , "[%s] Stopping flow integration at t >= %g \n\n" , 
	   tag , (double)WFLOW_TIME_STOP ) ; 
  return ;
}

// use the flow of G and W for scale setting
int
scaleset( struct wfmeas *curr ,
	  const size_t NT0 ,
	  const double T_0[NT0] ,
	  const size_t NW0 ,
	  const double W_0[NW0] ,
	  const size_t count ,
	  const GLU_bool is_clover ,
	  const wflow_force force ) 
{
  struct wfmeas *Head = curr ;
  
  // now we have the number of measurements in count
  double *GT   = malloc( ( count + 1 ) * sizeof( double ) ) ;
  double *time = malloc( ( count + 1 ) * sizeof( double ) ) ;
  double *der  = malloc( ( count + 1 ) * sizeof( double ) ) ;
  
  // error handling
  double t0 = -1 , w0 = -1 ;
  int flag = GLU_SUCCESS ;
  char clovstr[ 64 ] = "Plaq" ;
  if( is_clover == GLU_TRUE ) {
    sprintf( clovstr , "Clover" ) ;
  }
  // Zeuthen flow scales get their own label e.g. [GT-scale Zeuthen-Plaq]
  if( force == WFLOW_FORCE_ZEUTHEN ) {
    sprintf( clovstr , "Zeuthen-%s" , is_clover == GLU_TRUE ? "Clover" : "Plaq" ) ;
  }
  // traverse the list backwards setting the time and GT
  size_t i ;
  // traverse back down the linked list
  for( i = 0 ; i < ( count + 1 ) ; i++ ) {
    time[ count - i ] = curr -> time ;
    GT[ count - i ] = curr->time*curr->time*32*(1-curr -> avplaq) ;
    if( is_clover == GLU_TRUE ) {
      GT[ count - i ] = curr -> Gt ;
    }
    curr = curr -> next ;
  }
  if( count > 0 ) {
    for( size_t tm = 0 ; tm < NT0 ; tm++ ) {
      t0 = evaluate_scale( der , time , GT , count , T_0[tm] ) ;
      if( t0 == -1 ) {
        #pragma omp master
	{
	  fprintf( stderr , "[%s] cannot compute %s t0 as we do not bracket GT\n" , wflow_force_tag( force ) , clovstr ) ;
	}
	flag = GLU_FAILURE ;
	goto free ;
      }
      #pragma omp master
      {
	fprintf( stdout , "[GT-scale %s] G(%g) %1.12e \n" , clovstr , T_0[tm] , sqrt( t0 ) ) ;
      }
    }
  }
  // W(t) = t ( dG(t) / dt )
  if( count > 0 ) {
    for( i = 0 ; i < ( count + 1 ) ; i++ ) {
      GT[ i ] = time[ i ] * der[ i ] ;
    }
    for( size_t wm = 0 ; wm < NW0 ; wm++ ) {
      w0 = evaluate_scale( der , time , GT , count , W_0[wm] ) ;
      if( w0 == -1 ) {
        #pragma omp master
	{
	  fprintf( stderr , "[%s] cannot compute %s w0 as we do not bracket WT\n" , wflow_force_tag( force ) , clovstr ) ;
	}
	flag = GLU_FAILURE ;
	goto free ;
      }
      #pragma omp master
      {
	fprintf( stdout , "[WT-scale %s] W(%g) %1.12e \n" , clovstr , W_0[wm] , sqrt( w0 ) ) ;
      }
    }
  }
 free :
  free( der ) ;
  free( time ) ;
  free( GT ) ;

  // just reset the linked list here
  curr = Head ;

  return flag ;
}

// driver function for the more memory expensive smearing
void
step_distance( struct site *__restrict lat ,
	       struct wflow_temps WF ,
	       const double delta_t ,
	       const smearing_types SM_TYPE ,
	       void (*project)( GLU_complex log[ NCNC ] , 
				GLU_complex *__restrict staple , 
				const GLU_complex link[ NCNC ] , 
				const double smear_alpha ) )
{
  // RK3 parameters
  const double rk1 = -0.52941176470588235294*delta_t ;
  const double rk2 =  delta_t ;
  const double rk3 = -delta_t ;
  const double mthreeOfour = -3.0/4.0 ;
  const double mseventeenOthsix = -17.0/36.0 ;
  const double eightOnine = 8.0/9.0 ;
  // set z to zero
  size_t i , mu ;
#pragma omp for private(i) collapse(2)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      memset( WF.Z[i].O[mu] , 0.0 , TRUE_HERM*sizeof( GLU_complex ) ) ;
    }
  }
  // flow forwards one fictitious timestep
  if( WF.force == WFLOW_FORCE_ZEUTHEN ) {
    RK3step_zeuthen( WF , lat , mseventeenOthsix , rk1 , project ) ;
    RK3step_zeuthen( WF , lat , eightOnine       , rk2 , project ) ;
    RK3step_zeuthen( WF , lat , mthreeOfour      , rk3 , project ) ;
    return ;
  }
  RK3step( WF , lat , mseventeenOthsix , rk1 , SM_TYPE , project ) ;
  RK3step( WF , lat , eightOnine       , rk2 , SM_TYPE , project ) ;
  RK3step( WF , lat , mthreeOfour      , rk3 , SM_TYPE , project ) ;
  return ;
}

// perform a usual step
void
step_distance_memcheap( struct site *__restrict lat ,
			struct wflow_temps WF ,
			const double delta_t ,
			const smearing_types SM_TYPE ,
			void (*project)( GLU_complex log[ NCNC ] , 
					 GLU_complex *__restrict staple , 
					 const GLU_complex link[ NCNC ] , 
					 const double smear_alpha ) )
{
  // RK3 parameters
  const double rk1 = -0.52941176470588235294 * delta_t ;
  const double rk2 =  delta_t ;
  const double rk3 = -delta_t ;
  const double mthreeOfour = -3.0/4.0 ;
  const double mseventeenOthsix = -17.0/36.0 ;
  const double eightOnine = 8.0/9.0 ;
  // set z to zero
  size_t i , mu ;
#pragma omp for private(i) collapse(2)
  for( i = 0 ; i < LVOLUME ; i++ ) {
    for( mu = 0 ; mu < ND ; mu++ ) {
      memset( WF.Z[i].O[mu] , 0.0 , TRUE_HERM*sizeof( GLU_complex ) ) ;
    }
  }
  // flow forwards one timestep
  RK3step_memcheap( WF , lat , mseventeenOthsix , rk1 , SM_TYPE , project ) ;
  RK3step_memcheap( WF , lat , eightOnine       , rk2 , SM_TYPE , project ) ;
  RK3step_memcheap( WF , lat , mthreeOfour      , rk3 , SM_TYPE , project ) ;
  return ;
}

// print the Wilson and Zeuthen measurements of a lockstep flow at the same
// flow time on one line tagged [WZFLOW], the Zeuthen ones as {p_z} {q_z} {Gt_z} {GtP_z}.
// if only one of the flows was measured it gets its usual line
void
print_flow_lockstep( const struct wfmeas *W ,
		     const GLU_bool measW ,
		     const struct wfmeas *Z ,
		     const GLU_bool measZ ,
		     const double err ,
		     const double delta_t )
{
#pragma omp master
  {
    if( measW == GLU_TRUE && measZ == GLU_TRUE ) {
      fprintf( stdout , "[%s] {err} %1.3e {t} %f {dt} %g " ,
	       delta_t < 0 ? "WZFLOW-TSTOP" : "WZFLOW" , err , W -> time , delta_t ) ;
      fprintf( stdout , "{p} %g {q} %g {Gt} %g {GtP} %g "
	       "{p_z} %g {q_z} %g {Gt_z} %g {GtP_z} %g\n" ,
	       W -> avplaq , W -> qtop , W -> Gt ,
	       W -> time * W -> time * 32 * ( 1 - W -> avplaq ) ,
	       Z -> avplaq , Z -> qtop , Z -> Gt ,
	       Z -> time * Z -> time * 32 * ( 1 - Z -> avplaq ) ) ;
    } else if( measW == GLU_TRUE ) {
      print_flow( W , err , delta_t , WFLOW_FORCE_STANDARD ) ;
    } else if( measZ == GLU_TRUE ) {
      print_flow( Z , err , delta_t , WFLOW_FORCE_ZEUTHEN ) ;
    }
  }
  return ;
}

// updates the measurement linked list without printing
void
update_meas_list_quiet( struct wfmeas *head ,
			struct wfmeas *curr ,
			double *red ,
			const double new_plaq ,
			const double t ,
			const struct site *lat )
{
  // compute field strength tensor
  compute_Gmunu_th( red , lat ) ;
  double GT = 0.0 , Q = 0.0 ;
  size_t i ;
  for( i = 0 ; i < Latt.Nthreads ; i++ ) {
    GT += red[ 0 + CLINE*i ] ;
    Q  += red[ 1 + CLINE*i ] ;
  }
  GT /= 16*LVOLUME ;
  Q *= -0.001583143494411527678811 ;
  
  curr -> time   = t ;
  curr -> Gt     = curr -> time * curr -> time * GT ;
  curr -> qtop   = Q ;
  curr -> avplaq = new_plaq ; 
  curr -> next = head ;
  return ;
}

// updates the measurement linked list
void
update_meas_list( struct wfmeas *head ,
		  struct wfmeas *curr ,
		  double *red ,
		  const double new_plaq ,
		  const double t ,
		  const double delta_t ,
		  const double errmax ,
		  const struct site *lat ,
		  const wflow_force force )
{
  // compute field strength tensor
  compute_Gmunu_th( red , lat ) ;
  double GT = 0.0 , Q = 0.0 ;
  size_t i ;
  for( i = 0 ; i < Latt.Nthreads ; i++ ) {
    GT += red[ 0 + CLINE*i ] ;
    Q  += red[ 1 + CLINE*i ] ;
  }
  GT /= 16*LVOLUME ;
  Q *= -0.001583143494411527678811 ;
  
  curr -> time   = t ;
  curr -> Gt     = curr -> time * curr -> time * GT ;
  curr -> qtop   = Q ;
  curr -> avplaq = new_plaq ; 
#pragma omp master
  {
    print_flow( curr , errmax , delta_t , force ) ;
  }
  curr -> next = head ;
  return ; 
}

