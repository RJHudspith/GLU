/*
Copyright 2013-2025 Renwick James Hudspith

    This file (wflowfuncs.h) is part of GLU.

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
   @file wflowfuncs.h
   @brief prototype functions for the wilson flow routines
 */
#ifndef GLU_WFLOWFUNCS_H
#define GLU_WFLOWFUNCS_H

/**
   @var W0_STOP
   @brief what derivative value do we decide to (roughly) measure at
 */
extern const double W0_STOP ;

/**
   @var T0_STOP
   @brief what flow value do we decide to (roughly) perform measurements at
 */
extern const double T0_STOP ;

/**
   @def WFLOW_MAX_SCALES
   @brief maximum number of t_0 or w_0 reference values in the input file
 */
#define WFLOW_MAX_SCALES (32)

/**
   @fn void set_wflow_scales( const double *t0s , const size_t nt0 , const double *w0s , const size_t nw0 )
   @brief set the t^2<E> (t_0) and w(t) (w_0) reference values the scales are computed at
   a length of zero gives the default of the single value T0_STOP (W0_STOP)
 */
void
set_wflow_scales( const double *t0s , const size_t nt0 ,
		  const double *w0s , const size_t nw0 ) ;

/**
   @fn const double *wflow_t0s( size_t *n )
   @brief the t_0 reference values, n is set to their number
 */
const double *
wflow_t0s( size_t *n ) ;

/**
   @fn const double *wflow_w0s( size_t *n )
   @brief the w_0 reference values, n is set to their number
 */
const double *
wflow_w0s( size_t *n ) ;

/**
   @fn GLU_bool wflow_keep_going( const double wapprox , const double flow , const double wfac )
   @brief should the flow continue? Until w(t) > wfac * max(w_0 values) and t^2<E> > 1.05 * max(t_0 values)
 */
GLU_bool
wflow_keep_going( const double wapprox ,
		  const double flow ,
		  const double wfac ) ;

/**
   @fn void print_wflow_scales( const char *tag )
   @brief prints the t_0 and w_0 reference values
 */
void
print_wflow_scales( const char *tag ) ;

/**
   @fn void set_wflow_force( const wflow_force force )
   @brief set which force (standard or Zeuthen) the flow routines integrate
 */
void
set_wflow_force( const wflow_force force ) ;

/**
   @fn wflow_force get_wflow_force( void )
   @brief which force the flow routines currently integrate
 */
wflow_force
get_wflow_force( void ) ;

/**
   @fn const char *wflow_force_tag( const wflow_force force )
   @brief output tag, "WFLOW" for the standard flow and "ZFLOW" for the Zeuthen flow
 */
const char *
wflow_force_tag( const wflow_force force ) ;

/**
   @fn const char *wflow_tag( void )
   @brief output tag, "WFLOW" for the standard flow and "ZFLOW" for the Zeuthen flow
 */
const char *
wflow_tag( void ) ;

/**
   @fn int allocate_WF( struct wflow_temps *WF , const GLU_bool memcheap , const GLU_bool adaptive )
   @brief allocate the temporary arrays for the Wilson flow
   @param WF :: struct with the temporary array pointers
   @param memcheap :: whether we are allocating the memory-cheaper routines
   @param adaptive :: whether we are calling the adaptive routine, requires more memory
   @return #GLU_SUCCESS or #GLU_FAILURE
 */
int
allocate_WF( struct wflow_temps *WF ,
	     const GLU_bool memcheap ,
	     const GLU_bool adaptive ) ;

/**
   @fn const double evaluate_scale( double *der , const double *x , const double *meas , const size_t Nmeas , const double scale ,	const char *message )
   @brief evaluate the flow at scale via its cubic spline
   @param der :: high-order finite difference in GLU_splines.h
   @param x :: flow time
   @param meas :: flow measurement
   @param Nmeas :: number of flow measurements
   @param scale :: the scale the flow is evaluated at
   @param message :: identifier to make grepping easier
   @warning computes the derivative @der in this function
 */
double
evaluate_scale( double *der , 
		const double *x ,
		const double *meas ,
		const size_t Nmeas ,
		const double scale ,
		const char *message ) ;

/**
   @fn void free_WF( struct wflow_temps *WF , const GLU_bool memcheap , const GLU_bool adaptive )
   @brief free the temporary arrays allocated in WF
   @param WF :: struct with the temporary array pointers
   @param memcheap :: whether we are allocating the memory-cheaper routines
   @param adaptive :: whether we are calling the adaptive routine, requires more memory
 */
void
free_WF( struct wflow_temps *WF ,
         const GLU_bool memcheap ,
	 const GLU_bool adaptive ) ;

/**
   @fn void print_flow( const struct wfmeas *curr , const double err , const double delta_t , const wflow_force force )
   @brief prints out the flow observable information
   @param force :: sets the output tag [WFLOW] or [ZFLOW]
 */
void
print_flow( const struct wfmeas *curr ,
	    const double err ,
	    const double delta_t ,
	    const wflow_force force ) ;

/**
   @fn void print_GG_info( void )
   @brief prints out some relevant information for the flow routines
 */
void
print_GG_info( void ) ;

/**
   @fn void scaleset( struct wfmeas *curr , const double W0 , const double T0 , const size_t count , const GLU_bool is_clover ) 
   @brief computes the flow in curr for T0 and W0
   @param curr :: measurement list
   @param NT0 :: number of t0 measurements
   @param T_0 :: array of wilson flow scale G(t) = T_0
   @param NW0 :: number of w0 measurements
   @param W_0 :: array of wilson flow scale t( dG(t)/dt ) = W_0
   @param count :: number of measurements made
   @param is_clover :: boolean plaquette is false
   @param force :: which flow the measurements came from, sets the output label
 */
void
scaleset( struct wfmeas *curr ,
	  const size_t NT0 ,
	  const double T_0[ NT0 ] ,
	  const size_t NW0 ,
	  const double W_0[ NW0 ] ,
	  const size_t count ,
	  const GLU_bool is_clover ,
	  const wflow_force force ) ;

/**
   @fn void second_deriv( const double flow_prev , const double flow , const double flow_next , const double t , const double delta_t )
   @brief compute the dimensionless second derivative of the wilson flow
   @param flow_prev :: the previous wilson flow result
   @param flow_next :: the result from an integration step
   @param flow :: the flow before the new step
   @param t :: flow time
   @param delta_t :: flow timestep
   \f[
   t^3 \frac{\left( w( t + \delta t ) + w( t - \delta t ) - 2 w(t) \right)}{(\delta t)^2}
   \f]
 */
void
second_deriv( const double flow_prev ,
	      const double flow ,
	      const double flow_next ,
	      const double t ,
	      const double delta_t ) ;

/**
   @fn void step_distance( struct site *__restrict lat , struct s_site *__restrict lat2 , struct s_site_herm *__restrict Z , const double rk1 , const double rk2 , const double rk3 , const smearing_types SM_TYPE , void (*project)( GLU_complex log[ NCNC ] , GLU_complex *__restrict staple , const GLU_complex link[ NCNC ] , const double smear_alpha ) )
   @brief perform one rk4 wilson flow integration step
   @warning only SM_LOG and SM_STOUT available
   @param lat :: lattice gauge field
   @param lat2 :: temporary, the updated field for each RK4 step
   @param Z :: the antihermitian, lattice wide "Z" from the luescher paper
   @param rk1 :: the first rk4 stepping parameter
   @param rk2 :: the second rk4 stepping parameter
   @param rk3 :: the third rk4 stepping parameter
   @param SM_TYPE :: the smearing projection used 
   the parameters rk1 , rk2 and rk3 are as follows <br>
   rk1 = -9.0/17.0 * delta_t <br>
   rk2 = delta_t <br>
   rk3 = -delta_t <br>
 */
void
step_distance( struct site *__restrict lat ,
	       struct wflow_temps WF ,
	       const double delta_t ,
	       const smearing_types SM_TYPE ,  
	       void (*project)( GLU_complex log[ NCNC ] , 
					 GLU_complex *__restrict staple , 
					 const GLU_complex link[ NCNC ] , 
					 const double smear_alpha ) ) ;

/**
   @fn void step_distance_memcheap( struct site *__restrict lat , struct s_site *__restrict lat2 , struct sp_site *__restrict lat3 , struct s_site *__restrict lat4 , struct s_site *__restrict Z , const double rk1 , const double rk2 , const double rk3 , const smearing_types SM_TYPE , void (*project)( GLU_complex log[ NCNC ] , GLU_complex *__restrict staple , const GLU_complex link[ NCNC ] , const double smear_alpha ) )
   @brief perform one rk4 wilson flow integration step
   @warning only SM_LOG and SM_STOUT available
   @param lat :: lattice gauge field
   @param lat2 :: temporary, the updated field on the previous slice
   @param lat3 :: temporary, the updated field on this slice
   @param lat4 :: temporary, the updated field on the very last slice
   @param Z :: the antihermitian, lattice wide "Z" from the luescher paper
   @param rk1 :: the first rk4 stepping parameter
   @param rk2 :: the second rk4 stepping parameter
   @param rk3 :: the third rk4 stepping parameter
   @param SM_TYPE :: the smearing projection used 
   the parameters rk1 , rk2 and rk3 are as follows <br>
   rk1 = -9.0/17.0 * delta_t <br>
   rk2 = delta_t <br>
   rk3 = -delta_t <br>
 */
void
step_distance_memcheap( struct site *__restrict lat ,
			struct wflow_temps WF ,
			const double delta_t ,
			const smearing_types SM_TYPE ,
			void (*project)( GLU_complex log[ NCNC ] , 
					 GLU_complex *__restrict staple , 
					 const GLU_complex link[ NCNC ] , 
					 const double smear_alpha ) ) ;

/**
   @fn void update_meas_list( struct wfmeas *head , struct wfmeas *curr , double *red , const double new_plaq , const double t , const double delta_t , const double errmax , const struct site *lat )
   @brief updates the measurement linked list with various gradient flow measurements
   @param head :: the head of the list
   @param curr :: the current node of the list that we will write into
   @param red :: reduction array
   @param new_plaq :: new value of the plaquette
   @param t :: flow time
   @param delta_t :: flow increment
   @param errmax :: maximum error for this step
   @param lat :: lattice gauge fields
   @param force :: which flow this is, sets the output tag
 */
void
update_meas_list( struct wfmeas *head ,
		  struct wfmeas *curr ,
		  double *red ,
		  const double new_plaq ,
		  const double t ,
		  const double delta_t ,
		  const double errmax ,
		  const struct site *lat ,
		  const wflow_force force ) ;

/**
   @fn void update_meas_list_quiet( struct wfmeas *head , struct wfmeas *curr , double *red , const double new_plaq , const double t , const struct site *lat )
   @brief as update_meas_list() but does not print, used by the lockstep flows
 */
void
update_meas_list_quiet( struct wfmeas *head ,
			struct wfmeas *curr ,
			double *red ,
			const double new_plaq ,
			const double t ,
			const struct site *lat ) ;

/**
   @fn void print_flow_lockstep( const struct wfmeas *W , const GLU_bool measW , const struct wfmeas *Z , const GLU_bool measZ , const double err , const double delta_t )
   @brief prints the Wilson and Zeuthen lockstep measurements at one flow time on one line
   the Zeuthen values are labelled {p_z} {q_z} {Gt_z} {GtP_z}, if only one flow
   was measured (the other has stopped) its usual [WFLOW] or [ZFLOW] line is printed
 */
void
print_flow_lockstep( const struct wfmeas *W ,
		     const GLU_bool measW ,
		     const struct wfmeas *Z ,
		     const GLU_bool measZ ,
		     const double err ,
		     const double delta_t ) ;

#endif
