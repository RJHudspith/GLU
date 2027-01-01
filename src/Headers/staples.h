/*
Copyright 2013-2025 Renwick James Hudspith

    This file (staples.h) is part of GLU.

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
   @file staples.h
   @brief prototype declarations for staple calculations 
 */
#ifndef GLU_STAPLES_H
#define GLU_STAPLES_H

/**
   @fn void all_staples( GLU_complex stap[ NCNC ] , const struct site *__restrict lat , const size_t i , const size_t mu , const size_t dir , const smearing types type )
   @brief the computation of the basic unimproved staple.
   @param stap :: sum of the contributing mu-nu staples
   @param lat :: lattice gauge field
   @param i :: site index
   @param mu :: direction of the link we are improving
   @param dir :: number of directions we smear in
   @param type :: smearing projection type
 **/
void
all_staples( GLU_complex stap[ NCNC ] , 
	     const struct site *__restrict lat , 
	     const size_t i , 
	     const size_t mu , 
	     const size_t dir , 
	     const smearing_types type ) ;

/**
   @fn void all_staples_LW( GLU_complex stap[ NCNC ] , const struct site *__restrict lat , const size_t i , const size_t mu , const size_t dir )
   @brief tree-level Symanzik (Luscher-Weisz) staple sum, c0 = 5/3 and c1 = -1/12
   @param stap :: weighted sum of the plaquette and rectangle staples
   @param lat :: lattice gauge field
   @param i :: site index
   @param mu :: direction of the link
   @param dir :: number of directions
   used by the Zeuthen flow, compiled in regardless of IMPROVED_SMEARING
 **/
void
all_staples_LW( GLU_complex stap[ NCNC ] , 
		const struct site *__restrict lat , 
		const size_t i , 
		const size_t mu , 
		const size_t dir ) ;

/**
   @fn void all_staples_LW_fact( GLU_complex stap[ NCNC ] , const struct site *__restrict lat , const size_t i , const size_t mu , const size_t dir )
   @brief as all_staples_LW() with shared link products factored out (61 instead of 84 multiplies)
 **/
void
all_staples_LW_fact( GLU_complex stap[ NCNC ] , 
		     const struct site *__restrict lat , 
		     const size_t i , 
		     const size_t mu , 
		     const size_t dir ) ;

/**
   @fn void all_staples_improve( GLU_complex stap[ NCNC ] , const struct site *__restrict lat , const size_t i , const size_t mu , const size_t dir , const size_t type )
   @brief he computation of the (over)improved staple(s)
   @param stap :: sum of the contributing mu-nu staples
   @param lat :: lattice gauge field
   @param i :: site index
   @param mu :: direction of the link we are improving
   @param dir :: number of directions we smear in
   @param type :: smearing projection type

   for the improvement strategies <br>
      > SYMANZIK          = Tree level Symanzik improvement <br>
      > IWASAKI/DBW2      = Change in the coefficients c0 and c1 <br>
      > SYMANZIK_ONE_LOOP = Tadpole improved action <br>
   
   @warning requires the #IMPROVED_SMEARING definition to be compiled in
 **/
void
all_staples_improve( GLU_complex stap[ NCNC ] , 
		     const struct site *__restrict lat , 
		     const size_t i , 
		     const size_t mu , 
		     const size_t dir , 
		     const size_t type ) ;

#endif
