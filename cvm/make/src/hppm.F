
C***********************************************************************
C   Portions of Models-3/CMAQ software were developed or based on      *
C   information from various groups: Federal Government employees,     *
C   contractors working on a United States Government contract, and    *
C   non-Federal sources (including research institutions).  These      *
C   research institutions have given the Government permission to      *
C   use, prepare derivative works, and distribute copies of their      *
C   work in Models-3/CMAQ to the public and to permit others to do     *
C   so.  EPA therefore grants similar permissions for use of the       *
C   Models-3/CMAQ software, but users are requested to provide copies  *
C   of derivative works to the Government without restrictions as to   *
C   use by others.  Users are responsible for acquiring their own      *
C   copies of commercial software associated with Models-3/CMAQ and    *
C   for complying with vendor requirements.  Software copyrights by    *
C   the MCNC Environmental Modeling Center are used with their         *
C   permissions subject to the above restrictions.                     *
C***********************************************************************

C RCS file, release, date & time of last delta, author, state, [and locker]
C $Header: /Volumes/Data/CVS/CMAQ_CVSrepos/CCTM/src/hadv/yamo_cadj_fwd/hppm.F,v 1.1 2013/05/14 15:53:42 ppercell Exp $

C what(1) key, module and SID; SCCS file; date and time of last delta:
C %W% %P% %G% %U%

C:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
      SUBROUTINE HPPM ( NI, N_SPC_ADV, CON, VEL, DT, DS, ORI )

C----------------------------------------------------------------------
C Function
C   This is the one-dimensional implementation of piecewise parabolic
C   method.  Variable grid spacing is allowed. The scheme is positive
C   definite and monotonic. It is conservative, and causes small
C   numerical diffusion.

C   A piecewise continuous parabola is used as the intepolation polynomial.
C   The slope of the parabola at cell edges are computed from a cumulative
C   function of the advected quantity.  These slopes are further modified
C   so that the interpolation function is monotone. For more detailed
C   information see:

C   Colella, P., and P. L. Woodward, (1984), "The Piecewise Parabolic
C   Method (PPM) for Gas-Dynamical Simulations," J. Comput. Phys. 54,
C   174-201.

C   The concentrations at boundary cells (i.e., at 1 and NI) are not
C   computed here.  They should be updated according to the boundary
C   conditions.

C   The following definitions are used:

C              |---------------> Positive direction
C
C  -->|Boundary|<----------------Main Grid----------------->|Boundary|<--
C
C     |<------>|<------>|       ~|<------>|~       |<------>|<------>|
C       CON(0)   CON(1)            CON(i)            CON(n)  CON(n+1)
C
C     VEL(1)-->|        VEL(i)-->|        |-->VEL(i+1)      |-->VEL(n+1)
C
C      FP(0)-->|       FP(i-1)-->|        |-->FP(i)         |-->FP(n)
C
C      FM(1)<--|         FM(i)<--|        |<--FM(i+1)       |<--FM(n+1)
C
C                             -->| DS(i)  |<--

C----------------------------------------------------------------------

C Revision History:

C   20 April, 1993 by M. Talat Odman at NCSC:
C   Created based on Colella and Woodward (1984)

C   15 Sept., 1993 by Daewon Byun at EPA:
C   Original code obtained from Phillip Colella at Berkeley

C   29 Nov.,  1993 by M. Talat Odman at NCSC:
C   Found no difference from original code

C   05 Oct.,  1993 by M. Talat Odman at NCSC:
C   Modified for EDSS archive, made discontinuity capturing an option

C   Sep 97 Jeff
C   Aug 98 - Jeff - optimize for mesh coefficients

C   David Wong - Sep. 1998
C     -- parallelized the code
C     -- Expanded the one-level nested loop which involves either with row or
C        column, into a three-level nested loop with layers and species.
C        Corresponding arrays' dimensions were adjusted accordingly
C   Jeff - optimize for mesh coefficients
C
C   David Wong - 1/8/99
C     -- BARRIER is removed
C
C   David Wong - 1/12/99
C     -- inside BNDY_HI_PE conditional code segment, NI is changed to MY_NI
C
C   David Wong - 1/12/99
C     -- change se_loop_index argument list
C     -- add new subroutine call to determine lo and hi boundary processor

C   22 Nov 00 J.Young: PE_COMM2E -> Dave Wong's f90 stenex COMM
C                      PE_COMM3E -> Dave Wong's f90 stenex COMM

C   23 Feb 01 J.Young: allocatable arrays ...
C                      Since F90 does not preserve dummy argument array
C                      indices, CONI( 1:NI+2,, ) is copied into local array
C                      CON( 0:NI+1,, ).
C                      The caller of HPPM dimensions the actual argument,
C                      as CON( -NTHIK+1:MY_NCOLS+NTHIK,, ).

C   3 Sep 01 David Wong
C     -- use "dynamic" data structure instead of F90 ALLOCATE statement to
C        avoid memory fragmentation which eventually leads to not enough
C        contigous memory (F90 bug?)
C   24 Mar 04 G.Hammond: moved all mpi communication to caller

C   06/16/04 by Peter Percell & Daewon Byun at UH-IMAQS:
C     - Fixed bug in using fluxes in non-uniform grids to update concentrations

C   14 Feb 05 J.Young: fix DS dimension bug
C   11 Oct 05 J.Young: re-dimension lattice arrays to one
C    1 Nov 06 J.Young: Following Glenn Hammond, moved all communication
C   out of HPPM; using "swap_sandia" communication in caller; update only
C   local values in the CGRID array within a time step, discarding previous
C   ghost values.
C    1 May 07 J.Young: Following Peter Percell, eliminate CONI,DSI using interface
C   specification in caller
C   11 May 09 J.Young: Simplify - remove STEEPEN option (never used); assume constant
C                      cell widths, DS( i )
C   11 May 10 D.Wong: Change local dynamic arrays: make allocatable to enable proper
C                     PGI compiliation; fix a max first dimension
C   Sep 2010 by Peter Percell at UH-IMAQS: modified for adjoint/4dvar

C----------------------------------------------------------------------

      USE HGRD_DEFN

      IMPLICIT NONE

C Parameters:
#ifdef parallel
      INTEGER, PARAMETER :: SWP = 3
      INTEGER, PARAMETER :: OFF_1 = 1
      INTEGER, PARAMETER :: OFF_3 = 3
#else
      INTEGER, PARAMETER :: SWP = 1
      INTEGER, PARAMETER :: OFF_1 = 0
      INTEGER, PARAMETER :: OFF_3 = 0
#endif

      REAL, PARAMETER :: TWO3RDS = 2.0 / 3.0
      REAL, PARAMETER :: SIXTH   = 1.0 / 6.0

C Arguments:
      INTEGER, INTENT( IN )    :: NI            ! number of zones (cells)
      INTEGER, INTENT( IN )    :: N_SPC_ADV     ! number of species advected
      complex*8,    INTENT( INOUT ) :: CON( 1-SWP:NI+SWP, 1:N_SPC_ADV ) ! conc's in the zones (cells)
      REAL,    INTENT( IN )    :: VEL( 1:NI+1 ) ! velocities at zone (cell) boundaries
      REAL,    INTENT( IN )    :: DT            ! time step
      REAL,    INTENT( IN )    :: DS            ! distance between zone (cell) boundaries
      CHARACTER, INTENT( IN )  :: ORI           ! orientation of advection ('C'-x or 'R'-y)

C Local Variables:
      CHARACTER, SAVE :: FIRSTORI = ' '   ! for test if Col or Row orientation change

      LOGICAL, SAVE :: BNDY_LO_PE, BNDY_HI_PE

      complex*8 :: FM( 1:NI+1, N_SPC_ADV )       ! outflux from left or bottom of cell
      complex*8 :: FP( 0:NI, N_SPC_ADV )         ! outflux from right or top of cell

      complex*8 :: CM( 1-OFF_1:NI+OFF_1+1, N_SPC_ADV ) ! zone R.H. trial intercept
      complex*8 :: CL( 1-OFF_1:NI+OFF_1 )              ! zone L.H. intercept
      complex*8 :: CR( 1-OFF_1:NI+OFF_1 )              ! zone R.H. intercept
      complex*8 :: DC( 0-OFF_1:NI+OFF_1+1, N_SPC_ADV ) ! CR - CL
      complex*8 :: C6( 1-OFF_1:NI+OFF_1 )              ! coefficient of second-order term

      complex*8 C0, C1

      REAL X, Y                 ! Courant number

      INTEGER I, S              ! loop indices

C----------------------------------------------------------------------

      IF ( ORI .NE. FIRSTORI ) THEN
         FIRSTORI = ORI
         IF ( ORI .EQ. 'C' ) THEN
            BNDY_LO_PE = ( COLSX_PE( 1,MYPE+1 ) .EQ. 1 )
            BNDY_HI_PE = ( COLSX_PE( 2,MYPE+1 ) .EQ. GL_NCOLS )
         ELSE
            BNDY_LO_PE = ( ROWSX_PE( 1,MYPE+1 ) .EQ. 1 )
            BNDY_HI_PE = ( ROWSX_PE( 2,MYPE+1 ) .EQ. GL_NROWS )
         END IF
      END IF   ! FIRSTORI

C Set all fluxes to zero. Either positive or negative flux will remain zero
C depending on the sign of the velocity.
      FM( 1:NI+1,: ) = 0.0
      FP( 0:NI,: ) = 0.0

C Second order polynomial inside the domain
      DO S = 1, N_SPC_ADV
         DO I = 2 - OFF_3, NI + OFF_3 - 1

C Compute average slope in the i'th zone

C Equation (1.7)
            C0 = CON( I,S )   - CON( I-1,S )
            C1 = CON( I+1,S ) - CON( I,S )
            DC( I,S ) = 0.5 * ( C0 + C1 )

C Guarantee that CM lies between CON(I) and CON(I+1) - monotonicity constraint

C Equation (1.8)
            IF ( real(C0) * real(C1) .GT. 0.0 ) THEN
!slzx               DC( I,S ) = SIGN( 1.0, DC( I,S ) )
!slzx     &                   * MIN(      ABS( DC( I,S ) ),
!slzx     &                         2.0 * ABS( C0 ),
!slzx     &                         2.0 * ABS( C1 ) )
               if(abs(real(2.0*C0)).lt.abs(real(DC(I,S)))) then  !slz
                DC(I,S)=sign(1.0, real(DC(I,S))) * 2.0 * C0  !slz
                if (real(C0).lt.0.) DC(I,S)=-DC(I,S)  !slz
               end if  !slz
               if(abs(real(2.0*C1)).lt.abs(real(DC(I,S)))) then  !slz
                DC(I,S)=sign(1.0, real(DC(I,S))) * 2.0 * C1  !slz
                if (real(C1).lt.0.) DC(I,S)=-DC(I,S)  !slz
               end if  !slz
            ELSE
               DC( I,S ) = 0.0
            END IF

         END DO   ! I

C Equation (1.6)
         DO I = 3 - OFF_3, NI + OFF_3 - 1
            CM( I,S ) = 0.5 * ( CON( I,S ) + CON( I-1,S ) )
     &                - SIXTH * ( DC( I,S ) - DC( I-1,S ) )
         END DO
      END DO   ! S

C If PE near bottom or left domain boundary...
C Zeroth order polynomial at the boundary cells
C First order polynomial at the next cells, no monotonicity constraint needed
      IF ( BNDY_LO_PE ) THEN
         DO S = 1, N_SPC_ADV
            CM( 1,S ) = CON( 1,S )
            CM( 2,S ) = 0.5 * ( CON( 1,S ) + CON( 2,S ) )
         END DO
      END IF

C If PE near top or right domain boundary...
C Zeroth order polynomial at the boundary cells
C First order polynomial at the next cells, no monotonicity constraint needed
      IF ( BNDY_HI_PE ) THEN
         DO S = 1, N_SPC_ADV
            CM( NI+1,S ) = CON( NI,S )
            CM( NI,S )   = 0.5 * ( CON( NI,S ) + CON( NI-1,S ) )
         END DO
      END IF

C Generate piecewise parabolic distributions
      DO S = 1, N_SPC_ADV

         DO I = 1 - OFF_1, NI + OFF_1

C Equation (1.15)
            CR( I ) = CM( I+1,S )
            CL( I ) = CM( I,S )

C Monotonicity
            IF ( ( real(CR( I )) - real(CON( I,S )) )
     &        * ( real(CON( I,S )) - real(CL( I )) ) .GT. 0.0 ) THEN

C Temporary computation of DC and C6
               DC( I,S ) = CR( I ) - CL( I )
               C6( I ) = 6.0 * ( CON( I,S ) - 0.5 * ( CL( I ) + CR( I ) ) )

C Overshoot cases - Equation (1.10)
               IF ( real(DC( I,S )) * real(C6( I )) .GT.
     &              real(DC( I,S )) * real(DC( I,S )) ) THEN
                  CL( I ) = 3.0 * CON( I,S ) - 2.0 * CR( I )
               ELSE IF ( -real(DC( I,S )) * real(DC( I,S )) .GT.
     &                    real(DC( I,S )) * real(C6( I )) ) THEN
                  CR( I ) = 3.0 * CON( I,S ) - 2.0 * CL( I )
               END IF

            ELSE                   ! Local extremum: Interpolation
                                   ! function is set to be a constant
               CL( I ) = CON( I,S )
               CR( I ) = CL( I )

            END IF

            DC( I,S ) = CR( I ) - CL( I )      ! Equation (1.5)
            C6( I ) = 6.0 * ( CON( I,S ) - 0.5 * ( CL( I ) + CR( I ) ) )

         END DO   ! I

C Compute fluxes from the parabolic distribution as in Equation (1.12)
         IF ( .NOT. BNDY_LO_PE ) THEN
            I = 0
            IF ( VEL( I+1 ) .GT. 0.0 ) THEN
               Y = VEL( I+1 ) * DT
               X = Y / DS
               FP( I,S ) = Y * ( CR( I ) - 0.5 * X * ( DC( I,S )
     &              - C6( I ) * ( 1.0 - TWO3RDS * X ) ) )
            END IF
         END IF

         DO I = 1, NI

C function for mass leaving interval I at lower face (I-1/2)
C = length of segment leaving * integral average concentration in that segment
            IF ( VEL( I ) .LT. 0.0 ) THEN
               Y = -VEL( I ) * DT
               X = Y / DS
               FM( I,S ) = Y * ( CL( I ) + 0.5 * X * ( DC( I,S )
     &                   + C6( I ) * ( 1.0 - TWO3RDS * X ) ) )
            END IF

C function for mass leaving interval I at upper face (I+1/2)
            IF ( VEL( I+1 ) .GT. 0.0 ) THEN
               Y = VEL( I+1 ) * DT
               X = Y / DS
               FP( I,S ) = Y * ( CR( I ) - 0.5 * X * ( DC( I,S )
     &                   - C6( I ) * ( 1.0 - TWO3RDS * X ) ) )
            END IF

         END DO   ! I

         IF ( .NOT. BNDY_HI_PE ) THEN
            I = NI + 1
            IF ( VEL( I ) .LT. 0.0 ) THEN
               Y = -VEL( I ) * DT
               X = Y / DS
               FM( I,S ) = Y * ( CL( I ) + 0.5 * X * ( DC( I,S )
     &              + C6( I ) * ( 1.0 - TWO3RDS * X ) ) )
            END IF
         END IF

      END DO   ! S

C Compute fluxes from boundary cells

C If PE near top or left boundary...
      IF ( BNDY_LO_PE ) THEN
         IF ( VEL( 1 ) .GT. 0.0 ) THEN
            Y = VEL( 1 ) * DT
            DO S = 1, N_SPC_ADV
               FP( 0,S ) = Y * CON( 0,S )
            END DO
         END IF
      END IF

C If PE near bottom or right boundary...
      IF ( BNDY_HI_PE ) THEN
         IF ( VEL( NI+1 ) .LT. 0.0 ) THEN
            Y = -VEL( NI+1 ) * DT
            DO S = 1, N_SPC_ADV
               FM( NI+1,S ) = Y * CON( NI+1,S )
            END DO
         END IF
      END IF

C Update concentrations as in Equation (1.13)
      DO S = 1, N_SPC_ADV
         DO I = 1, NI
            CON( I,S ) = CON( I,S )
     &                 + ( FP( I-1,S ) - FP( I,S ) + FM( I+1,S ) - FM( I,S ) ) / DS
         END DO
      END DO

      RETURN
      END
