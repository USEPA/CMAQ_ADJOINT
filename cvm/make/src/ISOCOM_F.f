!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISOROPIA
! *** THIS SUBROUTINE IS THE MASTER ROUTINE FOR THE ISORROPIA
!     THERMODYNAMIC EQUILIBRIUM AEROSOL MODEL (VERSION 1.1 and above)
!
! ======================== ARGUMENTS / USAGE ===========================
!
!  INPUT:
!  1. [WI] 
!     COMPLEX(8) array of length [5].
!     Concentrations, expressed in moles/m3. Depending on the type of
!     problem solved (specified in CNTRL(1)), WI contains either 
!     GAS+AEROSOL or AEROSOL only concentratios.
!     WI(1) - sodium
!     WI(2) - sulfate
!     WI(3) - ammonium
!     WI(4) - nitrate
!     WI(5) - chloride
!
!  2. [RHI] 
!     COMPLEX(8) variable.  
!     Ambient relative humidity expressed on a (0,1) scale.
!
!  3. [TEMPI]
!     COMPLEX(8) variable. 
!     Ambient temperature expressed in Kelvins. 
!
!  4. [CNTRL]
!     COMPLEX(8) array of length [2].
!     Parameters that control the type of problem solved.
!
!     CNTRL(1): Defines the type of problem solved.
!     0 - Forward problem is solved. In this case, array WI contains 
!         GAS and AEROSOL concentrations together.
!     1 - Reverse problem is solved. In this case, array WI contains
!         AEROSOL concentrations only.
!
!     CNTRL(2): Defines the state of the aerosol
!     0 - The aerosol can have both solid+liquid phases (deliquescent)
!     1 - The aerosol is in only liquid state (metastable aerosol)
!
!  OUTPUT:
!  1. [WT] 
!     COMPLEX(8) array of length [5].
!     Total concentrations (GAS+AEROSOL) of species, expressed in moles/m3. 
!     If the foreward probelm is solved (CNTRL(1)=0), array WT is 
!     identical to array WI.
!     WT(1) - total sodium
!     WT(2) - total sulfate
!     WT(3) - total ammonium
!     WT(4) - total nitrate
!     WT(5) - total chloride
!
!  2. [GAS]
!     COMPLEX(8) array of length [03]. 
!     Gaseous species concentrations, expressed in moles/m3. 
!     GAS(1) - NH3
!     GAS(2) - HNO3
!     GAS(3) - HCl 
!
!  3. [AERLIQ]
!     COMPLEX(8) array of length [11]. 
!     Liquid aerosol species concentrations, expressed in moles/m3. 
!     AERLIQ(01) - H+(aq)          
!     AERLIQ(02) - Na+(aq)         
!     AERLIQ(03) - NH4+(aq)
!     AERLIQ(04) - Cl-(aq)         
!     AERLIQ(05) - SO4--(aq)       
!     AERLIQ(06) - HSO4-(aq)       
!     AERLIQ(07) - NO3-(aq)        
!     AERLIQ(08) - H2O             
!     AERLIQ(09) - NH3(aq) (undissociated)
!     AERLIQ(10) - HNCl(aq) (undissociated)
!     AERLIQ(11) - HNO3(aq) (undissociated)
!     AERLIQ(12) - OH-(aq)
!
!  4. [AERSLD]
!     COMPLEX(8) array of length [09]. 
!     Solid aerosol species concentrations, expressed in moles/m3. 
!     AERSLD(01) - NaNO3(s)
!     AERSLD(02) - NH4NO3(s)
!     AERSLD(03) - NaCl(s)         
!     AERSLD(04) - NH4Cl(s)
!     AERSLD(05) - Na2SO4(s)       
!     AERSLD(06) - (NH4)2SO4(s)
!     AERSLD(07) - NaHSO4(s)
!     AERSLD(08) - NH4HSO4(s)
!     AERSLD(09) - (NH4)4H(SO4)2(s)
!
!  5. [SCASI]
!     CHARACTER(15) variable.
!     Returns the subcase which the input corresponds to.
!
!  6. [OTHER]
!     COMPLEX(8) array of length [6].
!     Returns solution information.
!
!     OTHER(1): Shows if aerosol water exists.
!     0 - Aerosol is WET
!     1 - Aerosol is DRY
!
!     OTHER(2): Aerosol Sulfate ratio, defined as (in moles/m3) :
!               (total ammonia + total Na) / (total sulfate)
!
!     OTHER(3): Sulfate ratio based on aerosol properties that defines 
!               a sulfate poor system:
!               (aerosol ammonia + aerosol Na) / (aerosol sulfate)
!           
!     OTHER(4): Aerosol sodium ratio, defined as (in moles/m3) :
!               (total Na) / (total sulfate)
!      
!     OTHER(5): Ionic strength of the aqueous aerosol (if it exists).
!      
!     OTHER(6): Total number of calls to the activity coefficient 
!               calculation subroutine.
! 
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISOROPIA (WI, RHI, TEMPI,  CNTRL, 
     &                     WT, GAS, AERLIQ, AERSLD, SCASI, OTHER, 
     &                     TRUSTISO)
      INCLUDE 'isrpia_comp.inc'
      INTEGER NCTRL, NOTHER
      PARAMETER (NCTRL=2,NOTHER=6)
      CHARACTER SCASI*15
      DOUBLE PRECISION CNTRL
      COMPLEX(8) AERSLD, OTHER
      LOGICAL   TRUSTISO
      COMPLEX(8) WI, RHI, TEMPI, WT, GAS, AERLIQ
      DIMENSION WI(NCOMP), WT(NCOMP),   GAS(NGASAQ),  AERSLD(NSLDS), 
     &          AERLIQ(NIONS+NGASAQ+2), CNTRL(NCTRL), OTHER(NOTHER)
!
! *** PROBLEM TYPE (0=FOREWARD, 1=REVERSE) ******************************
!
      IPROB   = NINT(CNTRL(1))
!
! *** AEROSOL STATE (0=SOLID+LIQUID, 1=METASTABLE) **********************
!
      METSTBL = NINT(CNTRL(2))
!
! *** SOLVE FOREWARD PROBLEM ********************************************
!
50    IF (IPROB.EQ.0) THEN
         IF (REAL(WI(1)+WI(2)+WI(3)+WI(4)+WI(5)) .LE. TINY) THEN ! Everything=0
            CALL INIT1 (WI, RHI, TEMPI)
         ELSE IF (REAL(WI(1)+WI(4)+WI(5)) .LE. TINY) THEN        ! Na,Cl,NO3=0
            CALL ISRP1F (WI, RHI, TEMPI)
         ELSE IF (REAL(WI(1)+WI(5)) .LE. TINY) THEN              ! Na,Cl=0
            CALL ISRP2F (WI, RHI, TEMPI)
         ELSE
            CALL ISRP3F (WI, RHI, TEMPI)
         ENDIF
!
! *** SOLVE REVERSE PROBLEM *********************************************
!
!      ELSE
!         IF (REAL(WI(1)+WI(2)+WI(3)+WI(4)+WI(5)) .LE.TINY) THEN ! Everything=0
!C            CALL INIT1 (WI, RHI, TEMPI)
!         ELSE IF (REAL(WI(1)+WI(4)+WI(5)) .LE. TINY) THEN        ! Na,Cl,NO3=0
!            CALL ISRP1R (WI, RHI, TEMPI)
!         ELSE IF (REAL(WI(1)+WI(5)) .LE. TINY) THEN              ! Na,Cl=0
!            CALL ISRP2R (WI, RHI, TEMPI)
!         ELSE
!            CALL ISRP3R (WI, RHI, TEMPI)
!         ENDIF
      ENDIF
!
! *** ADJUST MASS BALANCE ***********************************************
!
      IF (NADJ.EQ.1) CALL ADJUST (WI)
!cC
!cC *** IF METASTABLE AND NO WATER - RESOLVE AS NORMAL ********************
!cC
!c      IF (WATER.LE.TINY .AND. METSTBL.EQ.1) THEN
!c         METSTBL = 0
!c         GOTO 50
!c      ENDIF
!
! *** SAVE RESULTS TO ARRAYS (units = mole/m3) ****************************
!
      GAS(1) = GNH3                ! Gaseous aerosol species
      GAS(2) = GHNO3
      GAS(3) = GHCL
!
      DO I=1,NIONS              ! Liquid aerosol species
         AERLIQ(I) = MOLAL(I)
      ENDDO 
      DO I=1,NGASAQ
         AERLIQ(NIONS+1+I) = GASAQ(I)
      ENDDO 
      AERLIQ(NIONS+1)        = WATER*1.0D3/18.0D0
      AERLIQ(NIONS+NGASAQ+2) = COH
!
      AERSLD(1) = CNANO3           ! Solid aerosol species
      AERSLD(2) = CNH4NO3
      AERSLD(3) = CNACL
      AERSLD(4) = CNH4CL
      AERSLD(5) = CNA2SO4
      AERSLD(6) = CNH42S4
      AERSLD(7) = CNAHSO4
      AERSLD(8) = CNH4HS4
      AERSLD(9) = CLC
!
      IF(REAL(WATER).LE.TINY) THEN       ! Dry flag
        OTHER(1) = 1.d0
      ELSE
        OTHER(1) = 0.d0
      ENDIF
!
      OTHER(2) = SULRAT            ! Other stuff
      OTHER(3) = SULRATW
      OTHER(4) = SODRAT
      OTHER(5) = IONIC
      OTHER(6) = ICLACT
!
      SCASI = SCASE
!
      WT(1) = WI(1)                ! Total gas+aerosol phase
      WT(2) = WI(2)
      WT(3) = WI(3) 
      WT(4) = WI(4)
      WT(5) = WI(5)
      IF (IPROB.GT.0 .AND. REAL(WATER).GT.TINY) THEN 
         WT(3) = WT(3) + GNH3 
         WT(4) = WT(4) + GHNO3
         WT(5) = WT(5) + GHCL
      ENDIF
!      WRITE(*,*) ''
!      WRITE(*,*) '******** Results and Sensitivities in CVM ***********'
!      WRITE(*,*) 'CVM: AERLIQ ', AERLIQ
!      WRITE(*,*) 'AERLIQ Perturbation', IMAG(AERLIQ)/1.d-18
!      WRITE(*,*) 'GAS ', GAS
!      WRITE(*,*) 'GAS Perturbation', IMAG(GAS)/1.d-18
!      WRITE(*,*) '***** End of Results and Sensitivities in CVM *******'
!      WRITE(*,*) ''
!
! *** Check for errors ****************************************************
!
      TRUSTISO = .TRUE.
      CALL ISERRINF (ERRSTK, ERRMSG, NOFER, STKOFL) ! Obtain error stack
      IF (NOFER.GT.0) TRUSTISO = .FALSE.   ! Errors found
!      WRITE(*,*) 'MOLAL',MOLAL
!      WRITE(*,*) 'W',W
!
      RETURN
!
! *** END OF SUBROUTINE ISOROPIA ******************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE SETPARM
! *** THIS SUBROUTINE REDEFINES THE SOLUTION PARAMETERS OF ISORROPIA
!
! ======================== ARGUMENTS / USAGE ===========================
!
! *** NOTE: IF NEGATIVE VALUES ARE GIVEN FOR A PARAMETER, IT IS
!     IGNORED AND THE CURRENT VALUE IS USED INSTEAD.
! 
!  INPUT:
!  1. [WFTYPI] 
!     INTEGER variable.
!     Defines the type of weighting algorithm for the solution in Mutual 
!     Deliquescence Regions (MDR's):
!     0 - MDR's are assumed dry. This is equivalent to the approach 
!         used by SEQUILIB.
!     1 - The solution is assumed "half" dry and "half" wet throughout
!         the MDR.
!     2 - The solution is a relative-humidity weighted mean of the
!         dry and wet solutions (as defined in Nenes et al., 1998)
!
!  2. [IACALCI] 
!     INTEGER variable.
!     Method of activity coefficient calculation:
!     0 - Calculate coefficients during runtime
!     1 - Use precalculated tables
! 
!  3. [EPSI] 
!     DOUBLE PRECITION variable.
!     Defines the convergence criterion for all iterative processes
!     in ISORROPIA, except those for activity coefficient calculations
!     (EPSACTI controls that).
!
!  4. [MAXITI]
!     INTEGER variable.
!     Defines the maximum number of iterations for all iterative 
!     processes in ISORROPIA, except for activity coefficient calculations 
!     (NSWEEPI controls that).
!
!  5. [NSWEEPI]
!     INTEGER variable.
!     Defines the maximum number of iterations for activity coefficient 
!     calculations.
! 
!  6. [EPSACTI] 
!     COMPLEX(8) variable.
!     Defines the convergence criterion for activity coefficient 
!     calculations.
! 
!  7. [NDIV] 
!     INTEGER variable.
!     Defines the number of subdivisions needed for the initial root
!     tracking for the bisection method. Usually this parameter should 
!     not be altered, but is included for completeness.
!
!  8. [NADJ]
!     INTEGER variable.
!     Forces the solution obtained to satisfy total mass balance
!     to machine precision
!     0 - No adjustment done (default)
!     1 - Do adjustment
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE SETPARM (WFTYPI,  IACALCI, EPSI, MAXITI, NSWEEPI, 
     &                    EPSACTI, NDIVI, NADJI)
      INCLUDE 'isrpia_comp.inc'
      DOUBLE PRECISION EPSI, EPSACTI
      INTEGER  WFTYPI
!
! *** SETUP SOLUTION PARAMETERS *****************************************
!
      IF (WFTYPI .GE. 0)   WFTYP  = WFTYPI
      IF (IACALCI.GE. 0)   IACALC = IACALCI
      IF (EPSI   .GE.ZERO) EPS    = EPSI
      IF (MAXITI .GT. 0)   MAXIT  = MAXITI
      IF (NSWEEPI.GT. 0)   NSWEEP = NSWEEPI
      IF (EPSACTI.GE.ZERO) EPSACT = EPSACTI
      IF (NDIVI  .GT. 0)   NDIV   = NDIVI
      IF (NADJI  .GE. 0)   NADJ   = NADJI
!
! *** END OF SUBROUTINE SETPARM *****************************************
!
      RETURN
      END




!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE GETPARM
! *** THIS SUBROUTINE OBTAINS THE CURRENT VAULES OF THE SOLUTION 
!     PARAMETERS OF ISORROPIA
!
! ======================== ARGUMENTS / USAGE ===========================
!
! *** THE PARAMETERS ARE THOSE OF SUBROUTINE SETPARM
! 
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE GETPARM (WFTYPI,  IACALCI, EPSI, MAXITI, NSWEEPI, 
     &                    EPSACTI, NDIVI, NADJI)
      INCLUDE 'isrpia_comp.inc'
      INTEGER  WFTYPI
!
! *** GET SOLUTION PARAMETERS *******************************************
!
      WFTYPI  = WFTYP
      IACALCI = IACALC
      EPSI    = EPS
      MAXITI  = MAXIT
      NSWEEPI = NSWEEP
      EPSACTI = EPSACT
      NDIVI   = NDIV
      NADJI   = NADJ
!
! *** END OF SUBROUTINE GETPARM *****************************************
!
      RETURN
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** BLOCK DATA BLKISO
! *** THIS SUBROUTINE PROVIDES INITIAL (DEFAULT) VALUES TO PROGRAM
!     PARAMETERS VIA DATA STATEMENTS
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
! *** ZSR RELATIONSHIP PARAMETERS MODIFIED BY DOUGLAS WALDRON
! *** OCTOBER 2003
! *** BASED ON AIM MODEL III (http://mae.ucdavis.edu/wexler/aim)
!
!=======================================================================
!
      BLOCK DATA BLKISO
      INCLUDE 'isrpia_comp.inc'
!
! *** DEFAULT VALUES *************************************************
!
      DATA TEMP/298.0/, R/82.0567D-6/, RH/(0.9D0, 0)/, EPS/1D-6/, 
     &     MAXIT/100/, TINY/1D-20/, GREAT/1D10/, ZERO/0.0D0/, 
     &     ONE/1.0D0/,NSWEEP/4/, TINY2/1D-11/,NDIV/5/
!
      DATA MOLAL/NIONS*0.0D0/, MOLALR/NPAIR*0.0D0/, GAMA/NPAIR*0.1D0/,
     &     GAMOU/NPAIR*1D10/,  GAMIN/NPAIR*1D10/,   CALAIN/.TRUE./,
!     &     CALAOU/.TRUE./,     EPSACT/5D-2/,        ICLACT/0/,
     &     CALAOU/.TRUE./,     EPSACT/1D-10/,        ICLACT/0/,
     &     IACALC/0/,          NADJ/0/,             WFTYP/2/
!
      DATA ERRSTK/NERRMX*0/,   ERRMSG/NERRMX*' '/,  NOFER/0/, 
     &     STKOFL/.FALSE./ 
!
      DATA IPROB/0/, METSTBL/0/
!
      DATA VERSION /'1.7 (03/26/07)'/
!
! *** OTHER PARAMETERS ***********************************************
!
      DATA SMW/58.5,142.,85.0,132.,80.0,53.5,98.0,98.0,115.,63.0,
     &         36.5,120.,247./
     &     IMW/ 1.0,23.0,18.0,35.5,96.0,97.0,63.0/,
     &     WMW/23.0,98.0,17.0,63.0,36.5/
!
      DATA Z /1.0D0,1.0D0,1.0D0,1.0D0,2.0D0,1.0D0,1.0D0/
      DATA ZZ/1,2,1,2,1,1,2,1,1,1,1,1,2/
!      DATA ZZ/1,2,1,2,1,1,2,1,1,1,1,1,2/, Z /1,1,1,1,2,1,1/
!
! *** ZSR RELATIONSHIP PARAMETERS **************************************
!
! awas= ammonium sulfate
!
      DATA AWAS/10*187.72,
     & 158.13,134.41,115.37,100.10, 87.86, 78.00, 70.00, 63.45, 58.02,
     &  53.46,
     &  49.59, 46.26, 43.37, 40.84, 38.59, 36.59, 34.79, 33.16, 31.67,
     &  30.31,
     &  29.07, 27.91, 26.84, 25.84, 24.91, 24.03, 23.21, 22.44, 21.70,
     &  21.01,
     &  20.34, 19.71, 19.11, 18.54, 17.99, 17.46, 16.95, 16.46, 15.99,
     &  15.54,
     &  15.10, 14.67, 14.26, 13.86, 13.47, 13.09, 12.72, 12.36, 12.01,
     &  11.67,
     &  11.33, 11.00, 10.68, 10.37, 10.06,  9.75,  9.45,  9.15,  8.86,
     &   8.57,
     &   8.29,  8.01,  7.73,  7.45,  7.18,  6.91,  6.64,  6.37,  6.10,
     &   5.83,
     &   5.56,  5.29,  5.02,  4.74,  4.47,  4.19,  3.91,  3.63,  3.34,
     &   3.05,
     &   2.75,  2.45,  2.14,  1.83,  1.51,  1.19,  0.87,  0.56,  0.26,
     &  0.1/
!
! awsn= sodium nitrate
!
      DATA AWSN/10*394.54,
     & 338.91,293.01,254.73,222.61,195.56,172.76,153.53,137.32,123.65,
     & 112.08,
     & 102.26, 93.88, 86.68, 80.45, 75.02, 70.24, 66.02, 62.26, 58.89,
     &  55.85,
     &  53.09, 50.57, 48.26, 46.14, 44.17, 42.35, 40.65, 39.06, 37.57,
     &  36.17,
     &  34.85, 33.60, 32.42, 31.29, 30.22, 29.20, 28.22, 27.28, 26.39,
     &  25.52,
     &  24.69, 23.89, 23.12, 22.37, 21.65, 20.94, 20.26, 19.60, 18.96,
     &  18.33,
     &  17.72, 17.12, 16.53, 15.96, 15.40, 14.85, 14.31, 13.78, 13.26,
     &  12.75,
     &  12.25, 11.75, 11.26, 10.77, 10.29,  9.82,  9.35,  8.88,  8.42,
     &   7.97,
     &   7.52,  7.07,  6.62,  6.18,  5.75,  5.32,  4.89,  4.47,  4.05,
     &   3.64,
     &   3.24,  2.84,  2.45,  2.07,  1.70,  1.34,  0.99,  0.65,  0.31,
     &  0.1/
!
! awsc= sodium chloride
!
      DATA AWSC/10*28.16,
     &  27.17, 26.27, 25.45, 24.69, 23.98, 23.33, 22.72, 22.14, 21.59,
     &  21.08,
     &  20.58, 20.12, 19.67, 19.24, 18.82, 18.43, 18.04, 17.67, 17.32,
     &  16.97,
     &  16.63, 16.31, 15.99, 15.68, 15.38, 15.08, 14.79, 14.51, 14.24,
     &  13.97,
     &  13.70, 13.44, 13.18, 12.93, 12.68, 12.44, 12.20, 11.96, 11.73,
     &  11.50,
     &  11.27, 11.05, 10.82, 10.60, 10.38, 10.16,  9.95,  9.74,  9.52,
     &   9.31,
     &   9.10,  8.89,  8.69,  8.48,  8.27,  8.07,  7.86,  7.65,  7.45,
     &   7.24,
     &   7.04,  6.83,  6.62,  6.42,  6.21,  6.00,  5.79,  5.58,  5.36,
     &   5.15,
     &   4.93,  4.71,  4.48,  4.26,  4.03,  3.80,  3.56,  3.32,  3.07,
     &   2.82,
     &   2.57,  2.30,  2.04,  1.76,  1.48,  1.20,  0.91,  0.61,  0.30,
     &  0.1/
!
! awac= ammonium chloride
!
      DATA AWAC/10*1209.00,
     & 1067.60,949.27,848.62,761.82,686.04,619.16,559.55,505.92,457.25,
     & 412.69,
     & 371.55,333.21,297.13,262.81,229.78,197.59,165.98,135.49,108.57,
     &  88.29,
     &  74.40, 64.75, 57.69, 52.25, 47.90, 44.30, 41.27, 38.65, 36.36,
     &  34.34,
     &  32.52, 30.88, 29.39, 28.02, 26.76, 25.60, 24.51, 23.50, 22.55,
     &  21.65,
     &  20.80, 20.00, 19.24, 18.52, 17.83, 17.17, 16.54, 15.93, 15.35,
     &  14.79,
     &  14.25, 13.73, 13.22, 12.73, 12.26, 11.80, 11.35, 10.92, 10.49,
     &  10.08,
     &   9.67,  9.28,  8.89,  8.51,  8.14,  7.77,  7.42,  7.06,  6.72,
     &   6.37,
     &   6.03,  5.70,  5.37,  5.05,  4.72,  4.40,  4.08,  3.77,  3.45,
     &   3.14,
     &   2.82,  2.51,  2.20,  1.89,  1.57,  1.26,  0.94,  0.62,  0.31,
     &  0.1/
!
! awss= sodium sulfate
!
      DATA AWSS/10*24.10,
     &  23.17, 22.34, 21.58, 20.90, 20.27, 19.69, 19.15, 18.64, 18.17,
     &  17.72,
     &  17.30, 16.90, 16.52, 16.16, 15.81, 15.48, 15.16, 14.85, 14.55,
     &  14.27,
     &  13.99, 13.73, 13.47, 13.21, 12.97, 12.73, 12.50, 12.27, 12.05,
     &  11.84,
     &  11.62, 11.42, 11.21, 11.01, 10.82, 10.63, 10.44, 10.25, 10.07,
     &   9.89,
     &   9.71,  9.53,  9.36,  9.19,  9.02,  8.85,  8.68,  8.51,  8.35,
     &   8.19,
     &   8.02,  7.86,  7.70,  7.54,  7.38,  7.22,  7.06,  6.90,  6.74,
     &   6.58,
     &   6.42,  6.26,  6.10,  5.94,  5.78,  5.61,  5.45,  5.28,  5.11,
     &   4.93,
     &   4.76,  4.58,  4.39,  4.20,  4.01,  3.81,  3.60,  3.39,  3.16,
     &   2.93,
     &   2.68,  2.41,  2.13,  1.83,  1.52,  1.19,  0.86,  0.54,  0.25,
     &  0.1/
!
! awab= ammonium bisulfate
!
      DATA AWAB/10*312.84,
     & 271.43,237.19,208.52,184.28,163.64,145.97,130.79,117.72,106.42,
     &  96.64,
     &  88.16, 80.77, 74.33, 68.67, 63.70, 59.30, 55.39, 51.89, 48.76,
     &  45.93,
     &  43.38, 41.05, 38.92, 36.97, 35.18, 33.52, 31.98, 30.55, 29.22,
     &  27.98,
     &  26.81, 25.71, 24.67, 23.70, 22.77, 21.90, 21.06, 20.27, 19.52,
     &  18.80,
     &  18.11, 17.45, 16.82, 16.21, 15.63, 15.07, 14.53, 14.01, 13.51,
     &  13.02,
     &  12.56, 12.10, 11.66, 11.24, 10.82, 10.42, 10.04,  9.66,  9.29,
     &   8.93,
     &   8.58,  8.24,  7.91,  7.58,  7.26,  6.95,  6.65,  6.35,  6.05,
     &   5.76,
     &   5.48,  5.20,  4.92,  4.64,  4.37,  4.09,  3.82,  3.54,  3.27,
     &   2.99,
     &   2.70,  2.42,  2.12,  1.83,  1.52,  1.22,  0.90,  0.59,  0.28,
     &  0.1/
!
! awsa= sulfuric acid
!
      DATA AWSA/34.00, 33.56, 29.22, 26.55, 24.61, 23.11, 21.89, 20.87,
     &  19.99, 18.45,
     &  17.83, 17.26, 16.73, 16.25, 15.80, 15.38, 14.98, 14.61, 14.26,
     &  13.93,
     &  13.61, 13.30, 13.01, 12.73, 12.47, 12.21, 11.96, 11.72, 11.49,
     &  11.26,
     &  11.04, 10.83, 10.62, 10.42, 10.23, 10.03,  9.85,  9.67,  9.49,
     &   9.31,
     &   9.14,  8.97,  8.81,  8.65,  8.49,  8.33,  8.18,  8.02,  7.87,
     &   7.73,
     &   7.58,  7.44,  7.29,  7.15,  7.01,  6.88,  6.74,  6.61,  6.47,
     &   6.34,
     &   6.21,  6.07,  5.94,  5.81,  5.68,  5.55,  5.43,  5.30,  5.17,
     &   5.04,
     &   4.91,  4.78,  4.65,  4.52,  4.39,  4.26,  4.13,  4.00,  3.86,
     &   3.73,
     &   3.59,  3.45,  3.31,  3.17,  3.02,  2.87,  2.71,  2.56,  2.39,
     &   2.22,
     &   2.05,  1.87,  1.68,  1.48,  1.27,  1.04,  0.80,  0.55,  0.28,
     &  0.1/
!
! awlc= (NH4)3H(SO4)2
!
      DATA AWLC/10*125.37,
     & 110.10, 97.50, 86.98, 78.08, 70.49, 63.97, 58.33, 53.43, 49.14,
     &  45.36,
     &  42.03, 39.07, 36.44, 34.08, 31.97, 30.06, 28.33, 26.76, 25.32,
     &  24.01,
     &  22.81, 21.70, 20.67, 19.71, 18.83, 18.00, 17.23, 16.50, 15.82,
     &  15.18,
     &  14.58, 14.01, 13.46, 12.95, 12.46, 11.99, 11.55, 11.13, 10.72,
     &  10.33,
     &   9.96,  9.60,  9.26,  8.93,  8.61,  8.30,  8.00,  7.72,  7.44,
     &   7.17,
     &   6.91,  6.66,  6.42,  6.19,  5.96,  5.74,  5.52,  5.31,  5.11,
     &   4.91,
     &   4.71,  4.53,  4.34,  4.16,  3.99,  3.81,  3.64,  3.48,  3.31,
     &   3.15,
     &   2.99,  2.84,  2.68,  2.53,  2.37,  2.22,  2.06,  1.91,  1.75,
     &   1.60,
     &   1.44,  1.28,  1.12,  0.95,  0.79,  0.62,  0.45,  0.29,  0.14,
     &  0.1/
!
! awan= ammonium nitrate
!
      DATA AWAN/10*960.19,
     & 853.15,763.85,688.20,623.27,566.92,517.54,473.91,435.06,400.26,
     & 368.89,
     & 340.48,314.63,291.01,269.36,249.46,231.11,214.17,198.50,184.00,
     & 170.58,
     & 158.15,146.66,136.04,126.25,117.24,108.97,101.39, 94.45, 88.11,
     &  82.33,
     &  77.06, 72.25, 67.85, 63.84, 60.16, 56.78, 53.68, 50.81, 48.17,
     &  45.71,
     &  43.43, 41.31, 39.32, 37.46, 35.71, 34.06, 32.50, 31.03, 29.63,
     &  28.30,
     &  27.03, 25.82, 24.67, 23.56, 22.49, 21.47, 20.48, 19.53, 18.61,
     &  17.72,
     &  16.86, 16.02, 15.20, 14.41, 13.64, 12.89, 12.15, 11.43, 10.73,
     &  10.05,
     &   9.38,  8.73,  8.09,  7.47,  6.86,  6.27,  5.70,  5.15,  4.61,
     &   4.09,
     &   3.60,  3.12,  2.66,  2.23,  1.81,  1.41,  1.03,  0.67,  0.32,
     &  0.1/
!
! awsb= sodium bisulfate
!
      DATA AWSB/10*55.99,
     &  53.79, 51.81, 49.99, 48.31, 46.75, 45.28, 43.91, 42.62, 41.39,
     &  40.22,
     &  39.10, 38.02, 36.99, 36.00, 35.04, 34.11, 33.21, 32.34, 31.49,
     &  30.65,
     &  29.84, 29.04, 28.27, 27.50, 26.75, 26.01, 25.29, 24.57, 23.87,
     &  23.17,
     &  22.49, 21.81, 21.15, 20.49, 19.84, 19.21, 18.58, 17.97, 17.37,
     &  16.77,
     &  16.19, 15.63, 15.08, 14.54, 14.01, 13.51, 13.01, 12.53, 12.07,
     &  11.62,
     &  11.19, 10.77, 10.36,  9.97,  9.59,  9.23,  8.87,  8.53,  8.20,
     &   7.88,
     &   7.57,  7.27,  6.97,  6.69,  6.41,  6.14,  5.88,  5.62,  5.36,
     &   5.11,
     &   4.87,  4.63,  4.39,  4.15,  3.92,  3.68,  3.45,  3.21,  2.98,
     &   2.74,
     &   2.49,  2.24,  1.98,  1.72,  1.44,  1.16,  0.87,  0.57,  0.28,
     &  0.1/
!
! *** ZSR RELATIONSHIP PARAMETERS **************************************
!
! awas= ammonium sulfate
!
!      DATA AWAS/33*100.,30,30,30,29.54,28.25,27.06,25.94,
!     & 24.89,23.90,22.97,22.10,21.27,20.48,19.73,19.02,18.34,17.69,
!     & 17.07,16.48,15.91,15.37,14.85,14.34,13.86,13.39,12.94,12.50,
!     & 12.08,11.67,11.27,10.88,10.51,10.14, 9.79, 9.44, 9.10, 8.78,
!     &  8.45, 8.14, 7.83, 7.53, 7.23, 6.94, 6.65, 6.36, 6.08, 5.81,
!     &  5.53, 5.26, 4.99, 4.72, 4.46, 4.19, 3.92, 3.65, 3.38, 3.11,
!     &  2.83, 2.54, 2.25, 1.95, 1.63, 1.31, 0.97, 0.63, 0.30, 0.001/
!
! awsn= sodium nitrate
!
!      DATA AWSN/ 9*1.e5,685.59,
!     & 451.00,336.46,268.48,223.41,191.28,
!     & 167.20,148.46,133.44,121.12,110.83,
!     & 102.09,94.57,88.03,82.29,77.20,72.65,68.56,64.87,61.51,58.44,
!     & 55.62,53.03,50.63,48.40,46.32,44.39,42.57,40.87,39.27,37.76,
!     & 36.33,34.98,33.70,32.48,31.32,30.21,29.16,28.14,27.18,26.25,
!     & 25.35,24.50,23.67,22.87,22.11,21.36,20.65,19.95,19.28,18.62,
!     & 17.99,17.37,16.77,16.18,15.61,15.05,14.51,13.98,13.45,12.94,
!     & 12.44,11.94,11.46,10.98,10.51,10.04, 9.58, 9.12, 8.67, 8.22,
!     &  7.77, 7.32, 6.88, 6.43, 5.98, 5.53, 5.07, 4.61, 4.15, 3.69,
!     &  3.22, 2.76, 2.31, 1.87, 1.47, 1.10, 0.77, 0.48, 0.23, 0.001/
!
! awsc= sodium chloride
!
!      DATA AWSC/
!     &  100., 100., 100., 100., 100., 100., 100., 100., 100., 100.,
!     &  100., 100., 100., 100., 100., 100., 100., 100., 100.,16.34,
!     & 16.28,16.22,16.15,16.09,16.02,15.95,15.88,15.80,15.72,15.64,
!     & 15.55,15.45,15.36,15.25,15.14,15.02,14.89,14.75,14.60,14.43,
!     & 14.25,14.04,13.81,13.55,13.25,12.92,12.56,12.19,11.82,11.47,
!     & 11.13,10.82,10.53,10.26,10.00, 9.76, 9.53, 9.30, 9.09, 8.88,
!     &  8.67, 8.48, 8.28, 8.09, 7.90, 7.72, 7.54, 7.36, 7.17, 6.99,
!     &  6.81, 6.63, 6.45, 6.27, 6.09, 5.91, 5.72, 5.53, 5.34, 5.14,
!     &  4.94, 4.74, 4.53, 4.31, 4.09, 3.86, 3.62, 3.37, 3.12, 2.85,
!     &  2.58, 2.30, 2.01, 1.72, 1.44, 1.16, 0.89, 0.64, 0.40, 0.18/
!
! awac= ammonium chloride
!
!      DATA AWAC/
!     &  100., 100., 100., 100., 100., 100., 100., 100., 100., 100.,
!     &  100., 100., 100., 100., 100., 100., 100., 100., 100.,31.45,
!     & 31.30,31.14,30.98,30.82,30.65,30.48,30.30,30.11,29.92,29.71,
!     & 29.50,29.29,29.06,28.82,28.57,28.30,28.03,27.78,27.78,27.77,
!     & 27.77,27.43,27.07,26.67,26.21,25.73,25.18,24.56,23.84,23.01,
!     & 22.05,20.97,19.85,18.77,17.78,16.89,16.10,15.39,14.74,14.14,
!     & 13.59,13.06,12.56,12.09,11.65,11.22,10.81,10.42,10.03, 9.66,
!     &  9.30, 8.94, 8.59, 8.25, 7.92, 7.59, 7.27, 6.95, 6.63, 6.32,
!     &  6.01, 5.70, 5.39, 5.08, 4.78, 4.47, 4.17, 3.86, 3.56, 3.25,
!     &  2.94, 2.62, 2.30, 1.98, 1.65, 1.32, 0.97, 0.62, 0.26, 0.13/
!
! awss= sodium sulfate
!
!      DATA AWSS/34*1.e5,23*14.30,14.21,12.53,11.47,
!     & 10.66,10.01, 9.46, 8.99, 8.57, 8.19, 7.85, 7.54, 7.25, 6.98,
!     &  6.74, 6.50, 6.29, 6.08, 5.88, 5.70, 5.52, 5.36, 5.20, 5.04,
!     &  4.90, 4.75, 4.54, 4.34, 4.14, 3.93, 3.71, 3.49, 3.26, 3.02,
!     &  2.76, 2.49, 2.20, 1.89, 1.55, 1.18, 0.82, 0.49, 0.22, 0.001/
!
! awab= ammonium bisulfate
!
!      DATA AWAB/356.45,296.51,253.21,220.47,194.85,
!     & 174.24,157.31,143.16,131.15,120.82,
!     & 111.86,103.99,97.04,90.86,85.31,80.31,75.78,71.66,67.90,64.44,
!     &  61.25,58.31,55.58,53.04,50.68,48.47,46.40,44.46,42.63,40.91,
!     &  39.29,37.75,36.30,34.92,33.61,32.36,31.18,30.04,28.96,27.93,
!     &  26.94,25.99,25.08,24.21,23.37,22.57,21.79,21.05,20.32,19.63,
!     &  18.96,18.31,17.68,17.07,16.49,15.92,15.36,14.83,14.31,13.80,
!     &  13.31,12.83,12.36,11.91,11.46,11.03,10.61,10.20, 9.80, 9.41,
!     &   9.02, 8.64, 8.28, 7.91, 7.56, 7.21, 6.87, 6.54, 6.21, 5.88,
!     &   5.56, 5.25, 4.94, 4.63, 4.33, 4.03, 3.73, 3.44, 3.14, 2.85,
!     &   2.57, 2.28, 1.99, 1.71, 1.42, 1.14, 0.86, 0.57, 0.29, 0.001/
!
! awsa= sulfuric acid
!
!      DATA AWSA/
!     & 34.0,33.56,29.22,26.55,24.61,23.11,21.89,20.87,19.99,
!     & 19.21,18.51,17.87,17.29,16.76,16.26,15.8,15.37,14.95,14.56,
!     & 14.20,13.85,13.53,13.22,12.93,12.66,12.40,12.14,11.90,11.67,
!     & 11.44,11.22,11.01,10.8,10.60,10.4,10.2,10.01,9.83,9.65,9.47,
!     & 9.3,9.13,8.96,8.81,8.64,8.48,8.33,8.17,8.02,7.87,7.72,7.58,
!     & 7.44,7.30,7.16,7.02,6.88,6.75,6.61,6.48,6.35,6.21,6.08,5.95,
!     & 5.82,5.69,5.56,5.44,5.31,5.18,5.05,4.92,4.79,4.66,4.53,4.40,
!     & 4.27,4.14,4.,3.87,3.73,3.6,3.46,3.31,3.17,3.02,2.87,2.72,
!     & 2.56,2.4,2.23,2.05,1.87,1.68,1.48,1.27,1.05,0.807,0.552,0.281/
!
! awlc= (NH4)3H(SO4)2
!
!      DATA AWLC/34*1.e5,17.0,16.5,15.94,15.31,14.71,14.14,
!     & 13.60,13.08,12.59,12.12,11.68,11.25,10.84,10.44,10.07, 9.71,
!     &  9.36, 9.02, 8.70, 8.39, 8.09, 7.80, 7.52, 7.25, 6.99, 6.73,
!     &  6.49, 6.25, 6.02, 5.79, 5.57, 5.36, 5.15, 4.95, 4.76, 4.56,
!     &  4.38, 4.20, 4.02, 3.84, 3.67, 3.51, 3.34, 3.18, 3.02, 2.87,
!     &  2.72, 2.57, 2.42, 2.28, 2.13, 1.99, 1.85, 1.71, 1.57, 1.43,
!     &  1.30, 1.16, 1.02, 0.89, 0.75, 0.61, 0.46, 0.32, 0.16, 0.001/
!
! awan= ammonium nitrate
!
!      DATA AWAN/31*1.e5,
!     &       97.17,92.28,87.66,83.15,78.87,74.84,70.98,67.46,64.11,
!     & 60.98,58.07,55.37,52.85,50.43,48.24,46.19,44.26,42.40,40.70,
!     & 39.10,37.54,36.10,34.69,33.35,32.11,30.89,29.71,28.58,27.46,
!     & 26.42,25.37,24.33,23.89,22.42,21.48,20.56,19.65,18.76,17.91,
!     & 17.05,16.23,15.40,14.61,13.82,13.03,12.30,11.55,10.83,10.14,
!     &  9.44, 8.79, 8.13, 7.51, 6.91, 6.32, 5.75, 5.18, 4.65, 4.14,
!     &  3.65, 3.16, 2.71, 2.26, 1.83, 1.42, 1.03, 0.66, 0.30, 0.001/
!
! awsb= sodium bisulfate
!
!      DATA AWSB/173.72,156.88,142.80,130.85,120.57,
!     & 111.64,103.80,96.88,90.71,85.18,
!     & 80.20,75.69,71.58,67.82,64.37,61.19,58.26,55.53,53.00,50.64,
!     & 48.44,46.37,44.44,42.61,40.90,39.27,37.74,36.29,34.91,33.61,
!     & 32.36,31.18,30.05,28.97,27.94,26.95,26.00,25.10,24.23,23.39,
!     & 22.59,21.81,21.07,20.35,19.65,18.98,18.34,17.71,17.11,16.52,
!     & 15.95,15.40,14.87,14.35,13.85,13.36,12.88,12.42,11.97,11.53,
!     & 11.10,10.69,10.28, 9.88, 9.49, 9.12, 8.75, 8.38, 8.03, 7.68,
!     &  7.34, 7.01, 6.69, 6.37, 6.06, 5.75, 5.45, 5.15, 4.86, 4.58,
!     &  4.30, 4.02, 3.76, 3.49, 3.23, 2.98, 2.73, 2.48, 2.24, 2.01,
!     &  1.78, 1.56, 1.34, 1.13, 0.92, 0.73, 0.53, 0.35, 0.17, 0.001/
!
! *** END OF BLOCK DATA SUBPROGRAM *************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE INIT1
! *** THIS SUBROUTINE INITIALIZES ALL GLOBAL VARIABLES FOR AMMONIUM     
!     SULFATE AEROSOL SYSTEMS (SUBROUTINE ISRP1)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE INIT1 (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) WI, RHI, TEMPI
      DIMENSION WI(NCOMP)
      COMPLEX(8) IC,GII,GI0,XX
      COMPLEX(8) ln10
      PARAMETER (LN10=2.30258509299404568402D0)
!
! *** SAVE INPUT VARIABLES IN COMMON BLOCK ******************************
!
      IF (IPROB.EQ.0) THEN                 ! FORWARD CALCULATION
         DO I=1,NCOMP
!            W(I) = (WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
               W(I) = CMPLX(TINY,AIMAG(WI(I)),8)
            ELSE
               W(I) = WI(I)
            ENDIF
!            WB(I) = 0.d0
         ENDDO
      ELSE
         DO I=1,NCOMP                      ! REVERSE CALCULATION
!            WAER(I) = MAXCR(WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
               WAER(I) = CMPLX(TINY,AIMAG(WI(I)),8)
            ELSE
               WAER(I) = WI(I)
            ENDIF
            W(I)    = ZERO
         ENDDO
      ENDIF
      RH      = RHI
      TEMP    = TEMPI
!
! *** CALCULATE EQUILIBRIUM CONSTANTS ***********************************
!
      XK1  = 1.015e-2  ! HSO4(aq)         <==> H(aq)     + SO4(aq)
      XK21 = 57.639    ! NH3(g)           <==> NH3(aq)
      XK22 = 1.805e-5  ! NH3(aq)          <==> NH4(aq)   + OH(aq)
      XK7  = 1.817     ! (NH4)2SO4(s)     <==> 2*NH4(aq) + SO4(aq)
      XK12 = 1.382e2   ! NH4HSO4(s)       <==> NH4(aq)   + HSO4(aq)
      XK13 = 29.268    ! (NH4)3H(SO4)2(s) <==> 3*NH4(aq) + HSO4(aq) + SO4(aq)
      XKW  = 1.010e-14 ! H2O              <==> H(aq)     + OH(aq)
!
      IF (INT(TEMP) .NE. 298) THEN   ! FOR T != 298K or 298.15K
         T0  = 298.15
         T0T = T0/TEMP
         COEF= 1.0+LOG(T0T)-T0T
         XK1 = XK1 *EXP(  8.85*(T0T-1.0) + 25.140*COEF)
         XK21= XK21*EXP( 13.79*(T0T-1.0) -  5.393*COEF)
         XK22= XK22*EXP( -1.50*(T0T-1.0) + 26.920*COEF)
         XK7 = XK7 *EXP( -2.65*(T0T-1.0) + 38.570*COEF)
         XK12= XK12*EXP( -2.87*(T0T-1.0) + 15.830*COEF)
         XK13= XK13*EXP( -5.19*(T0T-1.0) + 54.400*COEF)
         XKW = XKW *EXP(-22.52*(T0T-1.0) + 26.920*COEF)
      ENDIF
      XK2 = XK21*XK22       
!
! *** CALCULATE DELIQUESCENCE RELATIVE HUMIDITIES (UNICOMPONENT) ********
!
      DRH2SO4  = 0.0000D0
      DRNH42S4 = 0.7997D0
      DRNH4HS4 = 0.4000D0
      DRLC     = 0.6900D0
      IF (INT(TEMP) .NE. 298) THEN
         T0       = 298.15d0
         TCF      = 1.0/TEMP - 1.0/T0
         DRNH42S4 = DRNH42S4*EXP( 80.*TCF) 
         DRNH4HS4 = DRNH4HS4*EXP(384.*TCF) 
         DRLC     = DRLC    *EXP(186.*TCF) 
      ENDIF
!
! *** CALCULATE MUTUAL DELIQUESCENCE RELATIVE HUMIDITIES ****************
!
      DRMLCAB = 0.3780D0              ! (NH4)3H(SO4)2 & NH4HSO4 
      DRMLCAS = 0.6900D0              ! (NH4)3H(SO4)2 & (NH4)2SO4 
!CC      IF (INT(TEMP) .NE. 298) THEN      ! For the time being.
!CC         T0       = 298.15d0
!CC         TCF      = 1.0/TEMP - 1.0/T0
!CC         DRMLCAB  = DRMLCAB*EXP(507.506*TCF) 
!CC         DRMLCAS  = DRMLCAS*EXP(133.865*TCF) 
!CC      ENDIF
!
! *** LIQUID PHASE ******************************************************
!
      CHNO3  = ZERO
      CHCL   = ZERO
      CH2SO4 = ZERO
      COH    = ZERO
      WATER  = TINY
!
      DO I=1,NPAIR
         MOLALR(I)=ZERO
         GAMA(I)  =0.1d0
         GAMIN(I) =GREAT
         GAMOU(I) =GREAT
         M0(I)    =1d5
      ENDDO
!
      DO I=1,NPAIR
         GAMA(I) = 0.1d0
      ENDDO
!
      DO I=1,NIONS
!         MOLALB(I) = 0.d0
         MOLAL(I)=ZERO
      ENDDO
      COH = ZERO
!
      DO I=1,NGASAQ
         GASAQ(I)=ZERO
      ENDDO
!
! *** SOLID PHASE *******************************************************
!
      CNH42S4= ZERO
      CNH4HS4= ZERO
      CNACL  = ZERO
      CNA2SO4= ZERO
      CNANO3 = ZERO
      CNH4NO3= ZERO
      CNH4CL = ZERO
      CNAHSO4= ZERO
      CLC    = ZERO
!
! *** GAS PHASE *********************************************************
!
      GNH3   = ZERO
      GHNO3  = ZERO
      GHCL   = ZERO
!
! *** CALCULATE ZSR PARAMETERS ******************************************
!
      IRH    = MIN (INT(RH*NZSR+0.5),NZSR)  ! Position in ZSR arrays
      IRH    = MAX (IRH, 1)
!
!      M0(01) = AWSC(IRH)      ! NACl
!      IF (M0(01) .LT. 100.0) THEN
!         IC = M0(01)
!         CALL KMTAB(IC,298.0,     GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(01) = M0(01)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(02) = AWSS(IRH)      ! (NA)2SO4
!      IF (M0(02) .LT. 100.0) THEN
!         IC = 3.0*M0(02)
!         CALL KMTAB(IC,298.0,     XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(02) = M0(02)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(03) = AWSN(IRH)      ! NANO3
!      IF (M0(03) .LT. 100.0) THEN
!         IC = M0(03)
!         CALL KMTAB(IC,298.0,     XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(03) = M0(03)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(04) = AWAS(IRH)      ! (NH4)2SO4
!      IF (M0(04) .LT. 100.0) THEN
!         IC = 3.0*M0(04)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(04) = M0(04)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(05) = AWAN(IRH)      ! NH4NO3
!      IF (M0(05) .LT. 100.0) THEN
!         IC     = M0(05)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX)
!         M0(05) = M0(05)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(06) = AWAC(IRH)      ! NH4CL
!      IF (M0(06) .LT. 100.0) THEN
!         IC = M0(06)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX)
!         M0(06) = M0(06)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(07) = AWSA(IRH)      ! 2H-SO4
!      IF (M0(07) .LT. 100.0) THEN
!         IC = 3.0*M0(07)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX)
!         M0(07) = M0(07)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(08) = AWSA(IRH)      ! H-HSO4
!CC      IF (M0(08) .LT. 100.0) THEN     ! These are redundant, because M0(8) is not used
!CC         IC = M0(08)
!CC         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CCCCC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX)
!CC         M0(08) = M0(08)*EXP(LN10*(GI0-GII))
!CC      ENDIF
!
      M0(09) = AWAB(IRH)      ! NH4HSO4
!      IF (M0(09) .LT. 100.0) THEN
!         IC = M0(09)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX)
!         M0(09) = M0(09)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(12) = AWSB(IRH)      ! NAHSO4
!      IF (M0(12) .LT. 100.0) THEN
!         IC = M0(12)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GI0)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GII)
!         M0(12) = M0(12)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(13) = AWLC(IRH)      ! (NH4)3H(SO4)2
!      IF (M0(13) .LT. 100.0) THEN
!         IC     = 4.0*M0(13)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G130   = 0.2*(3.0*GI0+2.0*GII)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G13I   = 0.2*(3.0*GI0+2.0*GII)
!         M0(13) = M0(13)*EXP(LN10*SNGL(G130-G13I))
!      ENDIF
!
! *** OTHER INITIALIZATIONS *********************************************
!
      ICLACT  = 0
      CALAOU  = .TRUE.
      CALAIN  = .TRUE.
      FRST    = .TRUE.
      SCASE   = '??'
      SULRATW = 2.D0
      SODRAT  = ZERO
      NOFER   = 0
      STKOFL  =.FALSE.
      DO I=1,NERRMX
         ERRSTK(I) =-999
         ERRMSG(I) = 'MESSAGE N/A'
      ENDDO
!
! *** END OF SUBROUTINE INIT1 *******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE INIT2
! *** THIS SUBROUTINE INITIALIZES ALL GLOBAL VARIABLES FOR AMMONIUM,
!     NITRATE, SULFATE AEROSOL SYSTEMS (SUBROUTINE ISRP2)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE INIT2 (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) WI, RHI, TEMPI
      DIMENSION WI(NCOMP)
      LOGICAL FLAGNP
      COMPLEX(8) IC,GII,GI0,XX
      COMPLEX(8) ln10
      PARAMETER (LN10=2.30258509299404568402D0)
!
! *** SAVE INPUT VARIABLES IN COMMON BLOCK ******************************
!
      IF (IPROB.EQ.0) THEN                 ! FORWARD CALCULATION
         DO I=1,NCOMP
!            W(I) = (WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
               W(I) = CMPLX(TINY,AIMAG(WI(I)),8)
            ELSE
               W(I) = WI(I)
            ENDIF
!            WB(I) = ZERO
         ENDDO
      ELSE
         DO I=1,NCOMP                   ! REVERSE CALCULATION
!            WAER(I) = MAXCR(WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
               WAER(I) = CMPLX(TINY,AIMAG(WI(I)),8)
            ELSE
               WAER(I) = WI(I)
            ENDIF
            W(I)    = ZERO
         ENDDO
      ENDIF
      RH      = RHI
      TEMP    = TEMPI
!
! *** CALCULATE EQUILIBRIUM CONSTANTS ***********************************
!
      XK1  = 1.015e-2  ! HSO4(aq)         <==> H(aq)     + SO4(aq)
      XK21 = 57.639    ! NH3(g)           <==> NH3(aq)
      XK22 = 1.805e-5  ! NH3(aq)          <==> NH4(aq)   + OH(aq)
      XK4  = 2.511e6   ! HNO3(g)          <==> H(aq)     + NO3(aq) ! ISORR
!CC      XK4  = 3.638e6   ! HNO3(g)          <==> H(aq)     + NO3(aq) ! SEQUIL
      XK41 = 2.100e5   ! HNO3(g)          <==> HNO3(aq)
      XK7  = 1.817     ! (NH4)2SO4(s)     <==> 2*NH4(aq) + SO4(aq)
      XK10 = 5.746e-17 ! NH4NO3(s)        <==> NH3(g)    + HNO3(g) ! ISORR
!CC      XK10 = 2.985e-17 ! NH4NO3(s)        <==> NH3(g)    + HNO3(g) ! SEQUIL
      XK12 = 1.382e2   ! NH4HSO4(s)       <==> NH4(aq)   + HSO4(aq)
      XK13 = 29.268    ! (NH4)3H(SO4)2(s) <==> 3*NH4(aq) + HSO4(aq) + SO4(aq)
      XKW  = 1.010e-14 ! H2O              <==> H(aq)     + OH(aq)
!
      IF (INT(TEMP) .NE. 298) THEN   ! FOR T != 298K or 298.15K
         T0  = 298.15D0
         T0T = T0/TEMP
         COEF= 1.0+LOG(T0T)-T0T
         XK1 = XK1 *EXP(  8.85*(T0T-1.0) + 25.140*COEF)
         XK21= XK21*EXP( 13.79*(T0T-1.0) -  5.393*COEF)
         XK22= XK22*EXP( -1.50*(T0T-1.0) + 26.920*COEF)
         XK4 = XK4 *EXP( 29.17*(T0T-1.0) + 16.830*COEF) !ISORR
!CC         XK4 = XK4 *EXP( 29.47*(T0T-1.0) + 16.840*COEF) ! SEQUIL
         XK41= XK41*EXP( 29.17*(T0T-1.0) + 16.830*COEF)
         XK7 = XK7 *EXP( -2.65*(T0T-1.0) + 38.570*COEF)
         XK10= XK10*EXP(-74.38*(T0T-1.0) +  6.120*COEF) ! ISORR
!CC         XK10= XK10*EXP(-75.11*(T0T-1.0) + 13.460*COEF) ! SEQUIL
         XK12= XK12*EXP( -2.87*(T0T-1.0) + 15.830*COEF)
         XK13= XK13*EXP( -5.19*(T0T-1.0) + 54.400*COEF)
         XKW = XKW *EXP(-22.52*(T0T-1.0) + 26.920*COEF)
      ENDIF
      XK2  = XK21*XK22       
      XK42 = XK4/XK41
!
! *** CALCULATE DELIQUESCENCE RELATIVE HUMIDITIES (UNICOMPONENT) ********
!
      DRH2SO4  = ZERO
      DRNH42S4 = 0.7997D0
      DRNH4HS4 = 0.4000D0
      DRNH4NO3 = 0.6183D0
      DRLC     = 0.6900D0
      IF (INT(TEMP) .NE. 298) THEN
         T0       = 298.15D0
         TCF      = 1.0/TEMP - 1.0/T0
         DRNH4NO3 = DRNH4NO3*EXP(852.*TCF)
         DRNH42S4 = DRNH42S4*EXP( 80.*TCF)
         DRNH4HS4 = DRNH4HS4*EXP(384.*TCF) 
         DRLC     = DRLC    *EXP(186.*TCF) 
         DRNH4NO3 = MIN (REAL(DRNH4NO3),REAL(DRNH42S4)) ! ADJUST FOR DRH CROSSOVER AT T<271K
      ENDIF
!
! *** CALCULATE MUTUAL DELIQUESCENCE RELATIVE HUMIDITIES ****************
!
      DRMLCAB = 0.3780D0              ! (NH4)3H(SO4)2 & NH4HSO4 
      DRMLCAS = 0.6900D0              ! (NH4)3H(SO4)2 & (NH4)2SO4 
      DRMASAN = 0.6000D0              ! (NH4)2SO4     & NH4NO3
!CC      IF (INT(TEMP) .NE. 298) THEN    ! For the time being
!CC         T0       = 298.15d0
!CC         TCF      = 1.0/TEMP - 1.0/T0
!CC         DRMLCAB  = DRMLCAB*EXP( 507.506*TCF) 
!CC         DRMLCAS  = DRMLCAS*EXP( 133.865*TCF) 
!CC         DRMASAN  = DRMASAN*EXP(1269.068*TCF)
!CC      ENDIF
!
! *** LIQUID PHASE ******************************************************
!
      CHNO3  = ZERO
      CHCL   = ZERO
      CH2SO4 = ZERO
      COH    = ZERO
      WATER  = TINY
!
      DO I=1,NPAIR
         MOLALR(I)=ZERO
         GAMA(I)  =0.1D0
         GAMIN(I) = 1.D10 ! GREAT
         GAMOU(I) = 1.D10 !GREAT
         M0(I)    =1d5
      ENDDO
!
      DO I=1,NPAIR
         GAMA(I) = 0.1d0
      ENDDO
!
      DO I=1,NIONS
         MOLAL(I)=ZERO
      ENDDO
      COH = ZERO
!
      DO I=1,NGASAQ
         GASAQ(I)=ZERO
      ENDDO
!
! *** SOLID PHASE *******************************************************
!
      CNH42S4= ZERO
      CNH4HS4= ZERO
      CNACL  = ZERO
      CNA2SO4= ZERO
      CNANO3 = ZERO
      CNH4NO3= ZERO
      CNH4CL = ZERO
      CNAHSO4= ZERO
      CLC    = ZERO
!
! *** GAS PHASE *********************************************************
!
      GNH3   = ZERO
      GHNO3  = ZERO
      GHCL   = ZERO
!
! *** CALCULATE ZSR PARAMETERS ******************************************
!
      IRH    = MIN (INT(RH*NZSR+0.5),NZSR)  ! Position in ZSR arrays
      IRH    = MAX (IRH, 1)
!
!      M0(01) = AWSC(IRH)      ! NACl
!      IF (M0(01) .LT. 100.0) THEN
!         IC = M0(01)
!         CALL KMTAB(IC,298.0,     GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(01) = M0(01)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(02) = AWSS(IRH)      ! (NA)2SO4
!      IF (M0(02) .LT. 100.0) THEN
!         IC = 3.0*M0(02)
!         CALL KMTAB(IC,298.0,     XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(02) = M0(02)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(03) = AWSN(IRH)      ! NANO3
!      IF (M0(03) .LT. 100.0) THEN
!         IC = M0(03)
!         CALL KMTAB(IC,298.0,     XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(03) = M0(03)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(04) = AWAS(IRH)      ! (NH4)2SO4
!      IF (M0(04) .LT. 100.0) THEN
!         IC = 3.0*M0(04)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(04) = M0(04)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(05) = AWAN(IRH)      ! NH4NO3
!      IF (M0(05) .LT. 100.0) THEN
!         IC     = M0(05)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX)
!         M0(05) = M0(05)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(06) = AWAC(IRH)      ! NH4CL
!      IF (M0(06) .LT. 100.0) THEN
!         IC = M0(06)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX)
!         M0(06) = M0(06)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(07) = AWSA(IRH)      ! 2H-SO4
!      IF (M0(07) .LT. 100.0) THEN
!         IC = 3.0*M0(07)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX)
!         M0(07) = M0(07)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(08) = AWSA(IRH)      ! H-HSO4
!CC      IF (M0(08) .LT. 100.0) THEN     ! These are redundant, because M0(8) is not used
!CC         IC = M0(08)
!CC         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CCCCC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX)
!CC         M0(08) = M0(08)*EXP(LN10*(GI0-GII))
!CC      ENDIF
!
      M0(09) = AWAB(IRH)      ! NH4HSO4
!      IF (M0(09) .LT. 100.0) THEN
!         IC = M0(09)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX)
!         M0(09) = M0(09)*EXP(LN10*(GI0-GII))
!      ENDIF
!
!      M0(12) = AWSB(IRH)      ! NAHSO4
!      IF (M0(12) .LT. 100.0) THEN
!         IC = M0(12)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GI0)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GII)
!         M0(12) = M0(12)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(13) = AWLC(IRH)      ! (NH4)3H(SO4)2
!      IF (M0(13) .LT. 100.0) THEN
!         IC     = 4.0*M0(13)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G130   = 0.2*(3.0*GI0+2.0*GII)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G13I   = 0.2*(3.0*GI0+2.0*GII)
!         M0(13) = M0(13)*EXP(LN10*SNGL(G130-G13I))
!      ENDIF
!
! *** OTHER INITIALIZATIONS *********************************************
!
      ICLACT  = 0
      CALAOU  = .TRUE.
      CALAIN  = .TRUE.
      FRST    = .TRUE.
      FLAGNP  = .FALSE.
      NONPHYS = .FALSE.
      SCASE   = '??'
      SULRATW = 2.D0
      SODRAT  = ZERO
      NOFER   = 0
      STKOFL  =.FALSE.
      DO 60 I=1,NERRMX
         ERRSTK(I) =-999
         ERRMSG(I) = 'MESSAGE N/A'
   60 CONTINUE
!
! *** END OF SUBROUTINE INIT2 *******************************************
!
      END





!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISOINIT3
! *** THIS SUBROUTINE INITIALIZES ALL GLOBAL VARIABLES FOR AMMONIUM,
!     SODIUM, CHLORIDE, NITRATE, SULFATE AEROSOL SYSTEMS (SUBROUTINE 
!     ISRP3)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISOINIT3 (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: WI(NCOMP), RHI, TEMPI
      COMPLEX(8)      IC,GII,GI0,XX
      COMPLEX(8) ln10
      
      PARAMETER (LN10=2.30258509299404568402D0)
!
! *** SAVE INPUT VARIABLES IN COMMON BLOCK ******************************
!
      IF (IPROB.EQ.0) THEN                 ! FORWARD CALCULATION
         DO I=1,NCOMP
!            W(I) = (WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
!               WRITE(*,*) 'WI',WI
               W(I) = CMPLX(TINY,AIMAG(WI(I)),8)
!               WRITE(*,*) 'W(I)',I, W(I)
!               PAUSE
            ELSE
               W(I) = WI(I)
            ENDIF
         ENDDO
      ELSE
         DO I=1,NCOMP                      ! REVERSE CALCULATION
!            WAER(I) = MAXCR(WI(I), TINY)
            IF (TINY .GT. REAL(WI(I))) THEN
!               WAER(I) = TINY
!               WRITE(*,*) 'WI',WI
               WAER(I) = CMPLX(TINY,AIMAG(WI(I)),8)
!               WRITE(*,*) 'WAER(I)',I, WAER(I)
!               PAUSE
            ELSE
               WAER(I) = WI(I)
            ENDIF
            W(I)    = ZERO
         ENDDO
      ENDIF
      RH      = RHI
      TEMP    = TEMPI
!
! *** CALCULATE EQUILIBRIUM CONSTANTS ***********************************
!
      XK1  = 1.015D-2  ! HSO4(aq)         <==> H(aq)     + SO4(aq)
      XK21 = 57.639D0  ! NH3(g)           <==> NH3(aq)
      XK22 = 1.805D-5  ! NH3(aq)          <==> NH4(aq)   + OH(aq)
      XK3  = 1.971D6   ! HCL(g)           <==> H(aq)     + CL(aq)
      XK31 = 2.500e3   ! HCL(g)           <==> HCL(aq)
      XK4  = 2.511e6   ! HNO3(g)          <==> H(aq)     + NO3(aq) ! ISORR
!CC      XK4  = 3.638e6   ! HNO3(g)          <==> H(aq)     + NO3(aq) ! SEQUIL
      XK41 = 2.100e5   ! HNO3(g)          <==> HNO3(aq)
      XK5  = 0.4799D0  ! NA2SO4(s)        <==> 2*NA(aq)  + SO4(aq)
      XK6  = 1.086D-16 ! NH4CL(s)         <==> NH3(g)    + HCL(g)
      XK7  = 1.817D0   ! (NH4)2SO4(s)     <==> 2*NH4(aq) + SO4(aq)
      XK8  = 37.661D0  ! NACL(s)          <==> NA(aq)    + CL(aq)
      XK10 = 5.746D-17 ! NH4NO3(s)        <==> NH3(g)    + HNO3(g) ! ISORR
!CC      XK10 = 2.985e-17 ! NH4NO3(s)        <==> NH3(g)    + HNO3(g) ! SEQUIL
      XK11 = 2.413D4   ! NAHSO4(s)        <==> NA(aq)    + HSO4(aq)
      XK12 = 1.382D2   ! NH4HSO4(s)       <==> NH4(aq)   + HSO4(aq)
      XK13 = 29.268D0  ! (NH4)3H(SO4)2(s) <==> 3*NH4(aq) + HSO4(aq) + SO4(aq)
      XK14 = 22.05D0   ! NH4CL(s)         <==> NH4(aq)   + CL(aq)
      XKW  = 1.010D-14 ! H2O              <==> H(aq)     + OH(aq)
      XK9  = 11.977D0  ! NANO3(s)         <==> NA(aq)    + NO3(aq)
!
      IF (INT(TEMP) .NE. 298) THEN   ! FOR T != 298K or 298.15K
         T0  = 298.15D0
         T0T = T0/TEMP
         COEF= 1.d0+LOG(T0T)-T0T
         XK1 = XK1 *EXP(  8.85d0*(T0T-1.d0) + 25.140d0*COEF)
         XK21= XK21*EXP( 13.79d0*(T0T-1.d0) -  5.393d0*COEF)
         XK22= XK22*EXP( -1.50d0*(T0T-1.d0) + 26.920d0*COEF)
         XK3 = XK3 *EXP( 30.20d0*(T0T-1.d0) + 19.910d0*COEF)
         XK31= XK31*EXP( 30.20d0*(T0T-1.d0) + 19.910d0*COEF)
         XK4 = XK4 *EXP( 29.17d0*(T0T-1.d0) + 16.830d0*COEF) !ISORR
!CC         XK4 = XK4 *EXP( 29.47d0*(T0T-1.d0) + 16.840d0*COEF) ! SEQUIL
         XK41= XK41*EXP( 29.17d0*(T0T-1.d0) + 16.830d0*COEF)
         XK5 = XK5 *EXP(  0.98d0*(T0T-1.d0) + 39.500d0*COEF)
         XK6 = XK6 *EXP(-71.00d0*(T0T-1.d0) +  2.400d0*COEF)
         XK7 = XK7 *EXP( -2.65d0*(T0T-1.d0) + 38.570d0*COEF)
         XK8 = XK8 *EXP( -1.56d0*(T0T-1.d0) + 16.900d0*COEF)
         XK9 = XK9 *EXP( -8.22d0*(T0T-1.d0) + 16.010d0*COEF)
         XK10= XK10*EXP(-74.38d0*(T0T-1.d0) +  6.120d0*COEF) ! ISORR
!CC         XK10= XK10*EXP(-75.11d0*(T0T-1.d0) + 13.460d0*COEF) ! SEQUIL
         XK11= XK11*EXP(  0.79d0*(T0T-1.d0) + 14.746d0*COEF)
         XK12= XK12*EXP( -2.87d0*(T0T-1.d0) + 15.830d0*COEF)
         XK13= XK13*EXP( -5.19d0*(T0T-1.d0) + 54.400d0*COEF)
         XK14= XK14*EXP( 24.55d0*(T0T-1.d0) + 16.900d0*COEF)
         XKW = XKW *EXP(-22.52d0*(T0T-1.d0) + 26.920d0*COEF)
      ENDIF
      XK2  = XK21*XK22       
      XK42 = XK4/XK41
      XK32 = XK3/XK31
!
! *** CALCULATE DELIQUESCENCE RELATIVE HUMIDITIES (UNICOMPONENT) ********
!
      DRH2SO4  = ZERO
      DRNH42S4 = 0.7997D0
      DRNH4HS4 = 0.4000D0
      DRLC     = 0.6900D0
      DRNACL   = 0.7528D0
      DRNANO3  = 0.7379D0
      DRNH4CL  = 0.7710D0
      DRNH4NO3 = 0.6183D0
      DRNA2SO4 = 0.9300D0
      DRNAHSO4 = 0.5200D0
      IF (INT(TEMP) .NE. 298) THEN
         T0       = 298.15D0
         TCF      = 1.d0/TEMP - 1.d0/T0
         DRNACL   = DRNACL  *EXP( 25.d0*TCF)
         DRNANO3  = DRNANO3 *EXP(304.d0*TCF)
         DRNA2SO4 = DRNA2SO4*EXP( 80.d0*TCF)
         DRNH4NO3 = DRNH4NO3*EXP(852.d0*TCF)
         DRNH42S4 = DRNH42S4*EXP( 80.d0*TCF)
         DRNH4HS4 = DRNH4HS4*EXP(384.d0*TCF) 
         DRLC     = DRLC    *EXP(186.d0*TCF)
         DRNH4CL  = DRNH4Cl *EXP(239.d0*TCF)
         DRNAHSO4 = DRNAHSO4*EXP(-45.d0*TCF) 
!
! *** ADJUST FOR DRH "CROSSOVER" AT LOW TEMPERATURES
!
         DRNH4NO3  = MIN (DRNH4NO3, DRNH4CL, DRNH42S4, DRNANO3, DRNACL)
         DRNANO3   = MIN (DRNANO3, DRNACL)
         DRNH4CL   = MIN (DRNH4Cl, DRNH42S4)
!
      ENDIF
!
! *** CALCULATE MUTUAL DELIQUESCENCE RELATIVE HUMIDITIES ****************
!
      DRMLCAB = 0.378D0    ! (NH4)3H(SO4)2 & NH4HSO4 
      DRMLCAS = 0.690D0    ! (NH4)3H(SO4)2 & (NH4)2SO4 
      DRMASAN = 0.600D0    ! (NH4)2SO4     & NH4NO3
      DRMG1   = 0.460D0    ! (NH4)2SO4, NH4NO3, NA2SO4, NH4CL
      DRMG2   = 0.691D0    ! (NH4)2SO4, NA2SO4, NH4CL
      DRMG3   = 0.697D0    ! (NH4)2SO4, NA2SO4
      DRMH1   = 0.240D0    ! NA2SO4, NANO3, NACL, NH4NO3, NH4CL
      DRMH2   = 0.596D0    ! NA2SO4, NANO3, NACL, NH4CL
      DRMI1   = 0.240D0    ! LC, NAHSO4, NH4HSO4, NA2SO4, (NH4)2SO4
      DRMI2   = 0.363D0    ! LC, NAHSO4, NA2SO4, (NH4)2SO4  - NO DATA -
      DRMI3   = 0.610D0    ! LC, NA2SO4, (NH4)2SO4 
      DRMQ1   = 0.494D0    ! (NH4)2SO4, NH4NO3, NA2SO4
      DRMR1   = 0.663D0    ! NA2SO4, NANO3, NACL
      DRMR2   = 0.735D0    ! NA2SO4, NACL
      DRMR3   = 0.673D0    ! NANO3, NACL
      DRMR4   = 0.694D0    ! NA2SO4, NACL, NH4CL
      DRMR5   = 0.731D0    ! NA2SO4, NH4CL
      DRMR6   = 0.596D0    ! NA2SO4, NANO3, NH4CL
      DRMR7   = 0.380D0    ! NA2SO4, NANO3, NACL, NH4NO3
      DRMR8   = 0.380D0    ! NA2SO4, NACL, NH4NO3
      DRMR9   = 0.494D0    ! NA2SO4, NH4NO3
      DRMR10  = 0.476D0    ! NA2SO4, NANO3, NH4NO3
      DRMR11  = 0.340D0    ! NA2SO4, NACL, NH4NO3, NH4CL
      DRMR12  = 0.460D0    ! NA2SO4, NH4NO3, NH4CL
      DRMR13  = 0.438D0    ! NA2SO4, NANO3, NH4NO3, NH4CL
!CC      IF (INT(TEMP) .NE. 298) THEN
!CC         T0       = 298.15d0
!CC         TCF      = 1.0/TEMP - 1.0/T0
!CC         DRMLCAB  = DRMLCAB*EXP( 507.506*TCF) 
!CC         DRMLCAS  = DRMLCAS*EXP( 133.865*TCF) 
!CC         DRMASAN  = DRMASAN*EXP(1269.068*TCF)
!CC         DRMG1    = DRMG1  *EXP( 572.207*TCF)
!CC         DRMG2    = DRMG2  *EXP(  58.166*TCF)
!CC         DRMG3    = DRMG3  *EXP(  22.253*TCF)
!CC         DRMH1    = DRMH1  *EXP(2116.542*TCF)
!CC         DRMH2    = DRMH2  *EXP( 650.549*TCF)
!CC         DRMI1    = DRMI1  *EXP( 565.743*TCF)
!CC         DRMI2    = DRMI2  *EXP(  91.745*TCF)
!CC         DRMI3    = DRMI3  *EXP( 161.272*TCF)
!CC         DRMQ1    = DRMQ1  *EXP(1616.621*TCF)
!CC         DRMR1    = DRMR1  *EXP( 292.564*TCF)
!CC         DRMR2    = DRMR2  *EXP(  14.587*TCF)
!CC         DRMR3    = DRMR3  *EXP( 307.907*TCF)
!CC         DRMR4    = DRMR4  *EXP(  97.605*TCF)
!CC         DRMR5    = DRMR5  *EXP(  98.523*TCF)
!CC         DRMR6    = DRMR6  *EXP( 465.500*TCF)
!CC         DRMR7    = DRMR7  *EXP( 324.425*TCF)
!CC         DRMR8    = DRMR8  *EXP(2660.184*TCF)
!CC         DRMR9    = DRMR9  *EXP(1617.178*TCF)
!CC         DRMR10   = DRMR10 *EXP(1745.226*TCF)
!CC         DRMR11   = DRMR11 *EXP(3691.328*TCF)
!CC         DRMR12   = DRMR12 *EXP(1836.842*TCF)
!CC         DRMR13   = DRMR13 *EXP(1967.938*TCF)
!CC      ENDIF
!
! *** LIQUID PHASE ******************************************************
!
      CHNO3  = ZERO
      CHCL   = ZERO
      CH2SO4 = ZERO
      COH    = ZERO
      WATER  = TINY
!
      DO I=1,NPAIR
         MOLALR(I)=ZERO
!         MOLALRB(I) = ZERO
         GAMA(I)  =0.1
         GAMIN(I) =GREAT
         GAMOU(I) =GREAT
         M0(I)    =1d5
      ENDDO
!
      DO I=1,NPAIR
         GAMA(I) = 0.1d0
      ENDDO
!
      DO I=1,NIONS
         MOLAL(I)=ZERO
      ENDDO
      COH = ZERO
!
      DO I=1,NGASAQ
         GASAQ(I)=ZERO
      ENDDO
!
! *** SOLID PHASE *******************************************************
!
      CNH42S4= ZERO
      CNH4HS4= ZERO
      CNACL  = ZERO
      CNA2SO4= ZERO
      CNANO3 = ZERO
      CNH4NO3= ZERO
      CNH4CL = ZERO
      CNAHSO4= ZERO
      CLC    = ZERO
!
! *** GAS PHASE *********************************************************
!
      GNH3   = ZERO
      GHNO3  = ZERO
      GHCL   = ZERO
!
! *** CALCULATE ZSR PARAMETERS ******************************************
!
      IRH    = MIN (INT(RH*NZSR+0.5),NZSR)  ! Position in ZSR arrays
      IRH    = MAX (IRH, 1)
!
      M0(01) = AWSC(IRH)      ! NACl
!      IF (M0(01) .LT. 100.0) THEN
!         IC = M0(01)
!         CALL KMTAB(IC,298.0,     GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(01) = M0(01)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(02) = AWSS(IRH)      ! (NA)2SO4
!      IF (M0(02) .LT. 100.0) THEN
!         IC = 3.0*M0(02)
!         CALL KMTAB(IC,298.0,     XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(02) = M0(02)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(03) = AWSN(IRH)      ! NANO3
!      IF (M0(03) .LT. 100.0) THEN
!         IC = M0(03)
!         CALL KMTAB(IC,298.0,     XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(03) = M0(03)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(04) = AWAS(IRH)      ! (NH4)2SO4
!      IF (M0(04) .LT. 100.0) THEN
!         IC = 3.0*M0(04)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX,XX)
!         M0(04) = M0(04)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(05) = AWAN(IRH)      ! NH4NO3
!      IF (M0(05) .LT. 100.0) THEN
!        IC     = M0(05)
!        CALL KMTAB(IC,298.0,     XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX,XX)
!        CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX,XX)
!         M0(05) = M0(05)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(06) = AWAC(IRH)      ! NH4CL
!      IF (M0(06) .LT. 100.0) THEN
!         IC = M0(06)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX,XX)
!         M0(06) = M0(06)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(07) = AWSA(IRH)      ! 2H-SO4
!      IF (M0(07) .LT. 100.0) THEN
!         IC = 3.0*M0(07)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX,XX)
!         M0(07) = M0(07)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(08) = AWSA(IRH)      ! H-HSO4
!CC      IF (M0(08) .LT. 100.0) THEN     ! These are redundant, because M0(8) is not used
!CC         IC = M0(08)
!CC         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX,XX)
!CCCCC         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX,XX)
!CC         M0(08) = M0(08)*EXP(LN10*(GI0-GII))
!CC      ENDIF
!
      M0(09) = AWAB(IRH)      ! NH4HSO4
!      IF (M0(09) .LT. 100.0) THEN
!         IC = M0(09)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,GI0,XX,XX,XX)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,GII,XX,XX,XX)
!         M0(09) = M0(09)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(12) = AWSB(IRH)      ! NAHSO4
!      IF (M0(12) .LT. 100.0) THEN
!         IC = M0(12)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GI0)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,XX,GII)
!         M0(12) = M0(12)*EXP(LN10*(GI0-GII))
!      ENDIF
!
      M0(13) = AWLC(IRH)      ! (NH4)3H(SO4)2
!      IF (M0(13) .LT. 100.0) THEN
!         IC     = 4.0*M0(13)
!         CALL KMTAB(IC,298.0,     XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G130   = 0.2*(3.0*GI0+2.0*GII)
!         CALL KMTAB(IC,SNGL(TEMP),XX,XX,XX,GI0,XX,XX,XX,XX,GII,XX,XX,XX)
!         G13I   = 0.2*(3.0*GI0+2.0*GII)
!         M0(13) = M0(13)*EXP(LN10*SNGL(G130-G13I))
!      ENDIF
!
! *** OTHER INITIALIZATIONS *********************************************
!
      ICLACT  = 0
      CALAOU  = .TRUE.
      CALAIN  = .TRUE.
      FRST    = .TRUE.
      SCASE   = '??'
      SULRATW = 2.D0
      NOFER   = 0
      STKOFL  =.FALSE.
      DO I=1,NERRMX
         ERRSTK(I) =-999
         ERRMSG(I) = 'MESSAGE N/A'
      ENDDO
!
! *** END OF SUBROUTINE ISOINIT3 *******************************************
!
      END
      
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ADJUST
! *** ADJUSTS FOR MASS BALANCE BETWEEN VOLATILE SPECIES AND SULFATE
!     FIRST CALCULATE THE EXCESS OF EACH PRECURSOR, AND IF IT EXISTS, THEN
!     ADJUST SEQUENTIALY AEROSOL PHASE SPECIES WHICH CONTAIN THE EXCESS
!     PRECURSOR.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ADJUST (WI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) WI(*)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** FOR AMMONIUM *****************************************************
!
      IF (IPROB.EQ.0) THEN         ! Calculate excess (solution - input)
         EXNH4 = GNH3 + MOLAL(3) + CNH4CL + CNH4NO3 + CNH4HS4
     &                + 2D0*CNH42S4       + 3D0*CLC
     &          -WI(3)
      ELSE
         EXNH4 = MOLAL(3) + CNH4CL + CNH4NO3 + CNH4HS4 + 2D0*CNH42S4
     &                    + 3D0*CLC
     &          -WI(3)

      ENDIF
      EXNH4 = MAXCR(EXNH4,ZERO)
      IF (REAL(EXNH4).LT.TINY) GOTO 20    ! No excess NH4, go to next precursor
!
      IF (REAL(MOLAL(3)).GT.REAL(EXNH4)) THEN   ! Adjust aqueous phase NH4
         MOLAL(3) = MOLAL(3) - EXNH4
         GOTO 20
      ELSE
         EXNH4    = EXNH4 - MOLAL(3)
         MOLAL(3) = ZERO
      ENDIF
!
      IF (REAL(CNH4CL).GT.REAL(EXNH4)) THEN     ! Adjust NH4Cl(s)
         CNH4CL   = CNH4CL - EXNH4  ! more solid than excess
         GHCL     = GHCL   + EXNH4  ! evaporate Cl to gas phase
         GOTO 20
      ELSE                          ! less solid than excess
         GHCL     = GHCL   + CNH4CL ! evaporate into gas phase
         EXNH4    = EXNH4  - CNH4CL ! reduce excess
         CNH4CL   = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CNH4NO3).GT.REAL(EXNH4)) THEN    ! Adjust NH4NO3(s)
         CNH4NO3  = CNH4NO3- EXNH4  ! more solid than excess
         GHNO3    = GHNO3  + EXNH4  ! evaporate NO3 to gas phase
         GOTO 20
      ELSE                          ! less solid than excess
         GHNO3    = GHNO3  + CNH4NO3! evaporate into gas phase
         EXNH4    = EXNH4  - CNH4NO3! reduce excess
         CNH4NO3  = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CLC).GT.3d0*REAL(EXNH4)) THEN    ! Adjust (NH4)3H(SO4)2(s)
         CLC      = CLC - EXNH4/3d0 ! more solid than excess
         GOTO 20
      ELSE                          ! less solid than excess
         EXNH4    = EXNH4 - 3d0*CLC ! reduce excess
         CLC      = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CNH4HS4).GT.REAL(EXNH4)) THEN    ! Adjust NH4HSO4(s)
         CNH4HS4  = CNH4HS4- EXNH4  ! more solid than excess
         GOTO 20
      ELSE                          ! less solid than excess
         EXNH4    = EXNH4  - CNH4HS4! reduce excess
         CNH4HS4  = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CNH42S4).GT.REAL(EXNH4)) THEN    ! Adjust (NH4)2SO4(s)
         CNH42S4  = CNH42S4- EXNH4  ! more solid than excess
         GOTO 20
      ELSE                          ! less solid than excess
         EXNH4    = EXNH4  - CNH42S4! reduce excess
         CNH42S4  = ZERO            ! zero salt concentration
      ENDIF
!
! *** FOR NITRATE ******************************************************
!
 20   IF (IPROB.EQ.0) THEN         ! Calculate excess (solution - input)
         EXNO3 = GHNO3 + MOLAL(7) + CNH4NO3
     &          -WI(4)
      ELSE
         EXNO3 = MOLAL(7) + CNH4NO3
     &          -WI(4)
      ENDIF
      EXNO3 = MAXCR(EXNO3,ZERO)
      IF (REAL(EXNO3).LT.TINY) GOTO 30    ! No excess NO3, go to next precursor
!
      IF (REAL(MOLAL(7)).GT.REAL(EXNO3)) THEN   ! Adjust aqueous phase NO3
         MOLAL(7) = MOLAL(7) - EXNO3
         GOTO 30
      ELSE
         EXNO3    = EXNO3 - MOLAL(7)
         MOLAL(7) = ZERO
      ENDIF
!
      IF (REAL(CNH4NO3).GT.REAL(EXNO3)) THEN    ! Adjust NH4NO3(s)
         CNH4NO3  = CNH4NO3- EXNO3  ! more solid than excess
         GNH3     = GNH3   + EXNO3  ! evaporate NO3 to gas phase
         GOTO 30
      ELSE                          ! less solid than excess
         GNH3     = GNH3   + CNH4NO3! evaporate into gas phase
         EXNO3    = EXNO3  - CNH4NO3! reduce excess
         CNH4NO3  = ZERO            ! zero salt concentration
      ENDIF
!
! *** FOR CHLORIDE *****************************************************
!
 30   IF (IPROB.EQ.0) THEN         ! Calculate excess (solution - input)
         EXCl = GHCL + MOLAL(4) + CNH4CL
     &         -WI(5)
      ELSE
         EXCl = MOLAL(4) + CNH4CL
     &         -WI(5)
      ENDIF
      EXCl = MAXCR(EXCl,ZERO)
      IF (REAL(EXCl).LT.TINY) GOTO 40    ! No excess Cl, go to next precursor
!
      IF (REAL(MOLAL(4)).GT.REAL(EXCL)) THEN   ! Adjust aqueous phase Cl
         MOLAL(4) = MOLAL(4) - EXCL
         GOTO 40
      ELSE
         EXCL     = EXCL - MOLAL(4)
         MOLAL(4) = ZERO
      ENDIF
!
      IF (REAL(CNH4CL).GT.REAL(EXCL)) THEN      ! Adjust NH4Cl(s)
         CNH4CL   = CNH4CL - EXCL   ! more solid than excess
         GHCL     = GHCL   + EXCL   ! evaporate Cl to gas phase
         GOTO 40
      ELSE                          ! less solid than excess
         GHCL     = GHCL   + CNH4CL ! evaporate into gas phase
         EXCL     = EXCL   - CNH4CL ! reduce excess
         CNH4CL   = ZERO            ! zero salt concentration
      ENDIF
!
! *** FOR SULFATE ******************************************************
!
 40   EXS4 = MOLAL(5) + MOLAL(6) + 2.d0*CLC + CNH42S4 + CNH4HS4 +
     &       CNA2SO4  + CNAHSO4 - WI(2)
      EXS4 = MAXCR(EXS4,ZERO)        ! Calculate excess (solution - input)
      IF (REAL(EXS4).LT.TINY) GOTO 50    ! No excess SO4, return
!
      IF (REAL(MOLAL(6)).GT.REAL(EXS4)) THEN   ! Adjust aqueous phase HSO4
         MOLAL(6) = MOLAL(6) - EXS4
         GOTO 50
      ELSE
         EXS4     = EXS4 - MOLAL(6)
         MOLAL(6) = ZERO
      ENDIF
!
      IF (REAL(MOLAL(5)).GT.REAL(EXS4)) THEN   ! Adjust aqueous phase SO4
         MOLAL(5) = MOLAL(5) - EXS4
         GOTO 50
      ELSE
         EXS4     = EXS4 - MOLAL(5)
         MOLAL(5) = ZERO
      ENDIF
!
      IF (REAL(CLC).GT.2d0*REAL(EXS4)) THEN     ! Adjust (NH4)3H(SO4)2(s)
         CLC      = CLC - EXS4/2d0  ! more solid than excess
         GNH3     = GNH3 +1.5d0*EXS4! evaporate NH3 to gas phase
         GOTO 50
      ELSE                          ! less solid than excess
         GNH3     = GNH3 + 1.5d0*CLC! evaporate NH3 to gas phase
         EXS4     = EXS4 - 2d0*CLC  ! reduce excess
         CLC      = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CNH4HS4).GT.REAL(EXS4)) THEN     ! Adjust NH4HSO4(s)
         CNH4HS4  = CNH4HS4 - EXS4  ! more solid than excess
         GNH3     = GNH3 + EXS4     ! evaporate NH3 to gas phase
         GOTO 50
      ELSE                          ! less solid than excess
         GNH3     = GNH3 + CNH4HS4  ! evaporate NH3 to gas phase
         EXS4     = EXS4  - CNH4HS4 ! reduce excess
         CNH4HS4  = ZERO            ! zero salt concentration
      ENDIF
!
      IF (REAL(CNH42S4).GT.REAL(EXS4)) THEN     ! Adjust (NH4)2SO4(s)
         CNH42S4  = CNH42S4- EXS4   ! more solid than excess
         GNH3     = GNH3 + 2.d0*EXS4! evaporate NH3 to gas phase
         GOTO 50
      ELSE                          ! less solid than excess
         GNH3     = GNH3+2.d0*CNH42S4 ! evaporate NH3 to gas phase
         EXS4     = EXS4  - CNH42S4 ! reduce excess
         CNH42S4  = ZERO            ! zero salt concentration
      ENDIF
!
! *** RETURN **********************************************************
!
 50   RETURN
      END
      
!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION GETASR
! *** CALCULATES THE LIMITING NH4+/SO4 RATIO OF A SULFATE POOR SYSTEM
!     (i.e. SULFATE RATIO = 2.0) FOR GIVEN SO4 LEVEL AND RH
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION GETASR (SO4I, RHI)
      IMPLICIT NONE
      INTEGER NSO4S, NRHS, NASRD
      PARAMETER (NSO4S=14, NRHS=20, NASRD=NSO4S*NRHS)
      COMPLEX(8) WF, ASRAT, ASSO4
      COMMON /ASRC/ ASRAT(NASRD), ASSO4(NSO4S)
      COMPLEX(8) SO4I, RHI, RAT
      COMPLEX(8) LOG10COMP
      INTEGER IA1, A1, INDS, INDR, INDSL, INDSH, IPOSL, IPOSH
!CC
!CC *** SOLVE USING FULL COMPUTATIONS, NOT LOOK-UP TABLES **************
!CC
!CC         W(2) = WAER(2)
!CC         W(3) = WAER(2)*2.0001D0
!CC         CALL CALCA2
!CC         SULRATW = MOLAL(3)/WAER(2)
!CC         CALL INIT1 (WI, RHI, TEMPI)   ! Re-initialize COMMON BLOCK
!
! *** CALCULATE INDICES ************************************************
!
      RAT    = SO4I/1.E-9    
      A1     = INT(LOG10COMP(RAT))                   ! Magnitude of RAT
      IA1    = INT(RAT/2.5/10.0**A1)
!
      INDS   = INT(4.0*A1 + MIN(IA1,4))
      INDS   = MIN(MAX(0, INDS), NSO4S-1) + 1     ! SO4 component of IPOS
!
      INDR   = INT(99.0-RHI*100.0) + 1
      INDR   = MIN(MAX(1, INDR), NRHS)            ! RH component of IPOS
!
! *** GET VALUE AND RETURN *********************************************
!
      INDSL  = INDS
      INDSH  = MIN(INDSL+1, NSO4S)
      IPOSL  = (INDSL-1)*NRHS + INDR              ! Low position in array
      IPOSH  = (INDSH-1)*NRHS + INDR              ! High position in array
!
      WF     = (SO4I-ASSO4(INDSL))/(ASSO4(INDSH)-ASSO4(INDSL) + 1.D-7)
!      WF     = MIN(MAX(REAL(WF), 0.0), 1.0)
      IF (REAL(WF) .LT. 0.D0) THEN
         WF = 0.d0
      ELSEIF (REAL(WF) .GT. 1.D0) THEN
         WF = 1.d0
      ENDIF
!
      GETASR = WF*ASRAT(IPOSH) + (1.0-WF)*ASRAT(IPOSL)
!
! *** END OF FUNCTION GETASR *******************************************
!
      RETURN
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** BLOCK DATA AERSR
! *** CONTAINS DATA FOR AEROSOL SULFATE RATIO ARRAY NEEDED IN FUNCTION 
!     GETASR
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      BLOCK DATA AERSR
      IMPLICIT NONE
      INTEGER NSO4S, NRHS, NASRD, I
      PARAMETER (NSO4S=14, NRHS=20, NASRD=NSO4S*NRHS)
      COMPLEX(8) ASRAT, ASSO4
      COMMON /ASRC/ ASRAT(NASRD), ASSO4(NSO4S)
!
      DATA ASSO4/1.0E-9, 2.5E-9, 5.0E-9, 7.5E-9, 1.0E-8,
     &           2.5E-8, 5.0E-8, 7.5E-8, 1.0E-7, 2.5E-7, 
     &           5.0E-7, 7.5E-7, 1.0E-6, 5.0E-6/
!
      DATA (ASRAT(I), I=1,280)/
     & 1.020464, 0.9998130, 0.9960167, 0.9984423, 1.004004,
     & 1.010885,  1.018356,  1.026726,  1.034268, 1.043846,
     & 1.052933,  1.062230,  1.062213,  1.080050, 1.088350,
     & 1.096603,  1.104289,  1.111745,  1.094662, 1.121594,
     & 1.268909,  1.242444,  1.233815,  1.232088, 1.234020,
     & 1.238068,  1.243455,  1.250636,  1.258734, 1.267543,
     & 1.276948,  1.286642,  1.293337,  1.305592, 1.314726,
     & 1.323463,  1.333258,  1.343604,  1.344793, 1.355571,
     & 1.431463,  1.405204,  1.395791,  1.393190, 1.394403,
     & 1.398107,  1.403811,  1.411744,  1.420560, 1.429990,
     & 1.439742,  1.449507,  1.458986,  1.468403, 1.477394,
     & 1.487373,  1.495385,  1.503854,  1.512281, 1.520394,
     & 1.514464,  1.489699,  1.480686,  1.478187, 1.479446,
     & 1.483310,  1.489316,  1.497517,  1.506501, 1.515816,
     & 1.524724,  1.533950,  1.542758,  1.551730, 1.559587,
     & 1.568343,  1.575610,  1.583140,  1.590440, 1.596481,
     & 1.567743,  1.544426,  1.535928,  1.533645, 1.535016,
     & 1.539003,  1.545124,  1.553283,  1.561886, 1.570530,
     & 1.579234,  1.587813,  1.595956,  1.603901, 1.611349,
     & 1.618833,  1.625819,  1.632543,  1.639032, 1.645276,
     & 1.707390,  1.689553,  1.683198,  1.681810, 1.683490,
     & 1.687477,  1.693148,  1.700084,  1.706917, 1.713507,
     & 1.719952,  1.726190,  1.731985,  1.737544, 1.742673,
     & 1.747756,  1.752431,  1.756890,  1.761141, 1.765190,
     & 1.785657,  1.771851,  1.767063,  1.766229, 1.767901,
     & 1.771455,  1.776223,  1.781769,  1.787065, 1.792081,
     & 1.796922,  1.801561,  1.805832,  1.809896, 1.813622,
     & 1.817292,  1.820651,  1.823841,  1.826871, 1.829745,
     & 1.822215,  1.810497,  1.806496,  1.805898, 1.807480,
     & 1.810684,  1.814860,  1.819613,  1.824093, 1.828306,
     & 1.832352,  1.836209,  1.839748,  1.843105, 1.846175,
     & 1.849192,  1.851948,  1.854574,  1.857038, 1.859387,
     & 1.844588,  1.834208,  1.830701,  1.830233, 1.831727,
     & 1.834665,  1.838429,  1.842658,  1.846615, 1.850321,
     & 1.853869,  1.857243,  1.860332,  1.863257, 1.865928,
     & 1.868550,  1.870942,  1.873208,  1.875355, 1.877389,
     & 1.899556,  1.892637,  1.890367,  1.890165, 1.891317,
     & 1.893436,  1.896036,  1.898872,  1.901485, 1.903908,
     & 1.906212,  1.908391,  1.910375,  1.912248, 1.913952,
     & 1.915621,  1.917140,  1.918576,  1.919934, 1.921220,
     & 1.928264,  1.923245,  1.921625,  1.921523, 1.922421,
     & 1.924016,  1.925931,  1.927991,  1.929875, 1.931614,
     & 1.933262,  1.934816,  1.936229,  1.937560, 1.938769,
     & 1.939951,  1.941026,  1.942042,  1.943003, 1.943911,
     & 1.941205,  1.937060,  1.935734,  1.935666, 1.936430,
     & 1.937769,  1.939359,  1.941061,  1.942612, 1.944041,
     & 1.945393,  1.946666,  1.947823,  1.948911, 1.949900,
     & 1.950866,  1.951744,  1.952574,  1.953358, 1.954099,
     & 1.948985,  1.945372,  1.944221,  1.944171, 1.944850,
     & 1.946027,  1.947419,  1.948902,  1.950251, 1.951494,
     & 1.952668,  1.953773,  1.954776,  1.955719, 1.956576,
     & 1.957413,  1.958174,  1.958892,  1.959571, 1.960213,
     & 1.977193,  1.975540,  1.975023,  1.975015, 1.975346,
     & 1.975903,  1.976547,  1.977225,  1.977838, 1.978401,
     & 1.978930,  1.979428,  1.979879,  1.980302, 1.980686,
     & 1.981060,  1.981401,  1.981722,  1.982025, 1.982312/
!
! *** END OF BLOCK DATA AERSR ******************************************
!
       END
      
       
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCHA
! *** CALCULATES CHLORIDES SPECIATION
!
!     HYDROCHLORIC ACID IN THE LIQUID PHASE IS ASSUMED A MINOR SPECIES,  
!     AND DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM. THE 
!     HYDROCHLORIC ACID DISSOLVED IS CALCULATED FROM THE 
!     HCL(G) <-> (H+) + (CL-) 
!     EQUILIBRIUM, USING THE (H+) FROM THE SULFATES.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCHA
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) KAPA, X, DELT, ALFA, DIAK
!      CHARACTER ERRINF*40     
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      CHARACTER ERRINF*40
!
! *** CALCULATE HCL DISSOLUTION *****************************************
!
      X    = W(5) 
      DELT = 0.0d0
      IF (REAL(WATER).GT.TINY) THEN
         KAPA = MOLAL(1)
         ALFA = XK3*R*TEMP*(WATER/GAMA(11))**2.0
         DIAK = SQRT( (KAPA+ALFA)**2.0 + 4.0*ALFA*X)
         DELT = 0.5*(-(KAPA+ALFA) + DIAK)
!CC
!CC Error is commented in original code
!CC
!         IF (REAL(DELT/KAPA).GT.0.1d0) THEN
!            WRITE (ERRINF,'(1PE10.3)') REAL(DELT/KAPA*100.0)
!            CALL PUSHERR (0033, ERRINF)    
!         ENDIF
      ENDIF
!
! *** CALCULATE HCL SPECIATION IN THE GAS PHASE *************************
!
      GHCL     = MAXCR(X-DELT, 0.0d0)  ! GAS HCL
!
! *** CALCULATE HCL SPECIATION IN THE LIQUID PHASE **********************
!
      MOLAL(4) = DELT                ! CL-
      MOLAL(1) = MOLAL(1) + DELT     ! H+ 
! 
      RETURN
!
! *** END OF SUBROUTINE CALCHA ******************************************
!
      END





!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCHAP
! *** CALCULATES CHLORIDES SPECIATION
!
!     HYDROCHLORIC ACID IN THE LIQUID PHASE IS ASSUMED A MINOR SPECIES, 
!     THAT DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM. 
!     THE HYDROCHLORIC ACID DISSOLVED IS CALCULATED FROM THE 
!     HCL(G) -> HCL(AQ)   AND  HCL(AQ) ->  (H+) + (CL-) 
!     EQUILIBRIA, USING (H+) FROM THE SULFATES.
!
!     THIS IS THE VERSION USED BY THE INVERSE PROBLEM SOVER
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCHAP
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: ALFA, DELT
!
! *** IS THERE A LIQUID PHASE? ******************************************
!
      IF (REAL(WATER).LE.TINY) RETURN
!
! *** CALCULATE HCL SPECIATION IN THE GAS PHASE *************************
!
      CALL CALCCLAQ (MOLAL(4), MOLAL(1), DELT)
      ALFA     = XK3*R*TEMP*(WATER/GAMA(11))**2.0
      GASAQ(3) = DELT
      MOLAL(1) = MOLAL(1) - DELT
      MOLAL(4) = MOLAL(4) - DELT
      GHCL     = MOLAL(1)*MOLAL(4)/ALFA
! 
      RETURN
!
! *** END OF SUBROUTINE CALCHAP *****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNA
! *** CALCULATES NITRATES SPECIATION
!
!     NITRIC ACID IN THE LIQUID PHASE IS ASSUMED A MINOR SPECIES, THAT 
!     DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM. THE NITRIC
!     ACID DISSOLVED IS CALCULATED FROM THE HNO3(G) -> (H+) + (NO3-) 
!     EQUILIBRIUM, USING THE (H+) FROM THE SULFATES.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNA
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: ALFA, DELT, KAPA, DIAK, X
      CHARACTER ERRINF*40     
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!C      CHARACTER ERRINF*40
!
! *** CALCULATE HNO3 DISSOLUTION ****************************************
!
      X    = W(4) 
      DELT = 0.0d0
      IF (REAL(WATER).GT.TINY) THEN
         KAPA = MOLAL(1)
         ALFA = XK4*R*TEMP*(WATER/GAMA(10))**2.d0
         DIAK = SQRT( (KAPA+ALFA)**2.d0 + 4.d0*ALFA*X)
         DELT = 0.5d0*(-(KAPA+ALFA) + DIAK)
!CC
!CC Error is commented in original code
!CC
!         IF (REAL(DELT/KAPA).GT.0.1d0) THEN
!            WRITE (ERRINF,'(1PE10.3)') REAL(DELT/KAPA*100.0)
!            CALL PUSHERR (0019, ERRINF)    ! WARNING ERROR: NO SOLUTION
!         ENDIF
      ENDIF
!
! *** CALCULATE HNO3 SPECIATION IN THE GAS PHASE ************************
!
      GHNO3    = MAXCR(X-DELT, 0.0d0)  ! GAS HNO3
!
! *** CALCULATE HNO3 SPECIATION IN THE LIQUID PHASE *********************
!
      MOLAL(7) = DELT                ! NO3-
      MOLAL(1) = MOLAL(1) + DELT     ! H+ 
! 
      RETURN
!
! *** END OF SUBROUTINE CALCNA ******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNAP
! *** CALCULATES NITRATES SPECIATION
!
!     NITRIC ACID IN THE LIQUID PHASE IS ASSUMED A MINOR SPECIES, THAT 
!     DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM. THE NITRIC
!     ACID DISSOLVED IS CALCULATED FROM THE HNO3(G) -> HNO3(AQ) AND
!     HNO3(AQ) -> (H+) + (CL-) EQUILIBRIA, USING (H+) FROM THE SULFATES.
!
!     THIS IS THE VERSION USED BY THE INVERSE PROBLEM SOVER
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNAP
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: ALFA, DELT
!
! *** IS THERE A LIQUID PHASE? ******************************************
!
      IF (REAL(WATER).LE.TINY) RETURN
!
! *** CALCULATE HNO3 SPECIATION IN THE GAS PHASE ************************
!
      CALL CALCNIAQ (MOLAL(7), MOLAL(1), DELT)
      ALFA     = XK4*R*TEMP*(WATER/GAMA(10))**2.0
      GASAQ(3) = DELT
      MOLAL(1) = MOLAL(1) - DELT
      MOLAL(7) = MOLAL(7) - DELT
      GHNO3    = MOLAL(1)*MOLAL(7)/ALFA
      
!      write (*,*) ALFA, MOLAL(1), MOLAL(7), GHNO3, DELT
! 
      RETURN
!
! *** END OF SUBROUTINE CALCNAP *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNH3
! *** CALCULATES AMMONIA IN GAS PHASE
!
!     AMMONIA IN THE GAS PHASE IS ASSUMED A MINOR SPECIES, THAT 
!     DOES NOT SIGNIFICANTLY PERTURB THE AEROSOL EQUILIBRIUM. 
!     AMMONIA GAS IS CALCULATED FROM THE NH3(g) + (H+)(l) <==> (NH4+)(l)
!     EQUILIBRIUM, USING (H+), (NH4+) FROM THE AEROSOL SOLUTION.
!
!     THIS IS THE VERSION USED BY THE DIRECT PROBLEM
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNH3
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: BB, CC, DIAK, PSI
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** IS THERE A LIQUID PHASE? ******************************************
!
      IF (REAL(WATER).LE.TINY) RETURN
!
! *** CALCULATE NH3 SUBLIMATION *****************************************
!
      A1   = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
      CHI1 = MOLAL(3)
      CHI2 = MOLAL(1)
!
      BB   =(CHI2 + ONE/A1)          ! a=1; b!=1; c!=1 
      CC   =-CHI1/A1             
      DIAK = SQRT(BB*BB - 4.D0*CC)   ! Always > 0
      PSI  = 0.5*(-BB + DIAK)        ! One positive root
      PSI  = MAXCR(MINCOMP(PSI,CHI1), TINY)! Constrict in acceptible range
!
! *** CALCULATE NH3 SPECIATION IN THE GAS PHASE *************************
!
      GNH3     = PSI                 ! GAS HNO3
!
! *** CALCULATE NH3 AFFECT IN THE LIQUID PHASE **************************
!
      MOLAL(3) = CHI1 - PSI          ! NH4+
      MOLAL(1) = CHI2 + PSI          ! H+ 
!      WRITE(*,*) 'PSI ', PSI
!      WRITE(*,*) 'After CALCNH3: MOLAL(1,3) ', MOLAL(1), MOLAL(3)
! 
      RETURN
!
! *** END OF SUBROUTINE CALCNH3 *****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNH3P
! *** CALCULATES AMMONIA IN GAS PHASE
!
!     AMMONIA GAS IS CALCULATED FROM THE NH3(g) + (H+)(l) <==> (NH4+)(l)
!     EQUILIBRIUM, USING (H+), (NH4+) FROM THE AEROSOL SOLUTION.
!
!     THIS IS THE VERSION USED BY THE INVERSE PROBLEM SOLVER
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNH3P
      INCLUDE 'isrpia_comp.inc'
!
! *** IS THERE A LIQUID PHASE? ******************************************
!
      IF (REAL(WATER).LE.TINY) RETURN
!
! *** CALCULATE NH3 GAS PHASE CONCENTRATION *****************************
!
      A1   = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
      GNH3 = MOLAL(3)/MOLAL(1)/A1
! 
      RETURN
!
! *** END OF SUBROUTINE CALCNH3P ****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNHA
!
!     THIS SUBROUTINE CALCULATES THE DISSOLUTION OF HCL, HNO3 AT
!     THE PRESENCE OF (H,SO4). HCL, HNO3 ARE CONSIDERED MINOR SPECIES,
!     THAT DO NOT SIGNIFICANTLY AFFECT THE EQUILIBRIUM POINT.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNHA
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) M1, M2, M3, DELCL, DELNO, OMEGA
      INTEGER ISLV
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      CHARACTER ERRINF*40     
!
! *** SPECIAL CASE; WATER=ZERO ******************************************
!
      IF (REAL(WATER).LE.TINY) THEN
         !write(*,*) 'water is too small: ',water
! wz
         GOTO 55
!
! *** SPECIAL CASE; HCL=HNO3=ZERO ***************************************
!
      ELSEIF (REAL(W(5)).LE.TINY .AND. REAL(W(4)).LE.TINY) THEN
         GOTO 60
!
! *** SPECIAL CASE; HCL=ZERO ********************************************
!
      ELSE IF (REAL(W(5)).LE.TINY) THEN
         CALL CALCNA              ! CALL HNO3 DISSOLUTION ROUTINE
         GOTO 60
!
! *** SPECIAL CASE; HNO3=ZERO *******************************************
!
      ELSE IF (REAL(W(4)).LE.TINY) THEN
         CALL CALCHA              ! CALL HCL DISSOLUTION ROUTINE
         GOTO 60
      ENDIF
!
! *** CALCULATE EQUILIBRIUM CONSTANTS ***********************************
!
      A3 = XK4*R*TEMP*(WATER/GAMA(10))**2.0   ! HNO3
      A4 = XK3*R*TEMP*(WATER/GAMA(11))**2.0   ! HCL
!
! *** CALCULATE CUBIC EQUATION COEFFICIENTS *****************************
!
      DELCL = ZERO
      DELNO = ZERO
!
      OMEGA = MOLAL(1)       ! H+
      CHI3  = W(4)           ! HNO3
      CHI4  = W(5)           ! HCL
!
      C1    = A3*CHI3
      C2    = A4*CHI4
      C3    = A3 - A4
!
      M1    = (C1 + C2 + (OMEGA+A4)*C3)/C3
      M2    = ((OMEGA+A4)*C2 - A4*C3*CHI4)/C3
      M3    =-A4*C2*CHI4/C3
!
! *** CALCULATE ROOTS ***************************************************
!
!      CALL POLY3 (M1, M2, M3, DELCL, ISLV) ! HCL DISSOLUTION
!  *  USING BISECTION INSTEAD FOR SAKE OF CVM   -   slc.4.11
!      HCLLO = TINY
!      HCLHI = CHI4
      ISLV  = 0
!      CALL POLY3B (M1, M2, M3, HCLLO, HCLHI, DELCL, ISLV) ! HCL DISSOLUTION
      !WRITE(*,*) 'POLY3: M1 ',M1,', M2 ',M2,', M3 ',M3
      CALL POLY3 (M1, M2, M3, DELCL, ISLV)
      !WRITE(*,*) 'POLY3: DELCL ',DELCL, 'ISLV',ISLV
!      PAUSE
!
      IF (ISLV.NE.0) THEN
         DELCL = TINY       ! TINY AMOUNTS OF HCL ASSUMED WHEN NO ROOT 
         !WRITE(*,*) 'Err: DELCL now ', tiny
         !WRITE (ERRINF,'(1PE10.1)') TINY
         CALL PUSHERR (0022, ERRINF)    ! WARNING ERROR: NO SOLUTION
      ENDIF
      DELCL = MINCOMP(DELCL, CHI4)
!
      DELNO = C1*DELCL/(C2 + C3*DELCL)  
      DELNO = MINCOMP(DELNO, CHI3)
!
      IF (REAL(DELCL).LT.ZERO .OR. REAL(DELNO).LT.ZERO .OR.
     &   REAL(DELCL).GT.REAL(CHI4) .OR. REAL(DELNO).GT.REAL(CHI3)) THEN
         DELCL = TINY  ! TINY AMOUNTS OF HCL ASSUMED WHEN NO ROOT 
         DELNO = TINY
         !WRITE(*,*) 'Err: DELNO / DELCL now ', tiny
         WRITE (ERRINF,'(1PE10.1)') TINY
         CALL PUSHERR (0022, ERRINF)    ! WARNING ERROR: NO SOLUTION
      ENDIF
!CC
!CC *** COMPARE DELTA TO TOTAL H+ ; ESTIMATE EFFECT TO HSO4 ***************
!CC
!      IF (REAL((DELCL+DELNO)/MOLAL(1)).GT.0.1d0) THEN
!         WRITE (ERRINF,'(1PE10.3)') REAL((DELCL+DELNO)/MOLAL(1)*100.0)
!         CALL PUSHERR (0021, ERRINF)   
!      ENDIF
!
! *** EFFECT ON LIQUID PHASE ********************************************
!
50    MOLAL(1) = MOLAL(1) + (DELNO+DELCL)  ! H+   CHANGE
      MOLAL(4) = MOLAL(4) + DELCL          ! CL-  CHANGE
      MOLAL(7) = MOLAL(7) + DELNO          ! NO3- CHANGE
!      WRITE(*,*) 'MOLAL(1,4,7)',MOLAL(1),MOLAL(4),MOLAL(7)
!      WRITE(*,*) 'C1-3',C1,C2,C3
!      WRITE(*,*) 'Numerator', C1*DELCL
!      WRITE(*,*) 'Denominator ',C2 + C3*DELCL
!      WRITE(*,*) 'DELCL ',DELCL, ' DELNO ',DELNO
!      PAUSE
!
! *** EFFECT ON GAS PHASE ***********************************************
!
55    GHCL     = MAXCR((W(5) - MOLAL(4)), TINY)
      GHNO3    = MAXCR((W(4) - MOLAL(7)), TINY)
!
60    RETURN
!
! *** END OF SUBROUTINE CALCNHA *****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNHP
!
!     THIS SUBROUTINE CALCULATES THE GAS PHASE NITRIC AND HYDROCHLORIC
!     ACID. CONCENTRATIONS ARE CALCULATED FROM THE DISSOLUTION 
!     EQUILIBRIA, USING (H+), (Cl-), (NO3-) IN THE AEROSOL PHASE.
!
!     THIS IS THE VERSION USED BY THE INVERSE PROBLEM SOLVER
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNHP
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: DELT
!
! *** IS THERE A LIQUID PHASE? ******************************************
!
      IF (REAL(WATER).LE.TINY) RETURN
!
! *** CALCULATE EQUILIBRIUM CONSTANTS ***********************************
!
      A3       = XK3*R*TEMP*(WATER/GAMA(11))**2.0
      A4       = XK4*R*TEMP*(WATER/GAMA(10))**2.0
      MOLAL(1) = MOLAL(1) + WAER(4) + WAER(5)  ! H+ increases because NO3, Cl are added.
!
! *** CALCULATE CONCENTRATIONS ******************************************
! *** ASSUME THAT 'DELT' FROM HNO3 >> 'DELT' FROM HCL
!
      CALL CALCNIAQ (WAER(4), MOLAL(1)+MOLAL(7)+MOLAL(4), DELT)
      MOLAL(1) = MOLAL(1) - DELT 
      MOLAL(7) = WAER(4)  - DELT  ! NO3- = Waer(4) minus any turned into (HNO3aq)
      GASAQ(3) = DELT
!
      CALL CALCCLAQ (WAER(5), MOLAL(1)+MOLAL(7)+MOLAL(4), DELT)
      MOLAL(1) = MOLAL(1) - DELT
      MOLAL(4) = WAER(5)  - DELT  ! Cl- = Waer(4) minus any turned into (HNO3aq)
      GASAQ(2) = DELT
!
      GHNO3    = MOLAL(1)*MOLAL(7)/A4
      GHCL     = MOLAL(1)*MOLAL(4)/A3
!
      RETURN
!
! *** END OF SUBROUTINE CALCNHP *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCAMAQ
! *** THIS SUBROUTINE CALCULATES THE NH3(aq) GENERATED FROM (H,NH4+).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCAMAQ (NH4I, OHI, DELT)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) NH4I, OHI, OM1, OM2, BB, CC, DD, DEL1, DEL2
!C      CHARACTER ERRINF*40
!
! *** EQUILIBRIUM CONSTANTS
!
      A22  = XK22/XKW/WATER*(GAMA(8)/GAMA(9))**2. ! GAMA(NH3) ASSUMED 1
      AKW  = XKW *RH*WATER*WATER
!
! *** FIND ROOT
!
      OM1  = NH4I          
      OM2  = OHI
      BB   =-(OM1+OM2+A22*AKW)
      CC   = OM1*OM2
      DD   = SQRT(BB*BB-4.D0*CC)

      DEL1 = 0.5D0*(-BB - DD)
      DEL2 = 0.5D0*(-BB + DD)
!
! *** GET APPROPRIATE ROOT.
!
      IF (REAL(DEL1).LT.ZERO) THEN                 
         IF (REAL(DEL2).GT.REAL(NH4I) .OR. REAL(DEL2).GT.REAL(OHI)) THEN
            DELT = ZERO
         ELSE
            DELT = DEL2
         ENDIF
      ELSE
         DELT = DEL1
      ENDIF
!C
!C *** COMPARE DELTA TO TOTAL NH4+ ; ESTIMATE EFFECT *********************
!C
!C      IF (DELTA/HYD.GT.0.1d0) THEN
!C         WRITE (ERRINF,'(1PE10.3)') DELTA/HYD*100.0
!C         CALL PUSHERR (0020, ERRINF)
!C      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCAMAQ ****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCAMAQ2
!
!     THIS SUBROUTINE CALCULATES THE NH3(aq) GENERATED FROM (H,NH4+).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCAMAQ2 (GGNH3, NH4I, OHI, NH3AQ)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) NH4I, NH3AQ, ALF1, ALF2, BB, CC, DEL, OHI
!
! *** EQUILIBRIUM CONSTANTS
!
      A22  = XK22/XKW/WATER*(GAMA(8)/GAMA(9))**2. ! GAMA(NH3) ASSUMED 1
      AKW  = XKW *RH*WATER*WATER
!
! *** FIND ROOT
!
      ALF1 = NH4I - GGNH3
      ALF2 = GGNH3
      BB   = ALF1 + A22*AKW
      CC   =-A22*AKW*ALF2
      DEL  = 0.5D0*(-BB + SQRT(BB*BB-4.D0*CC))
!
! *** ADJUST CONCENTRATIONS
!
      NH4I  = ALF1 + DEL
      OHI   = DEL
      IF (REAL(OHI).LE.TINY) OHI = SQRT(AKW)   ! If solution is neutral.
      NH3AQ = ALF2 - DEL 
!
      RETURN
!
! *** END OF SUBROUTINE CALCAMAQ2 ****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCCLAQ
!
!     THIS SUBROUTINE CALCULATES THE HCL(aq) GENERATED FROM (H+,CL-).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCCLAQ (CLI, HI, DELT)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) CLI, HI, OM1, OM2, BB, CC, DD, DELT
!
! *** EQUILIBRIUM CONSTANTS
!
      A32  = XK32*WATER/(GAMA(11))**2. ! GAMA(HCL) ASSUMED 1
!
! *** FIND ROOT
!
      OM1  = CLI          
      OM2  = HI
      BB   =-(OM1+OM2+A32)
      CC   = OM1*OM2
      DD   = SQRT(BB*BB-4.D0*CC)

      DEL1 = 0.5D0*(-BB - DD)
      DEL2 = 0.5D0*(-BB + DD)
!
! *** GET APPROPRIATE ROOT.
!
      IF (REAL(DEL1).LT.ZERO) THEN                 
         IF (REAL(DEL2).LT.ZERO .OR. REAL(DEL2).GT.REAL(CLI) .OR.
     +       REAL(DEL2).GT.REAL(HI)) THEN
            DELT = ZERO
         ELSE
            DELT = DEL2
         ENDIF
      ELSE
         DELT = DEL1
      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCCLAQ ****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCCLAQ2
!
!     THIS SUBROUTINE CALCULATES THE HCL(aq) GENERATED FROM (H+,CL-).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCCLAQ2 (GGCL, CLI, HI, CLAQ)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) GGCL, CLI, HI, CLAQ, ALF1, ALF2, DEL1
!
! *** EQUILIBRIUM CONSTANTS
!
      A32  = XK32*WATER/(GAMA(11))**2. ! GAMA(HCL) ASSUMED 1
      AKW  = XKW *RH*WATER*WATER
!
! *** FIND ROOT
!
      ALF1  = CLI - GGCL
      ALF2  = GGCL
      COEF  = (ALF1+A32)
      DEL1  = 0.5*(-COEF + SQRT(COEF*COEF+4.D0*A32*ALF2))
!
! *** CORRECT CONCENTRATIONS
!
      CLI  = ALF1 + DEL1
      HI   = DEL1
      IF (REAL(HI).LE.TINY) HI = SQRT(AKW)   ! If solution is neutral.
      CLAQ = ALF2 - DEL1
!
      RETURN
!
! *** END OF SUBROUTINE CALCCLAQ2 ****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNIAQ
!
!     THIS SUBROUTINE CALCULATES THE HNO3(aq) GENERATED FROM (H,NO3-).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNIAQ (NO3I, HI, DELT)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) NO3I, HI, DELT
      COMPLEX(8) OM1, OM2, BB, CC, DD, DEL1, DEL2
!
! *** EQUILIBRIUM CONSTANTS
!
      A42  = XK42*WATER/(GAMA(10))**2. ! GAMA(HNO3) ASSUMED 1
!
! *** FIND ROOT
!
      OM1  = NO3I          
      OM2  = HI
      BB   =-(OM1+OM2+A42)
      CC   = OM1*OM2
      DD   = SQRT(BB*BB-4.D0*CC)

      DEL1 = 0.5D0*(-BB - DD)
      DEL2 = 0.5D0*(-BB + DD)
!
! *** GET APPROPRIATE ROOT.
!
      IF (REAL(DEL1).LT.ZERO .OR. REAL(DEL1).GT.REAL(HI) .OR.
     &    REAL(DEL1).GT.REAL(NO3I)) THEN
         DELT = ZERO
      ELSE
         DELT = DEL1
         RETURN
      ENDIF
!
      IF (REAL(DEL2).LT.ZERO .OR. REAL(DEL2).GT.REAL(NO3I) .OR. 
     &    REAL(DEL2).GT.REAL(HI)) THEN
         DELT = ZERO
      ELSE
         DELT = DEL2
      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCNIAQ ****************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCNIAQ2
!
!     THIS SUBROUTINE CALCULATES THE UNDISSOCIATED HNO3(aq)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCNIAQ2 (GGNO3, NO3I, HI, NO3AQ)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) GGNO3, NO3I, HI, NO3AQ
      COMPLEX(8) OM1, OM2, BB, CC, DD, ALF1, ALF2, ALF3, DEL1
!
! *** EQUILIBRIUM CONSTANTS
!
      A42  = XK42*WATER/(GAMA(10))**2. ! GAMA(HNO3) ASSUMED 1
      AKW  = XKW *RH*WATER*WATER
!
! *** FIND ROOT
!
      ALF1  = NO3I - GGNO3
      ALF2  = GGNO3
      ALF3  = HI
!
      BB    = ALF3 + ALF1 + A42
      CC    = ALF3*ALF1 - A42*ALF2
      DEL1  = 0.5*(-BB + SQRT(BB*BB-4.D0*CC))
!
! *** CORRECT CONCENTRATIONS
!
      NO3I  = ALF1 + DEL1
      HI    = ALF3 + DEL1
      IF (REAL(HI).LE.TINY) HI = SQRT(AKW)   ! If solution is neutral.
      NO3AQ = ALF2 - DEL1
!
      RETURN
!
! *** END OF SUBROUTINE CALCNIAQ2 ****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCMR
! *** THIS SUBROUTINE CALCULATES:
!     1. ION PAIR CONCENTRATIONS (FROM [MOLAR] ARRAY)
!     2. WATER CONTENT OF LIQUID AEROSOL PHASE (FROM ZSR CORRELATION)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCMR
      INCLUDE 'isrpia_comp.inc'
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
      CHARACTER SC*1
      COMPLEX(8) HSO4I, SO4I, AML5, TOTS4, FRNO3, FRCL, FRNH4
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** CALCULATE ION PAIR CONCENTRATIONS ACCORDING TO SPECIFIC CASE ****
! 
      SC =SCASE(1:1)                   ! SULRAT & SODRAT case
!
! *** NH4-SO4 SYSTEM ; SULFATE POOR CASE
!
      IF (SC.EQ.'A') THEN      
         MOLALR(4) = MOLAL(5)+MOLAL(6) ! (NH4)2SO4 - CORRECT FOR SO4 TO HSO4
!
! *** NH4-SO4 SYSTEM ; SULFATE RICH CASE ; NO FREE ACID
!
      ELSE IF (SC.EQ.'B') THEN
         SO4I  = MOLAL(5)-MOLAL(1)     ! CORRECT FOR HSO4 DISSOCIATION 
         HSO4I = MOLAL(6)+MOLAL(1)              
         IF (REAL(SO4I).LT.REAL(HSO4I)) THEN                
            MOLALR(13) = SO4I                   ! [LC] = [SO4]       
            MOLALR(9)  = MAXCR(HSO4I-SO4I, ZERO)  ! NH4HSO4
         ELSE                                   
            MOLALR(13) = HSO4I                  ! [LC] = [HSO4]
            MOLALR(4)  = MAXCR(SO4I-HSO4I, ZERO)  ! (NH4)2SO4
         ENDIF
!
! *** NH4-SO4 SYSTEM ; SULFATE RICH CASE ; FREE ACID 
!
      ELSE IF (SC.EQ.'C') THEN
         MOLALR(9) = MOLAL(3)                     ! NH4HSO4
         MOLALR(7) = MAXCR(W(2)-W(3), ZERO)         ! H2SO4
!
! *** NH4-SO4-NO3 SYSTEM ; SULFATE POOR CASE
!
      ELSE IF (SC.EQ.'D') THEN      
         MOLALR(4) = MOLAL(5) + MOLAL(6)          ! (NH4)2SO4
         AML5      = MOLAL(3)-2.D0*MOLALR(4)      ! "free" NH4
         MOLALR(5) = MAXCR(MINCOMP(AML5,MOLAL(7)), ZERO)! NH4NO3 = MIN("free", NO3)
!
! *** NH4-SO4-NO3 SYSTEM ; SULFATE RICH CASE ; NO FREE ACID
!
      ELSE IF (SC.EQ.'E') THEN      
         SO4I  = MAXCR(MOLAL(5)-MOLAL(1),ZERO)      ! FROM HSO4 DISSOCIATION 
         HSO4I = MOLAL(6)+MOLAL(1)              
         IF (REAL(SO4I).LT.REAL(HSO4I)) THEN                
            MOLALR(13) = SO4I                     ! [LC] = [SO4] 
            MOLALR(9)  = MAXCR(HSO4I-SO4I, ZERO)    ! NH4HSO4
         ELSE                                   
            MOLALR(13) = HSO4I                    ! [LC] = [HSO4]
            MOLALR(4)  = MAXCR(SO4I-HSO4I, ZERO)    ! (NH4)2SO4
         ENDIF
!
! *** NH4-SO4-NO3 SYSTEM ; SULFATE RICH CASE ; FREE ACID
!
      ELSE IF (SC.EQ.'F') THEN      
         MOLALR(9) = MOLAL(3)                              ! NH4HSO4
         MOLALR(7) = MAXCR(MOLAL(5)+MOLAL(6)-MOLAL(3),ZERO)  ! H2SO4
!
! *** NA-NH4-SO4-NO3-CL SYSTEM ; SULFATE POOR ; SODIUM POOR CASE
!
      ELSE IF (SC.EQ.'G') THEN      
         MOLALR(2) = 0.5*MOLAL(2)                          ! NA2SO4
         TOTS4     = MOLAL(5)+MOLAL(6)                     ! Total SO4
         MOLALR(4) = MAXCR(TOTS4 - MOLALR(2), ZERO)          ! (NH4)2SO4
         FRNH4     = MAXCR(MOLAL(3) - 2.D0*MOLALR(4), ZERO)
         MOLALR(5) = MINCOMP(MOLAL(7),FRNH4)                   ! NH4NO3
         FRNH4     = MAXCR(FRNH4 - MOLALR(5), ZERO)
         MOLALR(6) = MINCOMP(MOLAL(4), FRNH4)                  ! NH4CL
!
! *** NA-NH4-SO4-NO3-CL SYSTEM ; SULFATE POOR ; SODIUM RICH CASE
! *** RETREIVE DISSOLVED SALTS DIRECTLY FROM COMMON BLOCK /SOLUT/
!
      ELSE IF (SC.EQ.'H') THEN      
         MOLALR(1) = PSI7                                  ! NACL 
         MOLALR(2) = PSI1                                  ! NA2SO4
         MOLALR(3) = PSI8                                  ! NANO3
         MOLALR(4) = ZERO                                  ! (NH4)2SO4
         FRNO3     = MAXCR(MOLAL(7) - MOLALR(3), ZERO)       ! "FREE" NO3
         FRCL      = MAXCR(MOLAL(4) - MOLALR(1), ZERO)       ! "FREE" CL
         MOLALR(5) = MINCOMP(MOLAL(3),FRNO3)                   ! NH4NO3
         FRNH4     = MAXCR(MOLAL(3) - MOLALR(5), ZERO)       ! "FREE" NH3
         MOLALR(6) = MINCOMP(FRCL, FRNH4)                      ! NH4CL
!
! *** NA-NH4-SO4-NO3-CL SYSTEM ; SULFATE RICH CASE ; NO FREE ACID
! *** RETREIVE DISSOLVED SALTS DIRECTLY FROM COMMON BLOCK /SOLUT/
!
      ELSE IF (SC.EQ.'I') THEN      
         MOLALR(04) = PSI5                                 ! (NH4)2SO4
         MOLALR(02) = PSI4                                 ! NA2SO4
         MOLALR(09) = PSI1                                 ! NH4HSO4
         MOLALR(12) = PSI3                                 ! NAHSO4
         MOLALR(13) = PSI2                                 ! LC
!
! *** NA-NH4-SO4-NO3-CL SYSTEM ; SULFATE RICH CASE ; FREE ACID
!
      ELSE IF (SC.EQ.'J') THEN      
         MOLALR(09) = MOLAL(3)                             ! NH4HSO4
         MOLALR(12) = MOLAL(2)                             ! NAHSO4
         MOLALR(07) = MOLAL(5)+MOLAL(6)-MOLAL(3)-MOLAL(2)  ! H2SO4
         MOLALR(07) = MAXCR(MOLALR(07),ZERO)
!
! ======= REVERSE PROBLEMS ===========================================
!
! *** NH4-SO4-NO3 SYSTEM ; SULFATE POOR CASE
!
      ELSE IF (SC.EQ.'N') THEN      
         MOLALR(4) = MOLAL(5) + MOLAL(6)          ! (NH4)2SO4
         AML5      = WAER(3)-2.D0*MOLALR(4)       ! "free" NH4
         MOLALR(5) = MAXCR(MINCOMP(AML5,WAER(4)), ZERO) ! NH4NO3 = MIN("free", NO3)
!
! *** NH4-SO4-NO3-NA-CL SYSTEM ; SULFATE POOR, SODIUM POOR CASE
!
      ELSE IF (SC.EQ.'Q') THEN      
         MOLALR(2) = PSI1                                  ! NA2SO4
         MOLALR(4) = PSI6                                  ! (NH4)2SO4
         MOLALR(5) = PSI5                                  ! NH4NO3
         MOLALR(6) = PSI4                                  ! NH4CL
!
! *** NH4-SO4-NO3-NA-CL SYSTEM ; SULFATE POOR, SODIUM RICH CASE
!
      ELSE IF (SC.EQ.'R') THEN      
         MOLALR(1) = PSI3                                  ! NACL 
         MOLALR(2) = PSI1                                  ! NA2SO4
         MOLALR(3) = PSI2                                  ! NANO3
         MOLALR(4) = ZERO                                  ! (NH4)2SO4
         MOLALR(5) = PSI5                                  ! NH4NO3
         MOLALR(6) = PSI4                                  ! NH4CL
!
! *** UNKNOWN CASE
!
      ELSE
         CALL PUSHERR (1001, ' ') ! FATAL ERROR: CASE NOT SUPPORTED 
      ENDIF
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
      WATER = ZERO
      DO I=1,NPAIR
         WATER = WATER + MOLALR(I)/M0(I)
      ENDDO
      WATER = MAXCR(WATER, TINY2)
!
      RETURN
!
! *** END OF SUBROUTINE CALCMR ******************************************
!
      END
!
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** SUBROUTINE CALCMDRH
!C
!C     THIS IS THE CASE WHERE THE RELATIVE HUMIDITY IS IN THE MUTUAL
!C     DRH REGION. THE SOLUTION IS ASSUMED TO BE THE SUM OF TWO WEIGHTED
!C     SOLUTIONS ; THE 'DRY' SOLUTION (SUBROUTINE DRYCASE) AND THE
!C     'SATURATED LIQUID' SOLUTION (SUBROUTINE LIQCASE).
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C *** WRITTEN BY ATHANASIOS NENES
!C *** UPDATED BY CHRISTOS FOUNTOUKIS
!C
!C=======================================================================
!C
!      SUBROUTINE CALCMDRH (RHI, RHDRY, RHLIQ, DRYCASE, LIQCASE)
!      INCLUDE 'isrpia_comp.inc'
!      EXTERNAL DRYCASE, LIQCASE
!C
!C *** FIND WEIGHT FACTOR **********************************************
!C
!      IF (WFTYP.EQ.0) THEN
!         WF = ONE
!      ELSEIF (WFTYP.EQ.1) THEN
!         WF = 0.5D0
!      ELSE
!         WF = (RHLIQ-RHI)/(RHLIQ-RHDRY)
!      ENDIF
!      ONEMWF  = ONE - WF
!C
!C *** FIND FIRST SECTION ; DRY ONE ************************************
!C
!      CALL DRYCASE
!      IF (ABS(ONEMWF).LE.1D-5) GOTO 200  ! DRY AEROSOL
!C
!      CNH42SO = CNH42S4                  ! FIRST (DRY) SOLUTION
!      CNH4HSO = CNH4HS4
!      CLCO    = CLC 
!      CNH4N3O = CNH4NO3
!      CNH4CLO = CNH4CL
!      CNA2SO  = CNA2SO4
!      CNAHSO  = CNAHSO4
!      CNANO   = CNANO3
!      CNACLO  = CNACL
!      GNH3O   = GNH3
!      GHNO3O  = GHNO3
!      GHCLO   = GHCL
!C
!C *** FIND SECOND SECTION ; DRY & LIQUID ******************************
!C
!      CNH42S4 = ZERO
!      CNH4HS4 = ZERO
!      CLC     = ZERO
!      CNH4NO3 = ZERO
!      CNH4CL  = ZERO
!      CNA2SO4 = ZERO
!      CNAHSO4 = ZERO
!      CNANO3  = ZERO
!      CNACL   = ZERO
!      GNH3    = ZERO
!      GHNO3   = ZERO
!      GHCL    = ZERO
!      CALL LIQCASE                   ! SECOND (LIQUID) SOLUTION
!C
!C *** ADJUST THINGS FOR THE CASE THAT THE LIQUID SUB PREDICTS DRY AEROSOL
!C
!      IF (REAL(WATER).LE.TINY) THEN
!         DO 100 I=1,NIONS
!            MOLAL(I)= ZERO           ! Aqueous phase
!  100    CONTINUE
!         WATER   = ZERO
!C
!         CNH42S4 = CNH42SO           ! Solid phase
!         CNA2SO4 = CNA2SO
!         CNAHSO4 = CNAHSO
!         CNH4HS4 = CNH4HSO
!         CLC     = CLCO
!         CNH4NO3 = CNH4N3O
!         CNANO3  = CNANO
!         CNACL   = CNACLO                                                  
!         CNH4CL  = CNH4CLO 
!C
!         GNH3    = GNH3O             ! Gas phase
!         GHNO3   = GHNO3O
!         GHCL    = GHCLO
!C
!         GOTO 200
!      ENDIF
!C
!C *** FIND SALT DISSOLUTIONS BETWEEN DRY & LIQUID SOLUTIONS.
!C
!      DAMSUL  = CNH42SO - CNH42S4
!      DSOSUL  = CNA2SO  - CNA2SO4
!      DAMBIS  = CNH4HSO - CNH4HS4
!      DSOBIS  = CNAHSO  - CNAHSO4
!      DLC     = CLCO    - CLC
!      DAMNIT  = CNH4N3O - CNH4NO3
!      DAMCHL  = CNH4CLO - CNH4CL
!      DSONIT  = CNANO   - CNANO3
!      DSOCHL  = CNACLO  - CNACL
!C
!C *** FIND GAS DISSOLUTIONS BETWEEN DRY & LIQUID SOLUTIONS.
!C
!      DAMG    = GNH3O   - GNH3 
!      DHAG    = GHCLO   - GHCL
!      DNAG    = GHNO3O  - GHNO3
!C
!C *** FIND SOLUTION AT MDRH BY WEIGHTING DRY & LIQUID SOLUTIONS.
!C
!C     LIQUID
!C
!      MOLAL(1)= ONEMWF*MOLAL(1)                                 ! H+
!      MOLAL(2)= ONEMWF*(2.D0*DSOSUL + DSOBIS + DSONIT + DSOCHL) ! NA+
!      MOLAL(3)= ONEMWF*(2.D0*DAMSUL + DAMG   + DAMBIS + DAMCHL +
!     &                  3.D0*DLC    + DAMNIT )                  ! NH4+
!      MOLAL(4)= ONEMWF*(     DAMCHL + DSOCHL + DHAG)            ! CL-
!      MOLAL(5)= ONEMWF*(     DAMSUL + DSOSUL + DLC - MOLAL(6))  ! SO4-- !VB 17 Sept 2001
!      MOLAL(6)= ONEMWF*(   MOLAL(6) + DSOBIS + DAMBIS + DLC)    ! HSO4-
!      MOLAL(7)= ONEMWF*(     DAMNIT + DSONIT + DNAG)            ! NO3-
!      WATER   = ONEMWF*WATER
!C
!C     SOLID
!C
!      CNH42S4 = WF*CNH42SO + ONEMWF*CNH42S4
!      CNA2SO4 = WF*CNA2SO  + ONEMWF*CNA2SO4
!      CNAHSO4 = WF*CNAHSO  + ONEMWF*CNAHSO4
!      CNH4HS4 = WF*CNH4HSO + ONEMWF*CNH4HS4
!      CLC     = WF*CLCO    + ONEMWF*CLC
!      CNH4NO3 = WF*CNH4N3O + ONEMWF*CNH4NO3
!      CNANO3  = WF*CNANO   + ONEMWF*CNANO3
!      CNACL   = WF*CNACLO  + ONEMWF*CNACL
!      CNH4CL  = WF*CNH4CLO + ONEMWF*CNH4CL
!C
!C     GAS
!C
!      GNH3    = WF*GNH3O   + ONEMWF*GNH3
!      GHNO3   = WF*GHNO3O  + ONEMWF*GHNO3
!      GHCL    = WF*GHCLO   + ONEMWF*GHCL
!C
!C *** RETURN POINT
!C
!200   RETURN
!C
!C *** END OF SUBROUTINE CALCMDRH ****************************************
!C
!      END
!
!
!
!
!
!
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** SUBROUTINE CALCMDRP
!C
!C     THIS IS THE CASE WHERE THE RELATIVE HUMIDITY IS IN THE MUTUAL
!C     DRH REGION. THE SOLUTION IS ASSUMED TO BE THE SUM OF TWO WEIGHTED
!C     SOLUTIONS ; THE 'DRY' SOLUTION (SUBROUTINE DRYCASE) AND THE
!C     'SATURATED LIQUID' SOLUTION (SUBROUTINE LIQCASE).
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C *** WRITTEN BY ATHANASIOS NENES
!C *** UPDATED BY CHRISTOS FOUNTOUKIS
!C
!C=======================================================================
!C
!      SUBROUTINE CALCMDRP (RHI, RHDRY, RHLIQ, DRYCASE, LIQCASE)
!      INCLUDE 'isrpia_comp.inc'
!      EXTERNAL DRYCASE, LIQCASE
!C
!C *** FIND WEIGHT FACTOR **********************************************
!C
!      IF (WFTYP.EQ.0) THEN
!         WF = ONE
!      ELSEIF (WFTYP.EQ.1) THEN
!         WF = 0.5D0
!      ELSE
!         WF = (RHLIQ-RHI)/(RHLIQ-RHDRY)
!      ENDIF
!      ONEMWF  = ONE - WF
!C
!C *** FIND FIRST SECTION ; DRY ONE ************************************
!C
!      CALL DRYCASE
!      IF (ABS(ONEMWF).LE.1D-5) GOTO 200  ! DRY AEROSOL
!C
!      CNH42SO = CNH42S4              ! FIRST (DRY) SOLUTION
!      CNH4HSO = CNH4HS4
!      CLCO    = CLC 
!      CNH4N3O = CNH4NO3
!      CNH4CLO = CNH4CL
!      CNA2SO  = CNA2SO4
!      CNAHSO  = CNAHSO4
!      CNANO   = CNANO3
!      CNACLO  = CNACL
!C
!C *** FIND SECOND SECTION ; DRY & LIQUID ******************************
!C
!      CNH42S4 = ZERO
!      CNH4HS4 = ZERO
!      CLC     = ZERO
!      CNH4NO3 = ZERO
!      CNH4CL  = ZERO
!      CNA2SO4 = ZERO
!      CNAHSO4 = ZERO
!      CNANO3  = ZERO
!      CNACL   = ZERO
!      GNH3    = ZERO
!      GHNO3   = ZERO
!      GHCL    = ZERO
!      CALL LIQCASE                   ! SECOND (LIQUID) SOLUTION
!C
!C *** ADJUST THINGS FOR THE CASE THAT THE LIQUID SUB PREDICTS DRY AEROSOL
!C
!      IF (REAL(WATER).LE.TINY) THEN
!         WATER = ZERO
!         DO 100 I=1,NIONS
!            MOLAL(I)= ZERO
! 100     CONTINUE
!         CALL DRYCASE
!         GOTO 200
!      ENDIF
!C
!C *** FIND SALT DISSOLUTIONS BETWEEN DRY & LIQUID SOLUTIONS.
!C
!      DAMBIS  = CNH4HSO - CNH4HS4
!      DSOBIS  = CNAHSO  - CNAHSO4
!      DLC     = CLCO    - CLC
!C
!C *** FIND SOLUTION AT MDRH BY WEIGHTING DRY & LIQUID SOLUTIONS.
!C
!C *** SOLID
!C
!      CNH42S4 = WF*CNH42SO + ONEMWF*CNH42S4
!      CNA2SO4 = WF*CNA2SO  + ONEMWF*CNA2SO4
!      CNAHSO4 = WF*CNAHSO  + ONEMWF*CNAHSO4
!      CNH4HS4 = WF*CNH4HSO + ONEMWF*CNH4HS4
!      CLC     = WF*CLCO    + ONEMWF*CLC
!      CNH4NO3 = WF*CNH4N3O + ONEMWF*CNH4NO3
!      CNANO3  = WF*CNANO   + ONEMWF*CNANO3
!      CNACL   = WF*CNACLO  + ONEMWF*CNACL
!      CNH4CL  = WF*CNH4CLO + ONEMWF*CNH4CL
!C
!C *** LIQUID
!C
!      WATER   = ONEMWF*WATER
!C
!      MOLAL(2)= WAER(1) - 2.D0*CNA2SO4 - CNAHSO4 - CNANO3 -     
!     &                         CNACL                            ! NA+
!      MOLAL(3)= WAER(3) - 2.D0*CNH42S4 - CNH4HS4 - CNH4CL - 
!     &                    3.D0*CLC     - CNH4NO3                ! NH4+
!      MOLAL(4)= WAER(5) - CNACL - CNH4CL                        ! CL-
!      MOLAL(7)= WAER(4) - CNANO3 - CNH4NO3                      ! NO3-
!      MOLAL(6)= ONEMWF*(MOLAL(6) + DSOBIS + DAMBIS + DLC)       ! HSO4-
!      MOLAL(5)= WAER(2) - MOLAL(6) - CLC - CNH42S4 - CNA2SO4    ! SO4--
!C
!      A8      = XK1*WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!      IF (REAL(MOLAL(5)).LE.TINY) THEN
!         HIEQ = SQRT(XKW *RH*WATER*WATER)  ! Neutral solution
!      ELSE
!         HIEQ = A8*MOLAL(6)/MOLAL(5)          
!      ENDIF
!      HIEN    = MOLAL(4) + MOLAL(7) + MOLAL(6) + 2.D0*MOLAL(5) -
!     &          MOLAL(2) - MOLAL(3)
!      MOLAL(1)= MAX (HIEQ, HIEN)                                ! H+
!C
!C *** GAS (ACTIVITY COEFS FROM LIQUID SOLUTION)
!C
!      A2      = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2. ! NH3  <==> NH4+
!      A3      = XK4 *R*TEMP*(WATER/GAMA(10))**2.        ! HNO3 <==> NO3-
!      A4      = XK3 *R*TEMP*(WATER/GAMA(11))**2.        ! HCL  <==> CL-
!C
!      GNH3    = MOLAL(3)/MAX(REAL(MOLAL(1)),TINY)/A2
!      GHNO3   = MOLAL(1)*MOLAL(7)/A3
!      GHCL    = MOLAL(1)*MOLAL(4)/A4
!C
!200   RETURN
!C
!C *** END OF SUBROUTINE CALCMDRP ****************************************
!C
!      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCHS4
! *** THIS SUBROUTINE CALCULATES THE HSO4 GENERATED FROM (H,SO4).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCHS4 (HI, SO4I, HSO4I, DELTA)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) HI, SO4I, HSO4I, DELTA, BB, CC, DD, SQDD, DELTA1,DELTA2
      COMPLEX(8) HYD
      CHARACTER ERRINF*40
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP
!
! *** IF TOO LITTLE WATER, DONT SOLVE
!
      IF (REAL(WATER).LE.1d1*TINY) THEN
         DELTA = ZERO 
         RETURN
      ENDIF
!
! *** CALCULATE HSO4 SPECIATION *****************************************
!
      A8 = XK1*WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!
      BB =-(HI + SO4I + A8)
      CC = HI*SO4I - HSO4I*A8
      DD = BB*BB - 4.D0*CC
!
      IF (REAL(DD).GE.ZERO) THEN
         SQDD   = SQRT(DD)
         DELTA1 = 0.5*(-BB + SQDD)
         DELTA2 = 0.5*(-BB - SQDD)
         IF (REAL(HSO4I).LE.TINY) THEN
            DELTA = DELTA2
         ELSEIF( REAL(HI*SO4I) .GE. REAL(A8*HSO4I) ) THEN
            DELTA = DELTA2
         ELSEIF( REAL(HI*SO4I) .LT. REAL(A8*HSO4I) ) THEN
            DELTA = DELTA1
         ELSE
            DELTA = ZERO
         ENDIF
      ELSE
         DELTA  = ZERO
      ENDIF
!CC
!CC *** COMPARE DELTA TO TOTAL H+ ; ESTIMATE EFFECT OF HSO4 ***************
!CC
!CC   HYD = MAXCOMP(HI, MOLAL(1))
!CC   IF (REAL(HYD).GT.TINY) THEN
!CC      IF (REAL(DELTA/HYD).GT.0.1d0) THEN
!CC          WRITE(*,*) 'Error in CALCHS4', delta/hyd
!CC         WRITE (ERRINF,'(1PE10.3)') REAL(DELTA/HYD*100.0)
!CC         CALL PUSHERR (0020, ERRINF)
!CC      ENDIF
!CC   ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCHS4 *****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCPH
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCPH (GG, HI, OHI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) CN, GG, HI, OHI, BB, CC, DD
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      AKW  = XKW *RH*WATER*WATER
      CN   = SQRT(AKW)
!
! *** GG = (negative charge) - (positive charge)
!
      IF (REAL(GG).GT.TINY) THEN                        ! H+ in excess
         BB =-GG
         CC =-AKW
         DD = BB*BB - 4.D0*CC
         HI = MAXCOMP(0.5D0*(-BB + SQRT(DD)),CN)
         OHI= AKW/HI
      ELSE                                        ! OH- in excess
         BB = GG
         CC =-AKW
         DD = BB*BB - 4.D0*CC
         OHI= MAXCOMP(0.5D0*(-BB + SQRT(DD)),CN)
         HI = AKW/OHI
      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCPH ******************************************
!
      END

!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE RSTGAM
! *** RESETS ACTIVITY COEFFICIENT ARRAYS TO DEFAULT VALUE OF 0.1
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE RSTGAM
      INCLUDE 'isrpia_comp.inc'
!
      DO I=1, NPAIR
         GAMA(I) = 0.1D0
      ENDDO
!
! *** END OF SUBROUTINE RSTGAM ******************************************
!
      RETURN
      END      
!
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE RSTGAMP
! *** RESETS ACTIVITY COEFFICIENT ARRAYS TO DEFAULT VALUE OF 0.1 IF 
! *** GREATER THAN THE THRESHOLD VALUE.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE RSTGAMP
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) GMAX, GTHRESH
      INTEGER I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      GTHRESH = 100.D0
      GMAX    = 0.1D0
      DO I=1, NPAIR
         GMAX = MAXCOMP(GMAX,GAMA(I))
      ENDDO
      IF (REAL(GMAX) .GT. REAL(GTHRESH)) THEN
         DO I = 1,NPAIR
            GAMA(I)  = 1.D-1
            GAMIN(I) = GREAT
            GAMOU(I) = GREAT
         ENDDO
         CALAOU   = .TRUE.
         FRST     = .TRUE.
      ENDIF
!      
      END SUBROUTINE RSTGAMP
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCACT3
! *** CALCULATES MULTI-COMPONENT ACTIVITY COEFFICIENTS FROM BROMLEYS
!     METHOD FOR AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM AEROSOL SYSTEM.
!     THE BINARY ACTIVITY COEFFICIENTS ARE CALCULATED BY
!     KUSIK-MEISNER RELATION (SUBROUTINE KMTAB or SUBROUTINE KMFUL3).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
!
! *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCACT3
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) G0(6,4),ZPL,ZMI,AGAMA,SION,H,CH,F1(3),F2(4)
      COMPLEX(8) MPL, XIJ, YJI
      REAL(8)    CHECK
      CHARACTER ERRINF*40
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
!
!      G(I,J)= (F1(I)/Z(I) + F2(J)/Z(J+3)) / (Z(I)+Z(J+3)) - H
!
! *** SAVE ACTIVITIES IN OLD ARRAY *************************************
!
      IF (FRST) THEN               ! Outer loop
         GAMOU = GAMA
      ENDIF
!
      GAMIN = GAMA
!
! *** CALCULATE IONIC ACTIVITY OF SOLUTION *****************************
!
      IONIC=0.D0
      DO I=1,7
         IONIC=IONIC + MOLAL(I)*Z(I)*Z(I)
      ENDDO
      CHECK = REAL(0.5d0*IONIC/WATER)
      IF (CHECK  >  200.d0) THEN
!         WRITE(*,*) 'Threshold exceeded in CALCACT: WATER',water,'IONIc'
!     &       ,IONIC
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCACT (',CHECK,')'
         CALL PUSHERR (0102, ERRINF)    ! WARNING ERROR: EXCEED IONIC THRESHOLD
      ELSEIF (CHECK .LT. TINY) THEN
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCACT (',CHECK,')'
         CALL PUSHERR (0102, ERRINF)    ! WARNING ERROR: EXCEED IONIC THRESHOLD
      ENDIF
      IONIC = MAXCR(MINCR(0.5D0*IONIC/WATER,200.d0), TINY)
!
! *** CALCULATE BINARY ACTIVITY COEFFICIENTS ***************************
!
!  G0(1,1)=G11;G0(1,2)=G07;G0(1,3)=G08;G0(1,4)=G10;G0(2,1)=G01;G0(2,2)=G02
!  G0(2,3)=G12;G0(2,4)=G03;G0(3,1)=G06;G0(3,2)=G04;G0(3,3)=G09;G0(3,4)=G05
!
!
      CALL KMFUL3 (IONIC, TEMP,G01,G02,G03,
     &           G04,G05,G06,G07,G08,G09,
     &           G10,G11,G12)
!
      G0(1,1)=G11
      G0(1,2)=G07
      G0(1,3)=G08
      G0(1,4)=G10
      G0(2,1)=G01
      G0(2,2)=G02
      G0(2,3)=G12
      G0(2,4)=G03
      G0(3,1)=G06
      G0(3,2)=G04
      G0(3,3)=G09
      G0(3,4)=G05
!
! *** CALCULATE MULTICOMPONENT ACTIVITY COEFFICIENTS *******************
!
      AGAMA = 0.511D0*(298.D0/TEMP)**1.5D0    ! Debye Huckel const. at T
      SION  = SQRT(IONIC)
      H     = AGAMA*SION/(1.D0+SION)

!
      DO I=1,3
         F1(I)=0.D0
         F2(I)=0.D0
      ENDDO
      F2(4)=0.D0
!
      DO I=1,3
         ZPL = Z(I)
         MPL = MOLAL(I)/WATER
         DO J=1,4
            ZMI   = Z(J+3)
            CH    = 0.25D0*(ZPL+ZMI)*(ZPL+ZMI)/IONIC
            XIJ   = CH*MPL
            YJI   = CH*MOLAL(J+3)/WATER
            F1(I) = F1(I) + (YJI*(G0(I,J) + ZPL*ZMI*H))
            F2(J) = F2(J) + (XIJ*(G0(I,J) + ZPL*ZMI*H))
         ENDDO
      ENDDO
!
! *** LOG10 OF ACTIVITY COEFFICIENTS ***********************************
!
!      GAMA(01) = G(2,1)*ZZ(01)                     ! NACL
      GAMA(01) = ((F1(2)/Z(2) + F2(1)/Z(4)) / (Z(2)+Z(4)) - H)*ZZ(01)  ! NACL
!      GAMA(02) = G(2,2)*ZZ(02)                     ! NA2SO4
      GAMA(02) = ((F1(2)/Z(2) + F2(2)/Z(5)) / (Z(2)+Z(5)) - H)*ZZ(02)  ! NA2SO4
!      GAMA(03) = G(2,4)*ZZ(03)                     ! NANO3
      GAMA(03) = ((F1(2)/Z(2) + F2(4)/Z(7)) / (Z(2)+Z(7)) - H)*ZZ(03)  ! NANO3
!      GAMA(04) = G(3,2)*ZZ(04)                     ! (NH4)2SO4
      GAMA(04) = ((F1(3)/Z(3) + F2(2)/Z(5)) / (Z(3)+Z(5)) - H)*ZZ(04)  ! (NH4)2SO4
!      GAMA(05) = G(3,4)*ZZ(05)                     ! NH4NO3
      GAMA(05) = ((F1(3)/Z(3) + F2(4)/Z(7)) / (Z(3)+Z(7)) - H)*ZZ(05)  ! NH4NO3
!      GAMA(06) = G(3,1)*ZZ(06)                     ! NH4CL
      GAMA(06) = ((F1(3)/Z(3) + F2(1)/Z(4)) / (Z(3)+Z(4)) - H)*ZZ(06)  ! NH4CL
!      GAMA(07) = G(1,2)*ZZ(07)                     ! 2H-SO4
      GAMA(07) = ((F1(1)/Z(1) + F2(2)/Z(5)) / (Z(1)+Z(5)) - H)*ZZ(07)  ! 2H-SO4
!      GAMA(08) = G(1,3)*ZZ(08)                     ! H-HSO4
      GAMA(08) = ((F1(1)/Z(1) + F2(3)/Z(6)) / (Z(1)+Z(6)) - H)*ZZ(08)  ! H-HSO4
!      GAMA(09) = G(3,3)*ZZ(09)                     ! NH4HSO4
      GAMA(09) = ((F1(3)/Z(3) + F2(3)/Z(6)) / (Z(3)+Z(6)) - H)*ZZ(09)  ! NH4HSO4
!      GAMA(10) = G(1,4)*ZZ(10)                     ! HNO3
      GAMA(10) = ((F1(1)/Z(1) + F2(4)/Z(7)) / (Z(1)+Z(7)) - H)*ZZ(10)  ! HNO3
!      GAMA(11) = G(1,1)*ZZ(11)                     ! HCL
      GAMA(11) = ((F1(1)/Z(1) + F2(1)/Z(4)) / (Z(1)+Z(4)) - H)*ZZ(11)  ! HCL
!      GAMA(12) = G(2,3)*ZZ(12)                     ! NAHSO4
      GAMA(12) = ((F1(2)/Z(2) + F2(3)/Z(6)) / (Z(2)+Z(6)) - H)*ZZ(12)  ! NAHSO4
      GAMA(13) = 0.2D0*(3.D0*GAMA(04)+2.D0*GAMA(09))  ! LC ; SCAPE
!
! *** CONVERT LOG (GAMA) COEFFICIENTS TO GAMA **************************
!
      DO I=1,13
         GAMA(I)=MAXCR(MINCR(GAMA(I),5.0d0), -5.0d0) ! F77 LIBRARY ROUTINE
         GAMA(I)=10.D0**GAMA(I)
      ENDDO
!
! *** SETUP ACTIVITY CALCULATION FLAGS *********************************
!
! OUTER CALCULATION LOOP ; ONLY IF FRST=.TRUE.
!
      IF (FRST) THEN
         ERROU = ZERO                    ! CONVERGENCE CRITERION
         DO I=1,13
            ERROU=MAXCOMP(ERROU, ABSCOMP((GAMOU(I)-GAMA(I))/GAMOU(I)))
         ENDDO
         CALAOU = REAL(ERROU) .GE. REAL(EPSACT)      ! SETUP FLAGS
         FRST   =.FALSE.
      ENDIF
!
! INNER CALCULATION LOOP ; ALWAYS
!
      ERRIN = ZERO                       ! CONVERGENCE CRITERION
      DO I=1,13
         ERRIN = MAXCOMP(ERRIN, ABSCOMP((GAMIN(I)-GAMA(I))/GAMIN(I)))
      ENDDO
      CALAIN = REAL(ERRIN) .GE. REAL(EPSACT)
!
      ICLACT = ICLACT + 1                ! Increment ACTIVITY call counter
!
! *** END OF SUBROUTINE ACTIVITY ****************************************
!
      RETURN
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCACT3
! *** CALCULATES MULTI-COMPONENT ACTIVITY COEFFICIENTS FROM BROMLEYS
!     METHOD FOR AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM AEROSOL SYSTEM.
!     THE BINARY ACTIVITY COEFFICIENTS ARE CALCULATED BY
!     KUSIK-MEISNER RELATION (SUBROUTINE KMTAB or SUBROUTINE KMFUL3).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
!
! *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCACT3P
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) G0(6,4),ZPL,ZMI,AGAMA,SION,H,CH,F1(3),F2(4)
      COMPLEX(8) MPL, XIJ, YJI
      CHARACTER ERRINF*40     
      DOUBLE PRECISION CHECK
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
!
!      G(I,J)= (F1(I)/Z(I) + F2(J)/Z(J+3)) / (Z(I)+Z(J+3)) - H
!
! *** CALCULATE IONIC ACTIVITY OF SOLUTION *****************************
!
      IONIC=0.D0
      DO I=1,7
         IONIC=IONIC + MOLAL(I)*Z(I)*Z(I)
      ENDDO
      CHECK = REAL(0.5d0*IONIC/WATER)
      IF (CHECK .GT. 100.d0) THEN
!         WRITE(*,*) 'Threshold exceeded in CALCACT: WATER',water,'IONIc'
!     &       ,IONIC
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCACT (',CHECK,')'
         CALL PUSHERR (0102, ERRINF)    ! WARNING ERROR: EXCEED IONIC THRESHOLD
      ELSEIF (REAL(0.5*IONIC/WATER) .LT. TINY) THEN
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCACT (',CHECK,')'
         CALL PUSHERR (0102, ERRINF)    ! WARNING ERROR: EXCEED IONIC THRESHOLD
      ENDIF
      IONIC = MAXCR(MINCR(0.5D0*IONIC/WATER,100.d0), TINY)
!
! *** CALCULATE BINARY ACTIVITY COEFFICIENTS ***************************
!
!  G0(1,1)=G11;G0(1,2)=G07;G0(1,3)=G08;G0(1,4)=G10;G0(2,1)=G01;G0(2,2)=G02
!  G0(2,3)=G12;G0(2,4)=G03;G0(3,1)=G06;G0(3,2)=G04;G0(3,3)=G09;G0(3,4)=G05
!
!
      CALL KMFUL3 (IONIC, TEMP,G01,G02,G03,
     &           G04,G05,G06,G07,G08,G09,
     &           G10,G11,G12)
!
      G0(1,1)=G11
      G0(1,2)=G07
      G0(1,3)=G08
      G0(1,4)=G10
      G0(2,1)=G01
      G0(2,2)=G02
      G0(2,3)=G12
      G0(2,4)=G03
      G0(3,1)=G06
      G0(3,2)=G04
      G0(3,3)=G09
      G0(3,4)=G05
!
! *** CALCULATE MULTICOMPONENT ACTIVITY COEFFICIENTS *******************
!
      AGAMA = 0.511D0*(298.D0/TEMP)**1.5D0    ! Debye Huckel const. at T
      SION  = SQRT(IONIC)
      H     = AGAMA*SION/(1.D0+SION)
!
      DO I=1,3
         F1(I)=0.D0
         F2(I)=0.D0
      ENDDO
      F2(4)=0.D0
!
      DO I=1,3
         ZPL = Z(I)
         MPL = MOLAL(I)/WATER
         DO J=1,4
            ZMI   = Z(J+3)
            CH    = 0.25D0*(ZPL+ZMI)*(ZPL+ZMI)/IONIC
            XIJ   = CH*MPL
            YJI   = CH*MOLAL(J+3)/WATER
            F1(I) = F1(I) + (YJI*(G0(I,J) + ZPL*ZMI*H))
            F2(J) = F2(J) + (XIJ*(G0(I,J) + ZPL*ZMI*H))
         ENDDO
      ENDDO
!
! *** LOG10 OF ACTIVITY COEFFICIENTS ***********************************
!
!      GAMA(01) = G(2,1)*ZZ(01)                     ! NACL
      GAMA(01) = ((F1(2)/Z(2) + F2(1)/Z(4)) / (Z(2)+Z(4)) - H)*ZZ(01)  ! NACL
!      GAMA(02) = G(2,2)*ZZ(02)                     ! NA2SO4
      GAMA(02) = ((F1(2)/Z(2) + F2(2)/Z(5)) / (Z(2)+Z(5)) - H)*ZZ(02)  ! NA2SO4
!      GAMA(03) = G(2,4)*ZZ(03)                     ! NANO3
      GAMA(03) = ((F1(2)/Z(2) + F2(4)/Z(7)) / (Z(2)+Z(7)) - H)*ZZ(03)  ! NANO3
!      GAMA(04) = G(3,2)*ZZ(04)                     ! (NH4)2SO4
      GAMA(04) = ((F1(3)/Z(3) + F2(2)/Z(5)) / (Z(3)+Z(5)) - H)*ZZ(04)  ! (NH4)2SO4
!      GAMA(05) = G(3,4)*ZZ(05)                     ! NH4NO3
      GAMA(05) = ((F1(3)/Z(3) + F2(4)/Z(7)) / (Z(3)+Z(7)) - H)*ZZ(05)  ! NH4NO3
!      GAMA(06) = G(3,1)*ZZ(06)                     ! NH4CL
      GAMA(06) = ((F1(3)/Z(3) + F2(1)/Z(4)) / (Z(3)+Z(4)) - H)*ZZ(06)  ! NH4CL
!      GAMA(07) = G(1,2)*ZZ(07)                     ! 2H-SO4
      GAMA(07) = ((F1(1)/Z(1) + F2(2)/Z(5)) / (Z(1)+Z(5)) - H)*ZZ(07)  ! 2H-SO4
!      GAMA(08) = G(1,3)*ZZ(08)                     ! H-HSO4
      GAMA(08) = ((F1(1)/Z(1) + F2(3)/Z(6)) / (Z(1)+Z(6)) - H)*ZZ(08)  ! H-HSO4
!      GAMA(09) = G(3,3)*ZZ(09)                     ! NH4HSO4
      GAMA(09) = ((F1(3)/Z(3) + F2(3)/Z(6)) / (Z(3)+Z(6)) - H)*ZZ(09)  ! NH4HSO4
!      GAMA(10) = G(1,4)*ZZ(10)                     ! HNO3
      GAMA(10) = ((F1(1)/Z(1) + F2(4)/Z(7)) / (Z(1)+Z(7)) - H)*ZZ(10)  ! HNO3
!      GAMA(11) = G(1,1)*ZZ(11)                     ! HCL
      GAMA(11) = ((F1(1)/Z(1) + F2(1)/Z(4)) / (Z(1)+Z(4)) - H)*ZZ(11)  ! HCL
!      GAMA(12) = G(2,3)*ZZ(12)                     ! NAHSO4
      GAMA(12) = ((F1(2)/Z(2) + F2(3)/Z(6)) / (Z(2)+Z(6)) - H)*ZZ(12)  ! NAHSO4
      GAMA(13) = 0.2D0*(3.D0*GAMA(04)+2.D0*GAMA(09))  ! LC ; SCAPE
!
! *** CONVERT LOG (GAMA) COEFFICIENTS TO GAMA **************************
!
      DO I=1,13
         GAMA(I)=MAXCR(MINCR(GAMA(I),5.0d0), -5.0d0) ! F77 LIBRARY ROUTINE
         GAMA(I)=10.D0**GAMA(I)
      ENDDO
!
      ICLACT = ICLACT + 1                ! Increment ACTIVITY call counter
!
! *** END OF SUBROUTINE ACTIVITY ****************************************
!
      RETURN
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCACT2
! *** CALCULATES MULTI-COMPONENT ACTIVITY COEFFICIENTS FROM BROMLEYS
!     METHOD FOR AN AMMONIUM-SULFATE-NITRATE AEROSOL SYSTEM.
!     THE BINARY ACTIVITY COEFFICIENTS ARE CALCULATED BY
!     KUSIK-MEISNER RELATION (SUBROUTINE KMTAB or SUBROUTINE KMFUL2).
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
!
! *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!
!=======================================================================
!
!      SUBROUTINE CALCACT2
!      INCLUDE 'isrpia_comp.inc'
!C
!      COMPLEX(8) G0(6,4),ZPL,ZMI,AGAMA,SION,H,CH,F1(3),F2(4)
!      COMPLEX(8) MPL, XIJ, YJI
!C
!      G(I,J)= (F1(I)/Z(I) + F2(J)/Z(J+3)) / (Z(I)+Z(J+3)) - H
!C
!C *** SAVE ACTIVITIES IN OLD ARRAY *************************************
!C
!      IF (FRST) THEN            ! Outer loop
!         DO I=7,10
!            GAMOU(I) = GAMA(I)
!         ENDDO
!         GAMOU(4) = GAMA(4)
!         GAMOU(5) = GAMA(5)
!         GAMOU(13) = GAMA(13)
!      ENDIF
!C
!         DO I=7,10              ! Inner loop
!            GAMIN(I) = GAMA(I)
!         ENDDO
!         GAMIN(4) = GAMA(4)
!         GAMIN(5) = GAMA(5)
!         GAMIN(13) = GAMA(13)
!C
!C *** CALCULATE IONIC ACTIVITY OF SOLUTION *****************************
!C
!      IONIC=0.D0
!      MOLAL(2) = ZERO
!      MOLAL(4) = ZERO
!      DO I=1,7
!         IONIC=IONIC + MOLAL(I)*Z(I)*Z(I)
!      ENDDO
!      IONIC = MAX(MIN(0.5D0*IONIC/WATER,100.d0), TINY)
!C
!C *** CALCULATE BINARY ACTIVITY COEFFICIENTS ***************************
!C
!C  G0(1,1)=G11;G0(1,2)=G07;G0(1,3)=G08;G0(1,4)=G10;G0(2,1)=G01;G0(2,2)=G02
!C  G0(2,3)=G12;G0(2,4)=G03;G0(3,1)=G06;G0(3,2)=G04;G0(3,3)=G09;G0(3,4)=G05
!C
!      CALL KMFUL2 (IONIC,TEMP,G0(3,2),G0(3,4),G0(1,2),
!     &             G0(1,3),G0(3,3),G0(1,4))
!C
!C *** CALCULATE MULTICOMPONENT ACTIVITY COEFFICIENTS *******************
!C
!      AGAMA = 0.511D0*(298.D0/TEMP)**1.5D0    ! Debye Huckel const. at T
!      SION  = SQRT(IONIC)
!      H     = AGAMA*SION/(1.D0+SION)
!C
!      DO I=1,3
!         F1(I)=0.D0
!         F2(I)=0.D0
!      ENDDO
!      F2(4)=0.D0
!C
!      DO I=1,3,2
!         ZPL = Z(I)
!         MPL = MOLAL(I)/WATER
!         DO J=2,4
!            ZMI   = Z(J+3)
!            CH    = 0.25D0*(ZPL+ZMI)*(ZPL+ZMI)/IONIC
!            XIJ   = CH*MPL
!            YJI   = CH*MOLAL(J+3)/WATER
!            F1(I) = F1(I) + (YJI*(G0(I,J) + ZPL*ZMI*H))
!            F2(J) = F2(J) + (XIJ*(G0(I,J) + ZPL*ZMI*H))
!         ENDDO
!      ENDDO
!C
!C *** LOG10 OF ACTIVITY COEFFICIENTS ***********************************
!C
!      GAMA(04) = G(3,2)*ZZ(04)                     ! (NH4)2SO4
!      GAMA(05) = G(3,4)*ZZ(05)                     ! NH4NO3
!      GAMA(07) = G(1,2)*ZZ(07)                     ! 2H-SO4
!      GAMA(08) = G(1,3)*ZZ(08)                     ! H-HSO4
!      GAMA(09) = G(3,3)*ZZ(09)                     ! NH4HSO4
!      GAMA(10) = G(1,4)*ZZ(10)                     ! HNO3
!      GAMA(13) = 0.2D0*(3.D0*GAMA(04)+2.D0*GAMA(09))  ! LC ; SCAPE
!C
!C *** CONVERT LOG (GAMA) COEFFICIENTS TO GAMA **************************
!C
!      DO I=7,10
!         GAMA(I)=MAX(-5.0d0, MIN(GAMA(I),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(I)=10.D0**GAMA(I)
!      ENDDO
!C
!      GAMA(4)=MAX(-5.0d0, MIN(GAMA(4),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(4)=10.D0**GAMA(4)
!C
!      GAMA(5)=MAX(-5.0d0, MIN(GAMA(5),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(5)=10.D0**GAMA(5)
!C
!      GAMA(13)=MAX(-5.0d0, MIN(GAMA(13),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(13)=10.D0**GAMA(13)
!C
!C *** SETUP ACTIVITY CALCULATION FLAGS *********************************
!C
!C OUTER CALCULATION LOOP ; ONLY IF FRST=.TRUE.
!C
!      IF (FRST) THEN
!         ERROU = ZERO                    ! CONVERGENCE CRITERION
!         DO I=7,10
!            ERROU=MAX(ERROU, ABS((GAMOU(I)-GAMA(I))/GAMOU(I)))
!         ENDDO
!         ERROU=MAX(ERROU, ABS((GAMOU(4)-GAMA(4))/GAMOU(4)))
!         ERROU=MAX(ERROU, ABS((GAMOU(5)-GAMA(5))/GAMOU(5)))
!         ERROU=MAX(ERROU, ABS((GAMOU(13)-GAMA(13))/GAMOU(13)))
!C
!         CALAOU = ERROU .GE. EPSACT      ! SETUP FLAGS
!         FRST   =.FALSE.
!      ENDIF
!C
!C INNER CALCULATION LOOP ; ALWAYS
!C
!      ERRIN = ZERO                       ! CONVERGENCE CRITERION
!      DO I=7,10
!         ERRIN = MAX (ERRIN, ABS((GAMIN(I)-GAMA(I))/GAMIN(I)))
!      ENDDO
!         ERRIN = MAX (ERRIN, ABS((GAMIN(4)-GAMA(4))/GAMIN(4)))
!         ERRIN = MAX (ERRIN, ABS((GAMIN(5)-GAMA(5))/GAMIN(5)))
!         ERRIN = MAX (ERRIN, ABS((GAMIN(13)-GAMA(13))/GAMIN(13)))
!      CALAIN = ERRIN .GE. EPSACT
!C
!      ICLACT = ICLACT + 1                ! Increment ACTIVITY call counter
!C
!C *** END OF SUBROUTINE ACTIVITY ****************************************
!C
!      RETURN
!      END
!C
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** SUBROUTINE CALCACT1
!C *** CALCULATES MULTI-COMPONENT ACTIVITY COEFFICIENTS FROM BROMLEYS
!C     METHOD FOR AN AMMONIUM-SULFATE AEROSOL SYSTEM.
!C     THE BINARY ACTIVITY COEFFICIENTS ARE CALCULATED BY
!C     KUSIK-MEISNER RELATION (SUBROUTINE KMTAB or SUBROUTINE KMFUL1).
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C
!C *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!C
!C=======================================================================
!C
!      SUBROUTINE CALCACT1
!      INCLUDE 'isrpia_comp.inc'
!C
!      COMPLEX(8) G0(6,4),ZPL,ZMI,AGAMA,SION,H,CH,F1(3),F2(4)
!      COMPLEX(8) MPL, XIJ, YJI
!C
!      G(I,J)= (F1(I)/Z(I) + F2(J)/Z(J+3)) / (Z(I)+Z(J+3)) - H
!C
!C *** SAVE ACTIVITIES IN OLD ARRAY *************************************
!C
!      IF (FRST) THEN            ! Outer loop
!         DO I=7,9
!            GAMOU(I) = GAMA(I)
!         ENDDO
!         GAMOU(4) = GAMA(4)
!         GAMOU(13) = GAMA(13)
!      ENDIF
!C
!         DO I=7,9              ! Inner loop
!            GAMIN(I) = GAMA(I)
!         ENDDO
!         GAMIN(4) = GAMA(4)
!         GAMIN(13) = GAMA(13)
!C
!C *** CALCULATE IONIC ACTIVITY OF SOLUTION *****************************
!C
!      IONIC=0.D0
!      MOLAL(2) = ZERO
!      MOLAL(4) = ZERO
!      MOLAL(7) = ZERO
!      DO I=1,7
!         IONIC=IONIC + MOLAL(I)*Z(I)*Z(I)
!      ENDDO
!      IONIC = MAX(MIN(0.5D0*IONIC/WATER,100.d0), TINY)
!C
!C *** CALCULATE BINARY ACTIVITY COEFFICIENTS ***************************
!C
!C  G0(1,1)=G11;G0(1,2)=G07;G0(1,3)=G08;G0(1,4)=G10;G0(2,1)=G01;G0(2,2)=G02
!C  G0(2,3)=G12;G0(2,4)=G03;G0(3,1)=G06;G0(3,2)=G04;G0(3,3)=G09;G0(3,4)=G05
!C
!      CALL KMFUL1 (IONIC,TEMP,G0(3,2),G0(1,2),
!     &             G0(1,3))
!C
!C *** CALCULATE MULTICOMPONENT ACTIVITY COEFFICIENTS *******************
!C
!      AGAMA = 0.511D0*(298.D0/TEMP)**1.5D0    ! Debye Huckel const. at T
!      SION  = SQRT(IONIC)
!      H     = AGAMA*SION/(1.D0+SION)
!C
!      DO I=1,3
!         F1(I)=0.D0
!         F2(I)=0.D0
!      ENDDO
!      F2(4)=0.D0
!C
!      DO I=1,3,2
!         ZPL = Z(I)
!         MPL = MOLAL(I)/WATER
!         DO J=2,3
!            ZMI   = Z(J+3)
!            CH    = 0.25D0*(ZPL+ZMI)*(ZPL+ZMI)/IONIC
!            XIJ   = CH*MPL
!            YJI   = CH*MOLAL(J+3)/WATER
!            F1(I) = F1(I) + (YJI*(G0(I,J) + ZPL*ZMI*H))
!            F2(J) = F2(J) + (XIJ*(G0(I,J) + ZPL*ZMI*H))
!         ENDDO
!      ENDDO
!C
!C *** LOG10 OF ACTIVITY COEFFICIENTS ***********************************
!C
!      GAMA(04) = G(3,2)*ZZ(04)                     ! (NH4)2SO4
!      GAMA(07) = G(1,2)*ZZ(07)                     ! 2H-SO4
!      GAMA(08) = G(1,3)*ZZ(08)                     ! H-HSO4
!      GAMA(09) = 0.5D0*(GAMA(04)+GAMA(07))           ! NH4HSO4 ; AIM (Wexler & Seinfeld, 1991)
!      GAMA(13) = 0.20D0*(3.D0*GAMA(04)+2.D0*GAMA(09))  ! LC ; SCAPE
!C
!C *** CONVERT LOG (GAMA) COEFFICIENTS TO GAMA **************************
!C
!      DO I=7,9
!         GAMA(I)=MAX(-5.0d0, MIN(GAMA(I),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(I)=10.D0**GAMA(I)
!      ENDDO
!C
!      GAMA(4)=MAX(-5.0d0, MIN(GAMA(4),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(4)=10.D0**GAMA(4)
!C
!      GAMA(13)=MAX(-5.0d0, MIN(GAMA(13),5.0d0) ) ! F77 LIBRARY ROUTINE
!         GAMA(13)=10.D0**GAMA(13)
!C
!C *** SETUP ACTIVITY CALCULATION FLAGS *********************************
!C
!C OUTER CALCULATION LOOP ; ONLY IF FRST=.TRUE.
!C
!      IF (FRST) THEN
!         ERROU = ZERO                    ! CONVERGENCE CRITERION
!         DO I=7,9
!            ERROU=MAX(ERROU, ABS((GAMOU(I)-GAMA(I))/GAMOU(I)))
!         ENDDO
!         ERROU=MAX(ERROU, ABS((GAMOU(4)-GAMA(4))/GAMOU(4)))
!         ERROU=MAX(ERROU, ABS((GAMOU(13)-GAMA(13))/GAMOU(13)))
!C
!         CALAOU = ERROU .GE. EPSACT      ! SETUP FLAGS
!         FRST   =.FALSE.
!      ENDIF
!C
!C INNER CALCULATION LOOP ; ALWAYS
!C
!      ERRIN = ZERO                       ! CONVERGENCE CRITERION
!      DO I=7,9
!         ERRIN = MAX (ERRIN, ABS((GAMIN(I)-GAMA(I))/GAMIN(I)))
!      ENDDO
!         ERRIN = MAX (ERRIN, ABS((GAMIN(4)-GAMA(4))/GAMIN(4)))
!         ERRIN = MAX (ERRIN, ABS((GAMIN(13)-GAMA(13))/GAMIN(13)))
!      CALAIN = ERRIN .GE. EPSACT
!C
!      ICLACT = ICLACT + 1                ! Increment ACTIVITY call counter
!C
!C *** END OF SUBROUTINE ACTIVITY ****************************************
!C
!      RETURN
!      END
!C
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** SUBROUTINE RSTGAM
!C *** RESETS ACTIVITY COEFFICIENT ARRAYS TO DEFAULT VALUE OF 0.1
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C *** WRITTEN BY ATHANASIOS NENES
!C *** UPDATED BY CHRISTOS FOUNTOUKIS
!C
!C=======================================================================
!C
!      SUBROUTINE RSTGAM
!      INCLUDE 'isrpia_comp.inc'
!C
!      DO I=1, NPAIR
!         GAMA(I) = 0.1D0
!      ENDDO
!C
!C *** END OF SUBROUTINE RSTGAM ******************************************
!C
!      RETURN
!      END      
!C
!C=======================================================================
!C
!C *** ISORROPIA CODE II
!C *** SUBROUTINE KMFUL4
!C *** CALCULATES BINARY ACTIVITY COEFFICIENTS BY KUSIK-MEISSNER METHOD
!C     FOR AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM-CALCIUM-POTASSIUM-MAGNESIUM
!C     AEROSOL SYSTEM.
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C
!C *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!C
!C=======================================================================
!C
!      SUBROUTINE KMFUL4 (IONIC,TEMP,G01,G02,G03,G04,G05,G06,G07,G08,G09,
!     &                             G10,G11,G12,G15,G16,G17,G18,G19,G20,
!     &                             G21,G22,G23)
!      IMPLICIT NONE
!      COMPLEX(8) IONIC, TEMP, SION, TI, TC, CF1, CF2
!      COMPLEX(8) G01,G02,G03,G04,G05,G06,G07,G08,G09,
!     &                  G10,G11,G12,G15,G16,G17,G18,G19,G20,G21,G22,G23
!      COMPLEX(8) Q1, Q2, Q3, Q4, Q5, Q6, Q7, Q8, Q10, Q11, 
!     &                 Q15, Q16, Q17, Q19, Q20, Q21, Q22, Q23
!      COMPLEX(8) Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11,Z15,Z16,
!     &                 Z17,Z19,Z20,Z21,Z22,Z23
!      DATA Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11,Z15,Z16,Z17,Z19,Z20,
!     &     Z21,Z22,Z23/1.D0,2.D0,1.D0,2.D0,1.D0,1.D0,2.D0,1.D0,1.D0,
!     &                 1.D0,2.D0,2.D0,2.D0,1.D0,1.D0,4.D0,2.D0,2.D0/
!C
!      SION = SQRT(IONIC)
!C
!C *** Coefficients at 25 oC
!C
!      Q1  = 2.230D0
!      Q2  = -0.19D0
!      Q3  = -0.39D0
!      Q4  = -0.25D0
!      Q5  = -1.15D0
!      Q6  = 0.820D0
!      Q7  = -.100D0
!      Q8  = 8.000D0
!      Q10 = 2.600D0
!      Q11 = 6.000D0
!      Q15 = 0.930D0
!      Q16 = 2.400D0
!      Q17 = -0.25D0
!      Q19 = -2.33D0
!      Q20 = 0.920D0
!      Q21 = 0.150D0
!      Q22 = 2.320D0
!      Q23 = 2.900D0
!C
!      CALL MKBI(Q1 , IONIC, SION, Z01, G01)
!      CALL MKBI(Q2 , IONIC, SION, Z02, G02)
!      CALL MKBI(Q3 , IONIC, SION, Z03, G03)
!      CALL MKBI(Q4 , IONIC, SION, Z04, G04)
!      CALL MKBI(Q5 , IONIC, SION, Z05, G05)
!      CALL MKBI(Q6 , IONIC, SION, Z06, G06)
!      CALL MKBI(Q7 , IONIC, SION, Z07, G07)
!      CALL MKBI(Q8 , IONIC, SION, Z08, G08)
!      CALL MKBI(Q10, IONIC, SION, Z10, G10)
!      CALL MKBI(Q11, IONIC, SION, Z11, G11)
!      CALL MKBI(Q15, IONIC, SION, Z15, G15)
!      CALL MKBI(Q16, IONIC, SION, Z16, G16)
!      CALL MKBI(Q17, IONIC, SION, Z17, G17)
!      CALL MKBI(Q19, IONIC, SION, Z19, G19)
!      CALL MKBI(Q20, IONIC, SION, Z20, G20)
!      CALL MKBI(Q21, IONIC, SION, Z21, G21)
!      CALL MKBI(Q22, IONIC, SION, Z22, G22)
!      CALL MKBI(Q23, IONIC, SION, Z23, G23)
!C
!C *** Correct for T other than 298 K
!C
!      TI  = TEMP-273.D0
!      TC  = TI-25.D0
!      IF (ABS(TC) .GT. 1.D0) THEN
!         CF1 = 1.125D0-0.005D0*TI
!         CF2 = (0.125D0-0.005D0*TI)*
!     &         (0.039D0*IONIC**0.92D0-0.41D0*SION/(1.D0+SION))
!         G01 = CF1*G01 - CF2*Z01
!         G02 = CF1*G02 - CF2*Z02
!         G03 = CF1*G03 - CF2*Z03
!         G04 = CF1*G04 - CF2*Z04
!         G05 = CF1*G05 - CF2*Z05
!         G06 = CF1*G06 - CF2*Z06
!         G07 = CF1*G07 - CF2*Z07
!         G08 = CF1*G08 - CF2*Z08
!         G10 = CF1*G10 - CF2*Z10
!         G11 = CF1*G11 - CF2*Z11
!         G15 = CF1*G15 - CF2*Z15
!         G16 = CF1*G16 - CF2*Z16
!         G17 = CF1*G17 - CF2*Z17
!         G19 = CF1*G19 - CF2*Z19
!         G20 = CF1*G20 - CF2*Z20
!         G21 = CF1*G21 - CF2*Z21
!         G22 = CF1*G22 - CF2*Z22
!         G23 = CF1*G23 - CF2*Z23
!
!      ENDIF
!C
!      G09 = G06 + G08 - G11
!      G12 = G01 + G08 - G11
!      G18 = G08 + G20 - G11
!C
!C *** Return point ; End of subroutine
!C
!      RETURN
!      END
!
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE KMFUL3
! *** CALCULATES BINARY ACTIVITY COEFFICIENTS BY KUSIK-MEISSNER METHOD
!     FOR AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM AEROSOL SYSTEM.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
!
! *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE KMFUL3 (IONIC,TEMP,G01,G02,G03,G04,G05,G06,G07,G08,G09,
     &                  G10,G11,G12)
      IMPLICIT NONE
      COMPLEX(8) IONIC, TEMP, SION, TI, TC, CF1, CF2
      COMPLEX(8) G01,G02,G03,G04,G05,G06,G07,G08,G09,
     &                  G10,G11,G12
      COMPLEX(8) Q1, Q2, Q3, Q4, Q5, Q6, Q7, Q8, Q10, Q11
      COMPLEX(8) Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
      DOUBLE PRECISION ABSIRE
      DATA Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
     &    /1.d0, 2.d0, 1.d0, 2.d0, 1.d0, 1.d0, 2.d0, 1.d0, 1.d0, 1.d0/
!
      SION = SQRT(IONIC)
!
! *** Coefficients at 25 oC
!
      Q1  = 2.230D0
      Q2  = -0.19D0
      Q3  = -0.39D0
      Q4  = -0.25D0
      Q5  = -1.15D0
      Q6  = 0.820D0
      Q7  = -.100D0
      Q8  = 8.000D0
      Q10 = 2.600D0
      Q11 = 6.000D0
!
      CALL MKBI(Q1 , IONIC, SION, Z01, G01)
      CALL MKBI(Q2 , IONIC, SION, Z02, G02)
      CALL MKBI(Q3 , IONIC, SION, Z03, G03)
      CALL MKBI(Q4 , IONIC, SION, Z04, G04)
      CALL MKBI(Q5 , IONIC, SION, Z05, G05)
      CALL MKBI(Q6 , IONIC, SION, Z06, G06)
      CALL MKBI(Q7 , IONIC, SION, Z07, G07)
      CALL MKBI(Q8 , IONIC, SION, Z08, G08)
      CALL MKBI(Q10, IONIC, SION, Z10, G10)
      CALL MKBI(Q11, IONIC, SION, Z11, G11)
!
! *** Correct for T other than 298 K
!
      TI  = TEMP-273.D0
      TC  = TI-25.D0
      IF (ABSIRE(TC) .GT. 1.D0) THEN
         CF1 = 1.125D0-0.005D0*TI
         CF2 = (0.125D0-0.005D0*TI)*(0.039D0*IONIC**0.92D0-
     &         0.41D0*SION/(1.D0+SION))
         G01 = CF1*G01 - CF2*Z01
         G02 = CF1*G02 - CF2*Z02
         G03 = CF1*G03 - CF2*Z03
         G04 = CF1*G04 - CF2*Z04
         G05 = CF1*G05 - CF2*Z05
         G06 = CF1*G06 - CF2*Z06
         G07 = CF1*G07 - CF2*Z07
         G08 = CF1*G08 - CF2*Z08
         G10 = CF1*G10 - CF2*Z10
         G11 = CF1*G11 - CF2*Z11
      ENDIF
!
      G09 = G06 + G08 - G11
      G12 = G01 + G08 - G11
!
! *** Return point ; End of subroutine
!
      RETURN
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE KMFUL2
! *** CALCULATES BINARY ACTIVITY COEFFICIENTS BY KUSIK-MEISSNER METHOD
!     FOR AN AMMONIUM-SULFATE-NITRATE AEROSOL SYSTEM.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
!
! *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!
!=======================================================================
!
!      SUBROUTINE KMFUL2 (IONIC,TEMP,G04,G05,G07,G08,G09,G10)
!      IMPLICIT NONE
!      COMPLEX(8) IONIC, TEMP, SION, TI, TC, CF1, CF2
!      COMPLEX(8) G01,G02,G03,G04,G05,G06,G07,G08,G09,
!     &                  G10,G11,G12
!      COMPLEX(8) Q4, Q5, Q7, Q8, Q10
!      COMPLEX(8) Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
!      DATA Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
!     &    /1.d0, 2.d0, 1.d0, 2.d0, 1.d0, 1.d0, 2.d0, 1.d0, 1.d0, 1.d0/
!C
!      SION = SQRT(IONIC)
!C
!C *** Coefficients at 25 oC
!C
!      Q4  = -0.25D0
!      Q5  = -1.15D0
!      Q7  = -.100D0
!      Q8  = 8.000D0
!      Q10 = 2.600D0
!C
!      CALL MKBI(Q4 , IONIC, SION, Z04, G04)
!      CALL MKBI(Q5 , IONIC, SION, Z05, G05)
!      CALL MKBI(Q7 , IONIC, SION, Z07, G07)
!      CALL MKBI(Q8 , IONIC, SION, Z08, G08)
!      CALL MKBI(Q10, IONIC, SION, Z10, G10)
!C
!C *** Correct for T other than 298 K
!C
!      TI  = TEMP-273.D0
!      TC  = TI-25.D0
!      IF (ABSIRE(TC) .GT. 1.D0) THEN
!         CF1 = 1.125D0-0.005D0*TI
!         CF2 = (0.125D0-0.005D0*TI)*(0.039D0*IONIC**0.92D0-
!     &         0.41D0*SION/(1.D0+SION))
!         G04 = CF1*G04 - CF2*Z04
!         G05 = CF1*G05 - CF2*Z05
!         G07 = CF1*G07 - CF2*Z07
!         G08 = CF1*G08 - CF2*Z08
!         G10 = CF1*G10 - CF2*Z10
!      ENDIF
!C
!      G09 = G05 + G08 - G10
!C
!C *** Return point ; End of subroutine
!C
!      RETURN
!      END
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** SUBROUTINE KMFUL1
!C *** CALCULATES BINARY ACTIVITY COEFFICIENTS BY KUSIK-MEISSNER METHOD
!C     FOR AN AMMONIUM-SULFATE AEROSOL SYSTEM.
!C
!C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
!C *** GEORGIA INSTITUTE OF TECHNOLOGY
!C
!C *** WRITTEN BY CHRISTOS FOUNTOUKIS & ATHANASIOS NENES
!C
!C=======================================================================
!C
!      SUBROUTINE KMFUL1 (IONIC,TEMP,G04,G07,G08)
!      IMPLICIT NONE
!      COMPLEX(8) IONIC, TEMP, SION, TI, TC, CF1, CF2
!      COMPLEX(8) G01,G02,G03,G04,G05,G06,G07,G08,G09,
!     &                  G10,G11,G12
!      COMPLEX(8) Q4, Q7, Q8
!      COMPLEX(8) Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
!      DATA Z01,Z02,Z03,Z04,Z05,Z06,Z07,Z08,Z10,Z11
!     &    /1.d0, 2.d0, 1.d0, 2.d0, 1.d0, 1.d0, 2.d0, 1.d0, 1.d0, 1.d0/
!C
!      SION = SQRT(IONIC)
!C
!C *** Coefficients at 25 oC
!C
!      Q4  = -0.25D0
!      Q7  = -.100D0
!      Q8  = 8.000D0
!C
!      CALL MKBI(Q4 , IONIC, SION, Z04, G04)
!      CALL MKBI(Q7 , IONIC, SION, Z07, G07)
!      CALL MKBI(Q8 , IONIC, SION, Z08, G08)
!C
!C *** Correct for T other than 298 K
!C
!      TI  = TEMP-273.D0
!      TC  = TI-25.D0
!      IF (ABSIRE(TC) .GT. 1.D0) THEN
!         CF1 = 1.125D0-0.005D0*TI
!         CF2 = (0.125D0-0.005D0*TI)*(0.039D0*IONIC**0.92D0-
!     &         0.41D0*SION/(1.D0+SION))
!         G04 = CF1*G04 - CF2*Z04
!         G07 = CF1*G07 - CF2*Z07
!         G08 = CF1*G08 - CF2*Z08
!      ENDIF
!C
!C *** Return point ; End of subroutine
!C
!      RETURN
!      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE MKBI
! *** CALCULATES BINARY ACTIVITY COEFFICIENTS BY KUSIK-MEISSNER METHOD. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE MKBI(Q,IONIC,SION,ZIP,BI)
!
      IMPLICIT NONE
      COMPLEX(8) Q, IONIC, SION, ZIP, BI
      COMPLEX(8) B, C, XX
      COMPLEX(8) LOG10COMP
!
      B=.75D0-.065D0*Q
!      C= 1.0
!      IF (IONIC.LT.6.0) C=1.+.055*Q*EXP(-.023*IONIC*IONIC*IONIC)
      C=1.+.055D0*Q*EXP(-.023D0*IONIC*IONIC*IONIC)
      XX=-0.5107D0*SION/(1.D0+C*SION)
      BI=(1.D0+B*(1.D0+.1D0*IONIC)**Q-B)
      BI=ZIP*LOG10COMP(BI) + ZIP*XX
!
      RETURN
      END
!

      FUNCTION LOG10COMP(Z) RESULT(R)
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: z
      COMPLEX(8)             :: r
      REAL(8)                :: x,y

      x = real(z);
      y = aimag(z);

      ! The log(10) at the end is to change the base
      ! Calculations of this match my TI-83 and Matlab
      r = cmplx(0.5*log10(x**2 + y**2), atan(y/x)/log(10.0))

      RETURN
      ENDFUNCTION LOG10COMP

!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION MAXCOMP
! *** RETURNS THE REAL AND IMAGINARY PARTS OF THE COMPLEX VARIABLE INPUTS 
! *** FOR WHICH THE REAL PART OF THE ARGUMENTS ARE GREATEST. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION MAXCOMP(INP1, INP2)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1, INP2
!
      IF (REAL(INP2) .GT. REAL(INP1)) THEN
         MAXCOMP = INP2
      ELSE 
         MAXCOMP = INP1
      ENDIF
!      
      END FUNCTION MAXCOMP

!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION MAXCOMP
! *** RETURNS THE REAL AND IMAGINARY PARTS OF THE REAL AND COMPLEX INPUT 
! *** VARIABLES FOR WHICH THE REAL PART OF THE ARGUMENTS ARE GREATEST. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION MAXCR(INP1, INP2)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1
      DOUBLE PRECISION, INTENT(IN) :: INP2
!
      IF (INP2 .GT. REAL(INP1)) THEN
         MAXCR = INP2
      ELSE 
         MAXCR = INP1
      ENDIF
!      
      END FUNCTION MAXCR

!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION MINCOMP
! *** RETURNS THE REAL AND IMAGINARY PARTS OF THE REAL AND COMPLEX INPUT 
! *** VARIABLES FOR WHICH THE REAL PART OF THE ARGUMENTS IS LEAST. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION MINCR(INP1, INP2)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1
      DOUBLE PRECISION, INTENT(IN) :: INP2
!
      IF (INP2 .LT. REAL(INP1)) THEN
         MINCR = INP2
      ELSE
         MINCR = INP1
      ENDIF
!      
      END FUNCTION MINCR


!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION MINRC
! *** RETURNS THE REAL AND IMAGINARY PARTS OF THE COMPLEX VARIABLE INPUTS 
! *** FOR WHICH THE REAL PART OF THE ARGUMENTS IS LEAST. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION MINCOMP(INP1, INP2)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1, INP2
!
      IF (REAL(INP2) .LT. REAL(INP1)) THEN
         MINCOMP = INP2
      ELSE 
         MINCOMP = INP1
      ENDIF
!      
      END FUNCTION MINCOMP


!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION ABSCOMP
! *** RETURNS THE ABSOLUTE VALUE OF THE REAL AND IMAGINARY PARTS OF THE 
! *** COMPLEX VARIABLE INPUT BASED ON THE SIGN OF THE REAL PART OF THE INPUT. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      COMPLEX(8) FUNCTION ABSCOMP(INP1)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1
      DOUBLE PRECISION ABSCOMPIM, ABSCOMPRE
!
      IF (REAL(INP1) .LT. 0.D0) THEN
         ABSCOMPRE = -1.D0*REAL(INP1)
      ELSE 
         ABSCOMPRE = REAL(INP1)
      ENDIF
      IF (AIMAG(INP1) .LT. 0.D0) THEN
         ABSCOMPIM = -1.D0*AIMAG(INP1)
      ELSE 
         ABSCOMPIM = AIMAG(INP1)
      ENDIF
!      
      ABSCOMP = CMPLX(ABSCOMPRE,ABSCOMPIM,8)
      END FUNCTION ABSCOMP


!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION ABSIRE
! *** RETURNS THE ABSOLUTE VALUE OF THE REAL PART OF THE 
! *** COMPLEX VARIABLE INPUT BASED ON THE SIGN OF THE REAL PART OF THE INPUT. 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
! *** UPDATED BY SHANNON CAPPS
!
!=======================================================================
!
      DOUBLE PRECISION FUNCTION ABSIRE(INP1)
!
      IMPLICIT NONE
      COMPLEX(8), INTENT(IN) :: INP1
!
      IF (REAL(INP1) .LT. 0.D0) THEN
         ABSIRE = -1.D0*REAL(INP1)
      ELSE 
         ABSIRE = REAL(INP1)
      ENDIF
!      
      END FUNCTION ABSIRE


!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE CHRBLN
!C  Purpose        : Position of last non-blank character in a string
!C  Author         : Athanasios Nenes
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  STR        is the CHARACTER variable containing the string examined
!C  IBLK       is a INTEGER variable containing the position of last non
!C             blank character. If string is all spaces (ie '   '), then
!C             the value returned is 1.
!C
!C  EXAMPLE:
!C             STR = 'TEST1.DAT     '
!C             CALL CHRBLN (STR, IBLK)
!C
!C  after execution of this code segment, "IBLK" has the value "9", which
!C  is the position of the last non-blank character of "STR".
!C
!C***********************************************************************
!C
      SUBROUTINE CHRBLN (STR, IBLK)
!C
!C***********************************************************************
      CHARACTER*(*) STR
!
      IBLK = 1                       ! Substring pointer (default=1)
      ILEN = LEN(STR)                ! Length of string
      DO 10 i=ILEN,1,-1
         IF (STR(i:i).NE.' ' .AND. STR(i:i).NE.CHAR(0)) THEN
            IBLK = i
            RETURN
         ENDIF
10    CONTINUE
      RETURN
!
      END


!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE SHFTRGHT
!C  Purpose        : RIGHT-JUSTIFICATION FUNCTION ON A STRING
!C  Author         : Athanasios Nenes
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  STRING     is the CHARACTER variable with the string to be justified
!C
!C  EXAMPLE:
!C             STRING    = 'AAAA    '
!C             CALL SHFTRGHT (STRING)
!C          
!C  after execution of this code segment, STRING contains the value
!C  '    AAAA'.
!C
!C*************************************************************************
!C
      SUBROUTINE SHFTRGHT (CHR)
!C
!C***********************************************************************
      CHARACTER CHR*(*)
!
      I1  = LEN(CHR)             ! Total length of string
      CALL CHRBLN(CHR,I2)        ! Position of last non-blank character
      IF (I2.EQ.I1) RETURN
!
      DO 10 I=I2,1,-1            ! Shift characters
         CHR(I1+I-I2:I1+I-I2) = CHR(I:I)
         CHR(I:I) = ' '
10    CONTINUE
      RETURN
!
      END




!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE RPLSTR
!C  Purpose        : REPLACE CHARACTERS OCCURING IN A STRING
!C  Author         : Athanasios Nenes
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  STRING     is the CHARACTER variable with the string to be edited
!C  OLD        is the old character which is to be replaced
!C  NEW        is the new character which OLD is to be replaced with
!C  IERR       is 0 if everything went well, is 1 if 'NEW' contains 'OLD'.
!C             In this case, this is invalid, and no change is done.
!C
!C  EXAMPLE:
!C             STRING    = 'AAAA'
!C             OLD       = 'A'
!C             NEW       = 'B' 
!C             CALL RPLSTR (STRING, OLD, NEW)
!C          
!C  after execution of this code segment, STRING contains the value
!C  'BBBB'.
!C
!C*************************************************************************
!C
      SUBROUTINE RPLSTR (STRING, OLD, NEW, IERR)
!C
!C***********************************************************************
      CHARACTER STRING*(*), OLD*(*), NEW*(*)
!
! *** INITIALIZE ********************************************************
!
      ILO = LEN(OLD)
!
! *** CHECK AND SEE IF 'NEW' CONTAINS 'OLD', WHICH CANNOT ***************
!      
      IP = INDEX(NEW,OLD)
      IF (IP.NE.0) THEN
         IERR = 1
         RETURN
      ELSE
         IERR = 0
      ENDIF
!
! *** PROCEED WITH REPLACING *******************************************
!      
10    IP = INDEX(STRING,OLD)      ! SEE IF 'OLD' EXISTS IN 'STRING'
      IF (IP.EQ.0) RETURN         ! 'OLD' DOES NOT EXIST ; RETURN
      STRING(IP:IP+ILO-1) = NEW   ! REPLACE SUBSTRING 'OLD' WITH 'NEW'
      GOTO 10                     ! GO FOR NEW OCCURANCE OF 'OLD'
!
      END
        

!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE INPTD
!C  Purpose        : Prompts user for a value (DOUBLE). A default value
!C                   is provided, so if user presses <Enter>, the default
!C                   is used. 
!C  Author         : Athanasios Nenes
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  VAR        is the COMPLEX(8) variable which value is to be saved 
!C  DEF        is a COMPLEX(8) variable, with the default value of VAR.        
!C  PROMPT     is a CHARACTER varible containing the prompt string.     
!C  PRFMT      is a CHARACTER variable containing the FORMAT specifier
!C             for the default value DEF.
!C  IERR       is an INTEGER error flag, and has the values:
!C             0 - No error detected.
!C             1 - Invalid FORMAT and/or Invalid default value.
!C             2 - Bad value specified by user
!C
!C  EXAMPLE:
!C             CALL INPTD (VAR, 1.0D0, 'Give value for A ', '*', Ierr)
!C          
!C  after execution of this code segment, the user is prompted for the
!C  value of variable VAR. If <Enter> is pressed (ie no value is specified)
!C  then 1.0 is assigned to VAR. The default value is displayed in free-
!C  format. The error status is specified by variable Ierr
!C
!C***********************************************************************
!C
      SUBROUTINE INPTD (VAR, DEF, PROMPT, PRFMT, IERR)
!C
!C***********************************************************************
      CHARACTER PROMPT*(*), PRFMT*(*), BUFFER*128
      DOUBLE PRECISION DEF, VAR
      INTEGER IERR
!
      IERR = 0
!
! *** WRITE DEFAULT VALUE TO WORK BUFFER *******************************
!
      WRITE (BUFFER, FMT=PRFMT, ERR=10) DEF
      CALL CHRBLN (BUFFER, IEND)
!
! *** PROMPT USER FOR INPUT AND READ IT ********************************
!
      WRITE (*,*) PROMPT,' [',BUFFER(1:IEND),']: '
      READ  (*, '(A)', ERR=20, END=20) BUFFER
      CALL CHRBLN (BUFFER,IEND)
!
! *** READ DATA OR SET DEFAULT ? ****************************************
!
      IF (IEND.EQ.1 .AND. BUFFER(1:1).EQ.' ') THEN
         VAR = DEF
      ELSE
         READ (BUFFER, *, ERR=20, END=20) VAR
      ENDIF
!
! *** RETURN POINT ******************************************************
!
30    RETURN
!
! *** ERROR HANDLER *****************************************************
!
10    IERR = 1       ! Bad FORMAT and/or bad default value
      GOTO 30
!
20    IERR = 2       ! Bad number given by user
      GOTO 30
!
      END


!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE Pushend 
!C  Purpose        : Positions the pointer of a sequential file at its end
!C                   Simulates the ACCESS='APPEND' clause of a F77L OPEN
!C                   statement with Standard Fortran commands.
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  Iunit      is a INTEGER variable, the file unit which the file is 
!C             connected to.
!C
!C  EXAMPLE:
!C             CALL PUSHEND (10)
!C          
!C  after execution of this code segment, the pointer of unit 10 is 
!C  pushed to its end.
!C
!C***********************************************************************
!C
      SUBROUTINE Pushend (Iunit)
!C
!C***********************************************************************
!
      LOGICAL OPNED
!
! *** INQUIRE IF Iunit CONNECTED TO FILE ********************************
!
      INQUIRE (UNIT=Iunit, OPENED=OPNED)
      IF (.NOT.OPNED) GOTO 25
!
! *** Iunit CONNECTED, PUSH POINTER TO END ******************************
!
10    READ (Iunit,'()', ERR=20, END=20)
      GOTO 10
!
! *** RETURN POINT ******************************************************
!
20    BACKSPACE (Iunit)
25    RETURN
      END



!C*************************************************************************
!C
!C  TOOLBOX LIBRARY v.1.0 (May 1995)
!C
!C  Program unit   : SUBROUTINE APPENDEXT
!C  Purpose        : Fix extension in file name string
!C
!C  ======================= ARGUMENTS / USAGE =============================
!C
!C  Filename   is the CHARACTER variable with the file name
!C  Defext     is the CHARACTER variable with extension (including '.',
!C             ex. '.DAT')
!C  Overwrite  is a LOGICAL value, .TRUE. overwrites any existing extension
!C             in "Filename" with "Defext", .FALSE. puts "Defext" only if 
!C             there is no extension in "Filename".
!C
!C  EXAMPLE:
!C             FILENAME1 = 'TEST.DAT'
!C             FILENAME2 = 'TEST.DAT'
!C             CALL APPENDEXT (FILENAME1, '.TXT', .FALSE.)
!C             CALL APPENDEXT (FILENAME2, '.TXT', .TRUE. )
!C          
!C  after execution of this code segment, "FILENAME1" has the value 
!C  'TEST.DAT', while "FILENAME2" has the value 'TEST.TXT'
!C
!C***********************************************************************
!C
      SUBROUTINE Appendext (Filename, Defext, Overwrite)
!C
!C***********************************************************************
      CHARACTER*(*) Filename, Defext
      LOGICAL       Overwrite
!
      CALL CHRBLN (Filename, Iend)
      IF (Filename(1:1).EQ.' ' .AND. Iend.EQ.1) RETURN  ! Filename empty
      Idot = INDEX (Filename, '.')                      ! Append extension ?
      IF (Idot.EQ.0) Filename = Filename(1:Iend)//Defext
      IF (Overwrite .AND. Idot.NE.0)
     &              Filename = Filename(:Idot-1)//Defext
      RETURN
      END



!	  SUBROUTINE TEST_QTCRT(degree,a,z)
!	  !-----------------------------------------------------------------------
!      !     Test program written to be compatible with ELF90 by
!      !        Alan Miller
!      !        amiller @ bigpond.net.au
!      !     WWW-page: http://users.bigpond.net.au/amiller
!      !     Latest revision - 27 February 1997
!      !-----------------------------------------------------------------------
!      USE constants_NSWC
!      IMPLICIT NONE
!      
!      INTEGER      :: degree, i
!      REAL (dp)    :: a(0:4)
!      COMPLEX (dp) :: z(4)
!      
!      INTERFACE
!        SUBROUTINE qdcrt (a, z)
!            USE constants_NSWC
!            IMPLICIT NONE
!            REAL (dp), INTENT(IN)     :: a(:)
!            COMPLEX (dp), INTENT(OUT) :: z(:)
!        END SUBROUTINE qdcrt
!      
!        SUBROUTINE cbcrt (a, z)
!            USE constants_NSWC
!            IMPLICIT NONE
!            REAL (dp), INTENT(IN)     :: a(:)
!            COMPLEX (dp), INTENT(OUT) :: z(:)
!        END SUBROUTINE cbcrt
!      
!        SUBROUTINE qtcrt (a, z)
!            USE constants_NSWC
!            IMPLICIT NONE
!            REAL (dp), INTENT(IN)     :: a(:)
!            COMPLEX (dp), INTENT(OUT) :: z(:)
!        END SUBROUTINE qtcrt
!      END INTERFACE
!      
!      WRITE(*, *)  'Solve quadratic, cubic, quartic eq. w/REAL coeffs'
!      WRITE(*, *)
!      
!C      DO
!        WRITE(*, *)'Enter 2, 3, 4 for quadratic, cubic or quartic eqn.:'
!C        READ(*, *) degree
!        SELECT CASE (degree)
!            CASE (2)
!              WRITE(*, *)'Enter a(0), a(1) then a(2): '
!              WRITE(*, *) a(0), a(1), a(2)
!              CALL qdcrt(a, z)
!              WRITE(*, '(a, 2(/2g20.12))') ' Rts: REAL PART  IMAG PART',
!     &                 (DBLE(z(i)), AIMAG(z(i)), i=1,2)
!            CASE (3)
!              WRITE(*, *)'Enter a(0), a(1), a(2) then a(3): '
!              WRITE(*, *) a(0), a(1), a(2), a(3)
!              CALL cbcrt(a, z)
!              WRITE(*, '(a, 3(/2g20.12))') ' Rts: REAL PART  IMAG PART',  
!     &              (DBLE(z(i)), AIMAG(z(i)), i=1,3)
!            CASE (4)
!              WRITE(*, *)'Enter a(0), a(1), a(2), a(3) then a(4): '
!              WRITE(*, *) a(0), a(1), a(2), a(3), a(4)
!              CALL qtcrt(a, z)
!              WRITE(*, '(a, 4(/2g20.12))') ' Rts: REAL PART  IMAG PART',  
!     &              (DBLE(z(i)), AIMAG(z(i)), i=1,4)
!            CASE DEFAULT
!              WRITE(*, *)'*** Try again! ***'
!              WRITE(*, *)'Use Ctrl-C to exit the program'
!        END SELECT
!C      END DO
!      
!      RETURN
!      END SUBROUTINE TEST_QTCRT
      

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE POLY3
! *** FINDS THE REAL ROOTS OF THE THIRD ORDER ALGEBRAIC EQUATION:
!     X**3 + A1*X**2 + A2*X + A3 = 0.0
!     THE EQUATION IS SOLVED ANALYTICALLY.
!
!     PARAMETERS A1, A2, A3 ARE SPECIFIED BY THE USER. THE MINIMUM
!     NONEGATIVE ROOT IS RETURNED IN VARIABLE 'ROOT'. IF NO ROOT IS 
!     FOUND (WHICH IS GREATER THAN ZERO), ROOT HAS THE VALUE 1D30.
!     AND THE FLAG ISLV HAS A VALUE GREATER THAN ZERO.
!
!     SOLUTION FORMULA IS FOUND IN PAGE 32 OF:
!     MATHEMATICAL HANDBOOK OF FORMULAS AND TABLES
!     SCHAUM'S OUTLINE SERIES
!     MURRAY SPIEGER, McGRAW-HILL, NEW YORK, 1968
!     (GREEK TRANSLATION: BY SOTIRIOS PERSIDES, ESPI, ATHENS, 1976)
!
!     A SPECIAL CASE IS CONSIDERED SEPERATELY ; WHEN A3 = 0, THEN
!     ONE ROOT IS X=0.0, AND THE OTHER TWO FROM THE SOLUTION OF THE
!     QUADRATIC EQUATION X**2 + A1*X + A2 = 0.0
!     THIS SPECIAL CASE IS CONSIDERED BECAUSE THE ANALYTICAL FORMULA 
!     DOES NOT YIELD ACCURATE RESULTS (DUE TO NUMERICAL ROUNDOFF ERRORS)
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE POLY3 (A1, A2, A3, ROOT, ISLV)
!
      IMPLICIT DOUBLE PRECISION (A-H, O-Z)
      DOUBLE PRECISION EPS, PI, THET2, ZERO, THET1, EXPON
      DOUBLE PRECISION ARGIM, ARGRE, THETRE, THETIM, SSIG, TSIG
      PARAMETER (EXPON=1.D0/3.D0,     ZERO=0.D0, THET1=120.D0/180.D0, 
     &           THET2=240.D0/180.D0, 
     &           PI=3.141592653589793238462643383279502884197, 
     &           EPS=1.D-50)
      DOUBLE PRECISION X(3), ROOTIM, ROOTRE
      COMPLEX(8) A1, A2, A3, ROOT
!
! *** Complex variable method ******************************************
!
!      COMPLEX(8) MAXCOMP, MAXCR
!      COMPLEX(8) MINCOMP, MINCR
!      COMPLEX(8) ABSCOMP
!      DOUBLE PRECISION ABSIRE
!
      A1RE = REAL(A1)
      A2RE = REAL(A2)
      A3RE = REAL(A3)
      A1IM = AIMAG(A1)
      A2IM = AIMAG(A2)
      A3IM = AIMAG(A3)
!
! *** SPECIAL CASE : QUADRATIC*X EQUATION *****************************
!
!      WRITE(*,*) 'A1-3',A1, A2, A3
      IF (ABS(A3RE).LE.EPS) THEN 
         ISLV = 1
         IX   = 1
         X(1) = ZERO
         D    = A1RE*A1RE-4.D0*A2RE
         IF (D.GE.ZERO) THEN
            IX   = 3
            SQD  = SQRT(D)
            X(2) = 0.5D0*(-A1RE+SQD)
            X(3) = 0.5D0*(-A1RE-SQD)
         ELSE
!               WRITE(*,*) 'No solution being determined'
            PAUSE
         ENDIF
      ELSE
!
! *** NORMAL CASE : CUBIC EQUATION ************************************
!
! DEFINE PARAMETERS Q, U, S, T, D 
!
         ISLV= 1
         Q   = (3.D0*A2RE - A1RE*A1RE)/9.D0
         U   = (9.D0*A1RE*A2RE - 27.D0*A3RE - 2.D0*A1RE*A1RE*A1RE)/54.D0
         D   = Q*Q*Q + U*U
!
! *** CALCULATE ROOTS *************************************************
!
!  D < 0, THREE REAL ROOTS
!
!         WRITE(*,*) 'D',D,'Q',Q,'U',U
         IF (D.LT.-EPS) THEN        ! D < -EPS  : D < ZERO
            IX   = 3
            THET = EXPON*ACOS(U/SQRT(-Q*Q*Q))
!            Z    = (U/SQRT(-Q*Q*Q))
!            THET = EXPON*(PI/2 -(Z + 0.5d0*(Z**3/3.d0) + (3.d0/8.d0*
!     +             (Z**5.d0/5.d0)) + (15.d0/48.d0)*(Z**7.d0/7.d0)))
!            THET = EXPON*(CMPLX(0,-1,8)*LOG(Z+(Z**2.d0-1.d0)**0.5d0))
!            ARG  = Z/(SQRT(1.d0-Z**2.d0))
!            TNACOS = 0.5d0*PI - ATAN(ARG)
!            WRITE(*,*) 'APACOS ', APACOS
!            THET = EXPON*TNACOS
            COEF = 2.D0*SQRT(-Q)
            X(1) = COEF*COS(THET)            - EXPON*A1RE
            X(2) = COEF*COS(THET + THET1*PI) - EXPON*A1RE
            X(3) = COEF*COS(THET + THET2*PI) - EXPON*A1RE
!C
!C *** Alternate analytical solution for using complex variables
!C
!C            a = A2 - (A1**2.d0)/3.d0
!C            b = A3 - (A1*A2)/3.d0 + (2.d0*A1**3.d0)/27.d0
!CC            
!C            A = (-0.5d0*b + ((b**2.d0/4.d0) + (a**3.d0/27.d0))**.5d0)
!C     +           **(1.d0/3.d0)
!C            B = (-0.5d0*b - ((b**2.d0/4.d0) + (a**3.d0/27.d0))**.5d0)
!C     +           **(1.d0/3.d0)
!C            u1 = A + B
!C            u2 = -0.5d0*(A+B) + (-0.75**0.5d0*(A-B))
!C            u3 = -0.5d0*(A+B) - (-0.75**0.5d0*(A-B))
!C            x(1) = u1 - A1/3.d0
!C            x(2) = u2 - A1/3.d0
!C            x(3) = u3 - A1/3.d0          
!C
!C *** Alternate analytical solution for using complex variables
!C
!             
!C            WRITE(*,*) 'D ', D
!C            WRITE(*,*) 'A1', A1, 'A2',A2,'A3',A3
!C            WRITE(*,*) 'X ', X
!C            PAUSE
!C
!C  D = 0, THREE REAL (ONE DOUBLE) ROOTS
!C
         ELSE IF (D.LE.EPS) THEN    ! -EPS <= D <= EPS  : D = ZERO
            IX   = 2
            SSIG = SIGN (1.D0, U)
            S    = SSIG*(ABS(U))**EXPON
            X(1) = 2.D0*S  - EXPON*A1RE
            X(2) =     -S  - EXPON*A1RE
!C
!C  D > 0, ONE REAL ROOT
!C
         ELSE                       ! D > EPS  : D > ZERO
!            IX   = 3
            IX   = 1
!            Z    = (U/SQRT(-Q*Q*Q))
!            ARG  = Z/(SQRT(1.d0-Z**2.d0))
!            TNACOS = 0.5d0*PI - ATAN(ARG)
!            WRITE(*,*) 'APACOS ', APACOS
!            THET = EXPON*TNACOS
!            COEF = 2.D0*SQRT(-Q)
!            X(1) = COEF*COS(THET)            - EXPON*A1
!            X(2) = COEF*COS(THET + THET1*PI) - EXPON*A1
!            X(3) = COEF*COS(THET + THET2*PI) - EXPON*A1
!
            SQD  = SQRT(D)
            SSIG = SIGN (1.D0, (U+SQD))       ! TRANSFER SIGN TO SSIG
            TSIG = SIGN (1.D0, (U-SQD))
            S    = SSIG*(ABS(U+SQD))**EXPON ! EXPONENTIATE ABS() 
            T    = TSIG*(ABS(U-SQD))**EXPON
            X(1) = S + T - EXPON*A1RE
         ENDIF
!
! *** Alternate analytical solution
!
!      IX = 3
!      S = (U + (D)**0.5d0)**(1.d0/3.d0)
!      T = (U - (D)**0.5d0)**(1.d0/3.d0)
!      Ssqrt = (U + SQRT(D))**(1.d0/3.d0)
!      Tsqrt = (U - SQRT(D))**(1.d0/3.d0)
!      X(1) = S + T - A1/3.d0
!      X(2) = 0.d0
!      X(3) = 0.d0
!      WRITE(*,*) 'S ',S
!      WRITE(*,*) 'Ssqrt',Ssqrt
!      WRITE(*,*) 'T ',T
!      WRITE(*,*) 'Tsqrt ',Tsqrt
!      WRITE(*,*) 'U',U
!      WRITE(*,*) 'D',D
!      WRITE(*,*) 'sqrt(D)',sqrt(D)
!      WRITE(*,*) 'Test root',X(1)
      ENDIF
!
! *** SELECT APPROPRIATE ROOT *****************************************
!
      ROOTRE = 1.D30
      DO I=1,IX
         IF (X(I).GT.ZERO) THEN
            ROOTRE = MIN(ROOTRE, X(I))
            ISLV = 0
         ENDIF
      ENDDO
!
! *** PROPAGATE SENSITIVITY TO IMAGINARY PART **************************
!
      ROOTIM = (-ROOTRE**2.D0*A1IM - ROOTRE*A2IM - A3IM)/(
     &         3.D0*ROOTRE**2.D0 + 2.D0*A1RE*ROOTRE + A2RE)
      ROOT = CMPLX(ROOTRE,ROOTIM)
!      
!      IF (ABS(1.d5*ROOTIM) .GT. ROOTRE) THEN
!         WRITE(*,*) 'Root',ROOT
!         WRITE(*,*) 'Numer',-ROOTRE**2.D0*A1IM - ROOTRE*A2IM - A3IM
!         WRITE(*,*) 'Denom',3.D0*ROOTRE**2.D0 + 2.D0*A1RE*ROOTRE + A2RE
!         PAUSE
!      ENDIF
!
! *** END OF SUBROUTINE POLY3 *****************************************
!
      RETURN
      END




!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE POLY3B
! *** FINDS A REAL ROOT OF THE THIRD ORDER ALGEBRAIC EQUATION:
!     X**3 + A1*X**2 + A2*X + A3 = 0.0
!     THE EQUATION IS SOLVED NUMERICALLY (BISECTION).
!
!     PARAMETERS A1, A2, A3 ARE SPECIFIED BY THE USER. THE MINIMUM
!     NONEGATIVE ROOT IS RETURNED IN VARIABLE 'ROOT'. IF NO ROOT IS 
!     FOUND (WHICH IS GREATER THAN ZERO), ROOT HAS THE VALUE 1D30.
!     AND THE FLAG ISLV HAS A VALUE GREATER THAN ZERO.
!
!     RTLW, RTHI DEFINE THE INTERVAL WHICH THE ROOT IS LOOKED FOR.
!
!=======================================================================
!
      SUBROUTINE POLY3B (A1, A2, A3, RTLW, RTHI, ROOT, ISLV)
!
      IMPLICIT COMPLEX(8) (A-H, O-Z)
      INTEGER ISLV, NDIV, MAXIT
      DOUBLE PRECISION ZERO, EPS
      PARAMETER (ZERO=0.D0, EPS=1D-40, MAXIT=100, NDIV=5)
      COMPLEX(8)  X, A1, A2, A3, RTLW, RTHI, ROOT
      CHARACTER ERRINF*40
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
      FUNC(X) = X**3.d0 + A1*X**2.0 + A2*X + A3
!
! *** INITIAL VALUES FOR BISECTION *************************************
!
      X1   = RTLW
      Y1   = FUNC(X1)
!      WRITE(*,*) 'A1-3',A1,A2,A3
!      WRITE(*,*) 'X1 ', X1, ' Y1 ',Y1
      IF (ABSIRE(Y1).LE.EPS) THEN     ! Is low a root?
         ROOT = RTLW
         GOTO 50
      ENDIF
!
! *** ROOT TRACKING ; FOR THE RANGE OF HI AND LO ***********************
!
      DX = (RTHI-RTLW)/FLOAT(NDIV)
      DO 10 I=1,NDIV
         X2 = X1+DX
         Y2 = FUNC (X2)
!         WRITE(*,*) 'X2 ', X2, ' Y2 ',Y2
         IF (SIGN(1.d0,REAL(Y1))*SIGN(1.d0,REAL(Y2)) .LT. ZERO) GOTO 20 ! (Y1*Y2.LT.ZERO)
         X1 = X2
         Y1 = Y2
10    CONTINUE
!
! *** NO SUBDIVISION WITH SOLUTION FOUND 
!
      IF (ABSIRE(Y2) .LT. EPS) THEN   ! X2 is a root
         ROOT = X2
      ELSE
         ROOT = 1.d30
         ISLV = 1
      ENDIF
      GOTO 50
!
! *** BISECTION *******************************************************
!
20    DO 30 I=1,MAXIT
         X3 = 0.5D0*(X1+X2)
         Y3 = FUNC (X3)
         IF (SIGN(1.d0,REAL(Y1))*SIGN(1.d0,REAL(Y3)) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
            Y2    = Y3
            X2    = X3
         ELSE
            Y1    = Y3
            X1    = X3
         ENDIF
         IF (ABSIRE(X2-X1) .LE. REAL(EPS*X1)) GOTO 40
30    CONTINUE
!
! *** CONVERGED ; RETURN ***********************************************
!
40    X3   = 0.5*(X1+X2)
      Y3   = FUNC (X3)
      ROOT = X3
      ISLV = 0
!
50    RETURN
!
! *** END OF SUBROUTINE POLY3B *****************************************
!
      END

!cc      PROGRAM DRIVER
!cc      COMPLEX(8) ROOT
!ccC
!cc      CALL POLY3 (-1.d0, 1.d0, -1.d0, ROOT, ISLV)
!cc      IF (ISLV.NE.0) STOP 'Error in POLY3'
!cc      WRITE (*,*) 'Root=', ROOT
!ccC
!cc      CALL POLY3B (-1.d0, 1.d0, -1.d0, -10.d0, 10.d0, ROOT, ISLV)
!cc      IF (ISLV.NE.0) STOP 'Error in POLY3B'
!cc      WRITE (*,*) 'Root=', ROOT
!ccC
!cc      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION EX10
! *** 10^X FUNCTION ; ALTERNATE OF LIBRARY ROUTINE ; USED BECAUSE IT IS
!     MUCH FASTER BUT WITHOUT GREAT LOSS IN ACCURACY. , 
!     MAXIMUM ERROR IS 2%, EXECUTION TIME IS 42% OF THE LIBRARY ROUTINE 
!     (ON A 80286/80287 MACHINE, using Lahey FORTRAN 77 v.3.0).
!
!     EXPONENT RANGE IS BETWEEN -K AND K (K IS THE REAL ARGUMENT 'K')
!     MAX VALUE FOR K: 9.999
!     IF X < -K, X IS SET TO -K, IF X > K, X IS SET TO K
!
!     THE EXPONENT IS CALCULATED BY THE PRODUCT ADEC*AINT, WHERE ADEC
!     IS THE MANTISSA AND AINT IS THE MAGNITUDE (EXPONENT). BOTH 
!     MANTISSA AND MAGNITUDE ARE PRE-CALCULATED AND STORED IN LOOKUP
!     TABLES ; THIS LEADS TO THE INCREASED SPEED.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      FUNCTION EX10(X,K)
      REAL    X, EX10, Y, AINT10, ADEC10, K
      INTEGER K1, K2
      COMMON /EXPNC/ AINT10(20), ADEC10(200)
!
! *** LIMIT X TO [-K, K] RANGE *****************************************
!
      Y    = MAX(-K, MIN(X,K))   ! MIN: -9.999, MAX: 9.999
!
! *** GET INTEGER AND DECIMAL PART *************************************
!
      K1   = INT(Y)
      K2   = INT(100*(Y-K1))
!
! *** CALCULATE EXP FUNCTION *******************************************
!
      EX10 = AINT10(K1+10)*ADEC10(K2+100)
!
! *** END OF EXP FUNCTION **********************************************
!
      RETURN
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** BLOCK DATA EXPON
! *** CONTAINS DATA FOR EXPONENT ARRAYS NEEDED IN FUNCTION EXP10
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      BLOCK DATA EXPONb
!
! *** Common block definition
!
      REAL AINT10, ADEC10
      COMMON /EXPNC/ AINT10(20), ADEC10(200)
!
! *** Integer part        
!
      DATA AINT10/
     & 0.1000E-08, 0.1000E-07, 0.1000E-06, 0.1000E-05, 0.1000E-04,
     & 0.1000E-03, 0.1000E-02, 0.1000E-01, 0.1000E+00, 0.1000E+01,
     & 0.1000E+02, 0.1000E+03, 0.1000E+04, 0.1000E+05, 0.1000E+06,
     & 0.1000E+07, 0.1000E+08, 0.1000E+09, 0.1000E+10, 0.1000E+11
     & /
!
! *** decimal part        
!
      DATA (ADEC10(I),I=1,200)/
     & 0.1023E+00, 0.1047E+00, 0.1072E+00, 0.1096E+00, 0.1122E+00,
     & 0.1148E+00, 0.1175E+00, 0.1202E+00, 0.1230E+00, 0.1259E+00,
     & 0.1288E+00, 0.1318E+00, 0.1349E+00, 0.1380E+00, 0.1413E+00,
     & 0.1445E+00, 0.1479E+00, 0.1514E+00, 0.1549E+00, 0.1585E+00,
     & 0.1622E+00, 0.1660E+00, 0.1698E+00, 0.1738E+00, 0.1778E+00,
     & 0.1820E+00, 0.1862E+00, 0.1905E+00, 0.1950E+00, 0.1995E+00,
     & 0.2042E+00, 0.2089E+00, 0.2138E+00, 0.2188E+00, 0.2239E+00,
     & 0.2291E+00, 0.2344E+00, 0.2399E+00, 0.2455E+00, 0.2512E+00,
     & 0.2570E+00, 0.2630E+00, 0.2692E+00, 0.2754E+00, 0.2818E+00,
     & 0.2884E+00, 0.2951E+00, 0.3020E+00, 0.3090E+00, 0.3162E+00,
     & 0.3236E+00, 0.3311E+00, 0.3388E+00, 0.3467E+00, 0.3548E+00,
     & 0.3631E+00, 0.3715E+00, 0.3802E+00, 0.3890E+00, 0.3981E+00,
     & 0.4074E+00, 0.4169E+00, 0.4266E+00, 0.4365E+00, 0.4467E+00,
     & 0.4571E+00, 0.4677E+00, 0.4786E+00, 0.4898E+00, 0.5012E+00,
     & 0.5129E+00, 0.5248E+00, 0.5370E+00, 0.5495E+00, 0.5623E+00,
     & 0.5754E+00, 0.5888E+00, 0.6026E+00, 0.6166E+00, 0.6310E+00,
     & 0.6457E+00, 0.6607E+00, 0.6761E+00, 0.6918E+00, 0.7079E+00,
     & 0.7244E+00, 0.7413E+00, 0.7586E+00, 0.7762E+00, 0.7943E+00,
     & 0.8128E+00, 0.8318E+00, 0.8511E+00, 0.8710E+00, 0.8913E+00,
     & 0.9120E+00, 0.9333E+00, 0.9550E+00, 0.9772E+00, 0.1000E+01,
     & 0.1023E+01, 0.1047E+01, 0.1072E+01, 0.1096E+01, 0.1122E+01,
     & 0.1148E+01, 0.1175E+01, 0.1202E+01, 0.1230E+01, 0.1259E+01,
     & 0.1288E+01, 0.1318E+01, 0.1349E+01, 0.1380E+01, 0.1413E+01,
     & 0.1445E+01, 0.1479E+01, 0.1514E+01, 0.1549E+01, 0.1585E+01,
     & 0.1622E+01, 0.1660E+01, 0.1698E+01, 0.1738E+01, 0.1778E+01,
     & 0.1820E+01, 0.1862E+01, 0.1905E+01, 0.1950E+01, 0.1995E+01,
     & 0.2042E+01, 0.2089E+01, 0.2138E+01, 0.2188E+01, 0.2239E+01,
     & 0.2291E+01, 0.2344E+01, 0.2399E+01, 0.2455E+01, 0.2512E+01,
     & 0.2570E+01, 0.2630E+01, 0.2692E+01, 0.2754E+01, 0.2818E+01,
     & 0.2884E+01, 0.2951E+01, 0.3020E+01, 0.3090E+01, 0.3162E+01,
     & 0.3236E+01, 0.3311E+01, 0.3388E+01, 0.3467E+01, 0.3548E+01,
     & 0.3631E+01, 0.3715E+01, 0.3802E+01, 0.3890E+01, 0.3981E+01,
     & 0.4074E+01, 0.4169E+01, 0.4266E+01, 0.4365E+01, 0.4467E+01,
     & 0.4571E+01, 0.4677E+01, 0.4786E+01, 0.4898E+01, 0.5012E+01,
     & 0.5129E+01, 0.5248E+01, 0.5370E+01, 0.5495E+01, 0.5623E+01,
     & 0.5754E+01, 0.5888E+01, 0.6026E+01, 0.6166E+01, 0.6310E+01,
     & 0.6457E+01, 0.6607E+01, 0.6761E+01, 0.6918E+01, 0.7079E+01,
     & 0.7244E+01, 0.7413E+01, 0.7586E+01, 0.7762E+01, 0.7943E+01,
     & 0.8128E+01, 0.8318E+01, 0.8511E+01, 0.8710E+01, 0.8913E+01,
     & 0.9120E+01, 0.9333E+01, 0.9550E+01, 0.9772E+01, 0.1000E+02
     & /
!
! *** END OF BLOCK DATA EXPON ******************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE PUSHERR
! *** THIS SUBROUTINE SAVES AN ERROR MESSAGE IN THE ERROR STACK
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE PUSHERR (IERR,ERRINF)
      INCLUDE 'isrpia_comp.inc'
      CHARACTER(*) ERRINF
!
! *** SAVE ERROR CODE IF THERE IS ANY SPACE ***************************
!
      !WRITE(*,*) 'Calling Error, IERR: ',IERR,ERRINF
!      PAUSE
      IF (NOFER.LT.NERRMX) THEN   
         NOFER         = NOFER + 1 
         ERRSTK(NOFER) = IERR
         ERRMSG(NOFER) = ERRINF   
         STKOFL        =.FALSE.
      ELSE
         STKOFL        =.TRUE.      ! STACK OVERFLOW
      ENDIF
!
! *** END OF SUBROUTINE PUSHERR ****************************************
!
      END
      


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISERRINF
! *** THIS SUBROUTINE OBTAINS A COPY OF THE ERROR STACK (& MESSAGES) 
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISERRINF (ERRSTKI, ERRMSGI, NOFERI, STKOFLI)
      INCLUDE 'isrpia_comp.inc'
      CHARACTER(40) ERRMSGI
      INTEGER   ERRSTKI
      LOGICAL   STKOFLI
      DIMENSION ERRMSGI(NERRMX), ERRSTKI(NERRMX)
!
! *** OBTAIN WHOLE ERROR STACK ****************************************
!
      DO I=1,NOFER              ! Error messages & codes
        ERRSTKI(I) = ERRSTK(I)
        ERRMSGI(I) = ERRMSG(I)
      ENDDO
!
      STKOFLI = STKOFL
      NOFERI  = NOFER
!
      RETURN
!
! *** END OF SUBROUTINE ISERRINF ***************************************
!
      END
      


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ERRSTAT
! *** THIS SUBROUTINE REPORTS ERROR MESSAGES TO UNIT 'IO'
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ERRSTAT (IO,IERR,ERRINF)
      INCLUDE 'isrpia_comp.inc'
      CHARACTER CER*4, NCIS*29, NCIF*27, NSIS*26, NSIF*24, ERRINF*(*)
      DATA NCIS /'NO CONVERGENCE IN SUBROUTINE '/,
     &     NCIF /'NO CONVERGENCE IN FUNCTION '  /,
     &     NSIS /'NO SOLUTION IN SUBROUTINE '   /,
     &     NSIF /'NO SOLUTION IN FUNCTION '     /
!
! *** WRITE ERROR IN CHARACTER *****************************************
!
      WRITE (CER,'(I4)') IERR
      CALL RPLSTR (CER, ' ', '0',IOK)   ! REPLACE BLANKS WITH ZEROS
      CALL CHRBLN (ERRINF, IEND)        ! LAST POSITION OF ERRINF CHAR
!
! *** WRITE ERROR TYPE (FATAL, WARNING ) *******************************
!
      IF (IERR.EQ.0) THEN
         WRITE (IO,1000) 'NO ERRORS DETECTED '
         GOTO 10
!
      ELSE IF (IERR.LT.0) THEN
         WRITE (IO,1000) 'ERROR STACK EXHAUSTED '
         GOTO 10
!
      ELSE IF (IERR.GT.1000) THEN
         WRITE (IO,1100) 'FATAL',CER
!
      ELSE
         WRITE (IO,1100) 'WARNING',CER
      ENDIF
!
! *** WRITE ERROR MESSAGE **********************************************
!
! FATAL MESSAGES
!
      IF (IERR.EQ.1001) THEN 
         CALL CHRBLN (SCASE, IEND)
         WRITE (IO,1000) 'CASE NOT SUPPORTED IN CALCMR ['//SCASE(1:IEND)
     &                   //']'
!
      ELSEIF (IERR.EQ.1002) THEN 
         CALL CHRBLN (SCASE, IEND)
         WRITE (IO,1000) 'CASE NOT SUPPORTED ['//SCASE(1:IEND)//']'
!
! WARNING MESSAGES
!
      ELSEIF (IERR.EQ.0001) THEN 
         WRITE (IO,1000) NSIS,ERRINF
!
      ELSEIF (IERR.EQ.0002) THEN 
         WRITE (IO,1000) NCIS,ERRINF
!
      ELSEIF (IERR.EQ.0003) THEN 
         WRITE (IO,1000) NSIF,ERRINF
!
      ELSEIF (IERR.EQ.0004) THEN 
         WRITE (IO,1000) NCIF,ERRINF
!
      ELSE IF (IERR.EQ.0019) THEN
         WRITE (IO,1000) 'HNO3(aq) AFFECTS H+, WHICH '//
     &                   'MIGHT AFFECT SO4/HSO4 RATIO'
         WRITE (IO,1000) 'DIRECT INCREASE IN H+ [',ERRINF(1:IEND),'] %'
!
      ELSE IF (IERR.EQ.0020) THEN
         IF (REAL(W(4)).GT.TINY .AND. REAL(W(5)).GT.TINY) THEN
            WRITE (IO,1000) 'HSO4-SO4 EQUILIBRIUM MIGHT AFFECT HNO3,'
     &                    //'HCL DISSOLUTION'
         ELSE
            WRITE (IO,1000) 'HSO4-SO4 EQUILIBRIUM MIGHT AFFECT NH3 '
     &                    //'DISSOLUTION'
         ENDIF
         WRITE (IO,1000) 'DIRECT DECREASE IN H+ [',ERRINF(1:IEND),'] %'
!
      ELSE IF (IERR.EQ.0021) THEN
         WRITE (IO,1000) 'HNO3(aq),HCL(aq) AFFECT H+, WHICH '//
     &                   'MIGHT AFFECT SO4/HSO4 RATIO'
         WRITE (IO,1000) 'DIRECT INCREASE IN H+ [',ERRINF(1:IEND),'] %'
!
      ELSE IF (IERR.EQ.0022) THEN
         WRITE (IO,1000) 'HCL(g) EQUILIBRIUM YIELDS NONPHYSICAL '//
     &                   'DISSOLUTION'
         WRITE (IO,1000) 'A TINY AMOUNT [',ERRINF(1:IEND),'] IS '//
     &                   'ASSUMED TO BE DISSOLVED'
!
      ELSEIF (IERR.EQ.0033) THEN
         WRITE (IO,1000) 'HCL(aq) AFFECTS H+, WHICH '//
     &                   'MIGHT AFFECT SO4/HSO4 RATIO'
         WRITE (IO,1000) 'DIRECT INCREASE IN H+ [',ERRINF(1:IEND),'] %'
!
      ELSEIF (IERR.EQ.0050) THEN
         WRITE (IO,1000) 'TOO MUCH SODIUM GIVEN AS INPUT.'
         WRITE (IO,1000) 'REDUCED TO COMPLETELY NEUTRALIZE SO4,Cl,NO3.'
         WRITE (IO,1000) 'EXCESS SODIUM IS IGNORED.'
!
      ELSEIF (IERR.EQ.0100) THEN
!         WRITE(*,*) 'Executing PUSHERR 100'
         WRITE (IO,1000) 'CONVERGENCE TO VALUE OTHER THAN 0 '
         WRITE (IO,1000) 'FUNCTION AND VALUE: ',ERRINF(1:IEND),'.'
!
      ELSEIF (IERR.EQ.0101) THEN
!         WRITE(*,*) 'Executing PUSHERR 101'
         WRITE (IO,1000) 'CONVERGENCE AT INITIAL VALUE.'
         WRITE (IO,1000) 'FUNCTION AND VALUE: ',ERRINF(1:IEND),'.'
!
      ELSEIF (IERR.EQ.0102) THEN
!         WRITE(*,*) 'Executing PUSHERR 102'
         WRITE (IO,1000) 'EXCEEDED THE THRESHOLD VALUE FOR IONIC.'
         WRITE (IO,1000) 'FUNCTION AND VALUE: ',ERRINF(1:IEND),'.'
!
      ELSEIF (IERR.EQ.0103) THEN
!         WRITE(*,*) 'Executing PUSHERR 103'
         WRITE (IO,1000) 'VERY SMALL VALUE FOR TEST VARIABLE.'
         WRITE (IO,1000) 'FUNCTION AND VALUE: ',ERRINF(1:IEND),'.'
!
      ELSEIF (IERR.EQ.0104) THEN
!         WRITE(*,*) 'Executing PUSHERR 104'
         WRITE (IO,1000) 'NEWTON METHOD NOT CONVERGING.'
         WRITE (IO,1000) 'FUNCTION AND Y1-Y2 DIFF: ',ERRINF(1:IEND),'.'
!
      ELSEIF (IERR.EQ.0105) THEN
!         WRITE(*,*) 'Executing PUSHERR 104'
         WRITE (IO,1000) 'POLY3B NOT FINDING ROOT.'
         WRITE (IO,1000) 'VALUE: ',ERRINF(1:IEND),'.'
!
      ELSE
         WRITE (IO,1000) 'NO DIAGNOSTIC MESSAGE AVAILABLE'
      ENDIF
!
10    RETURN
!
! *** FORMAT STATEMENTS *************************************
!
1000  FORMAT (1X,A:A:A:A:A)
1100  FORMAT (1X,A,' ERROR [',A4,']:')
!
! *** END OF SUBROUTINE ERRSTAT *****************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISORINF
! *** THIS SUBROUTINE PROVIDES INFORMATION ABOUT ISORROPIA
!
! ======================== ARGUMENTS / USAGE ===========================
!
!  OUTPUT:
!  1. [VERSI]
!     CHARACTER*15 variable. 
!     Contains version-date information of ISORROPIA 
!
!  2. [NCMP]
!     INTEGER variable. 
!     The number of components needed in input array WI
!     (or, the number of major species accounted for by ISORROPIA)
!
!  3. [NION]
!     INTEGER variable
!     The number of ions considered in the aqueous phase
!
!  4. [NAQGAS]
!     INTEGER variable
!     The number of undissociated species found in aqueous aerosol
!     phase
!
!  5. [NSOL]
!     INTEGER variable
!     The number of solids considered in the solid aerosol phase
!
!  6. [NERR]
!     INTEGER variable
!     The size of the error stack (maximum number of errors that can
!     be stored before the stack exhausts).
!
!  7. [TIN]
!     COMPLEX(8) variable
!     The value used for a very small number.
!
!  8. [GRT]
!     COMPLEX(8) variable
!     The value used for a very large number.
! 
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISORINF (VERSI, NCMP, NION, NAQGAS, NSOL, NERR, TIN,
     &                    GRT)
      INCLUDE 'isrpia_comp.inc'
      DOUBLE PRECISION TIN, GRT
      CHARACTER VERSI*(*)
!
! *** ASSIGN INFO *******************************************************
!
      VERSI  = VERSION
      NCMP   = NCOMP
      NION   = NIONS
      NAQGAS = NGASAQ
      NSOL   = NSLDS
      NERR   = NERRMX
      TIN    = TINY
      GRT    = GREAT
!
      RETURN
!
! *** END OF SUBROUTINE ISORINF *******************************************
!
      END
