!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP1F
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE FOREWARD PROBLEM OF 
!     AN AMMONIUM-SULFATE AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE RATIO AND BY 
!     THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISRP1F (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) WI, RHI, TEMPI
      COMPLEX(8) WP(NCOMP), MOLALP(NIONS)
      COMPLEX(8) DC
      DIMENSION WI(NCOMP)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** INITIALIZE ALL VARIABLES IN COMMON BLOCK **************************
!
      CALL INIT1 (WI, RHI, TEMPI)
!
! *** CALCULATE SULFATE RATIO *******************************************
!
      SULRAT = REAL(W(3))/REAL(W(2))
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************
!
! *** SULFATE POOR 
!
      IF (2.0.LE.SULRAT) THEN 
         DC   = W(3) - 2.001D0*W(2)  ! For numerical stability
         W(3) = W(3) + MAXCR(-DC, ZERO)
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'A2'
         CALL CALCA2                 ! Only liquid (metastable)
!      ELSE
!
!         IF (RH.LT.DRNH42S4) THEN    
!            SCASE = 'A1'
!            CALL CALCA1              ! NH42SO4              ; case A1
!C
!         ELSEIF (DRNH42S4.LE.RH) THEN
!            SCASE = 'A2'
!            CALL CALCA2              ! Only liquid          ; case A2
!         ENDIF
!      ENDIF
!
! *** SULFATE RICH (NO ACID)
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.2.0) THEN 
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'B4'
         CALL CALCB4                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'B1'
!            CALL CALCB1              ! NH4HSO4,LC,NH42SO4   ; case B1
!C
!         ELSEIF (DRNH4HS4.LE.RH .AND. RH.LT.DRLC) THEN         
!            SCASE = 'B2'
!            CALL CALCB2              ! LC,NH42S4            ; case B2
!C
!         ELSEIF (DRLC.LE.RH .AND. RH.LT.DRNH42S4) THEN         
!            SCASE = 'B3'
!            CALL CALCB3              ! NH42S4               ; case B3
!C
!         ELSEIF (DRNH42S4.LE.RH) THEN         
!            SCASE = 'B4'
!            CALL CALCB4              ! Only liquid          ; case B4
!         ENDIF
!      ENDIF
      CALL CALCACT3P              ! Checking for IONIC too high
      CALL CALCNH3
!
! *** SULFATE RICH (FREE ACID)
!
      ELSEIF (SULRAT.LT.1.0) THEN             
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'C2'
         CALL CALCC2                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'C1'
!            CALL CALCC1              ! NH4HSO4              ; case C1
!C
!         ELSEIF (DRNH4HS4.LE.RH) THEN         
!            SCASE = 'C2'
!            CALL CALCC2              ! Only liquid          ; case C2
!C
!         ENDIF
!      ENDIF
      CALL CALCACT3P              ! Checking for IONIC too high
      CALL CALCNH3
      ENDIF
!
! *** RETURN POINT
!
      RETURN
!
! *** END OF SUBROUTINE ISRP1F *****************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP2F
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE FOREWARD PROBLEM OF 
!     AN AMMONIUM-SULFATE-NITRATE AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE RATIO AND BY
!     THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISRP2F (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) WI, RHI, TEMPI
      DIMENSION WI(NCOMP)
!
! *** INITIALIZE ALL VARIABLES IN COMMON BLOCK **************************
!
      CALL INIT2 (WI, RHI, TEMPI)
!
! *** CALCULATE SULFATE RATIO *******************************************
!
      SULRAT = REAL(W(3))/REAL(W(2))
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************
!
! *** SULFATE POOR 
!
      IF (2.0.LE.SULRAT) THEN                
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'D3'
         CALL CALCD3                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4NO3) THEN    
!            SCASE = 'D1'
!            CALL CALCD1              ! NH42SO4,NH4NO3       ; case D1
!C
!         ELSEIF (DRNH4NO3.LE.RH .AND. RH.LT.DRNH42S4) THEN         
!            SCASE = 'D2'
!            CALL CALCD2              ! NH42S4               ; case D2
!C
!         ELSEIF (DRNH42S4.LE.RH) THEN
!            SCASE = 'D3'
!            CALL CALCD3              ! Only liquid          ; case D3
!         ENDIF
!      ENDIF
!
! *** SULFATE RICH (NO ACID)
!     FOR SOLVING THIS CASE, NITRIC ACID IS ASSUMED A MINOR SPECIES, 
!     THAT DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM.
!     SUBROUTINES CALCB? ARE CALLED, AND THEN THE NITRIC ACID IS DISSOLVED
!     FROM THE HNO3(G) -> (H+) + (NO3-) EQUILIBRIUM.
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.2.0) THEN 
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'E4'
         CALL CALCB4E                 ! Only liquid (metastable)
         SCASE = 'E4'
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'B1'
!            CALL CALCB1              ! NH4HSO4,LC,NH42SO4   ; case E1
!            SCASE = 'E1'
!C
!         ELSEIF (DRNH4HS4.LE.RH .AND. RH.LT.DRLC) THEN         
!            SCASE = 'B2'
!            CALL CALCB2              ! LC,NH42S4            ; case E2
!            SCASE = 'E2'
!C
!         ELSEIF (DRLC.LE.RH .AND. RH.LT.DRNH42S4) THEN         
!            SCASE = 'B3'
!            CALL CALCB3              ! NH42S4               ; case E3
!            SCASE = 'E3'
!C
!         ELSEIF (DRNH42S4.LE.RH) THEN         
!            SCASE = 'B4'
!            CALL CALCB4              ! Only liquid          ; case E4
!            SCASE = 'E4'
!         ENDIF
!      ENDIF
!
      CALL CALCACT3P              ! Checking for IONIC too high
      CALL CALCNA                 ! HNO3(g) DISSOLUTION
!
! *** SULFATE RICH (FREE ACID)
!     FOR SOLVING THIS CASE, NITRIC ACID IS ASSUMED A MINOR SPECIES, 
!     THAT DOES NOT SIGNIFICANTLY PERTURB THE HSO4-SO4 EQUILIBRIUM
!     SUBROUTINE CALCC? IS CALLED, AND THEN THE NITRIC ACID IS DISSOLVED
!     FROM THE HNO3(G) -> (H+) + (NO3-) EQUILIBRIUM.
!
      ELSEIF (SULRAT.LT.1.0) THEN             
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'F2'
         CALL CALCC2F                 ! Only liquid (metastable)
         SCASE = 'F2'
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'C1'
!            CALL CALCC1              ! NH4HSO4              ; case F1
!            SCASE = 'F1'
!C
!         ELSEIF (DRNH4HS4.LE.RH) THEN         
!            SCASE = 'C2'
!            CALL CALCC2              ! Only liquid          ; case F2
!            SCASE = 'F2'
!         ENDIF
!      ENDIF
!
      CALL CALCACT3P              ! Checking for IONIC too high
      CALL CALCNA                 ! HNO3(g) DISSOLUTION
      ENDIF
!
! *** RETURN POINT
!
      RETURN
!
! *** END OF SUBROUTINE ISRP2F *****************************************
!
      END
!
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP3F
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE FORWARD PROBLEM OF
!     AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE & SODIUM 
!     RATIOS AND BY THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE ISRP3F (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      DIMENSION WI(NCOMP)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** ADJUST FOR TOO LITTLE AMMONIUM AND CHLORIDE ***********************
!
      WI(3) = MAXCR(WI(3), 1.D-10)  ! NH4+ : 1e-4 umoles/m3
      WI(5) = MAXCR(WI(5), 1.D-10)  ! Cl-  : 1e-4 umoles/m3
!
! *** ADJUST FOR TOO LITTLE SODIUM, SULFATE AND NITRATE COMBINED ********
!
      IF (REAL(WI(1)+WI(2)+WI(4)) .LE. 1d-10) THEN
         WI(1) = 1.D-10  ! Na+  : 1e-4 umoles/m3
         WI(2) = 1.D-10  ! SO4- : 1e-4 umoles/m3
      ENDIF
!
! *** INITIALIZE ALL VARIABLES IN COMMON BLOCK **************************
!
      CALL ISOINIT3 (WI, RHI, TEMPI)
!
! *** CHECK IF TOO MUCH SODIUM ; ADJUST AND ISSUE ERROR MESSAGE *********
!
      REST = 2.D0*W(2) + W(4) + W(5) 
      IF (REAL(W(1)).GT.REAL(REST)) THEN            ! NA > 2*SO4+CL+NO3 ?
         W(1) = (ONE-1D-6)*REST         ! Adjust Na amount
         CALL PUSHERR (0050, 'ISRP3F')  ! Warning error: Na adjusted
      ENDIF
!
! *** CALCULATE SULFATE & SODIUM RATIOS *********************************
!
      SULRAT = (W(1)+W(3))/W(2)
      SODRAT = W(1)/W(2)
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************

! *** SULFATE POOR ; SODIUM POOR
!
      IF (2.0.LE.SULRAT .AND. SODRAT.LT.2.0) THEN                
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'G5'
         CALL CALCG5                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4NO3) THEN    
!            SCASE = 'G1'
!            CALL CALCG1              ! NH42SO4,NH4NO3,NH4CL,NA2SO4
!C
!         ELSEIF (DRNH4NO3.LE.RH .AND. RH.LT.DRNH4CL) THEN         
!            SCASE = 'G2'
!            CALL CALCG2              ! NH42SO4,NH4CL,NA2SO4
!C
!         ELSEIF (DRNH4CL.LE.RH  .AND. RH.LT.DRNH42S4) THEN         
!            SCASE = 'G3'
!            CALL CALCG3              ! NH42SO4,NA2SO4
!C 
!        ELSEIF (DRNH42S4.LE.RH  .AND. RH.LT.DRNA2SO4) THEN         
!            SCASE = 'G4'
!            CALL CALCG4              ! NA2SO4
!C
!         ELSEIF (DRNA2SO4.LE.RH) THEN         
!            SCASE = 'G5'
!            CALL CALCG5              ! Only liquid
!         ENDIF
!      ENDIF
!
! *** SULFATE POOR ; SODIUM RICH
!
      ELSE IF (SULRAT.GE.2.0 .AND. SODRAT.GE.2.0) THEN                
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'H6'
         CALL CALCH6                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4NO3) THEN    
!            SCASE = 'H1'
!            CALL CALCH1              ! NH4NO3,NH4CL,NA2SO4,NACL,NANO3
!C
!         ELSEIF (DRNH4NO3.LE.RH .AND. RH.LT.DRNANO3) THEN         
!            SCASE = 'H2'
!            CALL CALCH2              ! NH4CL,NA2SO4,NACL,NANO3
!C
!         ELSEIF (DRNANO3.LE.RH  .AND. RH.LT.DRNACL) THEN         
!            SCASE = 'H3'
!            CALL CALCH3              ! NH4CL,NA2SO4,NACL
!C
!         ELSEIF (DRNACL.LE.RH   .AND. RH.LT.DRNH4Cl) THEN         
!            SCASE = 'H4'
!            CALL CALCH4              ! NH4CL,NA2SO4
!C
!         ELSEIF (DRNH4Cl.LE.RH .AND. RH.LT.DRNA2SO4) THEN         
!            SCASE = 'H5'
!            CALL CALCH5              ! NA2SO4
!C
!         ELSEIF (DRNA2SO4.LE.RH) THEN         
!            SCASE = 'H6'
!            CALL CALCH6              ! NO SOLID
!         ENDIF
!      ENDIF
!
! *** SULFATE RICH (NO ACID) 
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.2.0) THEN 
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'I6'
         CALL CALCI6                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'I1'
!            CALL CALCI1              ! NA2SO4,(NH4)2SO4,NAHSO4,NH4HSO4,LC
!C
!         ELSEIF (DRNH4HS4.LE.RH .AND. RH.LT.DRNAHSO4) THEN         
!            SCASE = 'I2'
!            CALL CALCI2              ! NA2SO4,(NH4)2SO4,NAHSO4,LC
!C
!         ELSEIF (DRNAHSO4.LE.RH .AND. RH.LT.DRLC) THEN         
!            SCASE = 'I3'
!            CALL CALCI3              ! NA2SO4,(NH4)2SO4,LC
!C
!         ELSEIF (DRLC.LE.RH     .AND. RH.LT.DRNH42S4) THEN         
!            SCASE = 'I4'
!            CALL CALCI4              ! NA2SO4,(NH4)2SO4
!C
!         ELSEIF (DRNH42S4.LE.RH .AND. RH.LT.DRNA2SO4) THEN         
!            SCASE = 'I5'
!            CALL CALCI5              ! NA2SO4
!C
!         ELSEIF (DRNA2SO4.LE.RH) THEN         
!            SCASE = 'I6'
!            CALL CALCI6              ! NO SOLIDS
!         ENDIF
!      ENDIF
!                                    
      CALL CALCNHA                ! MINOR SPECIES: HNO3, HCl       
!      WRITE(*,*) 'GAMA before CALCACT3 ', GAMA(5),GAMA(10)
      CALL CALCACT3P
!      WRITE(*,*) 'GAMA after CALCACT3 ', GAMA(5),GAMA(10)
      CALL CALCNH3                !                NH3 
!      PAUSE
!
! *** SULFATE RICH (FREE ACID)
!
      ELSEIF (SULRAT.LT.1.0) THEN             
!
!      IF(METSTBL.EQ.1) THEN
         SCASE = 'J3'
         CALL CALCJ3                 ! Only liquid (metastable)
!      ELSE
!C
!         IF (RH.LT.DRNH4HS4) THEN         
!            SCASE = 'J1'
!            CALL CALCJ1              ! NH4HSO4,NAHSO4
!C
!         ELSEIF (DRNH4HS4.LE.RH .AND. RH.LT.DRNAHSO4) THEN         
!            SCASE = 'J2'
!            CALL CALCJ2              ! NAHSO4
!C
!         ELSEIF (DRNAHSO4.LE.RH) THEN         
!            SCASE = 'J3'
!            CALL CALCJ3              
!         ENDIF
!      ENDIF
!                                    
      CALL CALCNHA                ! MINOR SPECIES: HNO3, HCl       
      CALL CALCACT3P
      CALL CALCNH3                !                NH3 
      ENDIF
!
! *** RETURN POINT
!
      RETURN
!
! *** END OF SUBROUTINE ISRP3F *****************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCA2
! *** CASE A2 
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. LIQUID AEROSOL PHASE ONLY POSSIBLE
!
!     FOR CALCULATIONS, A !!!!!BISECTION IS PERFORMED TOWARDS X, THE
!     AMOUNT OF HYDROGEN IONS (H+) FOUND IN THE LIQUID PHASE.
!     FOR EACH ESTIMATION OF H+, FUNCTION FUNCB2A CALCULATES THE
!     CONCENTRATION OF IONS FROM THE NH3(GAS) - NH4+(LIQ) EQUILIBRIUM.
!     ELECTRONEUTRALITY IS USED AS THE OBJECTIVE FUNCTION.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCA2
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) DELTA
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** CREATE ACTIVE VARIABLES FOR DIFFERENTIATION *********************
!
!      W(2) = XiSO4
!      W(3) = XiNH3
!
! *** SETUP PARAMETERS ************************************************
!
      CALAOU    =.TRUE.              ! Outer loop activity calculation flag
!      UCONLO    = TINY               ! Low  limit: No excess NH3 dissolves
!      UCONHI    = W(3) - 2.0D0*W(2)  ! High limit: All NH3 remaining in gas dissolves
!
! *** CALCULATE WATER CONTENT *****************************************
!
      MOLAL(5) = W(2)
      MOLAL(6) = ZERO
!
!      CALL CALCMR
!
         MOLALR(4) = MOLAL(5)+MOLAL(6) ! (NH4)2SO4 - CORRECT FOR SO4 TO HSO4
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
      WATER = ZERO
      DO I=1,NPAIR
         WATER = WATER + MOLALR(I)/M0(I)
      ENDDO
      WATER = MAXCR(WATER, TINY)
!
! *** CREATE ITERATION FOR ACTIVITY COEFFICIENTS
!
      CALL FUNCA2P
!
      IF (REAL(MOLAL(1)).GT.TINY) THEN
         CALL CALCHS4 (MOLAL(1), MOLAL(5), (0.D0,0.D0), DELTA)
         MOLAL(1) = MOLAL(1) - DELTA                     ! H+   EFFECT
         MOLAL(5) = MOLAL(5) - DELTA                     ! SO4  EFFECT
         MOLAL(6) = DELTA                                ! HSO4 EFFECT
      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCA2H ****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION FUNCA2P
! *** CASE A2 
!     FUNCTION THAT SOLVES THE SYSTEM OF EQUATIONS FOR CASE A2 ; 
!     AND RETURNS THE VALUE OF THE ZEROED FUNCTION IN FUNCA2P.
!
!=======================================================================
!
      SUBROUTINE FUNCA2P
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) LAMDA, DISC, SQDR, THRSHHI, THRSHLO
      COMPLEX(8) NCON, QCON, UCON, UCONOLD
      COMPLEX(8) :: W2, W3
      LOGICAL TST, TST2
      INTEGER I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      TST    = .TRUE.
      TST2   = .TRUE.
      FRST   = .TRUE.
      CALAIN = .TRUE.
      W2    = W(2)         ! INITIAL AMOUNT OF (NH4)2SO4 IN SOLUTION
      W3    = W(3)
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      I=1
      UCON = 0.D0
      DO WHILE ((I.LE.14).AND. TST .AND. TST2)
!      DO I=1,14 !NSWEEP
         UCONOLD = UCON
         A2    = XK2*R*TEMP/XKW*(GAMA(8)/GAMA(9))**2.
!
         AA   = -A2
         BB   = A2*W3 - 2.D0*A2*W2 + 1
         CC   = 2.d0*W2
         DISC = BB*BB - 4.D0*AA*CC
         SQDR = SQRT(DISC)
!
         RT1  = (-BB + SQDR)/2.D0/AA
         RT2  = (-BB - SQDR)/2.D0/AA
!         WRITE(*,*) 'ROOTS', RT1, RT2
!
         IF (REAL(RT1).LT.ZERO .AND. REAL(RT2).GE.ZERO) THEN
            UCON = RT1
         ELSEIF (REAL(RT2).LT.ZERO .AND. REAL(RT1).GE.ZERO) THEN
            UCON = RT2
         ELSE
             TST2 = .FALSE.
         ENDIF
!
         QCON = -UCON
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL (1) = QCON                        ! HI
!         MOLAL (3) = MAX(W(3)/(ONE/A2/OMEGI + ONE), 2.*MOLAL(5)) ! NH4I
!         MOLAL (3) = MAX(2.D0*W2 + UCON, TINY)   ! NH4I
         IF (TINY .GT. REAL(2.D0*W2 + UCON)) THEN
            MOLAL(3) = TINY
         ELSE
            MOLAL(3) = 2.D0*W2 + UCON
         ENDIF
         MOLAL (5) = W2                          ! SO4I
         MOLAL (6) = ZERO                        ! HSO4I
!         GNH3      = MAXCR(W(3)-MOLAL(3), TINY)   ! NH3GI
         IF (TINY .GT. REAL(W(3)-MOLAL(3))) THEN
            GNH3 = TINY
         ELSE
            GNH3 = W(3)-MOLAL(3)
         ENDIF
         COH       = XKW/QCON                    ! OHI
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3P     
         THRSHLO = UCONOLD - UCONOLD*1.0D-15
         THRSHHI = UCONOLD + UCONOLD*1.0D-15 
         IF ((REAL(UCON).LE.REAL(THRSHLO)).AND.
     &       (REAL(UCON).GE.REAL(THRSHHI))) THEN
          	TST = .FALSE.
         ELSE 
            TST = .TRUE.
         ENDIF
!         CALL CALCACT     
!         ELSE
!            GOTO 20
!         ENDIF
         I = I + 1
!C
!C *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!C
!C         WRITE(*,*) 'THRESHOLDS', THRSHHI, THRSHLO
!         IF ((UCON.LE.THRSHLO).AND.(UCON.GE.THRSHHI)) THEN
!C            WRITE(*,*) 'At convergence, I:', I
!            RETURN
!         ELSE
!            CALL CALCACT     
!         ENDIF
      ENDDO
!10    CONTINUE
!
! *** END OF FUNCTION FUNCA2 ********************************************
!
      END SUBROUTINE FUNCA2P
!
!C=======================================================================
!C
!C *** ISORROPIA CODE
!C *** FUNCTION FUNCA2
!C *** CASE A2 
!C     FUNCTION THAT SOLVES THE SYSTEM OF EQUATIONS FOR CASE A2 ; 
!C     AND RETURNS THE VALUE OF THE ZEROED FUNCTION IN FUNCA2.
!C
!C=======================================================================
!C
!      COMPLEX(8) FUNCTION FUNCA2 (OMEGI)
!      INCLUDE 'isrpia_comp.inc'
!      COMPLEX(8) LAMDA
!C
!C *** SETUP PARAMETERS ************************************************
!C
!      FRST   = .TRUE.
!      CALAIN = .TRUE.
!      PSI    = W(2)         ! INITIAL AMOUNT OF (NH4)2SO4 IN SOLUTION
!C
!C *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!C
!      DO 10 I=1,NSWEEP
!         A1    = XK1*WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!         A2    = XK2*R*TEMP/XKW*(GAMA(8)/GAMA(9))**2.
!         A3    = XKW*RH*WATER*WATER
!C
!         LAMDA = PSI/(A1/OMEGI+ONE)
!         ZETA  = A3/OMEGI
!C
!C *** SPECIATION & WATER CONTENT ***************************************
!C
!         MOLAL (1) = OMEGI                        ! HI
!C         MOLAL (3) = MAXCOMP(W(3)/(ONE/A2/OMEGI + ONE), 2.*MOLAL(5)) ! NH4I
!         MOLAL (3) = W(3)/(ONE/A2/OMEGI + ONE) ! NH4I
!         MOLAL (5) = MAXCOMP(PSI-LAMDA,TINY)          ! SO4I
!         MOLAL (6) = LAMDA                        ! HSO4I
!         GNH3      = MAXCOMP(W(3)-MOLAL(3), TINY)    ! NH3GI
!         COH       = ZETA                         ! OHI
!C
!C *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!C
!         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
!            CALL CALCACT     
!         ELSE
!            GOTO 20
!         ENDIF
!10    CONTINUE
!C
!C *** CALCULATE OBJECTIVE FUNCTION ************************************
!C
!20    DENOM = (2.0*MOLAL(5)+MOLAL(6))
!      FUNCA2= (MOLAL(3)/DENOM - ONE) + MOLAL(1)/DENOM
!      RETURN
!C
!C *** END OF FUNCTION FUNCA2 ********************************************
!C
!      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCB4
! *** CASE B4 
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, NO FREE ACID (1.0 <= SULRAT < 2.0)
!     2. LIQUID AEROSOL PHASE ONLY POSSIBLE
!
!     FOR CALCULATIONS, A BISECTION IS PERFORMED WITH RESPECT TO H+.
!     THE OBJECTIVE FUNCTION IS THE DIFFERENCE BETWEEN THE ESTIMATED H+
!     AND THAT CALCULATED FROM ELECTRONEUTRALITY.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCB4!(WP,MOLALP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: X,Y, SO4I, HSO4I, BB, CC, DD
!      COMPLEX(8) WP(NCOMP), MOLALP(NIONS)
      INTEGER    :: I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SOLVE EQUATIONS **************************************************
!
!      DO I = 1,5
!         W(I) = WP(I)
!      ENDDO
      FRST       = .TRUE.
      CALAIN     = .TRUE.
      CALAOU     = .TRUE.
!
! *** CALCULATE WATER CONTENT ******************************************
!
!
!      CALL CALCB1A         ! GET DRY SALT CONTENT, AND USE FOR WATER.
!
! *** SETUP PARAMETERS ************************************************
!
      X = 2.d0*W(2)-W(3)       ! Equivalent NH4HSO4
      Y = W(3)-W(2)         ! Equivalent (NH4)2SO4
!
! *** CALCULATE COMPOSITION *******************************************
!
      IF (REAL(X).LE.REAL(Y)) THEN      ! LC is the MINCOMP(x,y)
         CLC     = 2.D0*W(2)-W(3) !X        ! NH4HSO4 >= (NH4)2S04
         CNH4HS4 = ZERO
         CNH42S4 = 2.D0*W(3) - 3.D0*W(2) !Y-X
      ELSE
         CLC     = W(3)-W(2)      !Y        ! NH4HSO4 <  (NH4)2S04
         CNH4HS4 = 3.D0*W(2) - 2.D0*W(3)   !X-Y
         CNH42S4 = ZERO
      ENDIF
!
      MOLALR(13) = CLC       
      MOLALR(9)  = CNH4HS4   
      MOLALR(4)  = CNH42S4   
      CLC        = ZERO
      CNH4HS4    = ZERO
      CNH42S4    = ZERO
      WATER      = MOLALR(13)/M0(13)+MOLALR(9)/M0(9)+MOLALR(4)/M0(4)
!
      MOLAL(3)   = W(3)   ! NH4I
!
      I = 1
!      NSWEEP = 50
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
!         IF (I.GT.1) CALL CALCACT3
         AK1   = XK1*((GAMA(8)/GAMA(7))**2.)*(WATER/GAMA(7))
         BET   = W(2)
         GAM   = MOLAL(3)
!
         BB    = BET + AK1 - GAM
         CC    =-AK1*BET
         DD    = BB*BB - 4.D0*CC
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL (5) = MAXCR(MINCOMP(0.5*(-BB + SQRT(DD)), W(2)),TINY) ! SO4I
         MOLAL (6) = MAXCR(MINCOMP(W(2)-MOLAL(5), W(2)), TINY)         ! HSO4I
         MOLAL (1) = MAXCR(MINCOMP(AK1*MOLAL(6)/MOLAL(5), W(2)), TINY) ! HI
!
!         CALL CALCMR                                           ! Water content
!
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
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
!         IF (.NOT.CALAIN) GOTO 30
         I = I + 1
         CALL CALCACT3  !*** slc.11.2009 moved to beginning of loop
!20    CONTINUE
      ENDDO
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCB4')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!      CALL CALCNH3
!      DO I = 1,7
!         MOLALP(I) = MOLAL(I)
!      ENDDO
!
!30    RETURN
!
! *** END OF SUBROUTINE CALCB4 ******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCB4E
! *** CASE B4 
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, NO FREE ACID (1.0 <= SULRAT < 2.0)
!     2. LIQUID AEROSOL PHASE ONLY POSSIBLE
!
!     FOR CALCULATIONS, A BISECTION IS PERFORMED WITH RESPECT TO H+.
!     THE OBJECTIVE FUNCTION IS THE DIFFERENCE BETWEEN THE ESTIMATED H+
!     AND THAT CALCULATED FROM ELECTRONEUTRALITY.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCB4E!(WP,MOLALP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: X,Y, SO4I, HSO4I, BB, CC, DD
!      COMPLEX(8) WP(NCOMP), MOLALP(NIONS)
      INTEGER    :: I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SOLVE EQUATIONS **************************************************
!
!      DO I = 1,5
!         W(I) = WP(I)
!      ENDDO
      FRST       = .TRUE.
      CALAIN     = .TRUE.
      CALAOU     = .TRUE.
!
! *** CALCULATE WATER CONTENT ******************************************
!
!
!      CALL CALCB1A         ! GET DRY SALT CONTENT, AND USE FOR WATER.
!
! *** SETUP PARAMETERS ************************************************
!
      X = 2*W(2)-W(3)       ! Equivalent NH4HSO4
      Y = W(3)-W(2)         ! Equivalent (NH4)2SO4
!
! *** CALCULATE COMPOSITION *******************************************
!
      IF (REAL(X).LE.REAL(Y)) THEN      ! LC is the MINCOMP(x,y)
         CLC     = 2*W(2)-W(3)	!X        ! NH4HSO4 >= (NH4)2S04
         CNH4HS4 = ZERO
         CNH42S4 = 2*W(3)-3*W(2) !Y-X
      ELSE
         CLC     = W(3)-W(2)    !Y        ! NH4HSO4 <  (NH4)2S04
         CNH4HS4 = 3*W(2)-2*W(3)     !X-Y
         CNH42S4 = ZERO
      ENDIF
!
      MOLALR(13) = CLC       
      MOLALR(9)  = CNH4HS4   
      MOLALR(4)  = CNH42S4   
      CLC        = ZERO
      CNH4HS4    = ZERO
      CNH42S4    = ZERO
      WATER      = MOLALR(13)/M0(13)+MOLALR(9)/M0(9)+MOLALR(4)/M0(4)
!
      MOLAL(3)   = W(3)   ! NH4I
!
      I = 1
!      NSWEEP = 50
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
!         IF (I.GT.1) CALL CALCACT3
         AK1   = XK1*((GAMA(8)/GAMA(7))**2.)*(WATER/GAMA(7))
         BET   = W(2)
         GAM   = MOLAL(3)
!
         BB    = BET + AK1 - GAM
         CC    =-AK1*BET
         DD    = BB*BB - 4.D0*CC
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL (5) = MAXCR(MINCOMP(0.5d0*(-BB + SQRT(DD)), W(2)),TINY) ! SO4I
!         WRITE(*,*) 'MOLAL(5) ', molal(5), 'w2 ', w(2)
         MOLAL (6) = MAXCR(MINCOMP(W(2)-MOLAL(5), W(2)), TINY)         ! HSO4I
!         WRITE(*,*) 'MOLAL(6) ', MOLAL(6)
         MOLAL (1) = MAXCR(MINCOMP(AK1*MOLAL(6)/MOLAL(5), W(2)), TINY) ! HI
!         WRITE(*,*) 'MOLAL(5, 6) ', MOLAL(5), MOLAL(6)
!
!         CALL CALCMR                                           ! Water content
!      slc.1.2011 - calling CALCMR for case E rather than B
!
         SO4I  = MOLAL(5)-MOLAL(1)     ! CORRECT FOR HSO4 DISSOCIATION  as from B4
!         SO4I  = MAXCR(MOLAL(5)-MOLAL(1),ZERO)      ! FROM HSO4 DISSOCIATION 
         HSO4I = MOLAL(6)+MOLAL(1)              
         IF (REAL(SO4I).LT.REAL(HSO4I)) THEN                
            MOLALR(13) = SO4I                     ! [LC] = [SO4] 
            MOLALR(9)  = MAXCR(HSO4I-SO4I, ZERO)    ! NH4HSO4
         ELSE                                   
            MOLALR(13) = HSO4I                    ! [LC] = [HSO4]
            MOLALR(4)  = MAXCR(SO4I-HSO4I, ZERO)    ! (NH4)2SO4
         ENDIF
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
!         IF (.NOT.CALAIN) GOTO 30
         I = I + 1
         CALL CALCACT3  !*** slc.11.2009 moved to beginning of loop
!20    CONTINUE
!         WRITE(*,*) 'Inside E4 loop, i: ',i
!         WRITE(*,*) ' MOLAL',MOLAL
!         WRITE(*,*) 'gama ', gama(4), gama(5), gama(7), gama(8)
!         WRITE(*,*) 'gama ', gama(9), gama(10), gama(13)
!         WRITE(*,*) 'water ',WATER
!         PAUSE
      ENDDO
!      WRITE(*,*) 'W',W,'RH',RH,'TEMP',TEMP
!      WRITE(*,*) ' MOLAL',MOLAL
!      WRITE(*,*) 'gama ', gama(4), gama(5), gama(7), gama(8)
!      WRITE(*,*) 'gama ', gama(9), gama(10), gama(13)
!      WRITE(*,*) 'water ',WATER
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCB4E')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!      CALL CALCNH3
!      DO I = 1,7
!         MOLALP(I) = MOLAL(I)
!      ENDDO
!
!30    RETURN
!
! *** END OF SUBROUTINE CALCB4 ******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCC2
! *** CASE C2 
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, FREE ACID (SULRAT < 1.0)
!     2. THERE IS ONLY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCC2!(WP,MOLALP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: LAMDA, KAPA, PSI, PARM
      COMPLEX(8) :: BB, CC
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!      COMPLEX(8) WP(NCOMP), MOLALP(NIONS)
      INTEGER :: I
!
!      DO I = 1,5
!         W(I) = WP(I)
!      ENDDO
      CALAOU =.TRUE.         ! Outer loop activity calculation flag
      FRST   =.TRUE.
      CALAIN =.TRUE.
!
! *** SOLVE EQUATIONS **************************************************
!
      LAMDA  = W(3)           ! NH4HSO4 INITIALLY IN SOLUTION
      PSI    = W(2)-W(3)      ! H2SO4 IN SOLUTION
      I = 1
!      NSWEEP = 50
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
!         IF (I.GT.1) CALL CALCACT3 
         PARM  = WATER*XK1/GAMA(7)*(GAMA(8)/GAMA(7))**2.
         BB    = PSI+PARM
         CC    =-PARM*(LAMDA+PSI)
         KAPA  = 0.5*(-BB+SQRT(BB*BB-4.0*CC))
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL(1) = PSI+KAPA                               ! HI
         MOLAL(3) = LAMDA                                  ! NH4I
         MOLAL(5) = KAPA                                   ! SO4I
         MOLAL(6) = MAXCR(LAMDA+PSI-KAPA, TINY)              ! HSO4I
         CH2SO4   = MAXCR(MOLAL(5)+MOLAL(6)-MOLAL(3), ZERO)  ! Free H2SO4
!
!         CALL CALCMR                                       ! Water content
!
         MOLALR(9) = MOLAL(3)                     ! NH4HSO4  *** As in ISORROPIA 1.7
         MOLALR(7) = MAXCR(W(2)-W(3), ZERO)         ! H2SO4
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
!         IF (.NOT.CALAIN) GOTO 30
         I = I + 1
         CALL CALCACT3   !*** slc.11.2009 Moved to beginning of loop     
!20    CONTINUE
      ENDDO
!      WRITE(*,*) 'I',I,'MOLAL(1,5,6)',MOLAL(1),MOLAL(5),MOLAL(6)
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCC2')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!      CALL CALCNH3
!      DO I = 1,7
!         MOLALP(I) = MOLAL(I)
!      ENDDO
! 
!30    RETURN
!    
! *** END OF SUBROUTINE CALCC2 *****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCC2
! *** CASE C2 
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, FREE ACID (SULRAT < 1.0)
!     2. THERE IS ONLY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCC2F!(WP,MOLALP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: LAMDA, KAPA, PSI, PARM
      COMPLEX(8) :: BB, CC
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!      COMPLEX(8) WP(NCOMP), MOLALP(NIONS)
      INTEGER :: I
!
!      DO I = 1,5
!         W(I) = WP(I)
!      ENDDO
      CALAOU =.TRUE.         ! Outer loop activity calculation flag
      FRST   =.TRUE.
      CALAIN =.TRUE.
!
! *** SOLVE EQUATIONS **************************************************
!
      LAMDA  = W(3)           ! NH4HSO4 INITIALLY IN SOLUTION
      PSI    = W(2)-W(3)      ! H2SO4 IN SOLUTION
      I = 1
!      NSWEEP = 50
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
!         IF (I.GT.1) CALL CALCACT3 
         PARM  = WATER*XK1/GAMA(7)*(GAMA(8)/GAMA(7))**2.
         BB    = PSI+PARM
         CC    =-PARM*(LAMDA+PSI)
         KAPA  = 0.5*(-BB+SQRT(BB*BB-4.0*CC))
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL(1) = PSI+KAPA                               ! HI
         MOLAL(3) = LAMDA                                  ! NH4I
         MOLAL(5) = KAPA                                   ! SO4I
         MOLAL(6) = MAXCR(LAMDA+PSI-KAPA, TINY)              ! HSO4I
         CH2SO4   = MAXCR(MOLAL(5)+MOLAL(6)-MOLAL(3), ZERO)  ! Free H2SO4
!
!         CALL CALCMR                                       ! Water content
!
!      slc.1.2011 - calling CALCMR for case F rather than C
!
         MOLALR(9) = MOLAL(3)                    ! NH4HSO4 - slc.1.2011 - from ISORROPIA 1.7
         MOLALR(7) = MAXCR(MOLAL(5)+MOLAL(6)-MOLAL(3),ZERO)  ! H2SO4
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!         WRITE(*,*) 'Iteration: i', I
!         WRITE(*,*) 'MOLAL ',MOLAL(1), MOLAL(3), MoLAL(5), MOLAL(6)
!         WRITE(*,*) 'MOLALR ', REAL(MOLALR(7)), REAL(MOLALR(4)) 
!         WRITE(*,*) 'M0 ',REAL(M0(7)), REAL(M0(4))
!         WRITE(*,*) 'GAMA ', real(GAMA)
!         WRITE(*,*) 'water', water
!         PAUSE
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
!         IF (.NOT.CALAIN) GOTO 30
         I = I + 1
         CALL CALCACT3   !*** slc.11.2009 Moved to beginning of loop     
!20    CONTINUE
      ENDDO
!      WRITE(*,*) 'I',I,'MOLAL(1,5,6)',MOLAL(1),MOLAL(5),MOLAL(6)
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCC2F')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!      CALL CALCNH3
!      DO I = 1,7
!         MOLALP(I) = MOLAL(I)
!      ENDDO
! 
!30    RETURN
!    
! *** END OF SUBROUTINE CALCC2 *****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCD3
! *** CASE D3
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. THERE IS OLNY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
!      SUBROUTINE CALCD3!(WI2,WI3,WI4,RHIi,TEMPIi)
      SUBROUTINE CALCD3
      INCLUDE 'isrpia_comp.inc'
!
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
!
      INTEGER :: NDIVOLD
      LOGICAL :: CHNDIVF, BISECT, EARLY, REX, LDIFFX
      COMPLEX(8) :: X1, X2, Y1, Y2, X3, Y3, YF, YLO
      COMPLEX(8) :: THRSH, DIFF, TSTSIGN, PSI4LO, PSI4HI, P4
      COMPLEX(8) :: DIFFX, DIFFXQ
      DOUBLE PRECISION :: FEPS
      LOGICAL :: TST1, TST2, TST
      CHARACTER(25) :: ERRINF
      INTEGER  :: ERRSTKI(25), J, CHECKIT
      LOGICAL    :: DEXS,       IEXS,       EOF
      CHARACTER(40)  :: ERRMSGI(25)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** FIND DRY COMPOSITION **********************************************
!
!      WRITE(*,*) 'W',W
      FEPS   = 1d-5
      REX = .FALSE.
      CALL CALCD1AL
!
! *** SETUP PARAMETERS ************************************************
!
      CHI1 = CNH4NO3               ! Save from CALCD1 run
      CHI2 = CNH42S4
      CHI3 = GHNO3
      CHI4 = GNH3
!
      PSI1 = CNH4NO3               ! ASSIGN INITIAL PSI's
      PSI2 = CHI2
      PSI3 = ZERO   
      PSI4 = ZERO  
!
      MOLAL(5) = PSI2              ! sc.7.2010  - include dissolved sulfate in initial water calc
      MOLAL(6) = ZERO
      MOLAL(3) = PSI1
      MOLAL(7) = PSI1
      CALL CALCMR                  ! Initial water
!
      CALAOU = .TRUE.              ! Outer loop activity calculation flag
      TST1   = .TRUE.
      TST2   = .TRUE.
      PSI4LO = TINY                ! Low  limit
      PSI4HI = CHI4                ! High limit
!
! *** INITIAL VALUES FOR BISECTION ************************************
!
60    X1 = PSI4LO
      CALL RSTGAMP
      CALL FUNCD3 (X1, Y1)
      IF (ABSIRE(Y1).LE.REAL(EPS)) THEN
         X3 = X1
         GOTO 50
      ENDIF
      YLO = Y1                 ! Save Y-value at HI position
!
! *** ROOT TRACKING ; FOR THE RANGE OF HI AND LO **********************
!
      DX = (PSI4HI-PSI4LO)/FLOAT(NDIV)
      X2 = X1
      Y2 = Y1
      I  = 1
      DO WHILE ((I.LE.NDIV) .AND. TST1)
         X1 = X2
         Y1 = Y2
         X2 = X1+DX 
         CALL FUNCD3 (X2, Y2)
!         IF (SIGN(1.d0,Y1)*SIGN(1.d0,Y2).LT.ZERO) THEN
         IF ((REAL(Y1) .LT. ZERO) .AND. (REAL(Y2) .GT. ZERO)) THEN
             TST1 = .FALSE.! (Y1*Y2.LT.ZERO)
         ENDIF
         I = I + 1
      ENDDO
      IF (.NOT.TST1) GOTO 20
!
! *** NO SUBDIVISION WITH SOLUTION FOUND 
!
      YHI= Y1                      ! Save Y-value at Hi position
      IF (ABSIRE(Y2) .LT. EPS) THEN   ! X2 IS A SOLUTION 
         X3 = X2
         Y3 = Y2
         GOTO 50
!
! *** { YLO, YHI } < 0.0 THE SOLUTION IS ALWAYS UNDERSATURATED WITH NH3
! Physically I dont know when this might happen, but I have put this
! branch in for completeness. I assume there is no solution; all NO3 goes to the
! gas phase.
!
      ELSE IF (REAL(YLO).LT.ZERO .AND. REAL(YHI).LT.ZERO) THEN
         P4 = TINY ! PSI4LO ! CHI4
         CALL RSTGAMP
         CALL FUNCD3(P4, Y3)
         X3 = P4
         GOTO 50
!
! *** { YLO, YHI } > 0.0 THE SOLUTION IS ALWAYS SUPERSATURATED WITH NH3
! This happens when Sul.Rat. = 2.0, so some NH4+ from sulfate evaporates
! and goes to the gas phase ; so I redefine the LO and HI limits of PSI4
! and proceed again with root tracking.
!
      ELSE IF (REAL(YLO).GT.ZERO .AND. REAL(YHI).GT.ZERO) THEN
         PSI4HI = PSI4LO
         PSI4LO = PSI4LO - 0.1*(PSI1+PSI2) ! No solution; some NH3 evaporates
         IF (REAL(PSI4LO).LT.REAL(-1.D0*(PSI1+PSI2))) THEN
!            WRITE(*,*) 'Error'
            CALL PUSHERR (0001, 'CALCD3')  ! WARNING ERROR: NO SOLUTION
            RETURN
         ELSE
            MOLAL(5) = PSI2              ! so4 included in water calc
            MOLAL(6) = ZERO
            MOLAL(3) = PSI1
            MOLAL(7) = PSI1
            CALL CALCMR                  ! Initial water
!            WRITE(*,*) 'Re-executing'
            IF ( CHECKIT .LT. 15 ) THEN
               REX = .TRUE.
               CHECKIT = CHECKIT + 1
               GOTO 60                   ! Redo root tracking
            ELSE
               CALL PUSHERR (0002, 'CALCD3')    ! WARNING ERROR: NO CONVERGENCE
               GOTO 50 
            ENDIF
         ENDIF
      ENDIF
!
! *** PERFORM BISECTION ***********************************************
!
20    I = 1
      TST2 = .TRUE.
      Y3 = Y2
      DO WHILE ((I.LE.MAXIT) .AND. TST2)
         X3 = 0.5*(X1+X2)
         CALL RSTGAMP
         CALL FUNCD3 (X3,Y3)
         IF (SIGN(1.d0,REAL(Y1))*SIGN(1.d0,REAL(Y3)) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
            Y2    = Y3
            X2    = X3
         ELSE
            Y1    = Y3
            X1    = X3
         ENDIF
!         IF (((ABS(X2-X1) .LE. EPS*X1) .OR. (ABS(X2-X1) .LE. TINY))
!     +      .AND. (ABS(Y3).LT.FEPS)) THEN
         IF ((ABSIRE(X2-X1) .LE. EPS*ABSIRE(X1)) .AND. 
     +       (ABSIRE(Y3).LT.FEPS)) THEN
!            WRITE(*,*) 'ABS(X2-X1)',ABSIRE(X2-X1)
!            WRITE(*,*) 'EPS*X1',EPS*X1,'Y3',Y3
            TST2 = .FALSE.
         ENDIF 
!      WRITE(*, '(A,E12.5,A,E12.5)') 'In loop: X3',REAL(X3),'Y3',REAL(Y3)
         I = I + 1
      ENDDO
      IF ((I.GT.MAXIT+1) .AND. TST2) THEN
         CALL PUSHERR (0002, 'CALCD3')    ! WARNING ERROR: NO CONVERGENCE
      ENDIF
!
! *** CONVERGED ; RETURN **********************************************
!
      X3 = 0.5*(X1+X2)
      CALL RSTGAMP
      CALL FUNCD3 (X3, Y3)
!      WRITE(*, '(A,E12.5,A,E12.5)') 'Final X3',X3, 'Y3',Y3
!
50    CONTINUE
!      IF (ABSIRE(Y3).GT. FEPS) THEN
!C         WRITE(*, '(A,E12.5,A,E12.5)')'Error: X3',REAL(X3),'Y3',REAL(Y3)
!         WRITE(ERRINF, '(A,E12.5,A)') 'CALCD3 (',REAL(Y3),')'
!         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
!         RETURN
!      ENDIF
!
      CALL FUNCD3P(X3,YF)
!
      RETURN
!
! *** END OF SUBROUTINE CALCD3 ******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION FUNCD3
! *** CASE D3 
!     FUNCTION THAT SOLVES THE SYSTEM OF EQUATIONS FOR CASE D3 ; 
!     AND RETURNS THE VALUE OF THE ZEROED FUNCTION IN FUNCD3.
!
!=======================================================================
!
      SUBROUTINE FUNCD3(P4, FD3)
      INCLUDE 'isrpia_comp.inc'
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
      LOGICAL :: TST
      COMPLEX(8) :: GMAX, GTHRESH, P4, FD3, BB, DENM
      INTEGER :: I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      FRST   = .TRUE.
      CALAIN = .TRUE.
      TST    = .TRUE.
      PSI4   = P4
      I      = 1
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      DO WHILE ((I.LE.NSWEEP) .AND. TST)
!
         IF (I.GT.1) CALL CALCACT3
!
         A2   = XK7*(WATER/GAMA(4))**3.0
         A3   = XK4*R*TEMP*(WATER/GAMA(10))**2.0
         A4   = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
         A7   = XKW *RH*WATER*WATER
!
         PSI3 = A3*A4*CHI3*(CHI4-PSI4) - PSI1*(2.D0*PSI2+PSI1+PSI4)
         PSI3 = PSI3/(A3*A4*(CHI4-PSI4) + 2.D0*PSI2+PSI1+PSI4) 
         PSI3 = MINCOMP(MAXCR(PSI3, ZERO), CHI3)
!
         BB   = PSI4 - PSI3
!CCOLD         AHI  = 0.5*(-BB + SQRT(BB*BB + 4.d0*A7)) ! This is correct also
!CC         AHI  =2.0*A7/(BB+SQRT(BB*BB + 4.d0*A7)) ! Avoid overflow when HI->0
         DENM = BB+SQRT(BB*BB + 4.d0*A7)
         IF (REAL(DENM).LE.TINY) THEN       ! Avoid overflow when HI->0
!            WRITE(*,*) 'TINY .GT. DENM: ',DENM
            ABB  = ABSCOMP(BB)
            DENM = BB + ABB + 2.0*A7/ABB - (2.0*A7*A7)/ABB**3.0 ! Taylor expansion of SQRT
!            WRITE(*,*) 'FUNCD3, TS approx. DENM: ',DENM
         ENDIF
         AHI = 2.0*A7/DENM
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL (1) = AHI                             ! HI
         MOLAL (3) = PSI1 + PSI4 + 2.D0*PSI2         ! NH4I
         MOLAL (5) = PSI2                            ! SO4I
         MOLAL (6) = ZERO                            ! HSO4I
         MOLAL (7) = PSI3 + PSI1                     ! NO3I
         CNH42S4   = CHI2 - PSI2                     ! Solid (NH4)2SO4
         CNH4NO3   = ZERO                            ! Solid NH4NO3
         GHNO3     = CHI3 - PSI3                     ! Gas HNO3
         GNH3      = CHI4 - PSI4                     ! Gas NH3
         CALL CALCMR                                 ! Water content
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
            TST = .TRUE.
         ELSE
            TST = .FALSE.
         ENDIF
         I = I+1
      ENDDO
!
! *** CALCULATE OBJECTIVE FUNCTION ************************************
!
!CC      FUNCD3= NH4I/HI/MAXCOMP(GNH3,TINY)/A4 - ONE 
      FD3= MOLAL(3)/MOLAL(1)/MAXCR(GNH3,TINY)/A4 - ONE 
!      WRITE(*,*) 'fd3 ',fd3
!      WRITE(*,*) 'molal(3)',molal(3),'molal(1)',molal(1)
!      WRITE(*,*) 'GNH3',GNH3
!      WRITE(*,*) 'a4',a4
      RETURN
!
! *** END OF FUNCTION FUNCD3 ********************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION FUNCD3P
! *** CASE D3 
!     FUNCTION THAT SOLVES THE SYSTEM OF EQUATIONS FOR CASE D3 ; 
!     AND RETURNS THE VALUE OF THE ZEROED FUNCTION IN FUNCD3.
!
!=======================================================================
!
      SUBROUTINE FUNCD3P (P4, Y1)
      INCLUDE 'isrpia_comp.inc'
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
      COMPLEX(8) :: WP(5), MOLALP(7), P4, Y1, PARM, X
      COMPLEX(8) :: X1, X2, XT, Y1D, Y2, XTD
      COMPLEX(8) :: PS, OM, OMPS, DIAK, ZE, DELTA
      CHARACTER(25) ERRINF
      INTEGER   ERRSTKI(25)
      LOGICAL   DEXS,       IEXS,       EOF
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE, FEPS
      CHARACTER(40) ERRMSGI(25)
      COMMON /CD1A/ OM, PS, ZE
!
! *** SETUP PARAMETERS ************************************************
!
!      DO I = 1,5
!         W(I) = WP(I)
!      ENDDO
!
! *** SETUP PARAMETERS ************************************************
!
      FEPS    = 1.D-5
      PARM    = XK10/(R*TEMP)/(R*TEMP)
!
! *** CALCULATE NH4NO3 THAT VOLATIZES *********************************
!
      CNH42S4 = W(2)
      X = MINCOMP(W(3)-2.0*W(2), W(4))
      IF (REAL(X) .GT. ZERO) THEN
         IF (REAL((W(3) - 2.0*W(2))) .LT. REAL(W(4))) THEN
            PS = ZERO
            OM = W(4) - W(3) + 2.0*W(2)
            IF (REAL(OM) .LT. TINY) THEN
               OM = ZERO
            ENDIF
         ELSE 
            PS = W(3) - W(4) - 2.0*W(2)
            IF (REAL(PS) .LT. TINY) THEN
               PS = ZERO
            ENDIF
            OM = ZERO
         ENDIF
      ELSE
         X  = ZERO
         PS = MAXCR(W(3) - 2.0*W(2), ZERO) 
         IF (REAL(PS) .LT. TINY) THEN
            PS = ZERO
         ENDIF
         OM = W(4)
      ENDIF
!
      OMPS    = OM+PS
      DIAK    = SQRT(OMPS*OMPS + 4.0*PARM)              ! DIAKRINOUSA
      ZE      = MINCOMP(X, 0.5*(-OMPS + DIAK))              ! THETIKI RIZA
!
! *** SPECIATION *******************************************************
!
      CNH4NO3 = X  - ZE    ! Solid NH4NO3
      GNH3    = PS + ZE    ! Gas NH3
      GHNO3   = OM + ZE    ! Gas HNO3
!
      CHI1 = CNH4NO3               ! Save from CALCD1 run
      CHI2 = CNH42S4
      CHI3 = GHNO3
      CHI4 = GNH3
!
      PSI1 = CNH4NO3               ! ASSIGN INITIAL PSI's
      PSI2 = CHI2
      PSI3 = ZERO
      PSI4 = P4
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
!
! *** NEWTON-RAPHSON DETERMINATION OF ROOT **********************
!
!      WRITE(*,*) 'Before FUNCD3B_DNRD, xt: ',PSI4
      XT  = PSI4
      XTD = 1.D0
!      WRITE(*,*) 'PSI4 ',PSI4
!      CALL FUNCD3B(XT,Y1)
      CALL FUNCD3B_DNRD(XT, XTD, Y1, Y1D)
      X2 = XT - (Y1/(Y1D*1.d0))
      CALL FUNCD3B(X2,Y2)
      IF (ABSIRE(Y2).GT. 10.d0*FEPS) THEN
!         WRITE(*, '(A,E12.5,A,E12.5)')'Error: X2',REAL(X2),
!     &            'Y2',REAL(Y2)
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCD3 (',REAL(Y2),')'
         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
         RETURN
      ENDIF
!      WRITE(*,*) '********** Testing Newton in CVM *******************'
!      WRITE(*,*) 'XT ',XT
!      WRITE(*,*) 'Y1 ', Y1
!      WRITE(*,*) 'Y1D ', Y1D
!      WRITE(*,*) 'X2 ',X2
!      WRITE(*,*) 'Y2 ',Y2
!      WRITE(*,*) '******** End of testing Newton in CVM ***************'
!
      IF (REAL(MOLAL(1)).GT.TINY .AND. REAL(MOLAL(5)).GT.TINY) THEN
         CALL CALCHS4 (MOLAL(1), MOLAL(5), (0.D0,0.D0), DELTA)
         MOLAL(1) = MOLAL(1) - DELTA                     ! H+   EFFECT
         MOLAL(5) = MOLAL(5) - DELTA                     ! SO4  EFFECT
         MOLAL(6) = DELTA                                ! HSO4 EFFECT
      ENDIF
!      PAUSE
!      DO I = 1,7
!         MOLALP(I) = MOLAL(I)
!      ENDDO
      RETURN
!
! *** END OF FUNCTION FUNCD3P *******************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** FUNCTION FUNCD3
! *** CASE D3 
!     FUNCTION THAT SOLVES THE SYSTEM OF EQUATIONS FOR CASE D3 ; 
!     AND RETURNS THE VALUE OF THE ZEROED FUNCTION IN FUNCD3.
!
!=======================================================================
!
      SUBROUTINE FUNCD3B (P4,FD3B)
      INCLUDE 'isrpia_comp.inc'
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
      COMPLEX(8) :: WP(5), MOLALP(7)
      COMPLEX(8) :: P4, BB,  DENM, AHI, AML5, FD3B
      CHARACTER(25) ::  ERRINF
      INTEGER   :: ERRSTKI(25), K, J
      LOGICAL   :: DEXS,       IEXS,       EOF
      CHARACTER(40) :: ERRMSGI(25)
      LOGICAL :: TST
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      PSI4   = P4
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      DO I = 1,3
!
         A2   = XK7*(WATER/GAMA(4))**3.0
         A3   = XK4*R*TEMP*(WATER/GAMA(10))**2.0
         A4   = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
         A7   = XKW *RH*WATER*WATER
!
         PSI3 = A3*A4*CHI3*(CHI4-PSI4) - PSI1*(2.D0*PSI2+PSI1+PSI4)
         PSI3 = PSI3/(A3*A4*(CHI4-PSI4) + 2.D0*PSI2+PSI1+PSI4) 
         PSI3 = MINCOMP(MAXCR(PSI3, ZERO), CHI3)
!
         BB   = PSI4 - PSI3
         DENM = BB+SQRT(BB*BB + 4.d0*A7)
         IF (REAL(DENM).LE.TINY) THEN       ! Avoid overflow when HI->0
!            WRITE(*,*) 'TINY .GT. DENM: ',DENM
            ABB  = ABSCOMP(BB)
            DENM = BB + ABB + 2.0*A7/ABB - (2.0*A7*A7)/ABB**3.0 ! Taylor expansion of SQRT
!            WRITE(*,*) 'TS approx. of DENM: ',DENM
         ENDIF
         AHI = 2.0*A7/DENM
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL (1) = AHI                             ! HI
         MOLAL (3) = PSI1 + PSI4 + 2.D0*PSI2         ! NH4I
         MOLAL (5) = PSI2                            ! SO4I
         MOLAL (6) = ZERO                            ! HSO4I
         MOLAL (7) = PSI3 + PSI1                     ! NO3I
         CNH42S4   = CHI2 - PSI2                     ! Solid (NH4)2SO4
         CNH4NO3   = ZERO                            ! Solid NH4NO3
         GHNO3     = CHI3 - PSI3                     ! Gas HNO3
         GNH3      = CHI4 - PSI4                     ! Gas NH3
!
!         CALL CALCMR                                ! Water content
!
         MOLALR(4) = MOLAL(5) + MOLAL(6)             ! (NH4)2SO4
         AML5      = MOLAL(3)-2.D0*MOLALR(4)         ! "free" NH4
         MOLALR(5) = MAXCR(MINCOMP(AML5,MOLAL(7)), ZERO)   ! NH4NO3 = MINCOMP("free", NO3)
!
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
         CALL CALCACT3P
      ENDDO
!
! *** CALCULATE OBJECTIVE FUNCTION ************************************
!
!CC      FUNCD3= NH4I/HI/MAXCOMP(GNH3,TINY)/A4 - ONE 
      FD3B = MOLAL(3)/MOLAL(1)/MAXCR(GNH3,TINY)/A4 - ONE 
      RETURN
!
! *** END OF FUNCTION FUNCD3P *******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCD1A
! *** CASE D1 ; SUBCASE 1
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. SOLID AEROSOL ONLY
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4NO3
!
!     THE SOLID (NH4)2SO4 IS CALCULATED FROM THE SULFATES, WHILE NH4NO3
!     IS CALCULATED FROM NH3-HNO3 EQUILIBRIUM. 'ZE' IS THE AMOUNT OF
!     NH4NO3 THAT VOLATIZES WHEN ALL POSSILBE NH4NO3 IS INITIALLY IN
!     THE SOLID PHASE.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCD1A
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: PARM, PS, OM, OMPS, DIAK, ZE, X
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      PARM    = XK10/(R*TEMP)/(R*TEMP)
!
! *** CALCULATE NH4NO3 THAT VOLATIZES *********************************
!
      CNH42S4 = W(2)                                    
      X       = MAXCR(MINCOMP(W(3)-2.d0*CNH42S4, W(4)), ZERO)  ! MAX NH4NO3
      PS      = MAXCR(W(3) - X - 2.d0*CNH42S4, ZERO)
      OM      = MAXCR(W(4) - X, ZERO)
!
      OMPS    = OM+PS
      DIAK    = SQRT(OMPS*OMPS + 4.0*PARM)              ! DIAKRINOUSA
      ZE      = MINCOMP(X, 0.5*(-OMPS + DIAK))              ! THETIKI RIZA
!
! *** SPECIATION *******************************************************
!
      CNH4NO3 = X  - ZE    ! Solid NH4NO3
      GNH3    = PS + ZE    ! Gas NH3
      GHNO3   = OM + ZE    ! Gas HNO3
!
!      PAUSE
      RETURN
!
! *** END OF SUBROUTINE CALCD1A *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCD1A
! *** CASE D1 ; SUBCASE 1
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. SOLID AEROSOL ONLY
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4NO3
!
!     THE SOLID (NH4)2SO4 IS CALCULATED FROM THE SULFATES, WHILE NH4NO3
!     IS CALCULATED FROM NH3-HNO3 EQUILIBRIUM. 'ZE' IS THE AMOUNT OF
!     NH4NO3 THAT VOLATIZES WHEN ALL POSSILBE NH4NO3 IS INITIALLY IN
!     THE SOLID PHASE.
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCD1AL
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) :: PARM, PS, OM, OMPS, DIAK, ZE, X
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      PARM    = XK10/(R*TEMP)/(R*TEMP)
!
! *** CALCULATE NH4NO3 THAT VOLATIZES *********************************
!
      CNH42S4 = W(2)
      X = MINCOMP(W(3)-2.0*W(2), W(4))
      IF (REAL(X) .GT. ZERO) THEN
         IF (REAL(W(3) - 2.0*W(2)) .LT. REAL(W(4))) THEN
            PS = ZERO
            OM = W(4) - W(3) + 2.0*W(2)
            IF (REAL(OM) .LT. TINY) THEN
               OM = ZERO
            ENDIF
         ELSE 
            PS = W(3) - W(4) - 2.0*W(2)
            IF (REAL(PS) .LT. TINY) THEN
               PS = ZERO
            ENDIF
            OM = ZERO
         ENDIF
      ELSE
         X  = ZERO
         PS = MAXCR(W(3) - 2.0*W(2), ZERO) 
         IF (REAL(PS) .LT. TINY) THEN
            PS = ZERO
         ENDIF
         OM = W(4)
      ENDIF
!
      OMPS    = OM+PS
      DIAK    = SQRT(OMPS*OMPS + 4.0*PARM)              ! DIAKRINOUSA
      ZE      = MINCOMP(X, 0.5*(-OMPS + DIAK))              ! THETIKI RIZA
!
! *** SPECIATION *******************************************************
!
      CNH4NO3 = X  - ZE    ! Solid NH4NO3
      GNH3    = PS + ZE    ! Gas NH3
      GHNO3   = OM + ZE    ! Gas HNO3
!
      RETURN
!
! *** END OF SUBROUTINE CALCD1A *****************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCG5
! *** CASE G5
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM POOR (SODRAT < 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCG5
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST1, TST2
      INTEGER I
      CHARACTER ERRINF*25
      INTEGER ERRSTKI(25)
      CHARACTER(40) ERRMSGI(25)
      DOUBLE PRECISION FEPS
      COMPLEX(8) AERLIQ(12), GAS(3), WP(5)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
!      WRITE(*,*) 'Beginning CALCG5'
      CALAOU = .TRUE.   
      CHI1   = 0.5d0*W(1)
      CHI2   = MAXCR (W(2)-0.5d0*W(1), ZERO)
      CHI3   = ZERO
      CHI4   = MAXCR (W(3)-2.D0*CHI2, ZERO)
      CHI5   = W(4)
      CHI6   = W(5)
! 
      PSI1   = CHI1
      PSI2   = CHI2
      PSI6LO = TINY                  
      PSI6HI = CHI6-TINY    ! MIN(CHI6-TINY, CHI4)
!
      WATER  = CHI2/M0(4) + CHI1/M0(2)
!
! *** INITIAL VALUES FOR BISECTION ************************************
!
      X1 = PSI6LO
      CALL FUNCG5A (X1, Y1)
      IF (REAL(CHI6).LE.TINY) THEN 
         X3 = X1
         Y3 = Y1
         GOTO 50  
      ENDIF
!cc      IF (ABS(Y1).LE.EPS .OR. CHI6.LE.TINY) GOTO 50  
!cc      IF (WATER .LE. TINY) RETURN                    ! No water
!
! *** ROOT TRACKING ; FOR THE RANGE OF HI AND LO **********************
!
      DX = (PSI6HI-PSI6LO)/FLOAT(NDIV)
      X2 = X1 
      Y2 = Y1
!      DO I=1,NDIV
!      WRITE(*,*) 'NDIV',NDIV
      I = 1
      TST1 = .TRUE.
      DO WHILE ((I.LE.NDIV) .AND. TST1)
         X1 = X2
         Y1 = Y2
         X2 = X1+DX 
         CALL FUNCG5A (X2, Y2)
!         IF (SIGN(1.d0,Y1)*SIGN(1.d0,Y2).LT.ZERO) GOTO 20  ! (Y1*Y2.LT.ZERO)
         IF ((REAL(Y1) .LT. ZERO) .AND. (REAL(Y2) .GT. ZERO)) THEN
             TST1 = .FALSE.! (Y1*Y2.LT.ZERO)
         ENDIF
         I = I+1
      ENDDO
!
! *** NO SUBDIVISION WITH SOLUTION; IF ABS(Y2)<EPS SOLUTION IS ASSUMED
!
!      IF (ABS(Y2) .GT. EPS) Y2 = FUNCG5A (PSI6LO)
!      GOTO 50
      IF ((ABS(Y2).GT.EPS).AND.TST1.AND.(I.GT.NDIV+1)) THEN
         CALL RSTGAMP
         CALL FUNCG5A (PSI6LO, Y3)
         X3 = PSI6LO
         CALL PUSHERR (0002, 'CALCG5')    ! WARNING ERROR: NO CONVERGENCE
!         WRITE(*,*) 'No subdivision with solution found'      
         GOTO 50
      ENDIF
!
! *** PERFORM BISECTION ***********************************************
!
      I    = 1
      TST2 = .TRUE.
      FEPS = 1.D-5
      DO WHILE ((I.LE.MAXIT).AND.TST2)
         X3 = 0.5*(X1+X2)
         CALL RSTGAMP
         CALL FUNCG5A (X3, Y3)
         IF (SIGN(1.d0,REAL(Y1))*SIGN(1.d0,REAL(Y3)) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
            Y2    = Y3
            X2    = X3
         ELSE
            Y1    = Y3
            X1    = X3
         ENDIF
         IF (ABSIRE(X2-X1) .LE. REAL(EPS*X1) .AND. 
     &         (ABSIRE(Y3).LT.FEPS)) THEN
            TST2 = .FALSE.   !GOTO 40
         ENDIF
         I = I+1
      ENDDO
      IF ((I.GT.(MAXIT+1)) .AND. TST2) THEN
         CALL PUSHERR (0002, 'CALCG5')    ! WARNING ERROR: NO CONVERGENCE
      ENDIF
!
! *** CONVERGED ; RETURN **********************************************
!
      X3 = 0.5d0*(X1+X2)
      CALL RSTGAMP
      CALL FUNCG5A (X3, Y3)
! 
! *** CALCULATE HSO4 SPECIATION AND RETURN *******************************
!
50    CONTINUE
! *** Execute differentiable Newton's function once ***********************
!      IF (ABSIRE(Y3).GT. REAL(FEPS)) THEN
!         WRITE(*, '(A,E12.5,A,E12.5)')'Error: X3',REAL(X3),'Y3',REAL(Y3)
!         WRITE(ERRINF, '(A,E12.5,A)') 'CALCG5 (',REAL(Y3),')'
!         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
!      ENDIF
!
      CALL FUNCG5AP(X3, Y3)
      CALL ISERRINF (ERRSTKI, ERRMSGI, NOFER, STKOFL) ! Obtain error stack
      IF (NOFER.EQ.0) THEN ! No errors
          NONPHYS = .FALSE.
      ELSE
          NONPHYS = .TRUE.
!          WRITE(*,*) 'Setting NONPHYS to TRUE'
!          PAUSE
!          WRITE(*,*) 'After pause'
      ENDIF
!
!      IF (MOLAL(1).GT.TINY .AND. MOLAL(5).GT.TINY) THEN  ! If quadrat.called
!         CALL CALCHS4 (MOLAL(1), MOLAL(5), ZERO, DELTA)
!         MOLAL(1) = MOLAL(1) - DELTA                    ! H+   EFFECT
!         MOLAL(5) = MOLAL(5) - DELTA                    ! SO4  EFFECT
!         MOLAL(6) = DELTA                               ! HSO4 EFFECT
!      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCG5 *******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCG5A
! *** CASE G5
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM POOR (SODRAT < 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCG5A (X, FG5A)
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST
      INTEGER SO4FLG
      COMPLEX(8) LAMDA, FG5A
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      PSI6   = X
      I      = 1
      TST = .TRUE.
      CALAIN = .TRUE.   
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      DO WHILE ((I.LE.NSWEEP).AND. TST)
!      WRITE(*,*) 'NSWEEP ',NSWEEP,'WATER',WATER
!
         IF (I.GT.1) CALL CALCACT3
!      WRITE(*,*) 'GAMA ', GAMA
!
         A1  = XK5 *(WATER/GAMA(2))**3.0
         A2  = XK7 *(WATER/GAMA(4))**3.0
         A4  = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
         A5  = XK4 *R*TEMP*(WATER/GAMA(10))**2.0
         A6  = XK3 *R*TEMP*(WATER/GAMA(11))**2.0
         AKK = A4*A6
!
!  CALCULATE DISSOCIATION QUANTITIES
!
         IF (REAL(CHI5).GE.TINY) THEN
            PSI5 = PSI6*CHI5/(A6/A5*(CHI6-PSI6) + PSI6)
         ELSE
!            WRITE(*,*) 'CHI5',CHI5
            PSI5 = CMPLX(TINY,AIMAG(CHI5))
!            WRITE(*,*) 'PSI5',PSI5
         ENDIF
!
!CC      IF(CHI4.GT.TINY) THEN
         IF(REAL(W(2)).GT.TINY) THEN       ! Accounts for NH3 evaporation
            BB   =-(CHI4 + PSI6 + PSI5 + 1.d0/A4)
            CC   = CHI4*(PSI5+PSI6) - 2.d0*PSI2/A4
            DD   = MAXCR(BB*BB-4.d0*CC,ZERO)           ! Patch proposed by Uma Shankar, 19/11/01
            PSI4 =0.5d0*(-BB - SQRT(DD))
         ELSE
            PSI4 = TINY
         ENDIF
!
! *** CALCULATE SPECIATION ********************************************
!
         MOLAL (2) = W(1)                                ! NAI
!      MOLAL (3) = 2.0*PSI2 + PSI4                     ! NH4I
         MOLAL (4) = PSI6                                ! CLI
         IF (REAL(W(2)-0.5d0*W(1)) .GT. ZERO) THEN
            MOLAL(3) = 2.d0*W(2) - W(1) + PSI4
            MOLAL(5) = W(2)                             ! SO4I
         ELSE
            MOLAL(3) = PSI4
            MOLAL(5) = 0.5d0*W(1)                       ! SO4I
         ENDIF
         MOLAL (6) = ZERO
         MOLAL (7) = PSI5                                ! NO3I
!
!      SMIN      = 2.d0*MOLAL(5)+MOLAL(7)+MOLAL(4)-MOLAL(2)-MOLAL(3)
         SMIN     = PSI5 + PSI6 - PSI4
         CALL CALCPH (SMIN, HI, OHI)
         MOLAL (1) = HI
! 
         GNH3      = MAXCR(CHI4 - PSI4, TINY)              ! Gas NH3
         GHNO3     = MAXCR(CHI5 - PSI5, TINY)              ! Gas HNO3
         GHCL      = MAXCR(CHI6 - PSI6, TINY)              ! Gas HCl
!
         CNH42S4   = ZERO                                ! Solid (NH4)2SO4
         CNH4NO3   = ZERO                                ! Solid NH4NO3
         CNH4CL    = ZERO                                ! Solid NH4Cl
!
!      CALL CALCMR                                     ! Water content
!
!      WRITE(*,*) 'MOLAL ',MOLAL
         MOLALR(2) = 0.5*W(1)                          ! NA2SO4
         IF (REAL(W(2)-0.5d0*W(1)) .GT. ZERO) THEN
            TOTS4     = W(2)                         ! Total SO4
            MOLALR(4) = W(2)-0.5d0*W(1)              ! (NH4)2SO4
            FRNH4     = MAXCR(PSI4, ZERO)
         ELSE
            TOTS4     = 0.5d0*W(1)                   ! Total SO4
            MOLALR(4) = ZERO          ! (NH4)2SO4
            FRNH4     = MAXCR(2.d0*W(2)-W(1) + PSI4, ZERO)
         ENDIF
         IF (REAL(PSI5) .LT. REAL(FRNH4)) THEN
            MOLALR(5) = PSI5
            FRNH4     = MAXCR(FRNH4 - PSI5, ZERO)
         ELSE 
            MOLALR(5) = FRNH4
            FRNH4     = ZERO
         ENDIF
         MOLALR(6) = MINCOMP(PSI6, FRNH4)                  ! NH4CL
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!         WRITE(*,*) 'After CALCMR: WATER ',WATER
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
            TST = .TRUE.
         ELSE 
            TST = .FALSE.
         ENDIF
!      CALL CALCACT 
         I = I + 1
!
      ENDDO
!
! *** CALCULATE FUNCTION VALUE FOR OUTER LOOP ***************************
!
20    FG5A = MOLAL(1)*MOLAL(4)/GHCL/A6 - ONE
!CC         FUNCG5A = MOLAL(3)*MOLAL(4)/GHCL/GNH3/A6/A4 - ONE
!
      RETURN
!
! *** END OF FUNCTION FUNCG5A *******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCG5A
! *** CASE G5
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM POOR (SODRAT < 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCG5AB (X, FG5AB)
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST
      INTEGER SO4FLG
      COMPLEX(8) FG5A
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
      PSI6   = X
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
!      WRITE(*,*) 'NSWEEP ',NSWEEP,'WATER',WATER
      DO I = 1,2
!
!      IF (I.GT.1) CALL CALCACT3P
!      WRITE(*,*) 'GAMA ', GAMA
!
      A1  = XK5 *(WATER/GAMA(2))**3.0
      A2  = XK7 *(WATER/GAMA(4))**3.0
      A4  = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
      A5  = XK4 *R*TEMP*(WATER/GAMA(10))**2.0
      A6  = XK3 *R*TEMP*(WATER/GAMA(11))**2.0
      AKK = A4*A6
!
!  CALCULATE DISSOCIATION QUANTITIES
!
      IF (REAL(CHI5).GE.TINY) THEN
         PSI5 = PSI6*CHI5/(A6/A5*(CHI6-PSI6) + PSI6)
      ELSE
         PSI5 = TINY
      ENDIF
!
!CC      IF(CHI4.GT.TINY) THEN
      IF(REAL(W(2)).GT.TINY) THEN       ! Accounts for NH3 evaporation
         BB   =-(CHI4 + PSI6 + PSI5 + 1.d0/A4)
         CC   = CHI4*(PSI5+PSI6) - 2.d0*PSI2/A4
         DD   = MAXCR(BB*BB-4.d0*CC,ZERO)           ! Patch proposed by Uma Shankar, 19/11/01
         PSI4 =0.5d0*(-BB - SQRT(DD))
      ELSE
         PSI4 = TINY
      ENDIF
!
! *** CALCULATE SPECIATION ********************************************
!
      MOLAL (2) = W(1)                                ! NAI
!      MOLAL (3) = 2.0*PSI2 + PSI4                     ! NH4I
      MOLAL (4) = PSI6                                ! CLI
      IF (REAL(W(2)-0.5d0*W(1)) .GT. ZERO) THEN
         MOLAL(3) = 2.d0*W(2) - W(1) + PSI4
         MOLAL(5) = W(2)                             ! SO4I
      ELSE
         MOLAL(3) = PSI4
         MOLAL(5) = 0.5d0*W(1)                       ! SO4I
      ENDIF
      MOLAL (6) = ZERO
      MOLAL (7) = PSI5                                ! NO3I
!
!      SMIN      = 2.d0*MOLAL(5)+MOLAL(7)+MOLAL(4)-MOLAL(2)-MOLAL(3)
      SMIN     = PSI5 + PSI6 - PSI4
      CALL CALCPH (SMIN, HI, OHI)
      MOLAL (1) = HI
! 
      GNH3      = MAXCR(CHI4 - PSI4, TINY)              ! Gas NH3
      GHNO3     = MAXCR(CHI5 - PSI5, TINY)              ! Gas HNO3
      GHCL      = MAXCR(CHI6 - PSI6, TINY)              ! Gas HCl
!
      CNH42S4   = ZERO                                ! Solid (NH4)2SO4
      CNH4NO3   = ZERO                                ! Solid NH4NO3
      CNH4CL    = ZERO                                ! Solid NH4Cl
!
!      CALL CALCMR                                     ! Water content
!
!      WRITE(*,*) 'MOLAL ',MOLAL
         MOLALR(2) = 0.5*W(1)                          ! NA2SO4
         IF (REAL(W(2)-0.5d0*W(1)) .GT. ZERO) THEN
            TOTS4     = W(2)                         ! Total SO4
            MOLALR(4) = W(2)-0.5d0*W(1)              ! (NH4)2SO4
            FRNH4     = MAXCR(PSI4, ZERO)
         ELSE
            TOTS4     = 0.5d0*W(1)                   ! Total SO4
            MOLALR(4) = ZERO          ! (NH4)2SO4
            FRNH4     = MAXCR(2.d0*W(2)-W(1) + PSI4, ZERO)
         ENDIF
         IF (REAL(PSI5) .LT. REAL(FRNH4)) THEN
            MOLALR(5) = PSI5
            FRNH4     = MAXCR(FRNH4 - PSI5, ZERO)
         ELSE 
            MOLALR(5) = FRNH4
            FRNH4     = ZERO
         ENDIF
         MOLALR(6) = MINCOMP(PSI6, FRNH4)                  ! NH4CL
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!         WRITE(*,*) 'After CALCMR: WATER ',WATER
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3P  
      ENDDO
!
! *** CALCULATE FUNCTION VALUE FOR OUTER LOOP ***************************
!
20    FG5AB = MOLAL(1)*MOLAL(4)/GHCL/A6 - ONE
!CC         FUNCG5A = MOLAL(3)*MOLAL(4)/GHCL/GNH3/A6/A4 - ONE
!
      RETURN
!
! *** END OF FUNCTION FUNCG5A *******************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCG5A
! *** CASE G5
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM POOR (SODRAT < 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCG5AP (X1, Y2)
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST
      DOUBLE PRECISION FEPS, LAMDA
      COMPLEX(8) WP(5),  X1, Y2
      COMPLEX(8) AERLIQ(12), GAS(3)
      CHARACTER ERRINF*25
      INTEGER ERRSTKI(25)
      CHARACTER(40) ERRMSGI(25)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** SETUP PARAMETERS ************************************************
!
!      W(I) = WP(I)
      FEPS   = 1.d-5
      CHI1   = 0.5d0*W(1)
      CHI2   = MAXCR(W(2)-0.5d0*W(1), ZERO)
      CHI3   = ZERO
      CHI4   = MAXCR(W(3)-2.D0*CHI2, ZERO)
      CHI5   = W(4)
      CHI6   = W(5)
! 
      PSI1   = CHI1
      PSI2   = CHI2
      I      = 1
      PSI6   = X1
!
! *** NEWTON-RAPHSON DETERMINATION OF ROOT **********************
!
      XT  = X1
      XTD = 1.D0
!
      CALL FUNCG5AB_GNRD(XT, XTD, Y1, Y1D)
      X2 = XT - (Y1/(Y1D*1.d0))
      CALL FUNCG5AB(X2,Y2)
!      CALL FUNCG5AB(XT,Y2)
!
      IF (absire(Y2) .GT. 10.d0*FEPS) THEN
         !WRITE(*, '(A,E12.5,A,E12.5)')'Error: X2',REAL(X2),
         !&            'Y2',REAL(Y2)
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCG5 (',real(Y2),')'
         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
         RETURN
      ENDIF
!
      IF (REAL(MOLAL(1)).GT.TINY .AND. REAL(MOLAL(5)).GT.TINY) THEN
         CALL CALCHS4 (MOLAL(1), MOLAL(5), (0.D0,0.D0), DELTA)
         MOLAL(1) = MOLAL(1) - DELTA                     ! H+   EFFECT
         MOLAL(5) = MOLAL(5) - DELTA                     ! SO4  EFFECT
         MOLAL(6) = DELTA                                ! HSO4 EFFECT
      ENDIF
!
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
      GAS(1) = GNH3                ! Gaseous aerosol species
      GAS(2) = GHNO3
      GAS(3) = GHCL
! 
!
! *** END OF FUNCTION FUNCG5A *******************************************
!
      END

!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCH6
! *** CASE H6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM RICH (SODRAT >= 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCH6
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST1, TST2, TST
      DOUBLE PRECISION FEPS
      COMPLEX(8) WP(5), AERLIQ(12), GAS(3), X3
      CHARACTER ERRINF*25
      INTEGER ERRSTKI(25)
      CHARACTER(40) ERRMSGI(25)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               CHI9, CHI10, CHI11, CHI12, CHI13, CHI14, CHI15,
!     &               CHI16, CHI17, PSI1, PSI2, PSI3, PSI4, PSI5, PSI6,
!     &               PSI7, PSI8, PSI9, PSI10, PSI11, PSI12, PSI13,
!     &               PSI14, PSI15, PSI16, PSI17, A1, A2, A3, A4, A5, A6,
!     &               A7, A8, A9, A10, A11, A12, A13, A14, A15, A16, A17
!
! *** SETUP PARAMETERS ************************************************
!
      CALAOU = .TRUE.   
      TST1   = .TRUE.
      TST2   = .TRUE.
      CHI1   = W(2)                                ! CNA2SO4
      CHI2   = ZERO                                ! CNH42S4
      CHI3   = ZERO                                ! CNH4CL
      FRNA   = MAXCR (W(1)-2.D0*W(2), ZERO)       
      CHI8   = MINCOMP (FRNA, W(4))                    ! CNANO3
!      IF (REAL(W(4)) .LT. REAL(FRNA)) THEN
!         WRITE(*,*) 'CHI8',CHI8
!      ENDIF
      CHI4   = W(3)                                ! NH3(g)
!      CHI5   = MAX (W(4)-CHI8, ZERO)               ! HNO3(g)
!      CHI7   = MIN (MAX(FRNA-CHI8, ZERO), W(5))    ! CNACL
!      CHI6   = MAX (W(5)-CHI7, ZERO)               ! HCL(g)
      IF (REAL(FRNA) .LT. REAL(W(4))) THEN
         CHI5 = MAXCR(W(4)-FRNA, ZERO)
         CHI7 = MINCR(W(5), ZERO)
         CHI6 = MAXCR(W(5), ZERO)
      ELSE 
         CHI5 = ZERO
         IF (REAL(MAXCR(FRNA-W(4),ZERO)) .LT. REAL(W(5))) THEN
            CHI7 = MAXCR(FRNA-W(4),ZERO)
            CHI6 = MAXCR(W(5)-CHI7,ZERO)
         ELSE
            CHI7 = W(5)
            CHI6 = ZERO
         ENDIF
      ENDIF
!
      PSI6LO = TINY                  
      PSI6HI = CHI6-TINY    ! MIN(CHI6-TINY, CHI4)
!
! *** INITIAL VALUES FOR BISECTION ************************************
!
      X1 = PSI6LO
      CALL FUNCH6A (X1, Y1)
      IF (ABSIRE(Y1).LE.EPS .OR. REAL(CHI6).LE.TINY) THEN
         X3 = X1
         Y3 = Y1 
         GOTO 50  
      ENDIF
!
! *** ROOT TRACKING ; FOR THE RANGE OF HI AND LO **********************
!
      I = 1
      X2 = X1
      Y2 = Y1
      DX = (PSI6HI-PSI6LO)/FLOAT(NDIV)
      DO WHILE ((I.LE.NDIV) .AND. TST1)
         X1 = X2
         Y2 = Y2         
         X2 = X1+DX 
         CALL FUNCH6A (X2, Y2)
         IF ((REAL(Y1) .LT. ZERO) .AND. (REAL(Y2) .GT. ZERO)) THEN
             TST1 = .FALSE.! (Y1*Y2.LT.ZERO)
         ENDIF
         I = I+1
      ENDDO 
!
! *** NO SUBDIVISION WITH SOLUTION; IF ABS(Y2)<EPS SOLUTION IS ASSUMED
!
      IF ((ABSIRE(Y2).GT.REAL(EPS)).AND.TST1.AND.(I.GT.NDIV+1)) THEN
         CALL RSTGAMP
         CALL FUNCH6A (PSI6LO, Y3)
         X3 = PSI6LO
         CALL PUSHERR (0002, 'CALCH6')    ! WARNING ERROR: NO CONVERGENCE
!         WRITE(*,*) 'No subdivision with solution found'      
         GOTO 50
      ENDIF
!
! *** PERFORM BISECTION ***********************************************
!
      I = 1
      TST2 = .TRUE.
      FEPS = 1.D-5
      DO WHILE ((I .LE. MAXIT) .AND. TST2)
         X3 = 0.5*(X1+X2)
         CALL RSTGAMP
         CALL FUNCH6A (X3, Y3)
         IF (SIGN(1.d0,REAL(Y1))*SIGN(1.d0,REAL(Y3)) .LE. ZERO) THEN  ! (Y1*Y3 .LE. ZERO)
            Y2    = Y3
            X2    = X3
         ELSE
            Y1    = Y3
            X1    = X3
         ENDIF
         IF ((ABSIRE(X2-X1) .LE. REAL(EPS*X1)) .AND. 
     &       (ABSIRE(Y3).LT.FEPS)) THEN
            TST2 = .FALSE.
         ENDIF
         I = I+1
      ENDDO
      IF ((I.GT.(MAXIT+1)) .AND. TST2) THEN
         CALL PUSHERR (0002, 'CALCH6')    ! WARNING ERROR: NO CONVERGENCE
      ENDIF
!
! *** CONVERGED ; RETURN **********************************************
!
      X3 = 0.5*(X1+X2)
      CALL RSTGAMP
      CALL FUNCH6A (X3, Y3)
! 
! *** CALCULATE HSO4 SPECIATION AND RETURN *******************************
!
50    CONTINUE
!
!      IF (ABSIRE(Y3).GT. FEPS) THEN
!         WRITE(ERRINF, '(A,E12.5,A)') 'CALCH6 (',REAL(Y3),')'
!         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
!         RETURN
!      ENDIF
!
      CALL FUNCH6AP(X3, Y3)
      CALL ISERRINF (ERRSTKI, ERRMSGI, NOFER, STKOFL) ! Obtain error stack
      IF (NOFER.EQ.0) THEN ! No errors
          NONPHYS = .FALSE.
      ELSE
          NONPHYS = .TRUE.
!          WRITE(*,*) 'Setting NONPHYS to TRUE'
!          PAUSE
!          WRITE(*,*) 'After pause'
      ENDIF
!      
!      IF (MOLAL(1).GT.TINY .AND. MOLAL(5).GT.TINY) THEN
!         CALL CALCHS4 (MOLAL(1), MOLAL(5), ZERO, DELTA)
!         MOLAL(1) = MOLAL(1) - DELTA                     ! H+   EFFECT
!         MOLAL(5) = MOLAL(5) - DELTA                     ! SO4  EFFECT
!         MOLAL(6) = DELTA                                ! HSO4 EFFECT
!      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE CALCH6 ******************************************
!
      END




!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCH6A
! *** CASE H6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM RICH (SODRAT >= 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCH6A (X, FH6A)
      INCLUDE 'isrpia_comp.inc'
!
      LOGICAL TST
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               CHI9, CHI10, CHI11, CHI12, CHI13, CHI14, CHI15,
!     &               CHI16, CHI17, PSI1, PSI2, PSI3, PSI4, PSI5, PSI6,
!     &               PSI7, PSI8, PSI9, PSI10, PSI11, PSI12, PSI13,
!     &               PSI14, PSI15, PSI16, PSI17, A1, A2, A3, A4, A5, A6,
!     &               A7, A8, A9, A10, A11, A12, A13, A14, A15, A16, A17
!
! *** SETUP PARAMETERS ************************************************
!
      I      = 1
      PSI6   = X
      PSI1   = CHI1
      PSI2   = ZERO
      PSI3   = ZERO
      PSI7   = CHI7
      PSI8   = CHI8 
      FRST   = .TRUE.
      CALAIN = .TRUE.
      TST    = .TRUE.
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      DO WHILE ((I .LE. NSWEEP) .AND. TST)
!
      A1  = XK5 *(WATER/GAMA(2))**3.0
      A4  = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
      A5  = XK4 *R*TEMP*(WATER/GAMA(10))**2.0
      A6  = XK3 *R*TEMP*(WATER/GAMA(11))**2.0
      A7  = XK8 *(WATER/GAMA(1))**2.0
      A8  = XK9 *(WATER/GAMA(3))**2.0
      A9  = XK1*WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!
!  CALCULATE DISSOCIATION QUANTITIES
!
      PSI5 = CHI5*(PSI6+PSI7) - A6/A5*PSI8*(CHI6-PSI6-PSI3)
      PSI5 = PSI5/(A6/A5*(CHI6-PSI6-PSI3) + PSI6 + PSI7)
      PSI5 = MAXCR(PSI5, TINY)
!
      IF (REAL(W(3)).GT.TINY .AND. REAL(WATER).GT.TINY) THEN  ! First try 3rd order soln
         BB   =-(CHI4 + PSI6 + PSI5 + 1.d0/A4)
         CC   = CHI4*(PSI5+PSI6)
         DD   = BB*BB-4.d0*CC
         PSI4 =0.5d0*(-BB - SQRT(DD))
         PSI4 = MINCOMP(PSI4,CHI4)
      ELSE
         PSI4 = TINY
      ENDIF
!
! *** CALCULATE SPECIATION ********************************************
!
      MOLAL (2) = PSI8 + PSI7 + 2.D0*PSI1               ! NAI
      MOLAL (3) = PSI4                                  ! NH4I
      MOLAL (4) = PSI6 + PSI7                           ! CLI
      MOLAL (5) = PSI2 + PSI1                           ! SO4I
      MOLAL (6) = ZERO                                  ! HSO4I
      MOLAL (7) = PSI5 + PSI8                           ! NO3I
!
!      SMIN      = 2.d0*MOLAL(5)+MOLAL(7)+MOLAL(4)-MOLAL(2)-MOLAL(3)
      SMIN      = 2.d0*PSI2 + PSI5 + PSI6 - PSI4
      CALL CALCPH (SMIN, HI, OHI)
      MOLAL (1) = HI
! 
      GNH3      = MAXCR(CHI4 - PSI4, TINY)
      GHNO3     = MAXCR(CHI5 - PSI5, TINY)
      GHCL      = MAXCR(CHI6 - PSI6, TINY)
!
      CNH42S4   = ZERO
      CNH4NO3   = ZERO
      CNACL     = MAXCR(CHI7 - PSI7, ZERO)
      CNANO3    = MAXCR(CHI8 - PSI8, ZERO)
      CNA2SO4   = MAXCR(CHI1 - PSI1, ZERO) 
!
      CALL CALCMR                                    ! Water content
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
      IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
         TST = .TRUE.
      ELSE 
         TST = .FALSE.
      ENDIF
      CALL CALCACT3
      I = I + 1
      ENDDO
!
! *** CALCULATE FUNCTION VALUE FOR OUTER LOOP ***************************
!
      FH6A = MOLAL(3)*MOLAL(4)/GHCL/GNH3/A6/A4 - ONE
!
      RETURN
!
! *** END OF FUNCTION FUNCH6A *******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCH6AB
! *** CASE H6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM RICH (SODRAT >= 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCH6AP (X1, Y2)
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) AERLIQ(12), GAS(3), WP(5)
      COMPLEX(8) X1, X2, XT, XTD, Y1, Y1D
      DOUBLE PRECISION FEPS
      CHARACTER ERRINF*25
      INTEGER ERRSTKI(25)
      CHARACTER(40) ERRMSGI(25)
!
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               CHI9, CHI10, CHI11, CHI12, CHI13, CHI14, CHI15,
!     &               CHI16, CHI17, PSI1, PSI2, PSI3, PSI4, PSI5, PSI6,
!     &               PSI7, PSI8, PSI9, PSI10, PSI11, PSI12, PSI13,
!     &               PSI14, PSI15, PSI16, PSI17, A1, A2, A3, A4, A5, A6,
!     &               A7, A8, A9, A10, A11, A12, A13, A14, A15, A16, A17
!
! *** SETUP PARAMETERS ************************************************
!
!      W      = WP
      FEPS   = 1.d-5
      CHI1   = W(2)                                ! CNA2SO4
      CHI2   = ZERO                                ! CNH42S4
      CHI3   = ZERO                                ! CNH4CL
      FRNA   = MAXCR (W(1)-2.D0*W(2), ZERO)       
      CHI8   = MINCOMP (FRNA, W(4))                    ! CNANO3
      CHI4   = W(3)                                ! NH3(g)
!      CHI5   = MAX (W(4)-CHI8, ZERO)               ! HNO3(g)
!      CHI7   = MIN (MAX(FRNA-CHI8, ZERO), W(5))    ! CNACL
!      CHI6   = MAX (W(5)-CHI7, ZERO)               ! HCL(g)
      IF (REAL(FRNA) .LT. REAL(W(4))) THEN
         CHI5 = MAXCR(W(4)-FRNA, ZERO)
         CHI7 = MINCR(W(5),ZERO)
         CHI6 = MAXCR(W(5),ZERO)
      ELSE 
         CHI5 = ZERO
         IF (REAL(MAXCR(FRNA-W(4),ZERO)) .LT. REAL(W(5))) THEN
            CHI7 = MAXCR(FRNA-W(4),ZERO)
            CHI6 = MAXCR(W(5)-CHI7,ZERO)
         ELSE
            CHI7 = W(5)
            CHI6 = ZERO
         ENDIF
      ENDIF
!
      PSI1   = CHI1
      PSI2   = ZERO
      PSI3   = ZERO
      PSI7   = CHI7
      PSI8   = CHI8 
      PSI6   = X1
!
! *** NEWTON-RAPHSON DETERMINATION OF ROOT **********************
!
      XT  = X1
      XTD = 1.D0
      CALL FUNCH6AB_HNRD(XT, XTD, Y1, Y1D)
      X2 = XT - (Y1/(Y1D*1.d0))
      CALL FUNCH6AB(X2,Y2)
!
      IF (abs(Y2).GT. 10.d0*FEPS) THEN
         !WRITE(*, '(A,E12.5,A,E12.5)')'Error: X2',REAL(X2),
         !&            'Y2',REAL(Y2)
         WRITE(ERRINF, '(A,E12.5,A)') 'CALCH6 (',REAL(Y2),')'
         CALL PUSHERR (0104, ERRINF)    ! WARNING ERROR: NO CONVERGENCE
         RETURN
      ENDIF
!
!      CALL FUNCH6AB(XT,Y2)
!
      IF (REAL(MOLAL(1)).GT.TINY .AND. REAL(MOLAL(5)).GT.TINY) THEN
         CALL CALCHS4 (MOLAL(1), MOLAL(5), (0.D0,0.D0), DELTA)
         MOLAL(1) = MOLAL(1) - DELTA                     ! H+   EFFECT
         MOLAL(5) = MOLAL(5) - DELTA                     ! SO4  EFFECT
         MOLAL(6) = DELTA                                ! HSO4 EFFECT
      ENDIF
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
      GAS(1) = GNH3                ! Gaseous aerosol species
      GAS(2) = GHNO3
      GAS(3) = GHCL
!
! *** END OF FUNCTION FUNCH6A *******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE FUNCH6AB
! *** CASE H6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0) ; SODIUM RICH (SODRAT >= 2.0)
!     2. THERE IS BOTH A LIQUID & SOLID PHASE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NH4CL, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE FUNCH6AB (X, FH6AB)
      INCLUDE 'isrpia_comp.inc'
!
      INTEGER J
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               CHI9, CHI10, CHI11, CHI12, CHI13, CHI14, CHI15,
!     &               CHI16, CHI17, PSI1, PSI2, PSI3, PSI4, PSI5, PSI6,
!     &               PSI7, PSI8, PSI9, PSI10, PSI11, PSI12, PSI13,
!     &               PSI14, PSI15, PSI16, PSI17, A1, A2, A3, A4, A5, A6,
!     &               A7, A8, A9, A10, A11, A12, A13, A14, A15, A16, A17
!
! *** SETUP PARAMETERS ************************************************
!
      PSI6   = X
      PSI1   = CHI1
      PSI2   = ZERO
      PSI3   = ZERO
      PSI7   = CHI7
      PSI8   = CHI8 
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      DO I = 1,2
!
         A1  = XK5 *(WATER/GAMA(2))**3.0
         A4  = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2.0
         A5  = XK4 *R*TEMP*(WATER/GAMA(10))**2.0
         A6  = XK3 *R*TEMP*(WATER/GAMA(11))**2.0
         A7  = XK8 *(WATER/GAMA(1))**2.0
         A8  = XK9 *(WATER/GAMA(3))**2.0
         A9  = XK1*WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!
!  CALCULATE DISSOCIATION QUANTITIES
!
         PSI5 = CHI5*(PSI6+PSI7) - A6/A5*PSI8*(CHI6-PSI6-PSI3)
         PSI5 = PSI5/(A6/A5*(CHI6-PSI6-PSI3) + PSI6 + PSI7)
         PSI5 = MAXCR(PSI5, TINY)
!
         IF (REAL(W(3)).GT.TINY .AND. REAL(WATER).GT.TINY) THEN  ! First try 3rd order soln
            BB   =-(CHI4 + PSI6 + PSI5 + 1.d0/A4)
            CC   = CHI4*(PSI5+PSI6)
            DD   = BB*BB-4.d0*CC
            PSI4 =0.5d0*(-BB - SQRT(DD))
            PSI4 = MINCOMP(PSI4,CHI4)
         ELSE
            PSI4 = TINY
         ENDIF
!
! *** CALCULATE SPECIATION ********************************************
!
         MOLAL (2) = PSI8 + PSI7 + 2.D0*PSI1               ! NAI
         MOLAL (3) = PSI4                                  ! NH4I
         MOLAL (4) = PSI6 + PSI7                           ! CLI
         MOLAL (5) = PSI2 + PSI1                           ! SO4I
         MOLAL (6) = ZERO                                  ! HSO4I
         MOLAL (7) = PSI5 + PSI8                           ! NO3I
!
!      SMIN      = 2.d0*MOLAL(5)+MOLAL(7)+MOLAL(4)-MOLAL(2)-MOLAL(3)
         SMIN      = 2.d0*PSI2 + PSI5 + PSI6 - PSI4
         CALL CALCPH (SMIN, HI, OHI)
         MOLAL (1) = HI
! 
         GNH3      = MAXCR(CHI4 - PSI4, TINY)
         GHNO3     = MAXCR(CHI5 - PSI5, TINY)
         GHCL      = MAXCR(CHI6 - PSI6, TINY)
! 
         CNH42S4   = ZERO
         CNH4NO3   = ZERO
         CNACL     = MAXCR(CHI7 - PSI7, ZERO)
         CNANO3    = MAXCR(CHI8 - PSI8, ZERO)
         CNA2SO4   = MAXCR(CHI1 - PSI1, ZERO) 
!
!      CALL CALCMR                                    ! Water content
!
! *** NA-NH4-SO4-NO3-CL SYSTEM ; SULFATE POOR ; SODIUM RICH CASE
! *** RETREIVE DISSOLVED SALTS DIRECTLY FROM COMMON BLOCK /SOLUT/
!
         MOLALR(1) = PSI7                                  ! NACL 
         MOLALR(2) = PSI1                                  ! NA2SO4
         MOLALR(3) = PSI8                                  ! NANO3
         MOLALR(4) = ZERO                                  ! (NH4)2SO4
!         FRNO3     = MAX(MOLAL(7) - MOLALR(3), ZERO)       ! "FREE" NO3
         FRNO3     = MAXCR(PSI5, ZERO)
!         FRCL      = MAX(MOLAL(4) - MOLALR(1), ZERO)       ! "FREE" CL
         FRCL      = MAXCR(PSI6, ZERO)
!         MOLALR(5) = MIN(MOLAL(3),FRNO3)                   ! NH4NO3
!         FRNH4     = MAX(MOLAL(3) - MOLALR(5), ZERO)       ! "FREE" NH3
!         MOLALR(6) = MIN(FRCL, FRNH4)                      ! NH4CL
         IF (REAL(PSI4) .LT. REAL(FRNO3)) THEN
            MOLALR(5) = PSI4
            FRNH4     = ZERO 
            MOLALR(6) = MINCR(FRCL, ZERO)
         ELSE 
            MOLALR(5) = FRNO3
            FRNH4     = MAXCR(PSI4-FRNO3,ZERO)
            MOLALR(6) = MINCOMP(FRCL, FRNH4)
         ENDIF
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3P
      ENDDO
!
! *** CALCULATE FUNCTION VALUE FOR OUTER LOOP ***************************
!
      FH6AB = MOLAL(3)*MOLAL(4)/GHCL/GNH3/A6/A4 - ONE
!
      RETURN
!
! *** END OF FUNCTION FUNCH6A *******************************************
!
      END



!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCI6
! *** CASE I6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, NO FREE ACID (1.0 <= SULRAT < 2.0)
!     2. SOLID & LIQUID AEROSOL POSSIBLE
!     3. SOLIDS POSSIBLE : (NH4)2SO4, NA2SO4
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCI6
      INCLUDE 'isrpia_comp.inc'
!      COMMON /SOLUT/ CHI1, CHI2, CHI3, CHI4, CHI5, CHI6, CHI7, CHI8,
!     &               PSI1, PSI2, PSI3, PSI4, PSI5, PSI6, PSI7, PSI8,
!     &               A1,   A2,   A3,   A4,   A5,   A6,   A7,   A8
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
! *** FIND DRY COMPOSITION **********************************************
!
!      CALL CALCI1A
!
! *** CALCULATE NON VOLATILE SOLIDS ***********************************
!
      CNA2SO4 = 0.5D0*W(1)
      CNH4HS4 = ZERO
      CNAHSO4 = ZERO
      CNH42S4 = ZERO
      FRSO4   = MAXCR(W(2)-CNA2SO4, ZERO)
!
      CLC     = MINCOMP(W(3)/3.D0, FRSO4/2.D0)
      FRSO4   = MAXCR(FRSO4-2.D0*CLC, ZERO)
      FRNH4   = MAXCR(W(3)-3.D0*CLC,  ZERO)
!
      IF (REAL(FRSO4).LE.TINY) THEN
         CLC     = MAXCR(CLC - FRNH4, ZERO)
         CNH42S4 = 2.D0*FRNH4

      ELSEIF (REAL(FRNH4).LE.TINY) THEN
         CNH4HS4 = 3.D0*MINCOMP(FRSO4, CLC)
         CLC     = MAXCR(CLC-FRSO4, ZERO)
         IF (REAL(CNA2SO4).GT.TINY) THEN
            FRSO4   = MAXCR(FRSO4-CNH4HS4/3.D0, ZERO)
            CNAHSO4 = 2.D0*FRSO4
            CNA2SO4 = MAXCR(CNA2SO4-FRSO4, ZERO)
         ENDIF
      ENDIF
!
! *** CALCULATE GAS SPECIES *********************************************
!
      GHNO3 = W(4)
      GHCL  = W(5)
      GNH3  = ZERO
!
! *** SETUP PARAMETERS ************************************************
!
      CHI1 = CNH4HS4               ! Save from CALCI1 run
      CHI2 = CLC    
      CHI3 = CNAHSO4
      CHI4 = CNA2SO4
      CHI5 = CNH42S4
!
      PSI1 = CNH4HS4               ! ASSIGN INITIAL PSI's
      PSI2 = CLC   
      PSI3 = CNAHSO4
      PSI4 = CNA2SO4
      PSI5 = CNH42S4
!
      CALAOU = .TRUE.              ! Outer loop activity calculation flag
      FRST   = .TRUE.
      CALAIN = .TRUE.
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      J = 1
      DO WHILE ((J.LE.NSWEEP).AND.(CALAIN))
!
         A6 = XK1 *WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.
!
!  CALCULATE DISSOCIATION QUANTITIES
!
         BB   = PSI2 + PSI4 + PSI5 + A6                    ! PSI6
         CC   =-A6*(PSI2 + PSI3 + PSI1)
         DD   = BB*BB - 4.D0*CC
         PSI6 = 0.5D0*(-BB + SQRT(DD))
!
! *** CALCULATE SPECIATION ********************************************
!
         MOLAL (1) = PSI6                                    ! HI
         MOLAL (2) = 2.D0*PSI4 + PSI3                        ! NAI
         MOLAL (3) = 3.D0*PSI2 + 2.D0*PSI5 + PSI1            ! NH4I
         MOLAL (5) = PSI2 + PSI4 + PSI5 + PSI6               ! SO4I
         MOLAL (6) = PSI2 + PSI3 + PSI1 - PSI6               ! HSO4I
         CLC       = ZERO
         CNAHSO4   = ZERO
         CNA2SO4   = CHI4 - PSI4
         CNH42S4   = ZERO
         CNH4HS4   = ZERO
!      CALL CALCMR                                         ! Water content
         MOLALR(04) = PSI5                                 ! (NH4)2SO4
         MOLALR(02) = PSI4                                 ! NA2SO4
         MOLALR(09) = PSI1                                 ! NH4HSO4
         MOLALR(12) = PSI3                                 ! NAHSO4
         MOLALR(13) = PSI2                                 ! LC
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO I=1,NPAIR
            WATER = WATER + MOLALR(I)/M0(I)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         J = J+1
      ENDDO
!      WRITE(*,*) 'J',J, 'NSWEEP ',NSWEEP
      IF (CALAIN .AND. (J .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCI6')    ! WARNING ERROR: NO SOLUTION
      ENDIF
! 
20    RETURN
!
! *** END OF SUBROUTINE CALCI6 *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCJ3
! *** CASE J3
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE RICH, FREE ACID (SULRAT < 1.0)
!     2. THERE IS ONLY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
! *** UPDATED BY CHRISTOS FOUNTOUKIS
!
!=======================================================================
!
      SUBROUTINE CALCJ3
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) LAMDA, KAPA
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
      DOUBLE PRECISION ABSIRE
!
!
! *** SETUP PARAMETERS ************************************************
!
      CALAOU = .TRUE.              ! Outer loop activity calculation flag
      FRST   = .TRUE.
      CALAIN = .TRUE.
!
      LAMDA  = MAXCR(W(2) - W(3) - W(1), TINY)  ! FREE H2SO4
      CHI1   = W(1)                           ! NA TOTAL as NaHSO4
      CHI2   = W(3)                           ! NH4 TOTAL as NH4HSO4
      PSI1   = CHI1
      PSI2   = CHI2                           ! ALL NH4HSO4 DELIQUESCED
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      J = 1
      DO WHILE ((J.LE.NSWEEP).AND.(CALAIN))
!
         A3 = XK1  *WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.0
!
!  CALCULATE DISSOCIATION QUANTITIES
!
         BB   = A3+LAMDA                        ! KAPA
         CC   =-A3*(LAMDA + PSI1 + PSI2)
         DD   = BB*BB-4.D0*CC
         KAPA = 0.5D0*(-BB+SQRT(DD))
!
! *** CALCULATE SPECIATION ********************************************
!
         MOLAL (1) = LAMDA + KAPA                 ! HI
         MOLAL (2) = PSI1                         ! NAI
         MOLAL (3) = PSI2                         ! NH4I
         MOLAL (4) = ZERO                         ! CLI
         MOLAL (5) = KAPA                         ! SO4I
         MOLAL (6) = LAMDA + PSI1 + PSI2 - KAPA   ! HSO4I
         MOLAL (7) = ZERO                         ! NO3I
!
         CNAHSO4   = ZERO
         CNH4HS4   = ZERO
!
!      CALL CALCMR                              ! Water content
!
         MOLALR(09) = MOLAL(3)                             ! NH4HSO4
         MOLALR(12) = MOLAL(2)                             ! NAHSO4
         MOLALR(07) = MOLAL(5)+MOLAL(6)-MOLAL(3)-MOLAL(2)  ! H2SO4
         MOLALR(07) = MAXCR(MOLALR(07),ZERO)
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO I=1,NPAIR
            WATER = WATER + MOLALR(I)/M0(I)
         ENDDO
         WATER = MAXCR(WATER, TINY2) ! slc.water.dbg
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         J = J+1
      ENDDO
      IF (CALAIN .AND. (J .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCJ3')    ! WARNING ERROR: NO SOLUTION
      ENDIF
! 
50    RETURN
!
! *** END OF SUBROUTINE CALCJ3 ******************************************
!
      END
!


