!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP1R
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE REVERSE PROBLEM OF 
!     AN AMMONIUM-SULFATE AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE RATIO AND BY 
!     THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE ISRP1R (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  WI(NCOMP), WTP(NCOMP)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
!
! *** INITIALIZE COMMON BLOCK VARIABLES *********************************
!
      CALL INIT1 (WI, RHI, TEMPI)
!
! *** CALCULATE SULFATE RATIO *******************************************
!
!      IF (REAL(RH).GE.DRNH42S4) THEN         ! WET AEROSOL, NEED NH4 AT SRATIO=2.0
         SULRATW = GETASR(WAER(2), RHI)     ! AEROSOL SULFATE RATIO
!      ELSE
!         SULRATW = 2.0D0                    ! DRY AEROSOL SULFATE RATIO
!      ENDIF
      SULRAT  = WAER(3)/WAER(2)         ! SULFATE RATIO
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************
!
! *** SULFATE POOR 
!
      IF (SULRATW.LE.SULRAT) THEN
!
         SCASE = 'S2'
         CALL CALCS2!(WAERP,GASP,AERLIQP)               ! Only liquid (metastable)
!
! *** SULFATE RICH (NO ACID)
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.SULRATW) THEN
         SCASE = 'B4R'
         CALL CALCB4R!(WAERP,GASP,AERLIQP)            ! Only liquid (metastable)
         SCASE = 'B4R'
!
! *** SULFATE RICH (FREE ACID)
!
      ELSEIF (SULRAT.LT.1.0) THEN             
         SCASE = 'C2R'
         CALL CALCC2R!(WAERP,GASP,AERLIQP)                 ! Only liquid (metastable)
         SCASE = 'C2R'
!
      ENDIF
      RETURN
!
! *** END OF SUBROUTINE ISRP1R *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP2R
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE REVERSE PROBLEM OF 
!     AN AMMONIUM-SULFATE-NITRATE AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE RATIO AND BY
!     THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE ISRP2R (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      DIMENSION WI(NCOMP)
      LOGICAL   TRYLIQ
      INTEGER   ADJCASE
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WTP(NCOMP)
!
! *** INITIALIZE ALL VARIABLES IN COMMON BLOCK **************************
!
!      TRYLIQ = .TRUE.             ! Assume liquid phase, sulfate poor limit 
!
      CALL INIT2 (WI, RHI, TEMPI)
!
! *** CALCULATE SULFATE RATIO *******************************************
!
!      IF (TRYLIQ .AND. RH.GE.DRNH4NO3) THEN ! *** WET AEROSOL
!      IF (REAL(RH).GE.DRNH4NO3) THEN ! *** WET AEROSOL
        SULRATW = GETASR(WAER(2), RHI)     ! LIMITING SULFATE RATIO
!      ELSE
!         SULRATW = 2.0D0                    ! *** DRY AEROSOL
!      ENDIF
      SULRAT = WAER(3)/WAER(2)
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************
!
! *** SULFATE POOR 
!
      IF (SULRATW.LE.SULRAT) THEN                
         SCASE = 'N3'
         CALL CALCN3!(WAERP, GASP, AERLIQP)      ! Only liquid (metastable)
!
! *** SULFATE RICH (NO ACID)
!
!     FOR SOLVING THIS CASE, NITRIC ACID AND AMMONIA IN THE GAS PHASE ARE
!     ASSUMED A MINOR SPECIES, THAT DO NOT SIGNIFICANTLY AFFECT THE 
!     AEROSOL EQUILIBRIUM.
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.SULRATW) THEN 
         SCASE = 'E4R'
         CALL CALCE4R!(WAERP, GASP, AERLIQP)         ! Only liquid (metastable)
         SCASE = 'E4R'
!
! *** SULFATE RICH (FREE ACID)
!
!     FOR SOLVING THIS CASE, NITRIC ACID AND AMMONIA IN THE GAS PHASE ARE
!     ASSUMED A MINOR SPECIES, THAT DO NOT SIGNIFICANTLY AFFECT THE 
!     AEROSOL EQUILIBRIUM.
!
      ELSEIF (SULRAT.LT.1.0) THEN             
         SCASE = 'F2R'
         CALL CALCF2R!(WAERP, GASP, AERLIQP)     ! Only liquid (metastable)
         SCASE = 'F2R'
!
      ENDIF
!
! *** IF SULRATW < SULRAT < 2.0 and WATER = 0 => SULFATE RICH CASE.
!
!      IF (SULRATW.LE.SULRAT .AND. SULRAT.LT.2.0  
!     &                                    .AND. WATER.LE.TINY) THEN
!          TRYLIQ = .FALSE.
!          GOTO 10
!      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE ISRP2R *****************************************
!
      END
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE ISRP3R
! *** THIS SUBROUTINE IS THE DRIVER ROUTINE FOR THE REVERSE PROBLEM OF
!     AN AMMONIUM-SULFATE-NITRATE-CHLORIDE-SODIUM AEROSOL SYSTEM. 
!     THE COMPOSITION REGIME IS DETERMINED BY THE SULFATE & SODIUM 
!     RATIOS AND BY THE AMBIENT RELATIVE HUMIDITY.
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE ISRP3R (WI, RHI, TEMPI)
      INCLUDE 'isrpia_comp.inc'
      DIMENSION WI(NCOMP)
      COMPLEX(8) ::  WAERP(NCOMP), GASP(3), AERLIQP(NIONS+NGASAQ+2)
      COMPLEX(8) ::  WTP(NCOMP)
      LOGICAL   TRYLIQ
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!cC
!cC *** ADJUST FOR TOO LITTLE AMMONIUM AND CHLORIDE ***********************
!cC
!c      WI(3) = MAX (WI(3), 1.D-10)  ! NH4+ : 1e-4 umoles/m3
!c      WI(5) = MAX (WI(5), 1.D-10)  ! Cl-  : 1e-4 umoles/m3
!
! *** INITIALIZE ALL VARIABLES ******************************************
!
!      TRYLIQ = .TRUE.             ! Use liquid phase sulfate poor limit 
!
      CALL ISOINIT3 (WI, RHI, TEMPI) ! COMMON block variables
!cC
!cC *** CHECK IF TOO MUCH SODIUM ; ADJUST AND ISSUE ERROR MESSAGE *********
!cC
!c      REST = 2.D0*WAER(2) + WAER(4) + WAER(5) 
!c      IF (WAER(1).GT.REST) THEN            ! NA > 2*SO4+CL+NO3 ?
!c         WAER(1) = (ONE-1D-6)*REST         ! Adjust Na amount
!c         CALL PUSHERR (0050, 'ISRP3R')     ! Warning error: Na adjusted
!c      ENDIF
!
! *** CALCULATE SULFATE & SODIUM RATIOS *********************************
!
!      IF (TRYLIQ .AND. RH.GE.DRNH4NO3) THEN  ! ** WET AEROSOL
!      IF (REAL(RH).GE.DRNH4NO3) THEN  ! ** WET AEROSOL
         FRSO4   = WAER(2) - WAER(1)/2.0D0     ! SULFATE UNBOUND BY SODIUM
         FRSO4   = MAXCR(FRSO4, TINY)
         SRI     = GETASR(FRSO4, RHI)          ! SULFATE RATIO FOR NH4+
         SULRATW = (WAER(1)+FRSO4*SRI)/WAER(2) ! LIMITING SULFATE RATIO
         SULRATW = MIN(SULRATW, 2.0D0)
!      ELSE
!         SULRATW = 2.0D0                     ! ** DRY AEROSOL
!      ENDIF
      SULRAT = (WAER(1)+WAER(3))/WAER(2)
      SODRAT = WAER(1)/WAER(2)
!
! *** FIND CALCULATION REGIME FROM (SULRAT,RH) **************************
!
! *** SULFATE POOR ; SODIUM POOR
!
      WRITE(*,*) 'SULRAT ',SULRAT,' SULRATW ',SULRATW
      WRITE(*,*) 'SODRAT ',SODRAT
!      PAUSE
      IF (SULRATW.LE.SULRAT .AND. SODRAT.LT.2.0) THEN                
!
         SCASE = 'Q5'
         CALL CALCQ5!(WAERP, GASP, AERLIQP)         ! Only liquid (metastable)
         SCASE = 'Q5'
!
! *** SULFATE POOR ; SODIUM RICH
!
      ELSE IF (SULRAT.GE.SULRATW .AND. SODRAT.GE.2.0) THEN                
!
         SCASE = 'R6'
         CALL CALCR6!(WAERP, GASP, AERLIQP)  ! Only liquid (metastable)
         SCASE = 'R6'
!
! *** SULFATE RICH (NO ACID) 
!
      ELSEIF (1.0.LE.SULRAT .AND. SULRAT.LT.SULRATW) THEN 
         SCASE = 'I6R'
         CALL CALCI6R!(WAERP, GASP, AERLIQP)         ! Only liquid (metastable)
         SCASE = 'I6R'
!
! *** SULFATE RICH (FREE ACID)
!
      ELSEIF (SULRAT.LT.1.0) THEN             
         SCASE = 'J3R'
         CALL CALCJ3R!(WAERP, GASP, AERLIQP)       ! Only liquid (metastable)
         SCASE = 'J3R'
!
      ENDIF
!
! *** IF AFTER CALCULATIONS, SULRATW < SULRAT < 2.0  
!                            and WATER = 0          => SULFATE RICH CASE.
!
!      IF (SULRATW.LE.SULRAT .AND. SULRAT.LT.2.0  
!     &                      .AND. WATER.LE.TINY) THEN
!          TRYLIQ = .FALSE.
!          GOTO 10
!      ENDIF
!
      RETURN
!
! *** END OF SUBROUTINE ISRP3R *****************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCS2
! *** CASE S2
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. LIQUID AEROSOL PHASE ONLY POSSIBLE
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCS2!(WAERP,GASP,AERLIQP,WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  NH4I, NH3GI, NH3AQ
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WTP(NCOMP)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** SETUP PARAMETERS ************************************************
!
      CALAOU   =.TRUE.     ! Outer loop activity calculation flag
      FRST     =.TRUE.
      CALAIN   =.TRUE.
!
! *** CALCULATE WATER CONTENT *****************************************
!
      MOLALR(4)= MINCOMP(WAER(2), 0.5d0*WAER(3))
      WATER    = MOLALR(4)/M0(4)  ! ZSR correlation
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      I = 1
      DO WHILE ((I .LE. NSWEEP).AND.(CALAIN))
!C         A21  = XK21*WATER*R*TEMP
         A2   = XK2 *R*TEMP/XKW/RH*(GAMA(8)/GAMA(9))**2.
         AKW  = XKW *RH*WATER*WATER
!
         NH4I = WAER(3)
         SO4I = WAER(2)
         HSO4I= ZERO
!
         CALL CALCPH (2.D0*SO4I - NH4I, HI, OHI)    ! Get pH
!
         NH3AQ = ZERO                               ! AMMONIA EQUILIBRIUM
         IF (REAL(HI).LT.REAL(OHI)) THEN
            CALL CALCAMAQ (NH4I, OHI, DEL)
            NH4I  = MAXCR(NH4I-DEL, ZERO) 
            OHI   = MAXCR(OHI -DEL, TINY)
            NH3AQ = DEL
            HI    = AKW/OHI
         ENDIF
!
         CALL CALCHS4 (HI, SO4I, (0.D0,0.D0), DEL)         ! SULFATE EQUILIBRIUM
         SO4I  = SO4I - DEL
         HI    = HI   - DEL
         HSO4I = DEL
!
         NH3GI = NH4I/HI/A2   !    NH3AQ/A21
!
! *** SPECIATION & WATER CONTENT ***************************************
!
         MOLAL(1) = HI
         MOLAL(3) = NH4I
         MOLAL(5) = SO4I
         MOLAL(6) = HSO4I
         COH      = OHI
         GASAQ(1) = NH3AQ
         GNH3     = NH3GI
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3     
         I = I + 1
      ENDDO 
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCS2')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
! *** END OF SUBROUTINE CALCS2 ****************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCB4R
! *** CASE B4R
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
      SUBROUTINE CALCB4R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  X,Y, SO4I, HSO4I, BB, CC, DD
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WTP(NCOMP) 
      DIMENSION WI(NCOMP)
      INTEGER          I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** SOLVE EQUATIONS **************************************************
!
      W(2) = WAER(2)
      W(3) = WAER(3)
!
      FRST       = .TRUE.
      CALAIN     = .TRUE.
      CALAOU     = .TRUE.
!
! *** CALCULATE WATER CONTENT ******************************************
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
      IF (REAL(X).LE.REAL(Y)) THEN      ! LC is the MIN(x,y)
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
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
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
         MOLAL (5) = MAXCR(MINCOMP(0.5d0*(-BB + SQRT(DD)), W(2)),
     +               TINY) ! SO4I
         MOLAL (6) = MAXCR(MINCOMP(W(2)-MOLAL(5), W(2)), TINY)         ! HSO4I
         MOLAL (1) = MAXCR(MINCOMP(AK1*MOLAL(6)/MOLAL(5), W(2)),
     +               TINY) ! HI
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
         WATER = MAXCR(WATER, TINY)
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3  !*** slc.11.2009 moved to beginning of loop
         I = I + 1
!20    CONTINUE
      ENDDO
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCB4')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
      CALL CALCNH3P          ! Compute NH3(g)
!
!30    RETURN
!
! *** END OF SUBROUTINE CALCB4 ******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCC2R
! *** CASE C2R 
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
      SUBROUTINE CALCC2R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  LAMDA, KAPA, PSI, PARM
      COMPLEX(8) ::  BB, CC
      COMPLEX(8) ::  WP, GAS(3), AERLIQ(7)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WTP(NCOMP) 
      DIMENSION WI(NCOMP) 
      INTEGER          I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      W(2) = WAER(2)
      W(3) = WAER(3)
!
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
         WATER = MAXCR(WATER, TINY)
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
!
      CALL CALCNH3P
! 
!30    RETURN
!    
! *** END OF SUBROUTINE CALCC2R ****************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCN3
! *** CASE N3
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0)
!     2. THERE IS ONLY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCN3!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  AML5, GG, DEL
      COMPLEX(8) ::  NH4I, NO3I, SO4I, HSO4I, HI, OHI, NH3AQ, NO3AQ
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WTP(NCOMP) 
      LOGICAL TST
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** SETUP PARAMETERS ************************************************
!
      CALAOU =.TRUE.              ! Outer loop activity calculation flag
      FRST   =.TRUE.
      CALAIN =.TRUE.
      TST    =.TRUE.
!
! *** AEROSOL WATER CONTENT
!
      MOLALR(4) = MINCOMP(WAER(2),0.5d0*WAER(3))       ! (NH4)2SO4
      AML5      = MAXCR(WAER(3)-2.D0*MOLALR(4),ZERO) ! "free" NH4
      MOLALR(5) = MAXCR(MINCOMP(AML5,WAER(4)), ZERO)     ! NH4NO3=MIN("free",NO3)
      WATER     = MOLALR(4)/M0(4) + MOLALR(5)/M0(5)
      WATER     = MAXCR(WATER, TINY)
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      I = 1
      DO WHILE ((I .LE. NSWEEP) .AND. TST)
!
         IF (I.GT.1) CALL CALCACT3     
!
         A2    = XK2 *R*TEMP/XKW/RH*(GAMA(8)/GAMA(9))**2.
!C         A21   = XK21*WATER*R*TEMP
         A3    = XK4*R*TEMP*(WATER/GAMA(10))**2.0
         A4    = XK7*(WATER/GAMA(4))**3.0
         AKW   = XKW *RH*WATER*WATER
!
! ION CONCENTRATIONS
!
         NH4I  = WAER(3)
         NO3I  = WAER(4)
         SO4I  = WAER(2)
         HSO4I = ZERO
!
         GG    = 2.D0*SO4I + NO3I - NH4I
         CALL CALCPH (GG, HI, OHI)
!
! AMMONIA ASSOCIATION EQUILIBRIUM
!
         NH3AQ = ZERO
         NO3AQ = ZERO
         GG    = 2.D0*SO4I + NO3I - NH4I
         IF (REAL(HI).LT.REAL(OHI)) THEN
            CALL CALCAMAQ2 (-GG, NH4I, OHI, NH3AQ)
            HI    = AKW/OHI
         ELSE
            HI    = ZERO
            CALL CALCNIAQ2 (GG, NO3I, HI, NO3AQ) ! HNO3
!
! CONCENTRATION ADJUSTMENTS ; HSO4 minor species.
!
            CALL CALCHS4 (HI, SO4I, (0.D0,0.D0), DEL)
            SO4I  = SO4I  - DEL
            HI    = HI    - DEL
            HSO4I = DEL
            OHI   = AKW/HI
         ENDIF
!
! *** SAVE CONCENTRATIONS IN MOLAL ARRAY ******************************
!
         MOLAL (1) = HI
         MOLAL (3) = NH4I
         MOLAL (5) = SO4I
         MOLAL (6) = HSO4I
         MOLAL (7) = NO3I
         COH       = OHI
!
         CNH42S4   = ZERO
         CNH4NO3   = ZERO
!
         GASAQ(1)  = NH3AQ
         GASAQ(3)  = NO3AQ
!
         GHNO3     = HI*NO3I/A3
         GNH3      = NH4I/HI/A2   !   NH3AQ/A21 
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP ******************
!
         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
            TST = .TRUE.
         ELSE
            TST = .FALSE. 
         ENDIF
         I = I+1
      ENDDO
!      
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCN3')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
! *** RETURN ***********************************************************
!
      RETURN
!
! *** END OF SUBROUTINE CALCN3 *****************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCB4R
! *** CASE B4R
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
      SUBROUTINE CALCE4R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  X,Y, SO4I, HSO4I, BB, CC, DD
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WI(NCOMP), WTP(NCOMP)
      INTEGER          I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** SOLVE EQUATIONS **************************************************
!
      W(2) = WAER(2)
      W(3) = WAER(3)
      W(4) = WAER(4)
!
      FRST       = .TRUE.
      CALAIN     = .TRUE.
      CALAOU     = .TRUE.
!
! *** CALCULATE WATER CONTENT ******************************************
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
      IF (REAL(X).LE.REAL(Y)) THEN      ! LC is the MIN(x,y)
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
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
!        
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
         MOLAL (5) = MAXCR(MINCOMP(0.5*(-BB + SQRT(DD)), W(2)),
     +               TINY) ! SO4I
         MOLAL (6) = MAXCR(MINCOMP(W(2)-MOLAL(5), W(2)), TINY)         ! HSO4I
         MOLAL (1) = MAXCR(MINCOMP(AK1*MOLAL(6)/MOLAL(5), W(2)),
     +               TINY) ! HI
!
!         CALL CALCMR        ! Water content   - now calculated here
!
         SO4I  = MOLAL(5)-MOLAL(1)     ! CORRECT FOR HSO4 DISSOCIATION  as from B4
!         SO4I  = MAX(MOLAL(5)-MOLAL(1),ZERO)      ! FROM HSO4 DISSOCIATION 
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
         WATER = MAXCR(WATER, TINY)
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         I = I + 1
         CALL CALCACT3  
!
      ENDDO
!      
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCE4R')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
      MOLAL(7) = WAER(4)             ! There is always water, so NO3(aer) is NO3-
      MOLAL(1) = MOLAL(1) + WAER(4)  ! Add H+ to balance out
      CALL CALCNAP                   ! HNO3, NH3 dissolved
      CALL CALCNH3P
!
!30    RETURN
!
! *** END OF SUBROUTINE CALCB4 ******************************************
!
      END


!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCF2R
! *** CASE C2R 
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
      SUBROUTINE CALCF2R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  LAMDA, KAPA, PSI, PARM
      COMPLEX(8) ::  BB, CC
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      DIMENSION WI(NCOMP), WTP(NCOMP)
      INTEGER          I
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      W(2) = WAER(2)
      W(3) = WAER(3)
      W(4) = WAER(4)
!
      CALAOU =.TRUE.         ! Outer loop activity calculation flag
      FRST   =.TRUE.
      CALAIN =.TRUE.
!
! *** SOLVE EQUATIONS **************************************************
!
      LAMDA  = W(3)           ! NH4HSO4 INITIALLY IN SOLUTION
      PSI    = W(2)-W(3)      ! H2SO4 IN SOLUTION
!     
      I = 1
      DO WHILE ((I.LE.NSWEEP).AND.(CALAIN))
         PARM  = WATER*XK1/GAMA(7)*(GAMA(8)/GAMA(7))**2.d0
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
         MOLALR(9) = MOLAL(3)                              ! NH4HSO4
         MOLALR(7) = MAXCR(MOLAL(5)+MOLAL(6)-MOLAL(3),ZERO)  ! H2SO4
         WATER = ZERO
         DO J=1,NPAIR
            WATER = WATER + MOLALR(J)/M0(J)
         ENDDO
         WATER = MAXCR(WATER, TINY)
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
!         IF (.NOT.CALAIN) GOTO 30
         I = I + 1
         CALL CALCACT3   !*** slc.11.2009 Moved to beginning of loop     
!
      ENDDO
!      WRITE(*,*) 'I',I,'MOLAL(1,5,6)',MOLAL(1),MOLAL(5),MOLAL(6)
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0001, 'CALCF2R')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
! *** Add the NO3 to the solution now and calculate partitioning.
!
      MOLAL(7) = WAER(4)             ! There is always water, so NO3(aer) is NO3-
      MOLAL(1) = MOLAL(1) + WAER(4)  ! Add H+ to balance out
!
      CALL CALCNAP                   ! HNO3, NH3 dissolved
      CALL CALCNH3P
!    
! *** END OF SUBROUTINE CALCC2R ****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCQ5
! *** CASE Q5
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0); SODIUM POOR (SODRAT < 2.0)
!     2. LIQUID AND SOLID PHASES ARE POSSIBLE
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCQ5!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) ::  NH4I, NAI, NO3I, NH3AQ, NO3AQ, CLAQ
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WTP(NCOMP)
      LOGICAL TST
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
! *** SETUP PARAMETERS ************************************************
!
      FRST    =.TRUE.
      CALAIN  =.TRUE. 
      CALAOU  =.TRUE.
      TST     =.TRUE.
!
      WRITE(*,*) 'Inside Q5: WAER',WAER
!      PAUSE
!
! *** CALCULATE INITIAL SOLUTION ***************************************
!
!      CALL CALCQ1A - code inserted below
!
! *** CALCULATE SOLIDS **************************************************
!
      CNA2SO4 = 0.5d0*WAER(1)
      FRSO4   = MAXCR(WAER(2)-CNA2SO4, ZERO)
!
      CNH42S4 = MAXCR(MINCOMP(FRSO4,0.5d0*WAER(3)), TINY)
      FRNH3   = MAXCR(WAER(3)-2.D0*CNH42S4, ZERO)
!
      CNH4NO3 = MINCOMP(FRNH3, WAER(4))
!CC      FRNO3   = MAX (WAER(4)-CNH4NO3, ZERO)
      FRNH3   = MAXCR(FRNH3-CNH4NO3, ZERO)
!
      CNH4CL  = MINCOMP(FRNH3, WAER(5))
!CC      FRCL    = MAX (WAER(5)-CNH4CL, ZERO)
      FRNH3   = MAXCR(FRNH3-CNH4CL, ZERO)
!
! *** OTHER PHASES ******************************************************
!
      WATER   = ZERO
!
      GNH3    = ZERO
      GHNO3   = ZERO
      GHCL    = ZERO
!
      PSI1   = CNA2SO4      ! SALTS DISSOLVED
      PSI4   = CNH4CL
      PSI5   = CNH4NO3
      PSI6   = CNH42S4
!
!      CALL CALCMR           ! WATER   -  code inserted here
!
      MOLALR(2) = PSI1       ! NA2SO4
      MOLALR(4) = PSI6       ! (NH4)2SO4
      MOLALR(5) = PSI5       ! NH4NO3
      MOLALR(6) = PSI4       ! NH4CL
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
      WATER = ZERO
      DO I=1,NPAIR
         WATER = WATER + MOLALR(I)/M0(I)
      ENDDO
      WATER = MAXCR(WATER, TINY)
!
      NH3AQ  = ZERO
      NO3AQ  = ZERO
      CLAQ   = ZERO
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      I = 1
      DO WHILE ((I.LE.NSWEEP) .AND. TST) 
         AKW = XKW*RH*WATER*WATER               ! H2O       <==> H+
!
! ION CONCENTRATIONS
!
         NAI    = WAER(1)
         SO4I   = WAER(2)
         NH4I   = WAER(3)
         NO3I   = WAER(4)
         CLI    = WAER(5)
!
! SOLUTION ACIDIC OR BASIC?
!
         GG   = 2.D0*SO4I + NO3I + CLI - NAI - NH4I
         IF (REAL(GG).GT.TINY) THEN                        ! H+ in excess
            BB =-GG
            CC =-AKW
            DD = BB*BB - 4.D0*CC
            HI = 0.5D0*(-BB + SQRT(DD))
            OHI= AKW/HI
         ELSE                                        ! OH- in excess
            BB = GG
            CC =-AKW
            DD = BB*BB - 4.D0*CC
            OHI= 0.5D0*(-BB + SQRT(DD))
            HI = AKW/OHI
         ENDIF
!
! UNDISSOCIATED SPECIES EQUILIBRIA
!
         IF (REAL(HI).LT.REAL(OHI)) THEN
            CALL CALCAMAQ2 (-GG, NH4I, OHI, NH3AQ)
            HI    = AKW/OHI
            HSO4I = ZERO
         ELSE
            GGNO3 = MAXCR(2.D0*SO4I + NO3I - NAI - NH4I, ZERO)
            GGCL  = MAXCR(GG-GGNO3, ZERO)
            IF (REAL(GGCL) .GT.TINY) CALL CALCCLAQ2(GGCL, CLI, HI, CLAQ) ! HCl
               IF (REAL(GGNO3).GT.REAL(TINY)) THEN
                  IF (REAL(GGCL).LE.TINY) HI = ZERO
                  CALL CALCNIAQ2 (GGNO3, NO3I, HI, NO3AQ)              ! HNO3
               ENDIF
!
! CONCENTRATION ADJUSTMENTS ; HSO4 minor species.
!
            CALL CALCHS4 (HI, SO4I, (0.D0,0.D0), DEL)
            SO4I  = SO4I  - DEL
            HI    = HI    - DEL
            HSO4I = DEL
            OHI   = AKW/HI
         ENDIF
!
! *** SAVE CONCENTRATIONS IN MOLAL ARRAY ******************************
!
         MOLAL(1) = HI
         MOLAL(2) = NAI
         MOLAL(3) = NH4I
         MOLAL(4) = CLI
         MOLAL(5) = SO4I
         MOLAL(6) = HSO4I
         MOLAL(7) = NO3I
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
            TST = .TRUE.
         ELSE
            TST = .FALSE.
         ENDIF
         I = I+1
      ENDDO
!
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0002, 'CALCQ5')    ! WARNING ERROR: NO SOLUTION
      ENDIF
! 
! *** CALCULATE GAS / SOLID SPECIES (LIQUID IN MOLAL ALREADY) *********
!
      A2      = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2. ! NH3  <==> NH4+
      A3      = XK4 *R*TEMP*(WATER/GAMA(10))**2.        ! HNO3 <==> NO3-
      A4      = XK3 *R*TEMP*(WATER/GAMA(11))**2.        ! HCL  <==> CL-
!
      GNH3    = NH4I/HI/A2
      GHNO3   = HI*NO3I/A3
      GHCL    = HI*CLI /A4
!
      GASAQ(1)= NH3AQ
      GASAQ(2)= CLAQ
      GASAQ(3)= NO3AQ
!
      CNH42S4 = ZERO
      CNH4NO3 = ZERO
      CNH4CL  = ZERO
      CNACL   = ZERO
      CNANO3  = ZERO
      CNA2SO4 = ZERO
!
      RETURN
!
! *** END OF SUBROUTINE CALCQ5 ******************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCR6
! *** CASE R6
!
!     THE MAIN CHARACTERISTICS OF THIS REGIME ARE:
!     1. SULFATE POOR (SULRAT > 2.0); SODIUM RICH (SODRAT >= 2.0)
!     2. THERE IS ONLY A LIQUID PHASE
!
! *** COPYRIGHT 1996-2008, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
! *** GEORGIA INSTITUTE OF TECHNOLOGY
! *** WRITTEN BY ATHANASIOS NENES
!
!=======================================================================
!
      SUBROUTINE CALCR6!(WAERP, GASP, AERLIQP, WTP)  
      INCLUDE 'isrpia_comp.inc'
!
      COMPLEX(8) ::  NH4I, NAI, NO3I, NH3AQ, NO3AQ, CLAQ
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2), WTP(NCOMP)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      LOGICAL TST
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      WRITE(*,*) 'Inside R6: WAER',WAER
!      PAUSE
!
      FRST   = .TRUE.
      CALAIN = .TRUE. 
      CALAOU = .TRUE. 
      TST    = .TRUE.
!
! *** SETUP PARAMETERS ************************************************
!
!      CALL CALCR1A     ! Code inserted below
!
! *** CALCULATE SOLIDS **************************************************
!
      CNA2SO4 = WAER(2)
      FRNA    = MAXCR(WAER(1)-2*CNA2SO4, ZERO)
!
      CNH42S4 = ZERO
!
      CNANO3  = MINCOMP(FRNA, WAER(4))
      FRNO3   = MAXCR(WAER(4)-CNANO3, ZERO)
      FRNA    = MAXCR(FRNA-CNANO3, ZERO)
!
      CNACL   = MINCOMP(FRNA, WAER(5))
      FRCL    = MAXCR(WAER(5)-CNACL, ZERO)
      FRNA    = MAXCR(FRNA-CNACL, ZERO)
!
      CNH4NO3 = MINCOMP(FRNO3, WAER(3))
      FRNO3   = MAXCR(FRNO3-CNH4NO3, ZERO)
      FRNH3   = MAXCR(WAER(3)-CNH4NO3, ZERO)
!
      CNH4CL  = MINCOMP(FRCL, FRNH3)
      FRCL    = MAXCR(FRCL-CNH4CL, ZERO)
      FRNH3   = MAXCR(FRNH3-CNH4CL, ZERO)
!
! *** OTHER PHASES ******************************************************
!
      WATER   = ZERO
!
      GNH3    = ZERO
      GHNO3   = ZERO
      GHCL    = ZERO
!
!
      PSI1   = CNA2SO4
      PSI2   = CNANO3
      PSI3   = CNACL
      PSI4   = CNH4CL
      PSI5   = CNH4NO3
!
! *** CALCULATE WATER **************************************************
!
!      CALL CALCMR    ! Code inserted below
!
      MOLALR(1) = PSI3                                  ! NACL 
      MOLALR(2) = PSI1                                  ! NA2SO4
      MOLALR(3) = PSI2                                  ! NANO3
      MOLALR(4) = ZERO                                  ! (NH4)2SO4
      MOLALR(5) = PSI5                                  ! NH4NO3
      MOLALR(6) = PSI4                                  ! NH4CL
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
      WATER = ZERO
      DO I=1,NPAIR
         WATER = WATER + MOLALR(I)/M0(I)
      ENDDO
      WATER = MAXCR(WATER, TINY)
!
! *** SETUP LIQUID CONCENTRATIONS **************************************
!
      HSO4I  = ZERO
      NH3AQ  = ZERO
      NO3AQ  = ZERO
      CLAQ   = ZERO
!
! *** SOLVE EQUATIONS ; WITH ITERATIONS FOR ACTIVITY COEF. ************
!
      I = 1
      DO WHILE ((I.LE.NSWEEP) .AND. TST) 
         AKW = XKW*RH*WATER*WATER                        ! H2O    <==> H+      
!
         NAI    = WAER(1)
         SO4I   = WAER(2)
         NH4I   = WAER(3)
         NO3I   = WAER(4)
         CLI    = WAER(5)
!
! SOLUTION ACIDIC OR BASIC?
!
         GG  = 2.D0*WAER(2) + NO3I + CLI - NAI - NH4I
         IF (REAL(GG).GT.TINY) THEN                        ! H+ in excess
            BB =-GG
            CC =-AKW
            DD = BB*BB - 4.D0*CC
            HI = 0.5D0*(-BB + SQRT(DD))
            OHI= AKW/HI
         ELSE                                        ! OH- in excess
            BB = GG
            CC =-AKW
            DD = BB*BB - 4.D0*CC
            OHI= 0.5D0*(-BB + SQRT(DD))
            HI = AKW/OHI
         ENDIF
!
! UNDISSOCIATED SPECIES EQUILIBRIA
!
         IF (REAL(HI).LT.REAL(OHI)) THEN
            CALL CALCAMAQ2 (-GG, NH4I, OHI, NH3AQ)
            HI    = AKW/OHI
         ELSE
            GGNO3 = MAXCR(2.D0*SO4I + NO3I - NAI - NH4I, ZERO)
            GGCL  = MAXCR(GG-GGNO3, ZERO)
            IF (REAL(GGCL).GT.TINY) CALL CALCCLAQ2 (GGCL, CLI, HI, CLAQ) ! HCl
            IF (REAL(GGNO3).GT.TINY) THEN
            IF (REAL(GGCL).LE.TINY) HI = ZERO
               CALL CALCNIAQ2 (GGNO3, NO3I, HI, NO3AQ)              ! HNO3
            ENDIF
!
! CONCENTRATION ADJUSTMENTS ; HSO4 minor species.
!
            CALL CALCHS4 (HI, SO4I, (0.D0,0.D0), DEL)
            SO4I  = SO4I  - DEL
            HI    = HI    - DEL
            HSO4I = DEL
            OHI   = AKW/HI
         ENDIF
!
! *** SAVE CONCENTRATIONS IN MOLAL ARRAY ******************************
!
         MOLAL(1) = HI
         MOLAL(2) = NAI
         MOLAL(3) = NH4I
         MOLAL(4) = CLI
         MOLAL(5) = SO4I
         MOLAL(6) = HSO4I
         MOLAL(7) = NO3I
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         IF (FRST.AND.CALAOU .OR. .NOT.FRST.AND.CALAIN) THEN
            TST = .TRUE. 
         ELSE
            TST = .FALSE. 
         ENDIF
         I = I + 1
      ENDDO
!
      IF (CALAIN .AND. (I .GT. (NSWEEP+1))) THEN
         CALL PUSHERR (0002, 'CALCR6')    ! WARNING ERROR: NO SOLUTION
      ENDIF
! 
! *** CALCULATE GAS / SOLID SPECIES (LIQUID IN MOLAL ALREADY) *********
!
      A2       = (XK2/XKW)*R*TEMP*(GAMA(10)/GAMA(5))**2. ! NH3  <==> NH4+
      A3       = XK4 *R*TEMP*(WATER/GAMA(10))**2.        ! HNO3 <==> NO3-
      A4       = XK3 *R*TEMP*(WATER/GAMA(11))**2.        ! HCL  <==> CL-
!
      WRITE(*,*) 'A2: ',A2
      WRITE(*,*) 'A3: ',A3
      WRITE(*,*) 'A4: ',A4
      WRITE(*,*) 'REAL(GNH3): ', REAL(NH4I)/REAL(HI)/REAL(A2)
      WRITE(*,*) 'REAL(GHNO3): ', REAL(HI)*REAL(NO3I)/REAL(A3)
      WRITE(*,*) 'REAL(GHCL): ',REAL(HI)*REAL(CLI)/REAL(A4)
!
      GNH3     = NH4I/HI/A2
      GHNO3    = HI*NO3I/A3
      GHCL     = HI*CLI /A4
      WRITE(*,*) 'COMPLEX GNH3: ',GNH3
      WRITE(*,*) 'COMPLEX GHNO3: ',GHNO3
      WRITE(*,*) 'COMPLEX GHCL: ',GHCL 
!
      GASAQ(1) = NH3AQ
      GASAQ(2) = CLAQ
      GASAQ(3) = NO3AQ
!
      CNH42S4  = ZERO
      CNH4NO3  = ZERO
      CNH4CL   = ZERO
      CNACL    = ZERO
      CNANO3   = ZERO
      CNA2SO4  = ZERO 
!
      RETURN
!
! *** END OF SUBROUTINE CALCR6 ******************************************
!
      END
!
!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCI6R
! *** CASE I6R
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
      SUBROUTINE CALCI6R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WP(5), WTP(NCOMP)
      INTEGER        I, J
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      W = WAER
      WRITE(*,*) 'Inside I6R: W',W
!      PAUSE
!         
! *** FIND DRY COMPOSITION ********************************************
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
         A6 = XK1 *WATER/GAMA(7)*(GAMA(8)/GAMA(7))**2.D0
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
         WATER = MAXCR(WATER, TINY)
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         J = J+1
      ENDDO
      WRITE(*,*) 'I6: J',J,' CALAIN', CALAIN,'NSWEEP',NSWEEP
      WRITE(*,*) 'MOLAL',MOLAL
!      PAUSE
      IF (CALAIN .AND. (J .GT. (NSWEEP+1))) THEN
!         WRITE(*,*) 'Error writing'
         CALL PUSHERR (0001, 'CALCI6R')    ! WARNING ERROR: NO SOLUTION
      ENDIF
      CALL CALCNHP                ! HNO3, NH3, HCL in gas phase
      CALL CALCNH3P
!
      RETURN
!
! *** END OF SUBROUTINE CALCI6R *****************************************
!
      END

!=======================================================================
!
! *** ISORROPIA CODE
! *** SUBROUTINE CALCJ3R
! *** CASE J3R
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
      SUBROUTINE CALCJ3R!(WAERP, GASP, AERLIQP, WTP)
      INCLUDE 'isrpia_comp.inc'
      COMPLEX(8) ::  LAMDA, KAPA
      COMPLEX(8) ::  GAS(3), AERLIQ(NIONS+NGASAQ+2)
      COMPLEX(8) ::  AERLIQP(NIONS+NGASAQ+2), GASP(3), WAERP(NCOMP)
      COMPLEX(8) ::  WP(5), WTP(NCOMP)
!
! *** Complex variable method ******************************************
!
      COMPLEX(8) MAXCOMP, MAXCR
      COMPLEX(8) MINCOMP, MINCR
      COMPLEX(8) ABSCOMP
!
      W = WAER
      WRITE(*,*) 'Inside J3R: W',W
!      PAUSE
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
         MOLALR(07) = MAXCR(MOLALR(7),ZERO)
!
! *** CALCULATE WATER CONTENT ; ZSR CORRELATION ***********************
!
         WATER = ZERO
         DO I=1,NPAIR
            WATER = WATER + MOLALR(I)/M0(I)
         ENDDO
         WATER = MAXCR(WATER, TINY)
!
! *** CALCULATE ACTIVITIES OR TERMINATE INTERNAL LOOP *****************
!
         CALL CALCACT3
         J = J+1
      ENDDO
!      WRITE(*,*) 'J3: J',J,' CALAIN', CALAIN,'NSWEEP',NSWEEP
!      PAUSE
      IF (CALAIN .AND. (J .GT. (NSWEEP+1))) THEN
!         WRITE(*,*) 'Error writing'
         CALL PUSHERR (0001, 'CALCJ3')    ! WARNING ERROR: NO SOLUTION
      ENDIF
!
      CALL CALCNHP                ! HNO3, NH3, HCL in gas phase
      CALL CALCNH3P
!
      RETURN
!
! *** END OF SUBROUTINE CALCJ3R *****************************************
!
      END
!


