C=======================================================================
C
C *** ISORROPIA CODE
C *** INCLUDE FILE 'ISRPIA_B.INC'
C *** THIS FILE CONTAINS THE DECLARATIONS OF THE GLOBAL CONSTANTS
C     AND VARIABLES. 
C
C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
C *** GEORGIA INSTITUTE OF TECHNOLOGY
C *** WRITTEN BY ATHANASIOS NENES
C *** UPDATED BY CHRISTOS FOUNTOUKIS
C
C=======================================================================
C
      IMPLICIT COMPLEX(8) (A-H,O-Z)
C      IMPLICIT NONE
      INTEGER nslds
      INTEGER nzsr
      INTEGER npair
      INTEGER ncomp
      INTEGER nions
      INTEGER ngasaq
      INTEGER nerrmx
C
C *** END OF INCLUDE FILE **********************************************
C
C=======================================================================
C
C *** ISORROPIA CODE
C *** INCLUDE FILE 'ISRPIA_COMP.INC'
C *** THIS FILE CONTAINS THE DECLARATIONS OF THE GLOBAL CONSTANTS
C     AND VARIABLES FOR THE COMPLEX VARIABLE ANALYSIS METHOD.
C
C *** COPYRIGHT 1996-2006, UNIVERSITY OF MIAMI, CARNEGIE MELLON UNIVERSITY,
C *** GEORGIA INSTITUTE OF TECHNOLOGY
C *** WRITTEN BY ATHANASIOS NENES
C *** UPDATED BY CHRISTOS FOUNTOUKIS
C *** IMPLEMENTED BY SHANNON CAPPS
C
C=======================================================================
C
      PARAMETER (ncomp=5, nions=7, ngasaq=3, nslds=9, npair=13, nzsr=100
     +   , nerrmx=25)
C
C *** INPUT VARIABLES **************************************************
C
      INTEGER METSTBL, IPROB, NADJ
      COMPLEX(8) W, WAER, TEMP, RH
      COMMON /INPT/ W(NCOMP), WAER(NCOMP), TEMP, RH, IPROB, METSTBL,
     &              NADJ
C
C *** WATER ACTIVITIES OF PURE SALT SOLUTIONS **************************
C
      COMPLEX(8) AWAS, AWSS, AWAC, AWSC, AWAN, AWSN, AWSB, AWAB
      COMPLEX(8) AWSA, AWLC
      COMMON /ZSR / AWAS(NZSR), AWSS(NZSR), AWAC(NZSR), AWSC(NZSR),
     &              AWAN(NZSR), AWSN(NZSR), AWSB(NZSR), AWAB(NZSR),
     &              AWSA(NZSR), AWLC(NZSR)
C
C *** DELIQUESCENCE RELATIVE HUMIDITIES ********************************
C
      INTEGER WFTYP
      DOUBLE PRECISION DRH2SO4, DRNH42S4, DRNAHSO4, DRNACL,   DRNANO3
      DOUBLE PRECISION DRNA2SO4, DRNH4HS4, DRLC,     DRNH4NO3, DRNH4CL
C
      COMMON /DRH / DRH2SO4,  DRNH42S4, DRNAHSO4, DRNACL,   DRNANO3, 
     &              DRNA2SO4, DRNH4HS4, DRLC,     DRNH4NO3, DRNH4CL
C
      DOUBLE PRECISION DRMLCAB,  DRMLCAS,  DRMASAN,  DRMG1,    DRMG2
      DOUBLE PRECISION DRMG3,    DRMH1,    DRMH2,    DRMI1,    DRMI2
      DOUBLE PRECISION DRMI3,    DRMQ1,    DRMR1,    DRMR2,    DRMR3
      DOUBLE PRECISION DRMR4,    DRMR5,    DRMR6,    DRMR7,    DRMR8
      DOUBLE PRECISION DRMR9,    DRMR10,   DRMR11,   DRMR12,   DRMR13
C
      COMMON /MDRH/ DRMLCAB,  DRMLCAS,  DRMASAN,  DRMG1,    DRMG2,
     &              DRMG3,    DRMH1,    DRMH2,    DRMI1,    DRMI2,
     &              DRMI3,    DRMQ1,    DRMR1,    DRMR2,    DRMR3,
     &              DRMR4,    DRMR5,    DRMR6,    DRMR7,    DRMR8,
     &              DRMR9,    DRMR10,   DRMR11,   DRMR12,   DRMR13,
     &              WFTYP
C
C *** VARIABLES FOR LIQUID AEROSOL PHASE *******************************
C
      COMPLEX(8) MOLAL
      COMPLEX(8) MOLALR
      COMPLEX(8) M0
      COMPLEX(8) IONIC
      COMPLEX(8) GAMA, ZZ, Z, GAMOU, GAMIN, GASAQ
      COMPLEX(8) COH, CHNO3, CHCL, WATER
      DOUBLE PRECISION EPSACT
      INTEGER IACALC
      LOGICAL CALAOU, CALAIN, FRST, DRYF
      COMMON /IONS/ MOLAL(NIONS), MOLALR(NPAIR), GAMA(NPAIR), ZZ(NPAIR),
     &              Z(NIONS),     GAMOU(NPAIR),  GAMIN(NPAIR),M0(NPAIR),
     &              GASAQ(NGASAQ),
     &              EPSACT,       COH,           CHNO3,       CHCL,         
     &              WATER,        IONIC,         IACALC,      
     &              FRST,         CALAIN,        CALAOU,      DRYF
C
C *** VARIABLES FOR SOLID AEROSOL PHASE ********************************
C
      COMPLEX(8) CH2SO4,  CNH42S4, CNH4HS4, CNACL,   CNA2SO4
      COMPLEX(8) CNANO3,  CNH4NO3, CNH4CL,  CNAHSO4, CLC
      COMMON /SALT/ CH2SO4,  CNH42S4, CNH4HS4, CNACL,   CNA2SO4, 
     &              CNANO3,  CNH4NO3, CNH4CL,  CNAHSO4, CLC
C
C *** VARIABLES FOR GAS PHASE ******************************************
C
      COMPLEX(8) GNH3, GHNO3, GHCL 
      COMMON /GAS / GNH3, GHNO3, GHCL 
C
C *** EQUILIBRIUM CONSTANTS ********************************************
C
      COMPLEX(8) XK1, XK2, XK3, XK4, XK5, XK6, XK7, XK8, XK9, XK10
      COMPLEX(8) XK11,XK12,XK13,XK14,XKW, XK21,XK22,XK31,XK32,XK41
      COMPLEX(8) XK42
C
      COMMON /EQUK/ XK1, XK2, XK3, XK4, XK5, XK6, XK7, XK8, XK9, XK10,
     &              XK11,XK12,XK13,XK14,XKW, XK21,XK22,XK31,XK32,XK41,
     &              XK42
C
C *** MOLECULAR WEIGHTS ************************************************
C
      COMPLEX(8) IMW, R, WMW, SMW
      COMMON /OTHR/ R, IMW(NIONS), WMW(NCOMP), SMW(NPAIR)
C
C *** SOLUTION/INFO VARIABLES ******************************************
C
      CHARACTER(15) scase
      DOUBLE PRECISION SULRATW, SULRAT, SODRAT
      COMMON /CASE/ SULRATW, SULRAT, SODRAT, SCASE
C
      DOUBLE PRECISION EPS
      INTEGER MAXIT, NSWEEP, NDIV, ICLACT
      LOGICAL GINIT
      COMMON /SOLN/ EPS, MAXIT, NSWEEP, NDIV, ICLACT, GINIT
C
C *** ERROR SYSTEM *****************************************************
C
      CHARACTER(40) errmsg
      INTEGER   ERRSTK, NOFER   
      LOGICAL   STKOFL, NONPHYS, tayser      
      COMMON /EROR/ STKOFL, NOFER, ERRSTK(NERRMX), ERRMSG(NERRMX),
     &              tayser, NONPHYS
C
C *** GENERIC VARIABLES ************************************************
C
      CHARACTER(15) version
      DOUBLE PRECISION GREAT, TINY, TINY2, ZERO, ONE
      COMMON /CGEN/ GREAT, TINY, TINY2, ZERO, ONE, VERSION
C
C *** For differentiated routine ***************************************
C
      COMPLEX(8) psi1
      COMPLEX(8) psi2
      COMPLEX(8) psi3
      COMPLEX(8) psi4
      COMPLEX(8) psi5
      COMPLEX(8) psi6
      COMPLEX(8) psi7
      COMPLEX(8) psi8
      COMPLEX(8) a1
      COMPLEX(8) a2
      COMPLEX(8) chi1
      COMPLEX(8) a3
      COMPLEX(8) chi2
      COMPLEX(8) a4
      COMPLEX(8) chi3
      COMPLEX(8) a5
      COMPLEX(8) chi4
      COMPLEX(8) a6
      COMPLEX(8) chi5
      COMPLEX(8) a7
      COMPLEX(8) chi6
      COMPLEX(8) a8
      COMPLEX(8) chi7
      COMPLEX(8) chi8
      COMMON /solut/ chi1, chi2, chi3, chi4, chi5, chi6, chi7, chi8, 
     +psi1, psi2, psi3, psi4, psi5, psi6, psi7, psi8, a1, a2, a3, a4, a5
     +, a6, a7, a8
CC
CC *** Case D Newton-Raphson *******************************************
CC
      COMPLEX(8) molaldnrd(nions)
      COMPLEX(8) gamadnrd(npair)
      COMPLEX(8) waterdnrd
      COMMON /ions_dnrd/ molaldnrd, gamadnrd, waterdnrd
CC
CC *** Case G Newton-Raphson *******************************************
CC
      COMPLEX(8) molalgnrd(nions)
      COMPLEX(8) gamagnrd(npair)
      COMPLEX(8) watergnrd
      COMMON /ions_gnrd/ molalgnrd, gamagnrd, watergnrd   
CC
CC *** Case H Newton-Raphson *******************************************
CC
      COMPLEX(8) molalhnrd(nions)
      COMPLEX(8) gamahnrd(npair)
      COMPLEX(8) waterhnrd
      COMMON /ions_hnrd/ molalhnrd, gamahnrd, waterhnrd
C
C *** END OF INCLUDE FILE **********************************************
C