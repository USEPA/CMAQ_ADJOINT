CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine mainloop (NSTEPS,NREPS,a_nlys,
     &                     JDATE,JTIME,TSTEP,ASTEP,CGRID,AGRID,
     &                     objf,objfw)
C Main processing loop:
      USE PCGRID_DEFN
	USE HGRD_DEFN
      USE STD_CONC
      USE AVG_CONC
	IMPLICIT NONE
	INCLUDE SUBST_PACTL_ID

C Local variables:
      INTEGER      TSTEP( 2 )   ! time step vector (HHMMSS)
                                ! TSTEP(1) = local output step
                                ! TSTEP(2) = sciproc sync. step (chem)
      INTEGER      ASTEP( : )
      INTEGER      NSTEPS       ! run duration: number of output time steps
      INTEGER      NREPS        ! number of model time steps per output step
      INTEGER      ISTEP        ! current output time step number
      INTEGER      IREP         ! model step number within this output step
      INTEGER      JDATE        ! current model date, coded YYYYDDD
      INTEGER      JTIME        ! current model time, coded HHMMSS
      INTEGER      C, R, L, K, S, V     ! loop induction variables

C      REAL, POINTER     :: CGRID( :,:,:,: )
      complex*8 :: CGRID(:,:,:,:)	
	complex*8 :: AGRID( :,:,:,: )
      REAL    DIVFAC      ! trapezoidal average factor
	
	integer a_nlys
C	integer astep(nlays)
C	real :: cgrid(my_ncols,MY_NROWS,nlays,nspcsd)
C      REAL :: AGRID( my_ncols,my_nrows,a_nlys,N_ASPCS )
	
	real objfw (:)
	complex*8 objf (:,:,:)

      INTERFACE
         SUBROUTINE ADVSTEP ( JDATE, JTIME, TSTEP, ASTEP, NREPS )
            IMPLICIT NONE
            INTEGER, INTENT( IN )     :: JDATE, JTIME
            INTEGER, INTENT( IN )     :: TSTEP( 2 )
            INTEGER, INTENT( OUT )    :: ASTEP( : )
            INTEGER, INTENT( OUT )    :: NREPS
         END SUBROUTINE ADVSTEP
	   SUBROUTINE SCIPROC ( CGRID, JDATE, JTIME, TSTEP, ASTEP )
            IMPLICIT NONE
!            REAL, POINTER             :: CGRID( :,:,:,: )
            complex*8       :: CGRID( :,:,:,: )
            INTEGER, INTENT( IN OUT ) :: JDATE, JTIME
            INTEGER, INTENT( IN )     :: TSTEP( 2 ), ASTEP( : )
         END SUBROUTINE SCIPROC
C         SUBROUTINE WR_ACONC ( AGRID, JDATE, JTIME, TSTEP )
C            IMPLICIT NONE
C            REAL,    INTENT( IN )     :: AGRID( :,:,:,: )
C            INTEGER, INTENT( IN )     :: JDATE, JTIME, TSTEP
C         END SUBROUTINE WR_ACONC
         SUBROUTINE WR_CGRID ( CGRID, JDATE, JTIME, TSTEP )
            IMPLICIT NONE
!            REAL, POINTER             :: CGRID( :,:,:,: )
            complex*8      :: CGRID( :,:,:,: )
            INTEGER, INTENT( IN )     :: JDATE, JTIME, TSTEP
         END SUBROUTINE WR_CGRID
C         SUBROUTINE PA_OUTPUT ( CGRID, JDATE, JTIME )
C            IMPLICIT NONE
C!            REAL, POINTER             :: CGRID( :,:,:,: )
C		REAL       :: CGRID( :,:,:,: )
C            INTEGER, INTENT( IN )     :: JDATE, JTIME
C         END SUBROUTINE PA_OUTPUT
	   subroutine calobjf (MY_NCOLS,MY_NROWS,NLAYS,nspcsd,CGRID,
     &                    objfw,objf)
	      IMPLICIT NONE
            INTEGER MY_NCOLS,MY_NROWS,NLAYS,nspcsd
	      complex*8 :: CGRID (:,:,:,:)
	      real :: objfw (:)
	      complex*8 :: objf (:,:,:)
	   end subroutine calobjf
      END INTERFACE
C	 Write(*,'(i5,g16.6)') (k, cgrid(18, 8, 1, k), k=1,137)

      DO 201 ISTEP = 1, NSTEPS   ! output time step loop

C Get synchronization and advection time steps, TSTEP(2), ASTEP(L) and NREPS

         CALL ADVSTEP ( JDATE, JTIME, TSTEP, ASTEP, NREPS )
C         CALL ADVSTEP (TSTEP,ASTEP,NREPS)
 
C         DO V = 1, N_ASPCS
C            S = AVG_CONC_MAP( V )
C            L = 0
C            DO K = ACONC_BLEV, ACONC_ELEV
C               L = L + 1
C               DO R = 1, MY_NROWS
C                  DO C = 1, MY_NCOLS
C                     AGRID( C,R,L,V ) = CGRID( C,R,K,S )
C                     END DO
C                  END DO
C               END DO
C            END DO

C science process sequence:
         
         DIVFAC = 0.5 / FLOAT( NREPS )

         DO IREP = 1, NREPS - 1

!slzdbg         call calobjf (MY_NCOLS,MY_NROWS,NLAYS,nspcsd,CGRID,
!slzdbg     &                    objfw,objf)
            CALL SCIPROC ( CGRID, JDATE, JTIME, TSTEP, ASTEP )

C            DO V = 1, N_ASPCS
C               S = AVG_CONC_MAP( V )
C               L = 0
C               DO K = ACONC_BLEV, ACONC_ELEV
C                  L = L + 1
C                  DO R = 1, MY_NROWS
C                     DO C = 1, MY_NCOLS
C                        AGRID( C,R,L,V ) = AGRID( C,R,L,V )
C     &                                   + 2.0 * CGRID( C,R,K,S )
C                        END DO
C                     END DO
C                  END DO
C               END DO

            END DO
!slzdbg         call calobjf (MY_NCOLS,MY_NROWS,NLAYS,nspcsd,CGRID,
!slzdbg     &                    objfw,objf)
         CALL SCIPROC ( CGRID, JDATE, JTIME, TSTEP, ASTEP )

C         DO V = 1, N_ASPCS
C            S = AVG_CONC_MAP( V )
C            L = 0
C            DO K = ACONC_BLEV, ACONC_ELEV
C               L = L + 1
C               DO R = 1, MY_NROWS
C                  DO C = 1, MY_NCOLS
C                     AGRID( C,R,L,V ) = DIVFAC * ( AGRID( C,R,L,V )
C     &                                +            CGRID( C,R,K,S ) )
C                     END DO
C                  END DO
C               END DO
C            END DO

         DO V = 1, N_CSPCS
            S = CONC_MAP( V )
            L = 0
            DO K = CONC_BLEV, CONC_ELEV
               L = L + 1
               DO R = 1, MY_NROWS
                  DO C = 1, MY_NCOLS
                     SGRID( C,R,L,V ) = CGRID( C,R,K,S )
                     END DO
                  END DO
               END DO
            END DO

C write conc fields
C         CALL WR_CONC ( JDATE, JTIME, TSTEP( 1 ) )

C         CALL WR_ACONC ( AGRID, JDATE, JTIME, TSTEP( 1 ) )

C         IF ( LIPR .OR. LIRR ) CALL PA_OUTPUT ( CGRID, JDATE, JTIME )

201      CONTINUE

! calculate objective function         
	   call calobjf (MY_NCOLS,MY_NROWS,NLAYS,nspcsd,CGRID,
     &                    objfw,objf)
	
	end subroutine mainloop
CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine initobjfw (nspcsd,objfw)
	IMPLICIT NONE

      INTEGER ns
      INTEGER nspcsd
	real :: objfw (:),TEMPV

      objfw=0.
	
	write (*,*) "retrieve objfw"
      OPEN( UNIT = 101, FILE = 'objfw.in')   
12346	read (101,*,END=12345) NS,TEMPV
      OBJFW(NS)=TEMPV
	write (*,*) "ns,objfw", ns,objfw(ns)
	GO TO 12346

12345 close(101)
C	stop
	
	end subroutine initobjfw
CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine calobjf (MY_NCOLS,MY_NROWS,NLAYS,nspcsd,CGRID,
     &                    objfw,objf)
	IMPLICIT NONE

      INTEGER nc,nr,nl,ns
      INTEGER MY_NCOLS,MY_NROWS,NLAYS,nspcsd
	complex*8 :: CGRID (:,:,:,:)
	real :: objfw (:)
	complex*8 :: objf (:,:,:)
 
	objf=0.
      do ns=1,nspcsd
!slzdbg	   do nl=1,NLAYS
	   do nl=1,1
	      do nr=1,MY_NROWS
		   DO nc=1,MY_NCOLS
		      objf(nc,nr,nl)=objf(nc,nr,nl)+
     &                           objfw(ns)*CGRID(nc,nr,nl,ns)
		   end do
		end do
	   end do
	end do
!slzdbg        objf=1./real(MY_NROWS*MY_NCOLS)*objf
	
	end subroutine calobjf	
CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine outobjf (MY_NCOLS,MY_NROWS,NLAYS,
     &                    objf)
	IMPLICIT NONE

      INTEGER nc,nr,nl
      INTEGER MY_NCOLS,MY_NROWS,NLAYS
	complex*8 :: objf (:,:,:)
 
	OPEN( UNIT = 101, FILE = 'objf.txt')
      do nl=1,1
	   do nr=1,MY_NROWS
	      DO nc=1,MY_NCOLS
                write (101,*) nc, nr, real(objf(nc,nr,nl))
		end do
	   end do
	end do
	
	CLOSE(101)
	end subroutine outobjf
CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine ptb_cgrid (cgrid)
	IMPLICIT NONE

      INTEGER ns
	complex*8 :: cgrid(:,:,:,:), ptbc
      real :: ptb
      INTEGER, EXTERNAL :: ENVINT  !slz
      REAL, EXTERNAL :: ENVREAL  !slz
      INTEGER :: STATUS  !slz

      ns=ENVINT('PTB_VAR', 'get perturbation variable', 1, STATUS) !slz	
      ptb=ENVREAL('PTB_SIZE', 'get perturbation size', 1.E-12, STATUS) !slz

	ptbc=(0,1.)
	ptbc=ptb*ptbc
	cgrid(:,:,1,ns)=cgrid(:,:,1,ns) + ptbc
!slzdbg	cgrid(:,:,10,ns)=cgrid(:,:,10,ns) + ptbc
!slzdbg        cgrid(30,14,1,98) = cgrid(30,14,1,98) + ptbc
	
	end subroutine ptb_cgrid
CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine outsc (MY_NCOLS,MY_NROWS,NLAYS,
     &                    objf)
	IMPLICIT NONE

      INTEGER nc,nr,nl
      INTEGER MY_NCOLS,MY_NROWS,NLAYS
	complex*8 :: objf (:,:,:)
	real ptb
      REAL, EXTERNAL :: ENVREAL  !slz
      INTEGER :: STATUS  !slz

      ptb=ENVREAL('PTB_SIZE', 'get perturbation size', 1.E-12, STATUS) !slz
 
	OPEN( UNIT = 101, FILE = 'sa_cvm.txt')
	
!slz      do nl=1,NLAYS
      do nl=1,1
	   do nr=1,MY_NROWS
	      DO nc=1,MY_NCOLS
               write (101,*) nc, nr, aimag(objf(nc,nr,nl))/ptb
		end do
	   end do
	end do
!slzdbg        write (101,*) aimag(objf)/ptb
	
	CLOSE(101)
	end subroutine outsc
