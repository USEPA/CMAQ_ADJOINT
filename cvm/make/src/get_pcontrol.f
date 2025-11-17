CCCCCC*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC	
      subroutine get_pcontrol (pcontrol)
	IMPLICIT NONE

      INTEGER pcontrol
!	OPEN( UNIT = 101, FILE = 'pcontrol.in')
!	read(101,*) pcontrol
!	CLOSE(101)
       pcontrol=0
	
	return
	end subroutine get_pcontrol
