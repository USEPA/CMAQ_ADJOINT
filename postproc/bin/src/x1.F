      program xone
!!
!! shunliu zhao
!! carleton university
!!
      implicit none
      include SUBST_IOPARMS
      include SUBST_IOFDESC 
      include SUBST_IODECL

      integer wc,wr,wl
      character*16 ws 
      integer wdate,wtime
      real var

      logical ok
      integer status,logunit
      character*16 :: pname='x1'
      character*96 :: xmsg=''
      integer, external :: trimlen
      character*16 :: input="input"
      integer, external :: envint

      wdate=envint("wdate","get wdate",2001204,status)
      wtime=envint("wtime","get wtime",000000,status)

      logunit=init3()
      ok=open3(input,fsread3,pname )
      if(.not.ok) then
       xmsg = 'could not open '//input(1:trimlen(input))//' file'
       call m3exit(pname,wdate,wtime,xmsg,xstat1 )
      end if

      wc=envint("wc","working column number",1,status)
      wr=envint("wr","working row number",1,status)
      wl=envint("wl","working layer number",1,status)
      call envstr('ws','spc name','AECJ',ws,status)

      ok=xtract3(input,ws,wl,wl,wr,wr,wc,wc,wdate,wtime,var)
      write (*,1001) wdate,wtime,var

      ok=close3(input)
1001  format("slzx1",x,i7,i6.6,x,e13.7)
      end program
