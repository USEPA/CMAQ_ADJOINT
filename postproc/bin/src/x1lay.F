      program xonelay
!!
!! shunliu zhao
!! carleton university
!!
!      use, intrinsic :: ieee_arithmetic
      implicit none
      include SUBST_IOPARMS
      include SUBST_IOFDESC 
      include SUBST_IODECL

      integer wl1,wl2,wc1,wc2,wr1,wr2
      integer nx,ny
      character*16 ws
      integer wdate,wtime
      integer x, x1, x2
      integer y, y1, y2
      real,allocatable :: var(:,:) !col/row or col/lay or row/lay

      logical ok
      integer status,logunit
      character*16 :: pname='x1lay'
      character*96 :: xmsg=''
      integer, external :: trimlen
      character*16 :: input='input'
      integer, external :: envint
      character*16 :: method
      character*256 :: inputfile
      character*256 :: output
      character*256 :: outputdefault


      logunit=init3()
      ok=open3(input,fsread3,pname )
      if(.not.ok) then
       xmsg = 'could not open '//input(1:trimlen(input))//' file'
       call m3exit(pname,000000,000000,xmsg,xstat1 )
      end if
      ok=desc3(input)

      wdate=envint("wdate","get wdate",sdate3d,status)
      wtime=envint("wtime","get wtime",stime3d,status)

      wr1=envint("wr1","starting row number",1,status)
      wr2=envint("wr2","ending  row number",nrows3d,status)
      wc1=envint("wc1","starting col number",1,status)
      wc2=envint("wc2","ending col number",ncols3d,status)
      wl1=envint("wl1","starting layer number",1,status)
      wl2=envint("wl2","ending layer number",nlays3d,status)
      call envstr("ws","working species name",trim(vname3d(1)),ws,status)
      call envstr("method","xtract3 or interpx","xtract3",method,status)

      if(wc1.ne.wc2) then
       x1=wc1; x2=wc2
       if(wr1.ne.wr2) then
        y1=wr1; y2=wr2
       else
        y1=wl1; y2=wl2
       end if
      else
       x1=wr1; x2=wr2; y1=wl1; y2=wl2
      end if

      nx=x2-x1+1; ny=y2-y1+1
      allocate(var(nx,ny),stat=status)

      if(trim(method).eq.'xtract3') then
       write (*,*) "xtract3 ..."
       ok=xtract3(input,ws,wl1,wl2,wr1,wr2,wc1,wc2,wdate,wtime,var)
      else
       write (*,*) "interpx ..."
       ok=interpx(input,ws,pname,wc1,wc2,wr1,wr2,wl1,wl2,wdate,wtime,var)
      end if
      ok=close3(input)

      call envstr("input","ncf file",'must be valid',inputfile,status)

      outputdefault=trim(inputfile(scan(inputfile,'/',.true.)+1:len(inputfile))) !slz basename of inputfile
      outputdefault=trim(outputdefault)//'-'//trim(ws)
      if(wl1.eq.wl2) write(outputdefault,'(a,i2.2)') trim(outputdefault)//'-l',wl1
      if(wc1.eq.wc2) write(outputdefault,'(a,i2.2)') trim(outputdefault)//'-c',wc1
      if(wr1.eq.wr2) write(outputdefault,'(a,i2.2)') trim(outputdefault)//'-r',wr1
      write(outputdefault,'(a,i7)') trim(outputdefault)//'-',wdate
      write(outputdefault,'(a,i6.6)') trim(outputdefault)//'-',wtime
      outputdefault=trim(outputdefault)//'.txt'

      call envstr("output","text file",outputdefault,output,status)
      open (101,FILE=trim(output))

      do y=y1,y2; do x=x1,x2  !slz keep the original indices
       write (101,*) x,y,var(x-x1+1,y-y1+1)
      end do; end do
      close(101)

      deallocate(var)
      end program
