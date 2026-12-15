c ======================================================================
c Stand-in for the CEEX library, linked when PHOKHARA is built without
c CEEX=<checkout>: a card asking for ceex = 1 or 2 stops here.
c ======================================================================
      subroutine ceexrun(flags,event,res)
      character*(*) flags
      external event
      real*8 res(10)
      write(*,*)'ceex = 1, 2 needs the CEEX library: build with'
     &         ,' make CEEX=<CEEX checkout>'
      write(10,*)'ceex = 1, 2 needs the CEEX library: build with'
     &         ,' make CEEX=<CEEX checkout>'
      stop 1
      end
