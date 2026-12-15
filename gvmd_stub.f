c ======================================================================
c Stand-ins for the GVMD loops (gvmd/), linked when PHOKHARA is built
c without GVMD=1: a card asking for gvmd = 1 or 2 stops here.
c ======================================================================
      subroutine gvmd_init()
      write(*,*)'gvmd = 1, 2 needs the GVMD loops: build with'
     &         ,' make GVMD=1 COLLIER=<COLLIER prefix>'
      write(10,*)'gvmd = 1, 2 needs the GVMD loops: build with'
     &         ,' make GVMD=1 COLLIER=<COLLIER prefix>'
      stop
      end
c ----------------------------------------------------------------------
      subroutine ISR_GVMD(amp,m12,m32,s14,s15,s23,s24,s35)
      complex*16 amp,m12,m32,s14,s15,s23,s24,s35
      call gvmd_init()
      end
c ----------------------------------------------------------------------
      subroutine FSR_GVMD(amp,m12,m32,s14,s15,s23,s24,s35)
      complex*16 amp,m12,m32,s14,s15,s23,s24,s35
      call gvmd_init()
      end
