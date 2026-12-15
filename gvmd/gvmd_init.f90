! gvmd_init: initialises COLLIER for the GVMD loops (gvmd = 1, 2), for
! phokhara_10.0.f, which does not use the module modInts itself (so that
! it compiles without COLLIER). Built with GVMD=1; see gvmd_stub.f.
subroutine gvmd_init()
  use modInts
  implicit none
  call initCollier()
end subroutine gvmd_init
