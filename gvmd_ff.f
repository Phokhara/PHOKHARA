c ======================================================================
c --- GVMD pion form factor, FF_pion = 4 -------------------------------
c ----------------------------------------------------------------------
c F(q2) = sum_v a_v L_v/(L_v - q2), L_v = m_v^2 - i m_v Gamma_v, over
c rho, rho' and omega, sum_v a_v = 1 (to 1e-5). P. Petit Rosas's
c FF_pion = 4 (github.com/paupetitrosas/PHOKARA_10.0, 9a842dd "GVMD
c final sync"): the tree form factor that goes with the GVMD loops
c (gvmd = 1, 2), whose amplitudes in gvmd/GVMD{ISR,FSR}.f90 use the
c same parameters. It is CEEX's CEEX_GVMD_SET=phk_final.
c ----------------------------------------------------------------------
      complex*16 function PionFF_GVMD(q2)
      implicit none
      double precision q2
      integer nv
      parameter (nv = 3)
      double precision m(nv),g(nv),absa(nv),arga(nv)
c                rho          rho'          omega
      data m    /0.77549d0,   1.3698d0,     0.78266d0/
      data g    /0.14570d0,   0.38521d0,    0.008560d0/
      data absa /1.08711d0,   0.0887d0,     0.0016d0/
      data arga /0.00115819d0,3.159d0,      0.179d0/
      complex*16 lv,av
      integer v

      PionFF_GVMD = dcmplx(0.d0,0.d0)
      do v = 1,nv
         lv = dcmplx(m(v)**2,-m(v)*g(v))
         av = absa(v)*exp(dcmplx(0.d0,arga(v)))
         PionFF_GVMD = PionFF_GVMD + av*lv/(lv - q2)
      enddo
      end
