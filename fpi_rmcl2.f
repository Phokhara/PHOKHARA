c ======================================================================
c --- RadioMonteCarLow 2 (Strong2020) pion form factor, FF_pion = 3 ---
c ----------------------------------------------------------------------
c Gounaris-Sakurai rho with omega and phi mixing, plus rho', rho'' and
c rho''' (parameters of the RadioMonteCarLow 2 report). Port of
c P. Petit Rosas's FF_pion = 3 (github.com/paupetitrosas/PHOKARA_10.0),
c written as the scalar form_factor_s of the CEEX Monte Carlo
c (SCRIPTS/fpi.f90): same parameters and pion mass, same expressions,
c in GeV instead of MeV; also defined for q2 < 4 mpi^2. The vacuum
c polarisation is part of this F_pi: run it with ivac = 0.
c ----------------------------------------------------------------------
      complex*16 function PionFF_RMCL2(q2)
      implicit none
      double precision q2
      double precision mr,gr,mw,gw,cw,aw,mphi,gphi,cphi,aphi
      double precision mrr,grr,crr,arr,mrrr,grrr,crrr,arrr
      double precision mrrrr,grrrr,crrrr,arrrr
      parameter (mr = 0.77456d0, gr = 0.14832d0)
      parameter (mw = 0.78248d0, gw = 0.00855d0)
      parameter (cw = 0.00158d0, aw = 0.075d0)
      parameter (mphi = 1.01947d0, gphi = 0.00425d0)
      parameter (cphi = 0.00045d0, aphi = 2.888d0)
      parameter (mrr = 1.4859d0, grr = 0.37360d0)
      parameter (crr = 0.14104d0, arr = 3.7797d0)
      parameter (mrrr = 1.8668d0, grrr = 0.30334d0)
      parameter (crrr = 0.0614d0, arrr = 1.429d0)
      parameter (mrrrr = 2.2645d0, grrrr = 0.11327d0)
      parameter (crrrr = 0.0047d0, arrrr = 0.921d0)
      complex*16 dw,dphi,drr,drrr,drrrr,i_
      complex*16 rmcl2_gs,rmcl2_bw

      i_    = dcmplx(0.d0,1.d0)
      dw    = cw   *exp(i_*aw)
      dphi  = cphi *exp(i_*aphi)
      drr   = crr  *exp(i_*arr)
      drrr  = crrr *exp(i_*arrr)
      drrrr = crrrr*exp(i_*arrrr)

      PionFF_RMCL2 = rmcl2_gs(q2,mr,gr)
     &     *(1.d0 + q2/mw**2*dw*rmcl2_bw(q2,mw,gw)
     &            + q2/mphi**2*dphi*rmcl2_bw(q2,mphi,gphi))
      PionFF_RMCL2 = PionFF_RMCL2 + drr*rmcl2_gs(q2,mrr,grr)
     &     + drrr*rmcl2_gs(q2,mrrr,grrr)
     &     + drrrr*rmcl2_gs(q2,mrrrr,grrrr)
      PionFF_RMCL2 = PionFF_RMCL2/(1.d0 + drr + drrr + drrrr)
      end
c ----------------------------------------------------------------------
c Breit-Wigner, m^2/(m^2 - q2 - i m Gamma)
      complex*16 function rmcl2_bw(q2,mass,width)
      implicit none
      double precision q2,mass,width
      rmcl2_bw = mass**2/dcmplx(mass**2 - q2, -mass*width)
      end
c ----------------------------------------------------------------------
c Gounaris-Sakurai propagator, normalised to 1 at q2 = 0
      complex*16 function rmcl2_gs(q2,mass,width)
      implicit none
      double precision q2,mass,width
      double precision mpi,pi
      parameter (mpi = 0.13957039d0)
      parameter (pi = 3.14159265358979323846d0)
      double precision pm,pq,d,hm,hp,gam,hq,f

      pm = 0.5d0*sqrt(mass**2 - 4.d0*mpi**2)
      pq = 0.5d0*sqrt(abs(q2 - 4.d0*mpi**2))
      d  = 3.d0/pi*mpi**2/pm**2*log((mass + 2.d0*pm)/2.d0/mpi)
     &   + 0.5d0*mass/pi/pm - mass*mpi**2/pi/pm**3
      hm = 2.d0/pi*pm/mass*log((mass + 2.d0*pm)/2.d0/mpi)
      hp = 0.5d0*mpi**2/pm**2/mass**2*hm + 0.5d0/pi/mass**2

      if (q2.gt.4.d0*mpi**2) then
         gam = width*(pq/pm)**3*sqrt(mass**2/q2)
         hq  = 2.d0/pi*pq/sqrt(abs(q2))
     &       *log((sqrt(abs(q2)) + 2.d0*pq)/2.d0/mpi)
         f   = width*mass**2/pm**3*((hq - hm)*pq**2
     &       + (mass**2 - q2)*hp*pm**2)
      elseif (abs(q2).lt.1.d-62) then
         gam = 0.d0
         hq  = 1.d0/pi
         f   = width*mass**2/pm**3*(-(hq - hm)*pq**2
     &       + (mass**2 - q2)*hp*pm**2)
      else
         gam = 0.d0
         hq  = 2.d0/pi*pq/sqrt(abs(q2))*atan(sqrt(abs(q2))/pq/2.d0)
         f   = width*mass**2/pm**3*(-(hq - hm)*pq**2
     &       + (mass**2 - q2)*hp*pm**2)
      endif
      rmcl2_gs = (mass**2 + d*mass*width)
     &         /dcmplx(mass**2 - q2 + f, -mass*gam)
      end
