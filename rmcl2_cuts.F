c ======================================================================
c --- RadioMonteCarLow 2 (Strong2020) event selections -----------------
c ----------------------------------------------------------------------
c Experimental cuts of the RMCL2 scenarios, applied after testcuts to
c every generated event (0, 1 or 2 photons). Port of the cuts of
c P. Petit Rosas (github.com/paupetitrosas/PHOKARA_10.0,
c variables_cuts_KLOE-I.f, variables_cuts_KLOE-II.f and the earlier
c cuts_function_{Bes3,CMD,b}.f), with the definitions aligned to the
c CEEX implementation (SCRIPTS/ANALYSIS/Cuts.f, Variables.f).
c
c The scenario is fixed at compile time (make RMCL2=<name>):
c   RMCL2_SCENARIO = 0  none     (no extra cut: plain PHOKHARA)
c                    1  CMD      mu+mu-, pi+pi-  (0ph Born, ph0 = 1)
c                    2  KLOE-SA  mu+mu-gamma, pi+pi-gamma (ph0 = 0)
c                    3  KLOE-LA  mu+mu-gamma, pi+pi-gamma (ph0 = 0)
c                    4  B        mu+mu-gamma, pi+pi-gamma (ph0 = 0)
c                    5  BES3     mu+mu-gamma, pi+pi-gamma (ph0 = 0)
c
c Conventions: momenta(1) = e+ along +z, momenta(2) = e- along -z,
c momenta(3), momenta(4) = photons (zero four-vector when absent),
c momenta(6) = mu+/pi+, momenta(7) = mu-/pi-. All polar angles are
c measured from the e- direction, theta = acos(-p_z/|p|), as in CEEX.
c The input card cuts must be looser than the scenario (see README).
c ----------------------------------------------------------------------
#ifndef RMCL2_SCENARIO
#define RMCL2_SCENARIO 0
#endif
      subroutine rmcl2_testcuts(n,accepted)
      include 'phokhara_10.0.inc'
      integer n
      logical accepted
      logical rmcl2_cmd,rmcl2_kloe_sa,rmcl2_kloe_la,rmcl2_b,rmcl2_bes3
      integer iscen
      logical first
      character*7 name(5)
      save first
      data first /.true./
      data name /'CMD','KLOE-SA','KLOE-LA','B','BES3'/

      iscen = RMCL2_SCENARIO
      if (first) then
         first = .false.
         if (iscen.ge.1.and.iscen.le.5) then
            write(*,*)  'RMCL2 cuts: ',name(iscen)
            write(10,*) 'RMCL2 cuts: ',name(iscen)
         endif
      endif
      if (.not.accepted) return

      if (iscen.eq.1) then
         accepted = rmcl2_cmd()
      elseif (iscen.eq.2) then
         accepted = rmcl2_kloe_sa()
      elseif (iscen.eq.3) then
         accepted = rmcl2_kloe_la()
      elseif (iscen.eq.4) then
         accepted = rmcl2_b()
      elseif (iscen.eq.5) then
         accepted = rmcl2_bes3()
      endif
      end
c ----------------------------------------------------------------------
c --- kinematic helpers ------------------------------------------------
c ----------------------------------------------------------------------
c |p| of particle i
      real*8 function rmcl2_pabs(i)
      include 'phokhara_10.0.inc'
      integer i
      rmcl2_pabs = dSqrt(momenta(i,1)**2+momenta(i,2)**2
     &                  +momenta(i,3)**2)
      end
c p_T of particle i
      real*8 function rmcl2_pt(i)
      include 'phokhara_10.0.inc'
      integer i
      rmcl2_pt = dSqrt(momenta(i,1)**2+momenta(i,2)**2)
      end
c cos(theta) of particle i with respect to the e- direction (-z)
      real*8 function rmcl2_cth(i)
      include 'phokhara_10.0.inc'
      integer i
      real*8 rmcl2_pabs
      rmcl2_cth = -momenta(i,3)/rmcl2_pabs(i)
      end
c theta of particle i with respect to the e- direction [rad]
      real*8 function rmcl2_th(i)
      include 'phokhara_10.0.inc'
      integer i
      real*8 rmcl2_cth
      rmcl2_th = dacos(max(-1.d0,min(1.d0,rmcl2_cth(i))))
      end
c M^2_xx = (p6+p7)^2
      real*8 function rmcl2_mxx2()
      include 'phokhara_10.0.inc'
      rmcl2_mxx2 = (momenta(6,0)+momenta(7,0))**2
     &           - (momenta(6,1)+momenta(7,1))**2
     &           - (momenta(6,2)+momenta(7,2))**2
     &           - (momenta(6,3)+momenta(7,3))**2
      end
c photon slot ig (3 or 4) holds a photon
      logical function rmcl2_has_photon(ig)
      include 'phokhara_10.0.inc'
      integer ig
      rmcl2_has_photon = momenta(ig,0).gt.0.d0
      end
c ----------------------------------------------------------------------
c --- CMD: theta_avg in [1, pi-1] rad, |p+-| > 0.45 E_beam,
c ---      xi = |theta+ + theta- - pi| < 0.25 rad, dphi < 0.15 rad
c ----------------------------------------------------------------------
      logical function rmcl2_cmd()
      include 'phokhara_10.0.inc'
      real*8 rmcl2_th,rmcl2_pabs
      real*8 thp,thm,thavg,xi,phip,phim,dphi,ebm

      ebm  = (momenta(1,0)+momenta(2,0))/2.d0
      thp  = rmcl2_th(6)
      thm  = rmcl2_th(7)
      thavg = (thm-thp+pi)/2.d0
      xi   = abs(thp+thm-pi)
      phip = atan2(momenta(6,2),momenta(6,1))
      phim = atan2(momenta(7,2),momenta(7,1))
      dphi = abs(abs(phip-phim)-pi)
      rmcl2_cmd = thavg.ge.1.d0 .and. thavg.le.pi-1.d0
     &     .and. rmcl2_pabs(6).gt.0.45d0*ebm
     &     .and. rmcl2_pabs(7).gt.0.45d0*ebm
     &     .and. xi.lt.0.25d0 .and. dphi.lt.0.15d0
      end
c ----------------------------------------------------------------------
c --- KLOE tracks: 50 < theta+- < 130 deg, |p_z| > 0.09 or p_T > 0.16
c ----------------------------------------------------------------------
      logical function rmcl2_kloe_tracks()
      include 'phokhara_10.0.inc'
      real*8 rmcl2_th,rmcl2_pt
      real*8 thp,thm

      thp = rmcl2_th(6)*180.d0/pi
      thm = rmcl2_th(7)*180.d0/pi
      rmcl2_kloe_tracks = thp.gt.50.d0 .and. thp.lt.130.d0
     &     .and. thm.gt.50.d0 .and. thm.lt.130.d0
     &     .and. (abs(momenta(6,3)).gt.0.09d0.or.rmcl2_pt(6).gt.0.16d0)
     &     .and. (abs(momenta(7,3)).gt.0.09d0.or.rmcl2_pt(7).gt.0.16d0)
      end
c ----------------------------------------------------------------------
c --- KLOE-SA (KLOE-II): tracks, missing momentum -(p6+p7) within 15 deg
c ---   of a beam, 0.35 < M^2_xx < 0.95 GeV^2
c ----------------------------------------------------------------------
      logical function rmcl2_kloe_sa()
      include 'phokhara_10.0.inc'
      logical rmcl2_kloe_tracks
      real*8 rmcl2_mxx2
      real*8 px,py,pz,thmiss,mxx2

      rmcl2_kloe_sa = .false.
      if (.not.rmcl2_kloe_tracks()) return
      mxx2 = rmcl2_mxx2()
      if (.not.(mxx2.gt.0.35d0.and.mxx2.lt.0.95d0)) return
c     missing momentum -(p6+p7), angle from the e- direction (-z)
      px = -(momenta(6,1)+momenta(7,1))
      py = -(momenta(6,2)+momenta(7,2))
      pz = -(momenta(6,3)+momenta(7,3))
      thmiss = dacos(max(-1.d0,min(1.d0,
     &         -pz/dSqrt(px**2+py**2+pz**2))))*180.d0/pi
      rmcl2_kloe_sa = thmiss.lt.15.d0 .or. thmiss.gt.165.d0
      end
c ----------------------------------------------------------------------
c --- KLOE-LA (KLOE-I): tracks, a photon with 50 < theta_g < 130 deg and
c ---   E_g > 0.02 GeV, 0.10 < M^2_xx < 0.85 GeV^2
c ----------------------------------------------------------------------
      logical function rmcl2_kloe_la()
      include 'phokhara_10.0.inc'
      logical rmcl2_kloe_tracks,rmcl2_has_photon
      real*8 rmcl2_mxx2,rmcl2_th
      real*8 thg,mxx2
      integer ig
      logical tag

      rmcl2_kloe_la = .false.
      if (.not.rmcl2_kloe_tracks()) return
      mxx2 = rmcl2_mxx2()
      if (.not.(mxx2.gt.0.10d0.and.mxx2.lt.0.85d0)) return
      tag = .false.
      do ig = 3,4
         if (rmcl2_has_photon(ig)) then
            thg = rmcl2_th(ig)*180.d0/pi
            if (thg.gt.50.d0.and.thg.lt.130.d0
     &          .and.momenta(ig,0).gt.0.02d0) tag = .true.
         endif
      enddo
      rmcl2_kloe_la = tag
      end
c ----------------------------------------------------------------------
c --- B: 0.65 < theta+- < 2.75 rad, |p+-| > 1 GeV; gamma^(h) = hardest
c ---   photon with 0.6 < theta_g < 2.7 rad and E_g > 3 GeV; its
c ---   angle to the missing momentum -(p6+p7) < 0.3 rad, M_xxg > 8 GeV
c ----------------------------------------------------------------------
      logical function rmcl2_b()
      include 'phokhara_10.0.inc'
      logical rmcl2_has_photon
      real*8 rmcl2_th,rmcl2_pabs
      real*8 thp,thm,thg,emax,pm(3),cgg,thgg,mxxg2
      integer ig,ih,k

      rmcl2_b = .false.
      thp = rmcl2_th(6)
      thm = rmcl2_th(7)
      if (.not.(thp.gt.0.65d0.and.thp.lt.2.75d0
     &     .and.thm.gt.0.65d0.and.thm.lt.2.75d0
     &     .and.rmcl2_pabs(6).gt.1.d0.and.rmcl2_pabs(7).gt.1.d0)) return
c     hardest photon inside the acceptance
      ih = 0
      emax = 0.d0
      do ig = 3,4
         if (rmcl2_has_photon(ig)) then
            thg = rmcl2_th(ig)
            if (thg.gt.0.6d0.and.thg.lt.2.7d0
     &          .and.momenta(ig,0).gt.3.d0) then
               if (ih.eq.0.or.momenta(ig,0).gt.emax) then
                  ih = ig
                  emax = momenta(ig,0)
               endif
            endif
         endif
      enddo
      if (ih.eq.0) return
c     3D angle between gamma^(h) and the missing momentum
      do k = 1,3
         pm(k) = -(momenta(6,k)+momenta(7,k))
      enddo
      cgg = (pm(1)*momenta(ih,1)+pm(2)*momenta(ih,2)
     &      +pm(3)*momenta(ih,3))
     &      /dSqrt(pm(1)**2+pm(2)**2+pm(3)**2)/rmcl2_pabs(ih)
      thgg = dacos(max(-1.d0,min(1.d0,cgg)))
      mxxg2 = (momenta(6,0)+momenta(7,0)+momenta(ih,0))**2
     &      - (momenta(6,1)+momenta(7,1)+momenta(ih,1))**2
     &      - (momenta(6,2)+momenta(7,2)+momenta(ih,2))**2
     &      - (momenta(6,3)+momenta(7,3)+momenta(ih,3))**2
      rmcl2_b = thgg.lt.0.3d0 .and. mxxg2.gt.64.d0
      end
c ----------------------------------------------------------------------
c --- BES3: |cos theta+-| < 0.93, p_T+- > 0.3 GeV; photons accepted if
c ---   |cos theta_g| < 0.8 and E_g > 0.025 GeV, or 0.86 < |cos theta_g|
c ---   < 0.92 and E_g > 0.05 GeV; exactly one accepted photon with
c ---   E_g > 0.4 GeV
c ----------------------------------------------------------------------
      logical function rmcl2_bes3()
      include 'phokhara_10.0.inc'
      logical rmcl2_has_photon
      real*8 rmcl2_cth,rmcl2_pt
      real*8 acg,eg
      integer ig,nhard
      logical acc

      rmcl2_bes3 = .false.
      if (.not.(abs(rmcl2_cth(6)).lt.0.93d0
     &     .and.abs(rmcl2_cth(7)).lt.0.93d0
     &     .and.rmcl2_pt(6).gt.0.3d0.and.rmcl2_pt(7).gt.0.3d0)) return
      nhard = 0
      do ig = 3,4
         if (rmcl2_has_photon(ig)) then
            acg = abs(rmcl2_cth(ig))
            eg  = momenta(ig,0)
            acc = (acg.lt.0.8d0.and.eg.gt.0.025d0)
     &        .or.(acg.gt.0.86d0.and.acg.lt.0.92d0.and.eg.gt.0.05d0)
            if (acc.and.eg.gt.0.4d0) nhard = nhard+1
         endif
      enddo
      rmcl2_bes3 = nhard.eq.1
      end
