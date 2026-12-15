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
c slot ig holds a photon: 3, 4; CEEX events (ceex_phokhara.f) also use
c 12, 13, 14. Slots 5-11 are other particles.
      logical function rmcl2_has_photon(ig)
      include 'phokhara_10.0.inc'
      integer ig
      rmcl2_has_photon = (ig.le.4 .or. ig.ge.12)
     &     .and. momenta(ig,0).gt.0.d0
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
      do ig = 3,14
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
      do ig = 3,14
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
      do ig = 3,14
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
c ======================================================================
c --- RMCL2 histograms -------------------------------------------------
c ----------------------------------------------------------------------
c The observables of the scenario, booked and binned as in CEEX
c (SCRIPTS/ANALYSIS/Histo.f, Variables.f: same names, ranges, bins and
c definitions), filled with the weights of PHOKHARA's MC-integrand
c histograms (second run), and written by rmcl2_histo_end to
c rmcl2_histograms.dat in CEEX's format: per histogram a line
c ' Histogram:<name>', then per bin 'x_low x_high dsigma/dx error'
c [nb per unit of x], then ' Integral = <sigma in range>'. As for
c PHOKHARA's own histograms, the photon multiplicities n = 0, 1, 2 are
c averaged over their own number of trials, count(n), and added.
c ----------------------------------------------------------------------
      block data rmcl2_hdata
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      character*8 hname(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      common /rmcl2_hn/ hname
      data booked /.false./, nh /0/
      end
c ----------------------------------------------------------------------
c book histogram k: name, range, bins
      subroutine rmcl2_book(k,name,xlo,xhi,nb)
      integer k,nb
      character*(*) name
      double precision xlo,xhi
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      character*8 hname(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      common /rmcl2_hn/ hname
      hname(k) = name
      hlo(k) = xlo
      hhi(k) = xhi
      nbin(k) = nb
      nh = max(nh,k)
      end
c ----------------------------------------------------------------------
c the scenario's histograms (CEEX scenario_hist_defs)
      subroutine rmcl2_histo_book()
      integer iscen
      iscen = RMCL2_SCENARIO
      if (iscen.eq.1) then
       call rmcl2_book( 1,'mxx',  0.3d0, 7.000000001d-1, 80)
       call rmcl2_book( 2,'cth+', -0.64d0, 0.64d0, 64)
       call rmcl2_book( 3,'cth-', -0.64d0, 0.64d0, 64)
       call rmcl2_book( 4,'thav', 1.d0, 3.14159265358979324d0-1.d0, 50)
       call rmcl2_book( 5,'xi',   0.d0, 0.25d0, 50)
       call rmcl2_book( 6,'p+',   0.45d0, 1.d0, 55)
       call rmcl2_book( 7,'dphi', 0.d0, 0.15d0, 30)
       call rmcl2_book( 8,'p-',   0.45d0, 1.d0, 55)
       call rmcl2_book( 9,'p+c',  0.45d0, 1.d0, 55)
       call rmcl2_book(10,'p-c',  0.45d0, 1.d0, 55)
      elseif (iscen.eq.2) then
       call rmcl2_book( 1,'sth+',  50.d0, 130.d0, 80)
       call rmcl2_book( 2,'sth-',  50.d0, 130.d0, 80)
       call rmcl2_book( 3,'sp+',  215.d0, 515.d0, 60)
       call rmcl2_book( 4,'sp-',  215.d0, 515.d0, 60)
       call rmcl2_book( 5,'spz+',   0.d0, 375.d0, 75)
       call rmcl2_book( 6,'spz-',   0.d0, 375.d0, 75)
       call rmcl2_book( 7,'spp+', 200.d0, 500.d0, 60)
       call rmcl2_book( 8,'spp-', 200.d0, 500.d0, 60)
       call rmcl2_book( 9,'smxx', 591.d0, 975.d0, 50)
       call rmcl2_book(10,'sxi',    0.d0,  60.d0, 60)
       call rmcl2_book(11,'sdphi',  0.d0,  25.d0, 50)
       call rmcl2_book(12,'sthav', 50.d0, 130.d0, 80)
       call rmcl2_book(13,'smtrk',  0.d0, 500.d0, 50)
       call rmcl2_book(14,'sthtgl',165.d0, 180.d0, 60)
       call rmcl2_book(15,'sthtgs', 0.d0,  15.d0, 60)
       call rmcl2_book(16,'smxxc',591.d0, 975.d0, 50)
       call rmcl2_book(17,'smtrkc', 0.d0, 500.d0, 50)
      elseif (iscen.eq.3) then
       call rmcl2_book( 1,'lth+',  50.d0, 130.d0, 80)
       call rmcl2_book( 2,'lth-',  50.d0, 130.d0, 80)
       call rmcl2_book( 3,'lp+',  140.d0, 515.d0, 75)
       call rmcl2_book( 4,'lp-',  140.d0, 515.d0, 75)
       call rmcl2_book( 5,'lpz+',   0.d0, 330.d0, 66)
       call rmcl2_book( 6,'lpz-',   0.d0, 330.d0, 66)
       call rmcl2_book( 7,'lpp+', 106.d0, 518.5d0, 75)
       call rmcl2_book( 8,'lpp-', 106.d0, 518.5d0, 75)
       call rmcl2_book( 9,'lmxx', 316.d0, 922.d0, 60)
       call rmcl2_book(10,'lxi',    0.d0,  80.d0, 40)
       call rmcl2_book(11,'ldphi',  0.d0, 180.d0, 60)
       call rmcl2_book(12,'lthav', 50.d0, 130.d0, 80)
       call rmcl2_book(13,'leg',   20.d0, 465.d0, 89)
       call rmcl2_book(14,'lthg',  50.d0, 130.d0, 80)
       call rmcl2_book(15,'lmxxg',270.d0,1020.d0, 75)
       call rmcl2_book(16,'lmtrk',  0.d0, 500.d0, 50)
       call rmcl2_book(17,'lmxxc',316.d0, 922.d0, 60)
       call rmcl2_book(18,'lmtrkc', 0.d0, 500.d0, 50)
      elseif (iscen.eq.4) then
       call rmcl2_book( 1,'bp+',  1.d3, 5.d3, 100)
       call rmcl2_book( 2,'bth+', 0.65d0, 2.75d0, 42)
       call rmcl2_book( 3,'bp-',  1.d3, 5.d3, 100)
       call rmcl2_book( 4,'bth-', 0.65d0, 2.75d0, 42)
       call rmcl2_book( 5,'beg',  3.d3, 5.d3, 100)
       call rmcl2_book( 6,'bthg', 0.6d0, 2.7d0, 42)
       call rmcl2_book( 7,'bthav',0.52d0, 2.63d0, 50)
       call rmcl2_book( 8,'bdphi',0.d0, 1.d0, 100)
       call rmcl2_book( 9,'bxi',  0.d0, 1.d0, 100)
       call rmcl2_book(10,'bmxx', 0.d0, 6.4d3, 160)
       call rmcl2_book(11,'bmxxrw',0.d0, 2.4d3, 600)
       call rmcl2_book(12,'bmxxg',8.d3, 1.d4, 50)
       call rmcl2_book(13,'bthgg',0.d0, 0.3d0, 60)
      elseif (iscen.eq.5) then
       call rmcl2_book( 1,'ecth+', 0.d0, 0.93d0, 31)
       call rmcl2_book( 2,'ecth-', 0.d0, 0.93d0, 31)
       call rmcl2_book( 3,'epp+',  3.d2, 2.d3, 85)
       call rmcl2_book( 4,'epp-',  3.d2, 2.d3, 85)
       call rmcl2_book( 5,'ep+',   3.d2, 2.d3, 85)
       call rmcl2_book( 6,'ep-',   3.d2, 2.d3, 85)
       call rmcl2_book( 7,'eeg',   2.5d1, 2.d3, 79)
       call rmcl2_book( 8,'edphi', 0.d0, 1.d0, 50)
       call rmcl2_book( 9,'exi',   0.d0, 2.4d0, 60)
       call rmcl2_book(10,'emxx',  8.d1, 4.08d3, 100)
       call rmcl2_book(11,'emxxrw',0.d0, 2.4d3, 600)
       call rmcl2_book(12,'emxxg', 0.d0, 4.d3, 100)
       call rmcl2_book(13,'ecthg', 0.d0, 1.d0, 50)
       call rmcl2_book(14,'ethav', 0.3d0, 2.8d0, 50)
      endif
      end
c ----------------------------------------------------------------------
c add weight wgt at x to histogram k, multiplicity n: CEEX fill_histogram
c (x_low <= x < x_high, the last bin closed up to 1e-9 of the range;
c outside, or NaN, nothing)
      subroutine rmcl2_hfill(k,x,n,wgt)
      integer k,n
      double precision x,wgt
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      integer j
      double precision dx

      dx = (hhi(k)-hlo(k))/dble(nbin(k))
      if (x.ge.hhi(k) .and. x.le.hhi(k)+1.d-9*(hhi(k)-hlo(k))) then
         j = nbin(k)
      elseif (.not.(x.ge.hlo(k) .and. x.lt.hhi(k))) then
         return
      else
         j = int((x-hlo(k))/(hhi(k)-hlo(k))*nbin(k)) + 1
         j = min(max(j,1),nbin(k))
         do while (x.lt.hlo(k)+(j-1)*dx .and. j.gt.1)
            j = j-1
         enddo
         do while (.not.(x.lt.hlo(k)+j*dx) .and. j.lt.nbin(k))
            j = j+1
         enddo
      endif
      hw(j,k,n)  = hw(j,k,n) + wgt
      hw2(j,k,n) = hw2(j,k,n) + wgt**2
      end
c ----------------------------------------------------------------------
c invariant mass of particles i (+ j, + l; 0 = none) [GeV]
      double precision function rmcl2_mass(i,j,l)
      include 'phokhara_10.0.inc'
      integer i,j,l,k
      double precision q(0:3)
      do k = 0,3
         q(k) = momenta(i,k)
         if (j.gt.0) q(k) = q(k) + momenta(j,k)
         if (l.gt.0) q(k) = q(k) + momenta(l,k)
      enddo
      rmcl2_mass = q(0)**2-q(1)**2-q(2)**2-q(3)**2
      rmcl2_mass = sign(dSqrt(abs(rmcl2_mass)),rmcl2_mass)
      end
c ----------------------------------------------------------------------
c fill the scenario's histograms with the accepted event in momenta,
c weight wgt, photon multiplicity n (CEEX fill_histo)
      subroutine rmcl2_histo(n,wgt)
      include 'phokhara_10.0.inc'
      integer n
      double precision wgt
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      double precision rmcl2_th,rmcl2_cth,rmcl2_pabs,rmcl2_pt
      double precision rmcl2_mass,rmcl2_mxx2
      logical rmcl2_has_photon
      integer iscen,ig,itag,k,k2
      double precision d2r,thp,thm,phip,phim,dphi,xi,thavg,mxx,pp,pm
      double precision ebm,pp2,pm2,a,m2,mtrk,lo,hi,thmiss,pmiss(3)
      double precision thg,eg,acg,cgg,emax
      logical acc

      iscen = RMCL2_SCENARIO
      if (iscen.lt.1 .or. iscen.gt.5) return
      if (.not.booked) then
         call rmcl2_histo_book()
         booked = .true.
      endif
      d2r = 180.d0/pi
      thp = rmcl2_th(6)
      thm = rmcl2_th(7)
      thavg = (thm-thp+pi)/2.d0
      xi = abs(thp+thm-pi)
      phip = atan2(momenta(6,2),momenta(6,1))
      phim = atan2(momenta(7,2),momenta(7,1))
      dphi = abs(abs(phip-phim)-pi)
      mxx = rmcl2_mass(6,7,0)

      if (iscen.eq.2 .or. iscen.eq.3) then
c ---    KLOE tracks (CEEX fill_kloe_tracks)
         call rmcl2_hfill( 1,thp*d2r,n,wgt)
         call rmcl2_hfill( 2,thm*d2r,n,wgt)
         call rmcl2_hfill( 3,rmcl2_pabs(6)*1.d3,n,wgt)
         call rmcl2_hfill( 4,rmcl2_pabs(7)*1.d3,n,wgt)
         call rmcl2_hfill( 5,abs(momenta(6,3))*1.d3,n,wgt)
         call rmcl2_hfill( 6,abs(momenta(7,3))*1.d3,n,wgt)
         call rmcl2_hfill( 7,rmcl2_pt(6)*1.d3,n,wgt)
         call rmcl2_hfill( 8,rmcl2_pt(7)*1.d3,n,wgt)
         call rmcl2_hfill( 9,mxx*1.d3,n,wgt)
         call rmcl2_hfill(10,xi*d2r,n,wgt)
         call rmcl2_hfill(11,dphi*d2r,n,wgt)
         call rmcl2_hfill(12,thavg*d2r,n,wgt)
c ---    track mass (CEEX get_mtrk, fill_kloe_track_mass)
         pp2 = rmcl2_pabs(6)**2
         pm2 = rmcl2_pabs(7)**2
         a = (momenta(1,0)+momenta(2,0)-dSqrt(
     &        (momenta(6,1)+momenta(7,1))**2
     &       +(momenta(6,2)+momenta(7,2))**2
     &       +(momenta(6,3)+momenta(7,3))**2))**2
         m2 = a/4.d0-(pp2+pm2)/2.d0+(pp2-pm2)**2/(4.d0*a)
         mtrk = sign(dSqrt(abs(m2)),m2)*1.d3
         if (pion.eq.0) then
            lo = 80.d0
            hi = 115.d0
         else
            lo = 130.d0
            hi = 220.d0
         endif
c        histogram numbers of M_trk, M_xx in the M_trk window, M_trk
c        for 0.5 < M^2_xx < 0.7: SA 13, 16, 17; LA 16, 17, 18
         if (iscen.eq.2) then
            k = 13
            k2 = 16
         else
            k = 16
            k2 = 17
         endif
         call rmcl2_hfill(k,mtrk,n,wgt)
         if (mtrk.gt.lo .and. mtrk.lt.hi)
     &      call rmcl2_hfill(k2,mxx*1.d3,n,wgt)
         if (rmcl2_mxx2().gt.0.5d0 .and. rmcl2_mxx2().lt.0.7d0)
     &      call rmcl2_hfill(k2+1,mtrk,n,wgt)
         if (iscen.eq.2) then
c ---       angle of the missing momentum -(p6+p7) from the e- beam
            do k = 1,3
               pmiss(k) = -(momenta(6,k)+momenta(7,k))
            enddo
            thmiss = dacos(max(-1.d0,min(1.d0,-pmiss(3)
     &           /dSqrt(pmiss(1)**2+pmiss(2)**2+pmiss(3)**2))))*d2r
            call rmcl2_hfill(14,thmiss,n,wgt)
            call rmcl2_hfill(15,thmiss,n,wgt)
         else
c ---       tagged photon: the hardest with 50 < theta < 130 deg and
c ---       E > 0.02 GeV (CEEX find_itag)
            itag = 0
            emax = 0.d0
            do ig = 3,14
               if (rmcl2_has_photon(ig)) then
                  thg = rmcl2_th(ig)*d2r
                  eg = momenta(ig,0)
                  if (thg.gt.50.d0.and.thg.lt.130.d0.and.eg.gt.0.02d0)
     &               then
                     if (itag.eq.0 .or. eg.gt.emax) then
                        itag = ig
                        emax = eg
                     endif
                  endif
               endif
            enddo
            if (itag.gt.0) then
               call rmcl2_hfill(13,momenta(itag,0)*1.d3,n,wgt)
               call rmcl2_hfill(14,rmcl2_th(itag)*d2r,n,wgt)
               call rmcl2_hfill(15,rmcl2_mass(6,7,itag)*1.d3,n,wgt)
            endif
         endif

      elseif (iscen.eq.1) then
         ebm = (momenta(1,0)+momenta(2,0))/2.d0
         pp = rmcl2_pabs(6)/ebm
         pm = rmcl2_pabs(7)/ebm
         call rmcl2_hfill( 1,mxx,n,wgt)
         call rmcl2_hfill( 2,rmcl2_cth(6),n,wgt)
         call rmcl2_hfill( 3,rmcl2_cth(7),n,wgt)
         call rmcl2_hfill( 4,thavg,n,wgt)
         call rmcl2_hfill( 5,xi,n,wgt)
         call rmcl2_hfill( 6,pp,n,wgt)
         call rmcl2_hfill( 7,dphi,n,wgt)
         call rmcl2_hfill( 8,pm,n,wgt)
         if (pm.gt.0.45d0 .and. pm.lt.0.6d0)
     &      call rmcl2_hfill( 9,pp,n,wgt)
         if (pp.gt.0.45d0 .and. pp.lt.0.6d0)
     &      call rmcl2_hfill(10,pm,n,wgt)

      else
c ---    B and BES3: gamma^(h), the hardest accepted photon
         itag = 0
         emax = 0.d0
         do ig = 3,14
            if (rmcl2_has_photon(ig)) then
               eg = momenta(ig,0)
               if (iscen.eq.4) then
                  thg = rmcl2_th(ig)
                  acc = thg.gt.0.6d0.and.thg.lt.2.7d0.and.eg.gt.3.d0
               else
                  acg = abs(rmcl2_cth(ig))
                  acc = (acg.lt.0.8d0.and.eg.gt.0.025d0)
     &              .or.(acg.gt.0.86d0.and.acg.lt.0.92d0
     &                   .and.eg.gt.0.05d0)
               endif
               if (acc .and. (itag.eq.0 .or. eg.gt.emax)) then
                  itag = ig
                  emax = eg
               endif
            endif
         enddo
         if (itag.eq.0) return
         if (iscen.eq.4) then
            do k = 1,3
               pmiss(k) = -(momenta(6,k)+momenta(7,k))
            enddo
            cgg = (pmiss(1)*momenta(itag,1)+pmiss(2)*momenta(itag,2)
     &           +pmiss(3)*momenta(itag,3))
     &         /dSqrt(pmiss(1)**2+pmiss(2)**2+pmiss(3)**2)
     &         /rmcl2_pabs(itag)
            call rmcl2_hfill( 1,rmcl2_pabs(6)*1.d3,n,wgt)
            call rmcl2_hfill( 2,thp,n,wgt)
            call rmcl2_hfill( 3,rmcl2_pabs(7)*1.d3,n,wgt)
            call rmcl2_hfill( 4,thm,n,wgt)
            call rmcl2_hfill( 5,momenta(itag,0)*1.d3,n,wgt)
            call rmcl2_hfill( 6,rmcl2_th(itag),n,wgt)
            call rmcl2_hfill( 7,thavg,n,wgt)
            call rmcl2_hfill( 8,dphi/pi,n,wgt)
            call rmcl2_hfill( 9,xi/pi,n,wgt)
            call rmcl2_hfill(10,mxx*1.d3,n,wgt)
            call rmcl2_hfill(11,mxx*1.d3,n,wgt)
            call rmcl2_hfill(12,rmcl2_mass(6,7,itag)*1.d3,n,wgt)
            call rmcl2_hfill(13,dacos(min(1.d0,cgg)),n,wgt)
         else
            call rmcl2_hfill( 1,abs(rmcl2_cth(6)),n,wgt)
            call rmcl2_hfill( 2,abs(rmcl2_cth(7)),n,wgt)
            call rmcl2_hfill( 3,rmcl2_pt(6)*1.d3,n,wgt)
            call rmcl2_hfill( 4,rmcl2_pt(7)*1.d3,n,wgt)
            call rmcl2_hfill( 5,rmcl2_pabs(6)*1.d3,n,wgt)
            call rmcl2_hfill( 6,rmcl2_pabs(7)*1.d3,n,wgt)
            call rmcl2_hfill( 7,momenta(itag,0)*1.d3,n,wgt)
            call rmcl2_hfill( 8,dphi/pi,n,wgt)
            call rmcl2_hfill( 9,xi,n,wgt)
            call rmcl2_hfill(10,mxx*1.d3,n,wgt)
            call rmcl2_hfill(11,mxx*1.d3,n,wgt)
            call rmcl2_hfill(12,rmcl2_mass(6,7,itag)*1.d3,n,wgt)
            call rmcl2_hfill(13,abs(rmcl2_cth(itag)),n,wgt)
            call rmcl2_hfill(14,thavg,n,wgt)
         endif
      endif
      end
c ----------------------------------------------------------------------
c multiply the histogram weights by f (CEEX events: filled with weight 1
c before the normalisation is known)
      subroutine rmcl2_histo_scale(f)
      double precision f
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      integer j,k,n
      do n = 0,2
         do k = 1,maxh
            do j = 1,maxb
               hw(j,k,n)  = hw(j,k,n)*f
               hw2(j,k,n) = hw2(j,k,n)*f**2
            enddo
         enddo
      enddo
      end
c ----------------------------------------------------------------------
c the scenario of this build, ' ' for none
      subroutine rmcl2_scenario_name(c)
      character*8 c,name(0:5)
      data name /' ','CMD','KLOE-SA','KLOE-LA','B','BES3'/
      c = name(RMCL2_SCENARIO)
      end
c ----------------------------------------------------------------------
c write the histograms: per multiplicity n the mean weight over count(n)
c trials and its error, added over n, divided by the bin width
      subroutine rmcl2_histo_end()
      include 'phokhara_10.0.inc'
      integer maxh,maxb
      parameter (maxh = 18, maxb = 600)
      double precision hw(maxb,maxh,0:2),hw2(maxb,maxh,0:2)
      double precision hlo(maxh),hhi(maxh)
      integer nh,nbin(maxh)
      character*8 hname(maxh)
      logical booked
      common /rmcl2_h/ hw,hw2,hlo,hhi,nh,nbin,booked
      common /rmcl2_hn/ hname
      integer k,j,m
      double precision dx,h,e2,hm,tot

      if (RMCL2_SCENARIO.lt.1 .or. RMCL2_SCENARIO.gt.5) return
      if (.not.booked) then
         call rmcl2_histo_book()
         booked = .true.
      endif
      open(31,file='rmcl2_histograms.dat',status='unknown')
      do k = 1,nh
         write(31,'(a)') ' Histogram:'//trim(hname(k))
         dx = (hhi(k)-hlo(k))/dble(nbin(k))
         tot = 0.d0
         do j = 1,nbin(k)
            h = 0.d0
            e2 = 0.d0
            do m = 0,2
               if (count(m).gt.0.d0) then
                  hm = hw(j,k,m)/count(m)
                  h = h + hm
                  e2 = e2 + abs(hw2(j,k,m)/count(m)-hm**2)/count(m)
               endif
            enddo
            write(31,'(4ES24.15)') hlo(k)+(j-1)*dx, hlo(k)+j*dx,
     &           h/dx, dSqrt(e2)/dx
            tot = tot + h
         enddo
         write(31,'(a,ES24.15)') ' Integral = ',tot
      enddo
      close(31)
      end
