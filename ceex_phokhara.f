c ======================================================================
c CEEX from the PHOKHARA input card (README, item 12): the optional line
c   ceex: no(0), fixed order(1), CEEX resummation(2)
c hands the run to the CEEX Monte Carlo (libceex.so, make CEEX=<checkout>).
c CEEX generates nges unweighted events of the card's channel, order,
c energy, soft cutoff and pion form factor in the acceptance of the RMCL2
c scenario this executable was built for; PHOKHARA checks them against its
c own cuts, fills the RMCL2 histograms and writes them.
c ----------------------------------------------------------------------
c Called by the main program after input(), in place of the generation
      subroutine ceex_generate(nges,nm,outfile)
      include 'phokhara_10.0.inc'
      integer*8 nges
      integer nm
      character outfile*20
      external ceexevt
      character*2000 flags
      character*200 c
      character*8 scen
      real*8 res(10),Ar(1),sumw,sumw2,nev,nfail,nph(0:5),omega
      integer i,l,iseed
      common /ceexev/ sumw,sumw2,nev,nfail,nph

      call rmcl2_scenario_name(scen)
      call ceex_check_card(scen)
      if (iprint.eq.1) open(10,file=outfile,status='new')

c --- the CEEX flags ---------------------------------------------------
      l = 0
      flags = ' '
      if (ph0.eq.0) then
         if (pion.eq.0) call ceex_add(flags,l,'--process=mumug')
         if (pion.eq.1) call ceex_add(flags,l,'--process=pipig')
      else
         if (pion.eq.0) call ceex_add(flags,l,'--process=mumu')
         if (pion.eq.1) call ceex_add(flags,l,'--process=pipi')
      endif
      call ceex_add(flags,l,'--scenario='//scen)
      if (nlo.eq.0) call ceex_add(flags,l,'--LO')
      if (nlo.eq.1) call ceex_add(flags,l,'--NLO')
      if (ceex.eq.2) call ceex_add(flags,l,'--resum')
      write(c,'(A,ES22.15)') '--sqrts=',dSqrt(Sp)
      call ceex_squeeze(c)
      call ceex_add(flags,l,c)
      write(c,'(A,ES22.15)') '--emin=',w*dSqrt(Sp)
      call ceex_squeeze(c)
      call ceex_add(flags,l,c)
      write(c,'(A,I12)') '--generate=',nges
      call ceex_squeeze(c)
      call ceex_add(flags,l,c)
      write(c,'(A,I12)') '--nsearch=',nm
      call ceex_squeeze(c)
      call ceex_add(flags,l,c)
      call ranlxdf(Ar,1)                    ! the seed, from seed.dat
      iseed = 1 + int(Ar(1)*2.d7)
      write(c,'(A,I12)') '--seed=',iseed
      call ceex_squeeze(c)
      call ceex_add(flags,l,c)
      call ceex_add(flags,l,'--nohisto --outdir=ceex_output/')
      if (iprint.eq.2) then
         call ceex_add(flags,l,'--hepmc=ceex_events.hepmc3')
      else
         call ceex_add(flags,l,'--hepmc=none')
      endif
      if (pion.eq.1) then
         if (FF_pion.eq.-1) call ceex_add(flags,l,'--pointlike')
         if (FF_pion.eq.4) call ceex_add(flags,l,
     &        'CEEX_FPI=gvmd CEEX_GVMD_SET=phk_final')
         if (gvmd.ne.0) call ceex_add(flags,l,'--gvmd')
         if (gvmd.eq.1) call ceex_add(flags,l,'CEEX_GVMD_PIPIG=isr')
      endif
      call ceex_add(flags,l,ceex_flags)

      do i = 6,10,4
         write(i,*) '------------------------------------------------',
     &              '----'
         if (ceex.eq.1) write(i,*) '     PHOKHARA 10.0 with CEEX: ',
     &        'unweighted events, fixed order'
         if (ceex.eq.2) write(i,*) '     PHOKHARA 10.0 with CEEX: ',
     &        'unweighted events, CEEX resummation'
         write(i,*) 'CEEX flags: ',flags(1:l)
         write(i,*) 'acceptance: RMCL2 ',scen,' (the card''s ',
     &        'experimental cuts are not used)'
      enddo
      call flush(6)

c --- generation: ceexevt is called with every event -------------------
      sumw  = 0.d0
      sumw2 = 0.d0
      nev   = 0.d0
      nfail = 0.d0
      do i = 0,5
         nph(i) = 0.d0
      enddo
      do i = 0,2
         count(i) = 0.d0
      enddo
      call ceexrun(flags(1:l),ceexevt,res)

c --- results ----------------------------------------------------------
      omega = res(4)
      count(0) = res(5)                     ! trials; the weights are w*Omega
      call rmcl2_histo_scale(omega)
      call rmcl2_histo_end()
      do i = 6,10,4
         write(i,*) int(nev),' unweighted events of '
         write(i,*) int(res(5)),' trials'
         write(i,300) 'efficiency           = ',nev/res(5)
         write(i,310) 'events with 0 - 5 photons: ',(int(nph(l)),l=0,5)
         write(i,310) 'negative weight (-1), overweight events: ',
     &        int(res(7)),int(res(8))
         write(i,310) 'events failing the PHOKHARA RMCL2 cuts: ',
     &        int(nfail)
         write(i,300) 'CPU search, generation (s) = ',res(9),res(10)
         write(i,*)
         write(i,320) 'sigma events(nbarn) = ',omega*sumw/res(5),
     &        ' +- ',omega*dSqrt(abs(sumw2/res(5)-(sumw/res(5))**2)
     &        /res(5))
         write(i,*) 'Monte Carlo integrand'
         write(i,320) 'sigma_MC (nbarn) = ',res(1),' +- ',res(2)
         write(i,*) '------------------------------------------------',
     &              '----'
      enddo
      if (nfail.gt.0.d0) stop 'CEEX events outside the RMCL2 cuts'
 300  format(' ',a,2es16.8)
 310  format(' ',a,6i12)
 320  format(' ',a,es22.14,a,es12.4)
      end
c ----------------------------------------------------------------------
c One unweighted event of CEEX: nph photons, p(1..4,k) = (E,px,py,pz) of
c mu+/pi+, mu-/pi-, photons; e+ along +z as in PHOKHARA
      subroutine ceexevt(n,p,wgt)
      include 'phokhara_10.0.inc'
      integer n,i,k,m
      real*8 p(4,*),wgt
      real*8 sumw,sumw2,nev,nfail,nph(0:5)
      logical accepted
      common /ceexev/ sumw,sumw2,nev,nfail,nph

      do i = 0,3
         momenta(6,i) = p(i+1,1)
         momenta(7,i) = p(i+1,2)
         do k = 1,5
            m = 2 + k                        ! photons: 3, 4, 12, 13, 14
            if (k.gt.2) m = 9 + k
            momenta(m,i) = 0.d0
            if (k.le.n) momenta(m,i) = p(i+1,2+k)
         enddo
      enddo
      nev = nev + 1.d0
      nph(n) = nph(n) + 1.d0
      sumw  = sumw + wgt
      sumw2 = sumw2 + wgt**2
      accepted = .true.
      call rmcl2_testcuts(0,accepted)
      if (.not.accepted) nfail = nfail + 1.d0
      call rmcl2_histo(0,wgt)
      if (iprint.eq.1) then
         call writeevent()
         do k = 3,n
            write(10,'(A,I1,A,4ES26.17)') ' Photon',k,':',
     &           (momenta(9+k,i),i=0,3)
         enddo
         write(10,'(A,ES24.16)') ' Weight: ',wgt
      endif
      end
c ----------------------------------------------------------------------
c What CEEX does not do stops the run instead of being ignored
      subroutine ceex_check_card(scen)
      include 'phokhara_10.0.inc'
      character*8 scen
      character*80 m
      m = ' '
      if (scen.eq.' ') m = 'use a scenario executable (make rmcl2)'
      if ((scen.eq.'CMD').neqv.(ph0.ne.0))
     &     m = 'CMD needs ph0 = 1 or -1, the other scenarios ph0 = 0'
      if (pion.ne.0.and.pion.ne.1) m = 'mu+mu- (0), pi+pi- (1) only'
      if (fsr.ne.2) m = 'always ISR+INT+FSR: set fsr = 2'
      if (nlo.eq.1.and.fsrnlo.ne.1) m = 'nlo = 1 needs IFSNLO = 1'
      if (nlo.eq.0.and.(fsrnlo.ne.0.or.nlo2.ne.0))
     &     m = 'nlo = 0 (LO) needs IFSNLO = 0 and full NLO = 0'
      if (pion.eq.1.and.nlo.eq.1.and.nlo2.ne.1)
     &     m = 'pi+pi- at nlo = 1 needs full NLO = 1'
      if (ivac.ne.0) m = 'ivac = 0 only (muons: --vp in ceex flags)'
      if (narr_res.ne.0.or.chi_sw.ne.0.or.be_r.ne.0)
     &     m = 'narr_res = chi_sw = be_r = 0 only'
      if (pion.eq.1.and.FF_pion.ne.-1.and.FF_pion.ne.3
     &     .and.FF_pion.ne.4) m = 'FF_pion = 3, -1 or 4 only'
      if (gvmd.lt.0.or.gvmd.gt.2) m = 'gvmd: no(0), ISR(1), ISR+FSR(2)'
      if (gvmd.ne.0.and.(pion.ne.1.or.FF_pion.ne.4.or.nlo.ne.1))
     &     m = 'gvmd = 1, 2 needs pion = 1, FF_pion = 4, nlo = 1'
      if (iprint.lt.0.or.iprint.gt.2)
     &     m = 'printing: no(0), outfile(1), HepMC3(2)'
      if (m.eq.' ') return
      write(*,*)  'ceex: ',m
      write(10,*) 'ceex: ',m
      stop 1
      end
c ----------------------------------------------------------------------
c append a flag and a blank
      subroutine ceex_add(flags,l,c)
      character*(*) flags,c
      integer l,n
      n = len(c)
      do while (n.gt.0)
         if (c(n:n).ne.' ') goto 10
         n = n-1
      enddo
 10   if (n.eq.0) return
      if (l+n+1.gt.len(flags)) stop 'ceex_add: flags too long'
      flags(l+1:l+n+1) = c(1:n)//' '
      l = l+n+1
      end
c remove the blanks
      subroutine ceex_squeeze(c)
      character*(*) c
      integer i,k
      k = 0
      do i = 1,len(c)
         if (c(i:i).ne.' ') then
            k = k+1
            c(k:k) = c(i:i)
         endif
      enddo
      if (k.lt.len(c)) c(k+1:) = ' '
      end
