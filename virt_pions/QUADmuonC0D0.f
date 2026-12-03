
c --------------------------------------
c   A0finG1=A0finG(0,musq)                                 
c --------------------------------------
      complex*32 function A0finG1_QUAD(musq)
      implicit none
      real*16 musq
      A0finG1_QUAD = (0.q0,0.q0)
      end

c --------------------------------------
c   A0finG2=A0finG(M,musq)                                 
c --------------------------------------
      complex*32 function A0finG2_QUAD(M,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M,musq
      A0finG2_QUAD = M*M*(-Log(M*M/musq)+1.q0)
      end

c --------------------------------------
c   B0finG1=B0finG(0,0,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG1_QUAD(s,musq)
      include 'QUADmuonc0d0.inc'
      real*16 s,musq,b,c

      if (s.gt.0.q0) then 
         B0finG1_QUAD = -(Log(s/musq)-Ipi)+2.q0
      else
         B0finG1_QUAD = -Log(-s/musq)+2.q0
      endif
      end

c --------------------------------------
c   B0finG2=B0finG(M1,0,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG2_QUAD(M1,s,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,s,musq,msq

      msq = M1*M1
      if (s.gt.msq) then 
         B0finG2_QUAD = -Log(msq/musq)
     &          +(msq-s)/s*(Log((s-msq)/msq)-Ipi)+2.q0
      else
         B0finG2_QUAD = -Log(msq/musq)
     &          +(msq-s)/s*Log(-(s-msq)/msq)+2.q0
      endif 
      end

c --------------------------------------
c   B0finG3=B0finG(M1,0,s=M^2,musq)          
c   one leg on-shell                       
c --------------------------------------
      complex*32 function B0finG3_QUAD(M1,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,s,musq,msq

      msq = M1*M1
      B0finG3_QUAD = -Log(msq/musq)+2.q0
      end

c --------------------------------------
c   B0finG3=B0finG(M1,M1,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG4_QUAD(M1,s,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,s,musq,msq
      complex*32 b,g1,g2

      msq = M1*M1
      b = Sqrt(s*s-4.q0*s*(msq-Ieps))
      g1 = .5q0*(s+b)/s
      g2 = .5q0*(s-b)/s

      B0finG4_QUAD = -cqLog((s-Ieps)/musq) 
     &        + (g1*cqLog((g1-1.q0)/g1)-cqLog(g1-1))
     &        + (g2*cqLog((g2-1.q0)/g2)-cqLog(g2-1)) + 2.q0 
      end
      
c --------------------------------------
c   B0finG5=B0finG(M1,M2,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG5_QUAD(M1,M2,s,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,s,musq,m1sq,m2sq
      complex*32 b,g1,g2

      m1sq = M1*M1
      m2sq = M2*M2
      b = Sqrt((s-m2sq+m1sq)**2-4.q0*s*(m1sq-Ieps))
      g1 = .5q0*(s-m2sq+m1sq+b)/s
      g2 = .5q0*(s-m2sq+m1sq-b)/s

      B0finG5_QUAD = -cqLog((s-Ieps)/musq) 
     &        + (g1*cqLog((g1-1.q0)/g1)-cqLog(g1-1))
     &        + (g2*cqLog((g2-1.q0)/g2)-cqLog(g2-1)) + 2.q0 
      end

c --------------------------------------
c   B0finG6=B0finG(M1,M1,0,musq)          
c --------------------------------------
      complex*32 function B0finG6_QUAD(M1,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,s,musq,msq

      msq = M1*M1
      B0finG6_QUAD = -Log(msq/musq)
      end


c --------------------------------------
c   C0finG1=C0finG(ME,0,MU,p1sq=ME^2,p2sq=MU^2,s12,musq)                  
c   two legs on-shell
c --------------------------------------
      complex*32 function C0finG1_QUAD(M1,M2,s,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,s,musq
      complex*32 b,xs,QUADcdilog

      b = Sqrt(1.q0-4.q0*M1*M2/(s+Ieps-(M1-M2)**2))
      xs = - (1.q0-b)/(1.q0+b)
      C0finG1_QUAD = xs/(M1*M2*(1.q0-xs*xs)) * ( 
     &  - cqLog(xs)*(-2.q0*cqLog(1.q0-xs*xs)-Log(M1*M2/musq))
     &  - .5q0*cqLog(xs)**2 + QUADcdilog(xs*xs)-pi*pi/6.q0
     &  + .5q0*Log(M1/M2)**2
     &  + QUADcdilog(1.q0-xs*M1/M2) + QUADcdilog(1.q0-xs*M2/M1))

      end

c --------------------------------------
c   C0finG2=C0finG full finite
c   only s3 can be zero
c --------------------------------------
      complex*32 function C0finG2_QUAD(M1,M2,M3,s1,s2,s3,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,M3,s1,s2,s3,musq,m1sq,m2sq,m3sq
      complex*32 x(3), ys(3,2), a, b, c, d, e, f,
     &                 alfa, deno, sqr,ce
      complex*32  QUADcdilog, x1, x2, C0
      external    QUADcdilog
      integer i,j
      real*16 eps
      parameter (eps=1q-14)

      m1sq = M1*M1
      m2sq = M2*M2
      m3sq = M3*M3
c     ---
      a = s3
      b = s2
      c = s1-s2-s3
      d = m3sq-m1sq-s3
      e = m2sq-m3sq+s3-s1
      f = m1sq-Ieps
      ce=m2sq-m3sq-s2
c     ---
      alfa = (-c + Sqrt(c*c-4.q0*b*a-2.q0*Ieps*(s1+s2+s3)))/(2.q0*b)
      deno = c + 2.q0*alfa*b

      

      x(1) = - (d+2.q0*a+(ce)*alfa)/deno
      x(2) = - (d+e*alfa)/((1.q0-alfa)*deno)
      x(3) = (d+e*alfa)/(alfa*deno)

      sqr = Sqrt((ce)**2-4.q0*b*(a+d+f))
      ys(1,1) = (-(ce)+sqr)/(2.q0*b)
      ys(1,2) = (-(ce)-sqr)/(2.q0*b)



      sqr = Sqrt((d+e)**2-4.q0*f*(a+b+c))
      ys(2,1) = (-(d+e)+sqr)/(2.q0*(a+b+c))
      ys(2,2) = (-(d+e)-sqr)/(2.q0*(a+b+c))


      C0 = (0.q0,0.q0)

      if (abs((a*a)).gt.eps) then 
      sqr = Sqrt(d*d-4.q0*a*f)
      ys(3,1) = (-d+sqr)/(2.q0*a)
      ys(3,2) = (-d-sqr)/(2.q0*a)

      do i = 1,3
         do j = 1,2
            x1 = x(i)/(x(i)-ys(i,j))
            x2 = (x(i)-1.q0)/(x(i)-ys(i,j))
c      write(*,'(A7,E25.15,E25.15)') 'x1',x1
c      write(*,'(A7,E25.15,E25.15)') 'x2',x2

            C0 = C0 + ((-1.q0)**i)*(QUADcdilog(x1) -  QUADcdilog(x2))
c            print*, 'C0',C0

         enddo
      enddo 
      else
      do i = 1,2
         do j = 1,2
            x1 = x(i)/(x(i)-ys(i,j))
            x2 = (x(i)-1.q0)/(x(i)-ys(i,j))
            C0 = C0 + ((-1.q0)**i)*(QUADcdilog(x1) -  QUADcdilog(x2))
c            print*, 'C0',C0
c      write(*,'(A7,E25.15,E25.15)') 'x1',x1
c      write(*,'(A7,E25.15,E25.15)') 'x2',x2
         enddo
      enddo 
      endif
      C0finG2_QUAD = C0/deno
c      C0finG2=a
c      Print*, ''
c      Print*, 'C0fin'
c      Print*, ''
c      write(*,'(A4,F25.15,F25.15)') 'deno',deno
c      write(*,'(A4,E25.15,E25.15)') 'alfa',alfa
c       write(*,'(A4,F25.15,F25.15)') 'x(1)',x(1)
c      write(*,'(A4,F25.15,F25.15)') 'x(2)',x(2)
c      write(*,'(A4,F25.15,F25.15)') 'x(3)',x(3)

c       Print*, 'M1',M1
c       Print*, 'M2',M2
c       Print*, 'M3',M3
c       Print*, 's1',s1
c       Print*, 's2',s2
c       Print*, 's3',s3

c      write(*,'(A4,F25.15,F25.15)') 'sqr',sqr
c      write(*,'(A7,E25.15,E25.15)') 'de ',d+e
c      write(*,'(A7,E25.15,E25.15)') '-de sqr',-(d+e)+sqr
c      write(*,'(A7,F25.15,F25.15)') 'ys(1,1) ',ys(1,1)
c      write(*,'(A7,F25.15,F25.15)') 'ys(1,2) ',ys(1,2)
c      write(*,'(A7,E25.15,E25.15)') 'ys(2,1) ',ys(2,1)

c      write(*,'(A7,F25.15,F25.15)') 'ys(2,2) ',ys(2,2)
c      write(*,'(A7,E25.15,E25.15)') 'x1',x1
c      write(*,'(A7,F25.15,F25.15)') 'x2',x2
      end




c --------------------------------------
c   C0finG2=C0finG full finite
c   only s3 can be zero
c --------------------------------------
      complex*32 function C0finG21_QUAD(M1,M2,M3,s1,s2,s3,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,M3,s1,s2,s3,musq,m1sq,m2sq,m3sq
      complex*32 x(3), ys(3,2), a, b, c, d, e, f,
     &                 alfa, deno, sqr,ce
      complex*32  QUADcdilog, x1, x2, C0
      external    QUADcdilog
      integer i,j
      real*16 eps
      parameter (eps=1q-14)

      m1sq = M1*M1
      m2sq = M2*M2
      m3sq = M3*M3
c     ---
      a = s3
      b = s2
      c = s1-s2-s3
      d = m3sq-m1sq-s3
      e = m2sq-m3sq+s3-s1
      f = m1sq-Ieps
      ce=m2sq-m3sq-s2
c     ---
      alfa = (-c + Sqrt(c*c-4.q0*b*a-2.q0*Ieps*(s1+s2+s3)))/(2.q0*b)
      deno = c + 2.q0*alfa*b

      

      x(1) = - (d+2.q0*a+(ce)*alfa)/deno
      x(2) = - (d+e*alfa)/((1.q0-alfa)*deno)
      x(3) = (d+e*alfa)/(alfa*deno)

      sqr = Sqrt((ce)**2-4.q0*b*(a+d+f))
      ys(1,1) = (-(ce)+sqr)/(2.q0*b)
      ys(1,2) = (-(ce)-sqr)/(2.q0*b)



      sqr = Sqrt((d+e)**2-4.q0*f*(a+b+c))
      ys(2,1) = (-(d+e)+sqr)/(2.q0*(a+b+c))
      ys(2,2) = (-(d+e)-sqr)/(2.q0*(a+b+c))


      C0 = (0.q0,0.q0)

      if (abs((a*a)).gt.eps) then 
      sqr = Sqrt(d*d-4.q0*a*f)
      ys(3,1) = (-d+sqr)/(2.q0*a)
      ys(3,2) = (-d-sqr)/(2.q0*a)

      do i = 1,3
         do j = 1,2
            x1 = x(i)/(x(i)-ys(i,j))
            x2 = (x(i)-1.q0)/(x(i)-ys(i,j))
c      write(*,'(A7,E25.15,E25.15)') 'x1',x1
c      write(*,'(A7,E25.15,E25.15)') 'x2',x2
       print*,"here",i,j
       write(*,'(A2,I1,A2,2E25.15,A4,I1,A1,I1,A3,2E25.15)')
     &   'x(',i,')=',x(i),"ys(",i,",",j,")=",ys(i,j)
      write(*,'(A2,I1,A2,2E25.15,A4,I1,A1,I1,A3,2E25.15)') 
     &   'x(',i,')=',x(i),"ys(",i,",",j,")=",ys(i,j)
      write(*,'(A2,4E25.15)') 'x1',x1
      write(*,'(A2,4E25.15)') 'x2',x2
            C0 = C0 + ((-1.q0)**i)*(QUADcdilog(x1) -  QUADcdilog(x2))
            print*, 'C0',C0

         enddo
      enddo 
      else
      do i = 1,2
         do j = 1,2
            x1 = x(i)/(x(i)-ys(i,j))
            x2 = (x(i)-1.q0)/(x(i)-ys(i,j))
            C0 = C0 + ((-1.q0)**i)*(QUADcdilog(x1) -  QUADcdilog(x2))
            print*, 'C0',C0
      write(*,'(A7,E25.15,E25.15)') 'x1',x1
      write(*,'(A7,E25.15,E25.15)') 'x2',x2
         enddo
      enddo 
      endif
      C0finG21_QUAD = C0/deno
c      C0finG2=a
      Print*, ''
      Print*, 'C0fin'
      Print*, ''
      write(*,'(A4,F25.15,F25.15)') 'deno',deno
      write(*,'(A4,E25.15,E25.15)') 'alfa',alfa
       write(*,'(A4,F25.15,F25.15)') 'x(1)',x(1)
      write(*,'(A4,F25.15,F25.15)') 'x(2)',x(2)
      write(*,'(A4,F25.15,F25.15)') 'x(3)',x(3)

       Print*, 'M1',M1
       Print*, 'M2',M2
       Print*, 'M3',M3
       Print*, 's1',s1
       Print*, 's2',s2
       Print*, 's3',s3

      write(*,'(A4,F25.15,F25.15)') 'sqr',sqr
      write(*,'(A7,E25.15,E25.15)') 'de ',d+e
      write(*,'(A7,E25.15,E25.15)') '-de sqr',-(d+e)+sqr
      write(*,'(A7,F25.15,F25.15)') 'ys(1,1) ',ys(1,1)
      write(*,'(A7,F25.15,F25.15)') 'ys(1,2) ',ys(1,2)
      write(*,'(A7,E25.15,E25.15)') 'ys(2,1) ',ys(2,1)

      write(*,'(A7,F25.15,F25.15)') 'ys(2,2) ',ys(2,2)
      write(*,'(A7,E25.15,E25.15)') 'x1',x1
      write(*,'(A7,F25.15,F25.15)') 'x2',x2
      end




c --------------------------------------
c   D0finG1=D0finG(0,ME,MU,MU)                  
c --------------------------------------
      complex*32 function D0finG1_QUAD(M1,M2,s12,s23,s2,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,s12,s23,s2,musq
      complex*32 b,x23,x2,QUADcdilog

      b = Sqrt(1.q0-4.q0*M1*M2/(s23+Ieps-(M1-M2)**2))
      x23 = - (1.q0-b)/(1.q0+b)
      b = Sqrt(1.q0-4.q0*M1*M2/(s2+Ieps-(M1-M2)**2))
      x2 = - (1.q0-b)/(1.q0+b)
      D0finG1_QUAD = x23/(M1*M2*(s12-M2*M2)*(1.q0-x23*x23)) * ( 
     &  - 2.q0*cqLog(x23)*cqLog(M2*Sqrt(musq)/(M2*M2-s12-Ieps)) 
     &  + cqLog(x2)**2 - QUADcdilog(1.q0-x23*x23)
     &  + 2.q0*QUADcdilog(1.q0-x23*x2) + 2.q0*QUADcdilog(1.q0-x23/x2) )
      end

c --------------------------------------
c   D0finG2=D0finG(0,ME,0,MU)                  
c --------------------------------------
      complex*32 function D0finG2_QUAD(M1,M2,s12,s23,s2,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,s12,s23,s2,musq
      complex*32 b,x23,QUADcdilog

      b = Sqrt(1.q0-4.q0*M1*M2/(s23+Ieps-(M1-M2)**2))
      x23 = - (1.q0-b)/(1.q0+b)
      D0finG2_QUAD = x23/(M1*M2*s12*(1.q0-x23*x23)) * ( 
     &  - 2.q0*cqLog(x23)*
     &  cqLog(Sqrt(musq)*(M1*M1-s2-Ieps)/(M1*(-s12-Ieps))) 
     &  - cqLog(x23)**2 - QUADcdilog(1.q0-x23*x23) )
      end


c --------------------------------------
c   D0finG3=D0finG(0,MU,MU,0)                  
c --------------------------------------
      complex*32 function D0finG3_QUAD(M1,s12,s23,s2,musq)
      include 'QUADmuonc0d0.inc'
      real*16 M1,M2,s12,s23,s2,musq
      complex*32 z1,z2,b,uno,c,QUADcdilog

      M2 = M1*M1
      z1 = M2/(M2-s23-Ieps)
      z2 = (M2-s12-Ieps)/(-s2-Ieps)
      b = .5q0*Sqrt(z2*(z2-4.q0*z1))/z1
      uno = -1.q0+.5q0*z2/z1
      c = (uno-b)/(uno+b)
      
      D0finG3_QUAD = 1.q0/(M2*s2*b) * ( 
     &  QUADcdilog(uno-b) - QUADcdilog(uno+b)
     &  + .5q0*QUADcdilog(1.q0/c) - .5q0*QUADcdilog(c) )
      end




c
c-------------  spence function  li2(z) ------------------------
c
      complex*32 function QUADcdilog(zin)
      implicit none
      complex*32 zin, z, unpo, ans, zext,test
      real*16 r, r2, r2n, fac
c
c determine the value of the dilogarithm 
c
c    li2(z) = - int_0^1  log(1-zt)/t dt  with cut along the positive 
c                                        real axis, z>1
c
c       Francisco Campanario
c  
      integer i
      real*16 c0,c1,c2,c4,c6,c8,c10,c12,c14,c16,c18,c20,c22
      real*16  c24,c26,c28,c30,c32,c34,c36,c38
      real*16 b0,b1,b2,b4,b6,b8,b10,b12,b14,b16,b18,b20,b22
      real*16  b24,b26,b28,b30,b32,b34,b36,b38
      real*16 d0,d1,d2,d4,d6,d8,d10,d12,d14,d16,d18,d20,d22
      real*16  d24,d26,d28,d30,d32,d34,d36,d38
     
      real*16  I2,I4,I9,I16,I25,I36,I49,I64,I81,I100,I121,I144
      real*16 I169
      complex*32  u,u2,u4,u6,u8,u16,u32
     

      parameter (b0=1q0,            d0 =1q0,      c0= b0/d0,I2=1q0/2q0, I4=1/4q0 )
      parameter (b1=-1q0/2q0,       d1 =2q0,      c1= b1/d1,I9=1q0/9q0)
      parameter (b2= 1q0/6q0,       d2 =6q0,      c2= b2/d2,I16=1q0/16q0)
      parameter (b4=-1q0/30q0,      d4 =12q1,     c4= b4/d4,I25=1q0/25q0)
      parameter (b6=1q0/42q0,       d6 =504q1,    c6= b6/d6,I36=1q0/36q0)
      parameter (b8=-1q0/30q0,      d8 =36288q1,  c8= b8/d8,I49=1q0/49q0)
      parameter (b10=5q0/66q0,      d10=399168q2,  c10=b10/d10,I64=1q0/64q0)
      parameter (b12=-691q0/2730q0, d12=62270208q2, c12=b12/d12,I81=1q0/81q0)
      parameter (b14=7q0/6q0,       d14=1307674368q3, c14=b14/d14,I100=1q0/100q0)
      parameter (b16=-3617q0/510q0, d16=355687428096q3, c16=b16/d16,I121=1q0/121q0)
      parameter (b18=43867q0/798q0, d18=121645100408832q3, c18=b18/d18,I144=1q0/144q0)
      parameter (b20=-174611q0/330q0,d20=5109094217170944q4, c20=b20/d20)
      parameter (b22=854513q0/138q0,d22=25 852 016 738 884 976 64q4,  c22=b22/d22)

      parameter (b24=-(236364091q0/2730q0),d24=15 511 210 043 330 985 984q6,  c24=b24/d24)
      parameter (b26=8553103q0/6q0,d26=10 888 869 450 418 352 160 768q6, c26=b26/d26)
      parameter (b28=-23749461029q0/870q0
     - ,d28=8 841 761 993 739 701 954 543 616q6, c28=b28/d28)
       parameter (b30=8615841276005q0/14322q0,
     - d30=8 222 838 654 177 922 817 725 562 88q7,  c30=b30/d30)
      parameter (b32=-7709321041217q0/510q0,
     -   d32=8 683 317 618 811 886 495 518 194 401 28q7,  c32=b32/d32)
      parameter (b34=2577687858367q0/6q0,
     -  d34=10 333 147 966 386 144 929 666 651 337 523 2q8, c34=b34/d34)
      parameter (b36=-26315271553053477373q0/1919190q0
     - ,d36=13 763 753 091 226 345 046 315 979 581 580 902 4q8,  
     -  c36=b36/d36)
      parameter (b38=2929993913841559q0/6q0,
     - d38=20 397 882 081 197 443 358 640 281 739 902 897 356 8q8,  
     - c38=b38/d38)
      parameter (I169=1q0/169q0)

      real*16 eps,eps1, epst, pi, pi2o6,pi2o3
      parameter (eps=1q-8, epst=1q-6,eps1=1q-70)
      parameter (pi=3.141 592 653 589 793 238 462 643 383 279 502 88q0
     &  , pi2o6=1.644 934 066 848 226 436 472 415 166 646 025 19q0, 
     &    pi2o3=3.289 868 133 696 452 872 944 830 333 292 050 38q0)

      real*16 zreal,zimag
      complex*32 zlog,zlog1
c
c debug information
      logical ldebug
      parameter (ldebug=.false.)

      z = zin
c      print*,' li2 call with z = ',z
      u = z*z
      zreal=qreal(z)
      zimag=qimag(z)

      r2 = zreal*zreal + zimag*zimag

      if (r2.lT.eps) then
         QUADcdilog = ((((I25*z+I16)*z+I9)*z+I4)*z+1q0)*z 
         return
      elseif (r2.lE.epst) then

         ans=((((((((((((I169*z+I144)*z+I121)*z+I100)*z+I81)*z+I64)*z+I49)*z+I36)
     c     *z+I25)*z+I16)*z+I9)*z+I4)*z+1q0)*z 
         QUADcdilog=ans
         return
      endif
      if (zreal.ge.1q0 .and. zimag.eq.0q0 ) then
         z = z + (0q0,1q0)*eps1
      endif
c
c use z-->1/z and z--> 1-z mappings of the spence function to restrict 
c agument to unit circle in the complex plane with Re(z) <= 0.5
c
      zext = (0q0,0q0)
      fac = 1q0

      if(zREAL.lt.0q0) then  
       ZLOG=CQlog(-z)
       zlog1=CQlog(1Q0-z)
       zext = zlog1*(zlog1*I2-zlog) -pi2o6
       z = 1q0/(1q0-z)
       zreal=qreal(z)
       zimag=qimag(z)
      r2 = zreal*zreal + zimag*zimag
      endif




        if (qsqrt(r2).gt.1q0) then     ! map z ---> 1/z
         fac = -fac
         ZLOG=CQlog(-z)
         zext = zext  -(pi2o6 + I2*zlog*zlog)
         z = 1q0/z
        zreal=qreal(z)
        zimag=qimag(z)
      endif



      if (zreal.gt.I2) then     ! map new z ---> 1-z
         zlog=cqlog(z)
         zlog1=cqlog(1q0-z)
         zext = zext + fac*(pi2o6-zlog*zlog1)
         fac = -fac
         z = 1q0-z
      endif
c
c now use t = 1 - exp(-u) mapping to write Li(z) in terms of Bernoulli 
c numbers
c
      u = - cqlog(1q0-z)
      u2 = u*u
      u4=u2*u2
      u8=u4*u4
      u16=u8*u8
      u32=u16*u16

      ans = ((c2*u+c1)*u+c0)*u
      ans = (((((c14*u2+c12)*u2+c10)*u2+c8)*u2+c6)*u2+c4)*u4*u+ans
      test=c16*u16*u
      ans=((((((c30*u2+c28)*u2+c26)*u2+c24)*u2+c22)*u2+c20)*u2+c18)*u2*u*u16+
     c test+ans
      test=c32*u32*u
      ans=((c38*u2+c36)*u2+c34)*u2*u32*u+test+ans
      QUADcdilog = fac*ans + zext
      Return
      end









c$$$
c$$$
c$$$
c$$$
c$$$
c$$$
c$$$c ------------------------------------------------------------------------
c$$$c ---- complex dilogarithm -----------------------------------------------
c$$$c ------------------------------------------------------------------------
c$$$       complex*32 function QUADcdilog1(z)                                    
c$$$       implicit none                                   
c$$$       complex*32 z,zl,coef,dilog1,u,caux                               
c$$$       real*16 pi,sign                                                   
c$$$       integer n,i 
c$$$       pi=3.141 592 653 589 793 238 462 643 383 279 502 88q0                                  
c$$$       zl=z      
c$$$                                                       
c$$$       dilog1=dcmplx(pi**2/6.q0)                                        
c$$$
c$$$       if(dreal(zl).eq.1.and.dimag(zl).eq.0.) then                      
c$$$          QUADcdilog=dilog1                                                    
c$$$          return                                                           
c$$$       else if (cdabs(zl).lt.1.d-2) then   
c$$$          n=-80./dlog(cdabs(zl))                                           
c$$$          caux=(0.q0,0.q0)                                                 
c$$$          do i=1,n                                                         
c$$$             caux=caux+zl**i/dble(i**2)                                       
c$$$          enddo                                                           
c$$$          QUADcdilog=caux                                                      
c$$$          return                                                           
c$$$       else if(cdabs(zl).lt.1.) then                                    
c$$$          sign=1.q0                                                       
c$$$          coef=dcmplx(dble(0.))                                           
c$$$       else                                                            
c$$$          coef=-cdlog(-zl)**2/2.q0-dilog1                                 
c$$$          sign=-1.q0                                                      
c$$$          zl=1.q0/zl                                                      
c$$$       endif                                                          
c$$$       if(dreal(zl).gt.0.5) then                   
c$$$          coef=coef+sign*(dilog1-cdlog(zl)*cdlog(1.q0-zl))                
c$$$          sign=-sign                                                      
c$$$          zl=1.q0-zl                                                      
c$$$       else   
c$$$       endif  
c$$$      u = - cqlog(1q0-zl)
c$$$      u2 = u*u
c$$$      u4=u2*u2
c$$$      u8=u4*u4
c$$$      u16=u8*u8
c$$$      u32=u16*u16
c$$$
c$$$      QUADcdilog= ((c2*u+c1)*u+c0)*u
c$$$      QUADcdilog= (((((c14*u2+c12)*u2+c10)*u2+c8)*u2+c6)*u2+c4)*u4*u+QUADcdilog
c$$$      test=c16*u16*u
c$$$      QUADcdilog=((((((c30*u2+c28)*u2+c26)*u2+c24)*u2+c22)*u2+c20)*u2+c18)*u2*u*u16+
c$$$     c test+QUADcdilog
c$$$      test=c32*u32*u
c$$$      QUADcdilog=((c38*u2+c36)*u2+c34)*u2*u32*u+test+QUADcdilog
c$$$      QUADcdilog= sign*QUADcdilog + coef
c$$$
c$$$                       
c$$$       return                                                          
c$$$       end                                                             





