
c ----   POLES 1/epsilon ---------------

c --------------------------------------
c   A0finG1=A0finG(0,musq)                                 
c --------------------------------------
      complex*32 function A0finG1Div_QUAD(musq)
      implicit none
      Real*16 musq
      A0finG1Div_QUAD = (0.q0,0.q0)
      end

c --------------------------------------
c   A0finG2=A0finG(M,musq)                                 
c --------------------------------------
      complex*32 function A0finG2Div_QUAD(M,musq)
c      include 'muonc0d0.inc'
      Real*16 M,musq
      A0finG2Div_QUAD = M*M
      end

c --------------------------------------
c   B0finG1=B0finG(0,0,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG1Div_QUAD(s,musq)
c      include 'muonc0d0.inc'
      Real*16 s,musq,b,c
      B0finG1Div_QUAD = 1.q0
      end

c --------------------------------------
c   B0finG2=B0finG(M1,0,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG2Div_QUAD(M1,s,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,s,musq,msq
      B0finG2Div_QUAD = 1.q0
      end

c --------------------------------------
c   B0finG3=B0finG(M1,0,s=M^2,musq)          
c   one leg on-shell                       
c --------------------------------------
      complex*32 function B0finG3Div_QUAD(M1,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,s,musq,msq
      B0finG3Div_QUAD = 1.q0
      end

c --------------------------------------
c   B0finG3=B0finG(M1,M1,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG4Div_QUAD(M1,s,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,s,musq,msq
      complex*32 b,g1,g2
      B0finG4Div_QUAD = 1.q0
      end
      
c --------------------------------------
c   B0finG5=B0finG(M1,M2,s,musq)                                 
c --------------------------------------
      complex*32 function B0finG5Div_QUAD(M1,M2,s,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,M2,s,musq,m1sq,m2sq
      complex*32 b,g1,g2
      B0finG5Div_QUAD = 1.q0
      end

c --------------------------------------
c   B0finG6=B0finG(M1,M1,0,musq)          
c --------------------------------------
      complex*32 function B0finG6Div_QUAD(M1,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,s,musq,msq
      B0finG6Div_QUAD = 1.q0
      end


c --------------------------------------
c   C0finG1=C0finG(ME,0,MU,p1sq=ME^2,p2sq=MU^2,s12,musq)                  
c   two legs on-shell
c --------------------------------------
      complex*32 function C0finG1Div_QUAD(M1,M2,s,musq)
      include 'QUADmuonc0d0.inc'
      Real*16 M1,M2,s,musq
      complex*32 b,xs,xs1

      b = Sqrt(1.q0-4.q0*M1*M2/(s+Ieps-(M1-M2)*(M1-M2)))
c      xs = - (1.q0-b)/(1.q0+b)
      xs = (4q0*M1*M2)/((-IEps + (M1 - M2)**2 - s)*(1 + b)*(1+b))
      xs1=-(1q0)/((s+Ieps-(M1-M2)*(M1-M2))*b)
      C0finG1Div_QUAD = xs1*(- Log(xs))
      end

c --------------------------------------
c   C0finG2=C0finG full finite
c   only s3 can be zero
c --------------------------------------
      complex*32 function C0finG2Div_QUAD(M1,M2,M3,s1,s2,s3,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,M2,M3,s1,s2,s3,musq,m1sq,m2sq,m3sq
c      complex*32 x(3), ys(3,2), a, b, c, d, e, f,
c     &                 alfa, deno, sqr
c      complex*32  cdilog, x1, x2, C0
c      external    cdilog
c      integer i,j

      C0finG2Div_QUAD = (0.q0,0.q0)
      end


c --------------------------------------
c   D0finG1=D0finG(0,ME,MU,MU)                  
c --------------------------------------
      complex*32 function D0finG1Div_QUAD(M1,M2,s12,s23,s2,musq)
      include 'QUADmuonc0d0.inc'
      Real*16 M1,M2,s12,s23,s2,musq
      complex*32 b,x23,x2

      b = Sqrt(1.q0-4.q0*M1*M2/(s23+Ieps-(M1-M2)**2))
      x23 = - (1.q0-b)/(1.q0+b)
      b = Sqrt(1.q0-4.q0*M1*M2/(s2+Ieps-(M1-M2)**2))
      x2 = - (1.q0-b)/(1.q0+b)
      D0finG1Div_QUAD = x23/(M1*M2*(s12-M2*M2)*(1.q0-x23*x23)) * ( 
     &  - Log(x23))
      end

c --------------------------------------
c   D0finG2=D0finG(0,ME,0,MU)                  
c --------------------------------------
      complex*32 function D0finG2Div_QUAD(M1,M2,s12,s23,s2,musq)
      include 'QUADmuonc0d0.inc'
      Real*16 M1,M2,s12,s23,s2,musq
      complex*32 b,x23,cdilog

      b = Sqrt(1.q0-4.q0*M1*M2/(s23+Ieps-(M1-M2)**2))
      x23 = - (1.q0-b)/(1.q0+b)
      D0finG2Div_QUAD = x23/(M1*M2*s12*(1.q0-x23*x23)) * ( 
     &  - Log(x23) )
      end


c --------------------------------------
c   D0finG3=D0finG(0,MU,MU,0)                  
c --------------------------------------
      complex*32 function D0finG3Div_QUAD(M1,s12,s23,s2,musq)
c      include 'muonc0d0.inc'
      Real*16 M1,M2,s12,s23,s2,musq
      complex*32 z1,z2,b,uno,c,cdilog
      
      D0finG3Div_QUAD = (0.q0,0.q0)
      end







