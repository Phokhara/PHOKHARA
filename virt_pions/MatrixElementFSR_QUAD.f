c This file contain the functions required to evaluate all the matrix elements 
c that appears in the hexlinexxxx, penlinexxx subroutines and in the boxline subroutines.
c They are extension of the function SC1 in the file brakets.f
c They evaluates matrix elements in the quark line with up to 7 insertion of gamma
c matrices. The sufix added to SC are: "1","3","5","7" number of gamma matrices
c "r" the position for a slash(p), and "c" the position of 
c a gamma matrix that has to be contracted with a external current of polarization vector.
c Alpha is the helicity of the spinors.
c Contain also the funtion randini, and fillmomenta subroutines which generate 
c randon momenta for pp-> WWW and alike processes. The sufix added to fillmomenta "1","3","4","5" indicates the number of massles particles,execpt for historical reasons "1" which set p1^2 and p2^2 to zero.
c Author: Francisco Campanario
c Date: 13/2/2008
c Modified:25/11/2009
c Include SC0,SC2cc,SC2cr,SC2rc,SC2rr,SC3crc,SC4cccc,SC4ccrc,SC4crrc
c SC5crcrc
c Modified:11/12/2009
C Include subroutine SCP2,SCP1,SCP2R,SCP2C,SCM2,SCM1,SCM2R,SCM2C
c Include Massive spinors
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION SC0_QUAD(CHII,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 SC0_QUAD
      COMPLEX*32  CHII(2), CHIF(2)
      integer alpha
      SC0_QUAD  = CHII(1)*CHIF(1) + CHII(2)*CHIF(2)
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C                         1
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION SC1c_QUAD(CHII,A1,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC1c_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  A1(0:3), AUX(0:3)
C
      DO I = 0,3
        AUX(I) = A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
        IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0) - AUX(3)
            ASLASH(1,2) = -AUX(1) + ZI*AUX(2)
            ASLASH(2,1) = -AUX(1) - ZI*AUX(2)
            ASLASH(2,2) = AUX(0) + AUX(3)
         ELSE
            ASLASH(1,1) = AUX(0) + AUX(3)
            ASLASH(1,2) = AUX(1) - ZI*AUX(2)
            ASLASH(2,1) = AUX(1) + ZI*AUX(2)
            ASLASH(2,2) = AUX(0) - AUX(3)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
C
      SC1c_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION SC1r_QUAD(CHII,A1,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC1r_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  AUX(0:3)
      REAL*16      A1(0:3)   
C
     
      DO I = 0,3
        AUX(I) = A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0) - AUX(3)
            ASLASH(1,2) = -AUX(1) + ZI*AUX(2)
            ASLASH(2,1) = -AUX(1) - ZI*AUX(2)
            ASLASH(2,2) = AUX(0) + AUX(3)
         ELSE
            ASLASH(1,1) = AUX(0) + AUX(3)
            ASLASH(1,2) = AUX(1) - ZI*AUX(2)
            ASLASH(2,1) = AUX(1) + ZI*AUX(2)
            ASLASH(2,2) = AUX(0) - AUX(3)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP

C
      SC1r_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC     
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C                         2
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC




      FUNCTION SC2cc_QUAD(CHII,A1,A2,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC2cc_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  AUX(0:3,2),A1(0:3),A2(0:3)
C
      N = 2
      DO I = 0,3
         AUX(I,2) =A2(I)
         AUX(I,1) =A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC2cc_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END




CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC


      FUNCTION SC2cr_QUAD(CHII,A1,A2,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC2cr_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  AUX(0:3,2),A1(0:3)
      REAL*16   A2(0:3)


C
      N = 2
      DO I = 0,3
         AUX(I,2) =A2(I)
         AUX(I,1) =A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC2cr_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END



CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

      FUNCTION SC2rc_QUAD(CHII,A1,A2,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC2rc_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  AUX(0:3,2), A2(0:3)
      REAL*16      A1(0:3)


C
      N = 2
      DO I = 0,3
         AUX(I,2) =A2(I)
         AUX(I,1) =A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC2rc_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION SC2rr_QUAD(CHII,A1,A2,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC2rr_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  AUX(0:3,2)
      REAL*16      A1(0:3), A2(0:3)


C
      N = 2
      DO I = 0,3
         AUX(I,2) =A2(I)
         AUX(I,1) =A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC2rr_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC1M_QUAD(vM,uM,FM)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VM(2),UM(2),FM(0:3)
      COMPLEX*32 uM1vM1,uM1vM2,uM2vM1,uM2vM2
 
      uM1vM1= uM(1)*vM(1)
      uM1vM2= uM(1)*vM(2)
      uM2vM1= uM(2)*vM(1)
      uM2vM2= uM(2)*vM(2)

      FM(0)=uM1vM1 + uM2vM2
      FM(1)=uM2vM1 + uM1vM2
      FM(2)=ZI*(uM1vM2 - uM2vM1)
      FM(3)=uM1vM1 - uM2vM2
   
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC1P_QUAD(vP,uP,FP)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VP(2),UP(2),FP(0:3)
      COMPLEX*32 uP1vP1,uP1vP2,uP2vP1,uP2vP2
 
      uP1vP1= uP(1)*vP(1)
      uP1vP2= uP(1)*vP(2)
      uP2vP1= uP(2)*vP(1)
      uP2vP2= uP(2)*vP(2)

      FP(0)=uP1vP1 + uP2vP2
      FP(1)=-uP2vP1 - uP1vP2
      FP(2)=ZI*(uP2vP1-uP1vP2)
      FP(3)=(uP2vP2-uP1vP1)
   
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC2M_QUAD(vP,uM,FM)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VP(2),UM(2),FM(0:3,0:3)
      COMPLEX*32 uM1vP1,uM1vP2,uM2vP1,uM2vP2
 
      uM1vP1= uM(1)*vP(1)
      uM1vP2= uM(1)*vP(2)
      uM2vP1= uM(2)*vP(1)
      uM2vP2= uM(2)*vP(2)

      FM(0,0)=uM1vP1 + uM2vP2
      FM(1,1)=-FM(0,0)
      FM(2,2)=FM(1,1)
      FM(3,3)=FM(2,2)
      FM(0,1)=uM2vP1 + uM1vP2
      FM(1,0)=-FM(0,1)
      FM(0,2)=ZI*(uM1vP2-uM2vP1)
      FM(2,0)=-FM(0,2)
      FM(0,3)=uM1vP1-uM2vP2
      FM(3,0)=-FM(0,3)
      FM(1,2)=ZI*(uM2vP2-uM1vP1)
      FM(2,1)=-FM(1,2)
      FM(1,3)=uM2vP1-uM1vP2
      FM(3,1)=-FM(1,3)
      FM(2,3)=-ZI*(uM2vP1+uM1vP2)
      FM(3,2)=-FM(2,3)
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC2P_QUAD(vM,uP,FP)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VM(2),UP(2),FP(0:3,0:3)
      COMPLEX*32 uP1vM1,uP1vM2,uP2vM1,uP2vM2
 
      uP1vM1= uP(1)*vM(1)
      uP1vM2= uP(1)*vM(2)
      uP2vM1= uP(2)*vM(1)
      uP2vM2= uP(2)*vM(2)

      FP(0,0)=uP1vM1 + uP2vM2
      FP(1,1)=-FP(0,0)
      FP(2,2)=FP(1,1)
      FP(3,3)=FP(2,2)
      FP(0,1)=-(uP2vM1 + uP1vM2)
      FP(1,0)=-FP(0,1)
      FP(0,2)=-ZI*(uP1vM2-uP2vM1)
      FP(2,0)=-FP(0,2)
      FP(0,3)=-(uP1vM1-uP2vM2)
      FP(3,0)=-FP(0,3)
      FP(1,2)=ZI*(uP2vM2-uP1vM1)
      FP(2,1)=-FP(1,2)
      FP(1,3)=(uP2vM1-uP1vM2)
      FP(3,1)=-FP(1,3)
      FP(2,3)=-ZI*(uP2vM1+uP1vM2)
      FP(3,2)=-FP(2,3)
 
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
c  GAD.FVD[v1]
      subroutine  SC2Mc_QUAD(vP,A,uM,FM)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VP(2),UM(2),FM(0:3),A(0:3)
      COMPLEX*32 uM1vP1,uM1vP2,uM2vP1,uM2vP2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      

      uM1vP1= uM(1)*vP(1)
      uM1vP2= uM(1)*vP(2)
      uM2vP1= uM(2)*vP(1)
      uM2vP2= uM(2)*vP(2)
      
      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
      g3=A(0)+A(3)
      aux1= g0*uM1vP1+g2*uM1vP2
      aux2= g1*uM2vP1+g3*uM2vP2
      aux3= g1*uM1vP1+g3*uM1vP2
      aux4= g0*uM2vP1+g2*uM2vP2

      FM(0)=aux1+aux2
      FM(1)=aux3+aux4
      FM(2)=ZI*(aux3-aux4)
      FM(3)=aux1-aux2



      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC2MR_QUAD(vP,A,uM,FM)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VP(2),UM(2),FM(0:3)
      COMPLEX*32 uM1vP1,uM1vP2,uM2vP1,uM2vP2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      REAL*16 A(0:3)

      uM1vP1= uM(1)*vP(1)
      uM1vP2= uM(1)*vP(2)
      uM2vP1= uM(2)*vP(1)
      uM2vP2= uM(2)*vP(2)
      
      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
      g3=A(0)+A(3)


      aux1= g0*uM1vP1+g2*uM1vP2
      aux2= g1*uM2vP1+g3*uM2vP2
      aux3= g1*uM1vP1+g3*uM1vP2
      aux4= g0*uM2vP1+g2*uM2vP2

      FM(0)=aux1+aux2
      FM(1)=aux3+aux4
      FM(2)=ZI*(aux3-aux4)
      FM(3)=aux1-aux2

      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
c  GAD.FVD[v1]
      subroutine  SC2MrM_QUAD(M,vP,A,uM,FM)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*16  VP(2),UM(2),FM(0:3)
      COMPLEX*32 uM1vP1,uM1vP2,uM2vP1,uM2vP2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      real*16 A(0:3),m
      

      uM1vP1= uM(1)*vP(1)
      uM1vP2= uM(1)*vP(2)
      uM2vP1= uM(2)*vP(1)
      uM2vP2= uM(2)*vP(2)
      
c      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
c      g3=A(0)+A(3)

      IF(A(3).gt.0d0) then
      g3=A(0)+A(3)
      g0=m*m/g3
      else
      g0=A(0)-A(3)
c      g1=-A(1)+ZI*A(2)
c      g2=-(A(1)+ZI*A(2))
      g3=m*m/g0
      endif



      aux1= g0*uM1vP1+g2*uM1vP2
      aux2= g1*uM2vP1+g3*uM2vP2
      aux3= g1*uM1vP1+g3*uM1vP2
      aux4= g0*uM2vP1+g2*uM2vP2

      FM(0)=aux1+aux2
      FM(1)=aux3+aux4
      FM(2)=ZI*(aux3-aux4)
      FM(3)=aux1-aux2

      RETURN
      END

cccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine  SC2Pc_QUAD(vM,A,uP,FP)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VM(2),UP(2),FP(0:3),A(0:3)
      COMPLEX*32 uP1vM1,uP1vM2,uP2vM1,uP2vM2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      

      uP1vM1= uP(1)*vM(1)
      uP1vM2= uP(1)*vM(2)
      uP2vM1= uP(2)*vM(1)
      uP2vM2= uP(2)*vM(2)
      
      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
      g3=A(0)+A(3)
 
      aux1= g3*uP1vM1-g2*uP1vM2
      aux2=-g1*uP2vM1+g0*uP2vM2
      aux3= g1*uP1vM1-g0*uP1vM2
      aux4=-g3*uP2vM1+g2*uP2vM2

      FP(0)=aux1+aux2
      FP(1)=aux3+aux4
      FP(2)=ZI*(aux3-aux4)
      FP(3)=-aux1+aux2


 
      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine  SC2Pr_QUAD(vM,A,uP,FP)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VM(2),UP(2),FP(0:3)
      COMPLEX*32 uP1vM1,uP1vM2,uP2vM1,uP2vM2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      REAL*16 A(0:3)

      uP1vM1= uP(1)*vM(1)
      uP1vM2= uP(1)*vM(2)
      uP2vM1= uP(2)*vM(1)
      uP2vM2= uP(2)*vM(2)
      
      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
      g3=A(0)+A(3)


      aux1= g3*uP1vM1-g2*uP1vM2
      aux2=-g1*uP2vM1+g0*uP2vM2
      aux3= g1*uP1vM1-g0*uP1vM2
      aux4=-g3*uP2vM1+g2*uP2vM2

      FP(0)=aux1+aux2
      FP(1)=aux3+aux4
      FP(2)=ZI*(aux3-aux4)
      FP(3)=-aux1+aux2


      RETURN
      END

ccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine  SC2PrM_QUAD(M,vM,A,uP,FP)
      IMPLICIT NONE 
      COMPLEX*32 ZI
      PARAMETER (ZI=(0q0,1q0) )
      COMPLEX*32  VM(2),UP(2),FP(0:3)
      COMPLEX*32 uP1vM1,uP1vM2,uP2vM1,uP2vM2
      COMPLEX*32 aux1,aux2,aux3,aux4
      COMPLEX*32 g0,g1,g2,g3
      REAL*16 A(0:3),M

      uP1vM1= uP(1)*vM(1)
      uP1vM2= uP(1)*vM(2)
      uP2vM1= uP(2)*vM(1)
      uP2vM2= uP(2)*vM(2)
      
c      g0=A(0)-A(3)
      g1=-A(1)+ZI*A(2)
      g2=-(A(1)+ZI*A(2))
c      g3=A(0)+A(3)

       IF(A(3).gt.0q0) then
      g3=A(0)+A(3)
      g0=m*m/g3
      else
      g0=A(0)-A(3)
c      g1=-A(1)+ZI*A(2)
c      g2=-(A(1)+ZI*A(2))
      g3=m*m/g0
      endif

      aux1= g3*uP1vM1-g2*uP1vM2
      aux2=-g1*uP2vM1+g0*uP2vM2
      aux3= g1*uP1vM1-g0*uP1vM2
      aux4=-g3*uP2vM1+g2*uP2vM2

      FP(0)=aux1+aux2
      FP(1)=aux3+aux4
      FP(2)=ZI*(aux3-aux4)
      FP(3)=-aux1+aux2

      RETURN
      END
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC



      FUNCTION SC3crr_QUAD(CHII,A1,A2,A3,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC3crr_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  A1(0:3), AUX(0:3,3)
      REAL*16  A2(0:3),A3(0:3)
C
      N = 3
      DO I = 0,3
         AUX(I,3) = A3(I)
         AUX(I,2) = A2(I)
         AUX(I,1) = A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC3crr_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION SC3rrc_QUAD(CHII,A1,A2,A3,CHIF,ALPHA)
      IMPLICIT NONE
      COMPLEX*32 ZI, SC3rrc_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32   A3(0:3), AUX(0:3,3)
      REAL*16  A1(0:3),A2(0:3)
C
      N = 3
      DO I = 0,3
         AUX(I,3) = A3(I)
         AUX(I,2) = A2(I)
         AUX(I,1) = A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC3rrc_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END

      



      FUNCTION SC3rcc_QUAD(CHII,A1,A2,A3,CHIF,ALPHA)
      IMPLICIT NONE 
      COMPLEX*32 ZI, SC3rcc_QUAD
      PARAMETER ( ZI=(0q0,1q0) )
      INTEGER  ALPHA, ALP, N, I
      COMPLEX*32  CHII(2), CHIF(2), CHIAUX(2), CHIDUM, ASLASH(2,2)
      COMPLEX*32  A2(0:3), A3(0:3), AUX(0:3,3)
      REAL*16  A1(0:3)
C
      N = 3
      DO I = 0,3
         AUX(I,3) = A3(I)
         AUX(I,2) = A2(I)
         AUX(I,1) = A1(I)
      ENDDO
      CHIAUX(1) = CHII(1)
      CHIAUX(2) = CHII(2)
      ALP = ALPHA
C
      DO 30 I = 1,N
         IF (ALP.GT.0) THEN
            ASLASH(1,1) = AUX(0,I) - AUX(3,I)
            ASLASH(1,2) = -AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,1) = -AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) + AUX(3,I)
         ELSE
            ASLASH(1,1) = AUX(0,I) + AUX(3,I)
            ASLASH(1,2) = AUX(1,I) - ZI*AUX(2,I)
            ASLASH(2,1) = AUX(1,I) + ZI*AUX(2,I)
            ASLASH(2,2) = AUX(0,I) - AUX(3,I)
         ENDIF
         CHIDUM = CHIAUX(1)*ASLASH(1,1) + CHIAUX(2)*ASLASH(2,1)
         CHIAUX(2) = CHIAUX(1)*ASLASH(1,2) + CHIAUX(2)*ASLASH(2,2)
         CHIAUX(1) = CHIDUM
         ALP = - ALP
 30   CONTINUE
C
      SC3rcc_QUAD  = CHIAUX(1) * CHIF(1) + CHIAUX(2) * CHIF(2)
      RETURN
      END
