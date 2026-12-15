subroutine IntegralsMNFSR(integrals, m12, m32, m52, s14, s15, s23, s24, s35)
 implicit none
 double complex :: result(0:0), resultUV(0:0)
 double complex :: result3d(3), result3dUV(3)
 double complex :: result4d(4), result4dUV(4)
 double complex :: result7d(7), result7dUV(7)
 double complex :: result11d(11), result11dUV(11)
 double complex :: result5d(0:0), result5dUV(0:0)

 double complex :: integrals(1:123)
 
 double complex :: m12, m32, m52
 double complex :: s14, s15, s23, s24, s35
 double complex :: zro
 
 call InitEvent_cll(5)
 zro = dcmplx(0d0,0d0)
 call B_cll(result, resultUV, &
[m12], &
[m12, m52],0)
integrals(1)=result(0)
call B_cll(result, resultUV, &
[m32], &
[m32, m52],0)
integrals(2)=result(0)
call B_cll(result, resultUV, &
[m12 + m32 - s14 - s15 + s23], &
[m32, m52],0)
integrals(3)=result(0)
call B_cll(result, resultUV, &
[m12 + m32 + s15 - s23 - s24], &
[m32, m52],0)
integrals(4)=result(0)
call B_cll(result, resultUV, &
[2*m12 - s14 - s24 + s35], &
[zro, m52],0)
integrals(5)=result(0)
call C_cll(result, resultUV, &
[zro,&
 m32,&
 m12 + m32 - s14 - s15 + s23], &
[m32, m32, m52],0)
integrals(6)=result(0)
call C_cll(result, resultUV, &
[zro,&
 m32,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52],0)
integrals(7)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m12,&
 2*m12 - s14 - s24 + s35], &
[zro, m12, m52],0)
integrals(8)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m32,&
 s15], &
[m12, m52, m32],0)
integrals(9)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m32,&
 s23], &
[m12, m52, m32],0)
integrals(10)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m32,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m12, m52, m32],0)
integrals(11)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m32,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m12, m52, m32],0)
integrals(12)=result(0)
call C_cll(result, resultUV, &
[m12,&
 s15,&
 m12 + m32 + s15 - s23 - s24], &
[m52, m12, m32],0)
integrals(13)=result(0)
call C_cll(result, resultUV, &
[m12,&
 s23,&
 m12 + m32 - s14 - s15 + s23], &
[m52, m12, m32],0)
integrals(14)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m12, m52, m32],0)
integrals(15)=result(0)
call C_cll(result, resultUV, &
[m12,&
 m12 + m32 + s15 - s23 - s24,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m12, m52, m32],0)
integrals(16)=result(0)
call C_cll(result, resultUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],0)
integrals(17)=result(0)
call C_cll(result, resultUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],0)
integrals(18)=result(0)
call C_cll(result, resultUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],0)
integrals(19)=result(0)
call C_cll(result, resultUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],0)
integrals(20)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 m12,&
 s15,&
 m12 + m32 + s15 - s23 - s24,&
 s23], &
[m32, m32, m52, m12],0)
integrals(21)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 m12,&
 s23,&
 m12 + m32 - s14 - s15 + s23,&
 s15], &
[m32, m32, m52, m12],0)
integrals(22)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 m12 + m32 + s15 - s23 - s24,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m32, m32, m52, m12],0)
integrals(23)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m32, m32, m52, m12],0)
integrals(24)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m52],0)
integrals(25)=result(0)
call D_cll(result, resultUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, zro],0)
integrals(26)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 s23], &
[zro, m12, m52, m32],0)
integrals(27)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 s23], &
[m52, m12, zro, m32],0)
integrals(28)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35], &
[zro, m12, m52, m32],0)
integrals(29)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m52, m12, zro, m32],0)
integrals(30)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 s15], &
[zro, m12, m52, m32],0)
integrals(31)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 s15], &
[m52, m12, zro, m32],0)
integrals(32)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 + s14 - s23 - s35], &
[zro, m12, m52, m32],0)
integrals(33)=result(0)
call D_cll(result, resultUV, &
[m12,&
 m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m52, m12, zro, m32],0)
integrals(34)=result(0)
call E_cll(result5d, result5dUV, &
[zro,&
 m32,&
 m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 s15,&
 2*m12 - s14 - s24 + s35,&
 s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m12, m52],0)
integrals(35)=result5d(0)
call E_cll(result5d, result5dUV, &
[zro,&
 m32,&
 m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 s15,&
 2*m12 - s14 - s24 + s35,&
 s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, m12, zro],0)
integrals(36)=result5d(0)
call E_cll(result5d, result5dUV, &
[zro,&
 m32,&
 m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m12, m52],0)
integrals(37)=result5d(0)
call E_cll(result5d, result5dUV, &
[zro,&
 m32,&
 m12,&
 m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, m12, zro],0)
integrals(38)=result5d(0)
call C_cll(result3d, result3dUV, &
[zro,&
 m32,&
 m12 + m32 - s14 - s15 + s23], &
[m32, m32, m52],1)
integrals(39)=result3d(2)
call C_cll(result3d, result3dUV, &
[zro,&
 m12 + m32 - s14 - s15 + s23,&
 m32], &
[m32, m32, m52],1)
integrals(40)=result3d(2)
call C_cll(result3d, result3dUV, &
[zro,&
 m12 + m32 + s15 - s23 - s24,&
 m32], &
[m32, m32, m52],1)
integrals(41)=result3d(2)
call C_cll(result3d, result3dUV, &
[m12,&
 2*m12 - s14 - s24 + s35,&
 m12], &
[m12, zro, m52],1)
integrals(42)=result3d(2)
call C_cll(result3d, result3dUV, &
[m12,&
 2*m12 - s14 - s24 + s35,&
 m12], &
[m12, m52, zro],1)
integrals(43)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro], &
[m32, m52, m32],1)
integrals(44)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],1)
integrals(45)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 zro], &
[m32, m52, m32],1)
integrals(46)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],1)
integrals(47)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],1)
integrals(48)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 - s14 - s15 + s23], &
[m32, zro, m52],1)
integrals(49)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, zro, m52],1)
integrals(50)=result3d(2)
call C_cll(result3d, result3dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m52, zro],1)
integrals(51)=result3d(2)
call C_cll(result3d, result3dUV, &
[m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 m32], &
[m32, zro, m52],1)
integrals(52)=result3d(2)
call C_cll(result3d, result3dUV, &
[m12 + m32 - s14 - s15 + s23,&
 2*m12 - s14 - s24 + s35,&
 m32], &
[m32, m52, zro],1)
integrals(53)=result3d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 m12,&
 s15,&
 m12 + m32 + s15 - s23 - s24,&
 s23], &
[m32, m32, m52, m12],1)
integrals(54)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 m12,&
 s23,&
 m12 + m32 - s14 - s15 + s23,&
 s15], &
[m32, m32, m52, m12],1)
integrals(55)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 m12 + m32 + s15 - s23 - s24,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m32, m32, m52, m12],1)
integrals(56)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m32, m32, m52, m12],1)
integrals(57)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m52],1)
integrals(58)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, zro],1)
integrals(59)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 s15,&
 m12,&
 m32,&
 s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m12, m52],1)
integrals(60)=result4d(2)
call D_cll(result4d, result4dUV, &
[zro,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m32,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m32, m32, m52, m12],1)
integrals(61)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 zro,&
 s23,&
 s15,&
 m12 + m32 - s14 - s15 + s23], &
[m12, m52, m32, m32],1)
integrals(62)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 zro,&
 m12 + 2*m32 - s15 + s24 - s35,&
 m12 + 2*m32 + s14 - s23 - s35,&
 m12 + m32 - s14 - s15 + s23], &
[m12, m52, m32, m32],1)
integrals(63)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 s23,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(64)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 s23,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(65)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(66)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(67)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 s15,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(68)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 s15,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(69)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(70)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(71)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 s15,&
 zro,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 s23], &
[m52, m12, m32, m32],1)
integrals(72)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 s15,&
 zro,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 s23], &
[m52, m12, m32, m32],1)
integrals(73)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12,&
 s23,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(74)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12,&
 s23,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(75)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(76)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12,&
 m12 + 2*m32 - s15 + s24 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(77)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12,&
 s15,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(78)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12,&
 s15,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(79)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, zro, m32, m52],1)
integrals(80)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 2*m12 - s14 - s24 + s35], &
[m12, m52, m32, zro],1)
integrals(81)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 zro,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m52, m12, m32, m32],1)
integrals(82)=result4d(2)
call D_cll(result4d, result4dUV, &
[m12,&
 m12 + 2*m32 + s14 - s23 - s35,&
 zro,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m52, m12, m32, m32],1)
integrals(83)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 s15,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12,&
 m12 + m32 + s15 - s23 - s24], &
[zro, m32, m12, m52],1)
integrals(84)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 s15,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12,&
 m12 + m32 + s15 - s23 - s24], &
[m52, m32, m12, zro],1)
integrals(85)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 s23,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12,&
 m12 + m32 - s14 - s15 + s23], &
[zro, m32, m12, m52],1)
integrals(86)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 s23,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12,&
 m12 + m32 - s14 - s15 + s23], &
[m52, m32, m12, zro],1)
integrals(87)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35], &
[zro, m32, m52, m12],1)
integrals(88)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 - s15 + s24 - s35], &
[m52, m32, zro, m12],1)
integrals(89)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, zro, m32, m52],1)
integrals(90)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, m52, m32, zro],1)
integrals(91)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 + s14 - s23 - s35], &
[zro, m32, m52, m12],1)
integrals(92)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m12,&
 m12,&
 2*m12 - s14 - s24 + s35,&
 m12 + 2*m32 + s14 - s23 - s35], &
[m52, m32, zro, m12],1)
integrals(93)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, zro, m32, m52],1)
integrals(94)=result4d(2)
call D_cll(result4d, result4dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, m52, m32, zro],1)
integrals(95)=result4d(2)
call C_cll(result7d, result7dUV, &
[zro,&
 m32,&
 m12 + m32 - s14 - s15 + s23], &
[m32, m32, m52],2)
integrals(96)=result7d(4)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],2)
integrals(97)=result7d(4)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],2)
integrals(98)=result7d(4)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m52],2)
integrals(99)=result11d(5)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, zro],2)
integrals(100)=result11d(5)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro], &
[m32, m52, m32],2)
integrals(101)=result7d(5)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],2)
integrals(102)=result7d(5)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],2)
integrals(103)=result7d(5)
call C_cll(result7d, result7dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, zro, m52],2)
integrals(104)=result7d(5)
call C_cll(result7d, result7dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m52, zro],2)
integrals(105)=result7d(5)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m52],2)
integrals(106)=result11d(6)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, zro],2)
integrals(107)=result11d(6)
call D_cll(result11d, result11dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, zro, m32, m52],2)
integrals(108)=result11d(6)
call D_cll(result11d, result11dUV, &
[m32,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m12 + m32 + s15 - s23 - s24,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, m52, m32, zro],2)
integrals(109)=result11d(6)
call D_cll(result11d, result11dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, zro, m32, m52],2)
integrals(110)=result11d(6)
call D_cll(result11d, result11dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 zro,&
 2*m12 - s14 - s24 + s35], &
[m32, m52, m32, zro],2)
integrals(111)=result11d(6)
call C_cll(result7d, result7dUV, &
[zro,&
 m12 + m32 - s14 - s15 + s23,&
 m32], &
[m32, m32, m52],2)
integrals(112)=result7d(6)
call C_cll(result7d, result7dUV, &
[m12 + m32 + s15 - s23 - s24,&
 m32,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],2)
integrals(113)=result7d(6)
call C_cll(result7d, result7dUV, &
[m12 + m32 + s15 - s23 - s24,&
 m32,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],2)
integrals(114)=result7d(6)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, zro, m52],2)
integrals(115)=result11d(7)
call D_cll(result11d, result11dUV, &
[zro,&
 m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m32, m52, zro],2)
integrals(116)=result11d(7)
call D_cll(result11d, result11dUV, &
[zro,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m32], &
[m32, m32, zro, m52],2)
integrals(117)=result11d(7)
call D_cll(result11d, result11dUV, &
[zro,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35,&
 m12 + m32 - s14 - s15 + s23,&
 m32,&
 m32], &
[m32, m32, m52, zro],2)
integrals(118)=result11d(7)
call D_cll(result11d, result11dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 zro,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, zro, m52, m32],2)
integrals(119)=result11d(7)
call D_cll(result11d, result11dUV, &
[m32,&
 2*m12 - s14 - s24 + s35,&
 m32,&
 zro,&
 m12 + m32 - s14 - s15 + s23,&
 m12 + m32 + s15 - s23 - s24], &
[m32, m52, zro, m32],2)
integrals(120)=result11d(7)
call C_cll(result7d, result7dUV, &
[zro,&
 m32,&
 m12 + m32 - s14 - s15 + s23], &
[m32, m32, m52],2)
integrals(121)=result7dUV(4)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[zro, m32, m52],2)
integrals(122)=result7dUV(4)
call C_cll(result7d, result7dUV, &
[m32,&
 m12 + m32 + s15 - s23 - s24,&
 2*m12 - s14 - s24 + s35], &
[m52, m32, zro],2)
integrals(123)=result7dUV(4)


end subroutine IntegralsMNFSR