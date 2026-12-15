subroutine ISR_GVMD(ampGVMD, m12, m32, s14, s15, s23, s24, s35)
 ! Rutine for e+(p1) e-(p2) pi-(p3) g(p4) pi+(p5)
 use modInts
 implicit none

 double complex :: ampGVMD
 double complex :: m12, m32, mp12, mp22, mp32
 double complex :: s14, s15, s23, s24, s35
 double complex :: av1,av2,av3
 double complex :: amp10, amp20, amp30, amp11
 double complex :: amp12, amp13, amp21, amp22 
 double complex :: amp23, amp31, amp32, amp33
 double complex :: intsNN(1:80), intsMN(1:119), intsMM(1:77)


 av1 = dcmplx(1.08711, 0.00125908)
 av2 = dcmplx(-8.86865615926463735E-002,-1.54395365012705054E-003)
 av3 = dcmplx(1.57443556865584583E-003,2.84873024611569179E-004)

 mp12 = dcmplx(0.60138474009999998,-0.11298889299999999)
 mp22 = dcmplx(1.8763520399999998,-0.52766065799999995)
 mp32 = dcmplx(0.61255667560000004,-6.69956960000000004E-003)

 call IntegralsNN(intsNN, m12, m32, s14, s15, s23, s24, s35)

 call IntegralsMN(intsMN,m12, m32, mp12, s14, s15, s23, s24, s35)
 call AmpMN(amp10, intsNN, intsMN, m12, m32, mp12, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp12, mp12, s14, s15, s23, s24, s35)
 call AmpMM(amp11, intsNN, intsMN, intsMM, m12, m32, mp12, mp12, s14, s15, s23, s24, s35)
 
 call IntegralsMM(intsMM,m12, m32, mp12, mp22, s14, s15, s23, s24, s35)
 call AmpMM(amp12, intsNN, intsMN, intsMM, m12, m32, mp12, mp22, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp12, mp32, s14, s15, s23, s24, s35)
 call AmpMM(amp13, intsNN, intsMN, intsMM, m12, m32, mp12, mp32, s14, s15, s23, s24, s35)
 call IntegralsMN(intsMN,m12, m32, mp22, s14, s15, s23, s24, s35)
 call AmpMN(amp20, intsNN, intsMN, m12, m32, mp22, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp22, mp12, s14, s15, s23, s24, s35)
 call AmpMM(amp21, intsNN, intsMN, intsMM, m12, m32, mp22, mp12, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp22, mp22, s14, s15, s23, s24, s35)
 call AmpMM(amp22, intsNN, intsMN, intsMM, m12, m32, mp22, mp22, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp22, mp32, s14, s15, s23, s24, s35)
 call AmpMM(amp23, intsNN, intsMN, intsMM, m12, m32, mp22, mp32, s14, s15, s23, s24, s35)

 call IntegralsMN(intsMN,m12, m32, mp32, s14, s15, s23, s24, s35)
 call AmpMN(amp30, intsNN, intsMN, m12, m32, mp32, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp32, mp12, s14, s15, s23, s24, s35)
 call AmpMM(amp31, intsNN, intsMN, intsMM, m12, m32, mp32, mp12, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp32, mp22, s14, s15, s23, s24, s35)
 call AmpMM(amp32, intsNN, intsMN, intsMM, m12, m32, mp32, mp22, s14, s15, s23, s24, s35)

 call IntegralsMM(intsMM,m12, m32, mp32, mp32, s14, s15, s23, s24, s35)
 call AmpMM(amp33, intsNN, intsMN, intsMM, m12, m32, mp32, mp32, s14, s15, s23, s24, s35)

 ampGVMD = -av1*amp10-av2*amp20-av3*amp30 + &
               av1**2*amp11 + av1*av2*amp12 + av1*av3*amp13 + &
               av2*av1*amp21 + av2**2*amp22 + av2*av3*amp23 + &
               av3*av1*amp31 + av3*av2*amp32 + av3**2*amp33

 ampGVMD = ampGVMD

end