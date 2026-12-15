subroutine FSR_GVMD(ampGVMD, m12, m32, s14, s15, s23, s24, s35)
 ! Rutine for e+(p1) e-(p2) pi-(p3) g(p4) pi+(p5)
 use modInts
 implicit none

 double complex :: ampGVMD
 double complex :: m12, m32, mp12, mp22, mp32
 double complex :: s14, s15, s23, s24, s35
 double complex :: av1,av2,av3
 double complex :: amp10FSR, amp20FSR, amp30FSR, amp11FSR
 double complex :: amp12FSR, amp13FSR, amp21FSR, amp22FSR
 double complex :: amp23FSR, amp31FSR, amp32FSR, amp33FSR
 double complex :: intsNNFSR(1:80), intsMNFSR(1:123), intsMMFSR(1:93)


 av1 = dcmplx(1.08711, 0.00125908)
 av2 = dcmplx(-8.86865615926463735E-002,-1.54395365012705054E-003)
 av3 = dcmplx(1.57443556865584583E-003,2.84873024611569179E-004)

 mp12 = dcmplx(0.60138474009999998,-0.11298889299999999)
 mp22 = dcmplx(1.8763520399999998,-0.52766065799999995)
 mp32 = dcmplx(0.61255667560000004,-6.69956960000000004E-003)

 call IntegralsNNFSR(intsNNFSR, m12, m32, s14, s15, s23, s24, s35)

 call IntegralsMNFSR(intsMNFSR,m12, m32, mp12, s14, s15, s23, s24, s35)
 call AmpMNFSR(amp10FSR, intsNNFSR, intsMNFSR, m12, m32, mp12, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp12, mp12, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp11FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp12, mp12, s14, s15, s23, s24, s35)
 
 call IntegralsMMFSR(intsMMFSR,m12, m32, mp12, mp22, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp12FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp12, mp22, s14, s15, s23, s24, s35)
 call IntegralsMMFSR(intsMMFSR,m12, m32, mp12, mp32, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp13FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp12, mp32, s14, s15, s23, s24, s35)
 call IntegralsMNFSR(intsMNFSR,m12, m32, mp22, s14, s15, s23, s24, s35)
 call AmpMNFSR(amp20FSR, intsNNFSR, intsMNFSR, m12, m32, mp22, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp22, mp12, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp21FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp22, mp12, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp22, mp22, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp22FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp22, mp22, s14, s15, s23, s24, s35)
 call IntegralsMMFSR(intsMMFSR,m12, m32, mp22, mp32, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp23FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp22, mp32, s14, s15, s23, s24, s35)

 call IntegralsMNFSR(intsMNFSR,m12, m32, mp32, s14, s15, s23, s24, s35)
 call AmpMNFSR(amp30FSR, intsNNFSR, intsMNFSR, m12, m32, mp32, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp32, mp12, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp31FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp32, mp12, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp32, mp22, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp32FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp32, mp22, s14, s15, s23, s24, s35)

 call IntegralsMMFSR(intsMMFSR,m12, m32, mp32, mp32, s14, s15, s23, s24, s35)
 call AmpMMFSR(amp33FSR, intsNNFSR, intsMNFSR, intsMMFSR, m12, m32, mp32, mp32, s14, s15, s23, s24, s35)
 
 ampGVMD = -av1*amp10FSR-av2*amp20FSR-av3*amp30FSR + &
               av1**2*amp11FSR + av1*av2*amp12FSR + av1*av3*amp13FSR + &
               av2*av1*amp21FSR + av2**2*amp22FSR + av2*av3*amp23FSR + &
               av3*av1*amp31FSR + av3*av2*amp32FSR + av3**2*amp33FSR

 ampGVMD = ampGVMD

end