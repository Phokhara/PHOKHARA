subroutine AmpMM(amp, NNInt, MNInt, MMInt, m12, m32, m52, m42, s14, s15, s23, s24, s35)


 implicit none

 double complex :: cof(1:160), MMInt(1:77), NNInt(1:80), MNInt(1:119)
 double complex :: m12, m32, m52, m42, amp
 double complex :: s14, s15, s23, s24, s35
 complex*32 Fs,Fq
 common/fsfq/Fs,Fq

 call cofMM(cof, m12, m32, m52, m42, s14, s15, s23, s24, s35)
 
 amp = (4*(( CONJG(Fq)&
      *(-4*cof(29)*MMInt(1) + 4*cof(30)*MMInt(4) + 2*cof(18)*MMInt(7)&
      - 2*cof(12)*MMInt(8) - 2*cof(6)*MMInt(10) + cof(14)*MMInt(13) + &
      2*cof(1)*MMInt(19) + 2*cof(5)*MMInt(21) + 4*cof(23)*MMInt(29) + &
      cof(2)*cof(31)*MMInt(32) - cof(8)*MMInt(33) + cof(7)*MMInt(34) - &
      4*cof(10)*MMInt(36) - 4*cof(35)*MNInt(3) + 2*cof(16)*MNInt(17) -&
       2*cof(15)*MNInt(18) + &
      cof(3)*(cof(58)*(MMInt(2) - MNInt(2)) + 2*(-2*cof(54)*MMInt(3) + &
      cof(34)*MMInt(6) - cof(49)*MMInt(9) - cof(28)*MMInt(11) + &
      2*cof(37)*MMInt(12) + cof(48)*MMInt(14) - cof(45)*MMInt(15) + &
      cof(9)*MMInt(20) + cof(27)*MMInt(22) - cof(13)*MMInt(23) - &
      cof(20)*MMInt(24) + 2*cof(41)*MMInt(30) + 2*cof(36)*MMInt(31) - &
      2*cof(33)*MMInt(35) + 2*cof(38)*MMInt(37) + cof(11)*MMInt(45) - &
      2*cof(22)*MMInt(52) + cof(21)*MMInt(54) + cof(83)*(cof(85)*MMInt(44)&
       + cof(82)*MMInt(51) + cof(84)*MMInt(57)) + &
      cof(52)*(cof(70)*MMInt(43) + cof(3)*MMInt(50) + cof(80)*MMInt(58)) &
      + cof(26)*MMInt(59) - cof(25)*MMInt(60) - &
      cof(46)*(cof(80)*MMInt(55) + cof(70)*MMInt(61)) + cof(67)*(&
       cof(69)*MMInt(48) + cof(68)*MMInt(56) + cof(66)*MMInt(62)) + &
      cof(19)*MMInt(64) - 2*cof(55)*MNInt(1) - 2*cof(57)*MNInt(4) + &
      cof(47)*MNInt(9) + cof(42)*MNInt(10) + 2*cof(43)*MNInt(19) - &
      2*cof(40)*MNInt(20) + 2*cof(4)**2*(cof(65)*MNInt(40) + &
      cof(74)*cof(86)*MNInt(42) - &
      cof(3)*(cof(64)*MMInt(38) + cof(63)*MNInt(61)) - &
      cof(87)*cof(88)*MNInt(71) + &
      cof(79)*(cof(87)*MNInt(54) + cof(78)*MNInt(60) + &
      cof(84)*MNInt(88)) + cof(63)*cof(71)*MNInt(95)) + &
      cof(4)*(-2*cof(53)*MMInt(5) - 2*cof(44)*MMInt(16) - &
      2*cof(51)*MMInt(17) + 2*cof(32)*MMInt(18) + 2*cof(17)*MMInt(25) + &
      2*cof(24)*MMInt(26) - cof(46)*MMInt(49) + 2*cof(73)*(cof(80)*MMInt(40)&
       + cof(72)*MMInt(47) + cof(74)*MMInt(53)) + &
      2*cof(3)*(-(cof(62)*MMInt(27)) + cof(82)*cof(84)*MMInt(28) + &
      cof(77)*(cof(87)*MMInt(39) + cof(76)*MMInt(42)) + &
      cof(64)*(-(cof(76)*MMInt(46)) + cof(81)*MMInt(63)) + &
      cof(74)*cof(75)*MMInt(65)) - 2*cof(56)*MNInt(7) + &
      2*cof(39)*MNInt(21) + 2*cof(50)*MNInt(24) - 2*cof(61)*NNInt(1) &
      + 2*cof(59)*NNInt(9) - 2*cof(60)*NNInt(10))))))/cof(2) - &
      (cof(3)*cof(4)*CONJG(Fs)&
      *(-4*cof(117)*MMInt(1) + 4*cof(121)*MMInt(4) + &
      2*cof(105)*MMInt(7) - 2*cof(99)*MMInt(8) - 2*cof(93)*MMInt(10) - &
      cof(97)*MMInt(13) + 2*cof(89)*MMInt(19) + 2*cof(92)*MMInt(21)&
       + 4*cof(112)*MMInt(29) + cof(2)*cof(160)*MMInt(32) - &
      cof(95)*MMInt(33) + cof(94)*MMInt(34) + cof(125)*(MMInt(2) -&
       MNInt(2)) - &
      2*(2*cof(102)*MMInt(36) + cof(113)*(cof(70)*MMInt(43) +&
       cof(80)*MMInt(58)) + &
      cof(152)*(cof(69)*MMInt(48) + cof(68)*MMInt(56) + &
      cof(66)*MMInt(62)) + 2*cof(118)*MNInt(3) - cof(100)*MNInt(17) + &
      cof(103)*MNInt(18)) + 4*cof(3)**2*cof(4)*cof(63)*cof(90)*MNInt(61) + &
      2*cof(3)*(-2*cof(143)*MMInt(3) + cof(120)*MMInt(6) - &
      cof(138)*MMInt(9) - cof(116)*MMInt(11) + 2*cof(122)*MMInt(12) + &
      cof(133)*MMInt(14) - cof(130)*MMInt(15) + cof(96)*MMInt(20) &
      + cof(115)*MMInt(22) - cof(101)*MMInt(23) - cof(107)*MMInt(24) + &
      2*cof(134)*MMInt(30) + 2*cof(132)*MMInt(31) - 2*cof(119)*MMInt(35) &
      - 2*cof(141)*MMInt(37) - &
      2*cof(4)**2*cof(64)*cof(90)*MMInt(38) + cof(98)*MMInt(45) - &
      cof(113)*MMInt(50) - 2*cof(109)*MMInt(52) + cof(108)*MMInt(54) + &
      cof(155)*(cof(85)*MMInt(44) + cof(82)*MMInt(51) + &
      cof(84)*MMInt(57)) + cof(114)*MMInt(59) - cof(111)*MMInt(60) - &
      cof(129)*(cof(80)*MMInt(55) + cof(70)*MMInt(61)) + &
      cof(106)*MMInt(64) - 2*cof(149)*MNInt(1) + 2*cof(144)*MNInt(4) + &
      cof(128)*MNInt(9) + cof(126)*MNInt(10) + 2*cof(131)*MNInt(19)&
       - 2*cof(127)*MNInt(20) + &
      cof(4)*(2*cof(145)*MMInt(5) + 2*cof(123)*MMInt(16) - &
      2*cof(140)*MMInt(17) - 2*cof(135)*MMInt(18) + 2*cof(104)*MMInt(25) + &
      2*cof(110)*MMInt(26) + 2*cof(84)*cof(157)*MMInt(28) - &
      2*cof(136)*MMInt(47) - cof(129)*MMInt(49) + &
      2*cof(70)*cof(80)**2*cof(91)*MMInt(70) + &
      2*cof(90)*(cof(64)*(-(cof(76)*MMInt(46)) + cof(81)*MMInt(63))&
       + cof(87)*cof(88)*MNInt(71) - cof(63)*cof(71)*MNInt(95)) - &
      2*cof(80)*(cof(151)*MMInt(27) + cof(142)*MMInt(40) - &
      cof(77)*(cof(87)*MMInt(39) + cof(76)*MMInt(42)) - &
      cof(74)*cof(75)*MMInt(65) - 2*cof(70)*cof(91)*(cof(154)*MMInt(41)&
       + cof(72)*MMInt(74) + cof(74)*MMInt(75)) + &
      cof(150)*MNInt(40) + cof(79)*(cof(87)*MNInt(54) + cof(78)*MNInt(60)&
       + cof(84)*MNInt(88)) + cof(156)*NNInt(1)) + &
      2*(-(cof(137)*MMInt(53)) + cof(70)*cof(91)*&
      (4*MMInt(66) + 4*cof(159)*MMInt(67) + cof(158)*MMInt(68) + &
      cof(2)*MMInt(69) + cof(72)**2*MMInt(71) + cof(74)**2*MMInt(72) + &
      cof(85)*MMInt(73) + 2*cof(72)*cof(74)*MMInt(76) - 2*MMInt(77)) - &
      cof(146)*MNInt(7) + cof(124)*MNInt(21) + &
      cof(139)*MNInt(24) - cof(74)*cof(153)*MNInt(42) + cof(147)*NNInt(9) &
      - cof(148)*NNInt(10))))))/(cof(80)*cof(90)*cof(91))))/ &
      (cof(3)**2*cof(4)**2)

end subroutine AmpMM