subroutine AmpMNFSR(amp, NNInt, MNInt, m12, m32, m52, s14, s15, s23, s24, s35)


 implicit none

 double complex :: cof(1:197), NNInt(1:80), MNInt(1:123)
 double complex :: m12, m32, m52, amp
 double complex :: s14, s15, s23, s24, s35
 complex*32 Fs,Fq
 common/fsfq/Fs,Fq
 call cofMNFSR(cof, m12, m32, m52, s14, s15, s23, s24, s35)
 ! Should be multiplied by appropiate tree level FF
 amp =          + CONJG(Fs) *&
       (  - 4*NNInt(1)/(cof(7)*cof(4)*cof(2))*cof(90)*cof(87)&
       + 32*NNInt(2)/(cof(7)*cof(4)*cof(3)**2*cof(2)**2)*cof(101)*cof(27)&
       - 4*NNInt(3)/(cof(7)*cof(4)*cof(3)**2*cof(2)**2)*cof(101)*cof(29)&
       - 4*NNInt(4)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(101)*cof(60)&
       + 4*NNInt(5)/(cof(7)*cof(4)*cof(3)*cof(2)**2)*cof(101)*cof(59)&
       - 32*NNInt(6)/(cof(7)*cof(3)**2*cof(2)**2)*cof(27)&
       - 4*NNInt(7)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(108)*cof(101)&
       - 4*NNInt(8)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(109)*cof(101)&
       - 16*NNInt(9)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(88)*cof(87)&
       - 16*NNInt(10)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(89)*cof(87)&
       + 16*NNInt(11)/(cof(7)*cof(3)**2*cof(2)**2)*cof(12)&
       - 16*NNInt(12)/(cof(7)*cof(4)*cof(3)*cof(2)**2)*cof(102)*cof(101)&
       - 16*NNInt(13)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(101)*cof(34)&
       + 16*NNInt(14)/(cof(7)*cof(4)*cof(3)*cof(2)**2)*cof(106)*cof(101)&
       + 16*NNInt(15)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(101)*cof(53)&
       - 16*NNInt(16)/(cof(7)*cof(4)*cof(3)*cof(2)**2)*cof(101)*cof(30)&
       - 16*NNInt(17)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(101)*cof(22)&
       + 16*NNInt(18)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(101)*cof(25)&
       + 16*NNInt(19)/(cof(7)*cof(4)*cof(3)*cof(2)**2)*cof(101)*cof(26)&
       + 4*NNInt(20)/(cof(7)*cof(3)**2*cof(2))*cof(47)&
       - 4*NNInt(21)/(cof(7)*cof(3)*cof(2)**2)*cof(44)&
       + 16*NNInt(22)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(103)*cof(101)&
       + 16*NNInt(23)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(104)*cof(101)&
       + 16*NNInt(24)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(105)*cof(101)&
       - 16*NNInt(25)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(107)*cof(101)&
       + 8*NNInt(26)/(cof(7)*cof(3)*cof(2))*cof(41)&
       - 16*NNInt(27)/(cof(7)*cof(3)**2*cof(2))*cof(21)&
       + 16*NNInt(28)/(cof(7)*cof(3)**2*cof(2))*cof(18)&
       + 16*NNInt(29)/(cof(7)*cof(3)*cof(2)**2)*cof(6)&
       - 16*NNInt(30)/(cof(7)*cof(3)*cof(2)**2)*cof(16)&
       + 16*NNInt(31)/(cof(7)*cof(3)*cof(2))*cof(11)&
       - 16*NNInt(32)/(cof(7)*cof(3)*cof(2))*cof(52)&
       - 4*NNInt(33)/(cof(7)*cof(4)*cof(2))*cof(110)*cof(101)&
       - 8*NNInt(34)/(cof(7)*cof(4))*cof(101)*cof(98)&
       + 32*NNInt(35)/(cof(7)*cof(3)**2*cof(2)**2)*cof(27)*cof(4)&
       - 8*NNInt(36)/(cof(7)*cof(4)*cof(2))*cof(111)*cof(101)&
       + 8*NNInt(37)/(cof(7)*cof(4))*cof(101)*cof(73)&
       + 4*NNInt(38)/(cof(7)*cof(3)*cof(2)**2)*cof(68)*cof(59)&
       + 4*NNInt(39)/(cof(7)*cof(3)**2*cof(2))*cof(84)*cof(83)&
       - 8*NNInt(40)/(cof(7)*cof(3)*cof(2)**2)*cof(59)*cof(4)&
       - 4*NNInt(41)/(cof(7)*cof(3)**2*cof(2))*cof(74)*cof(60)&
       + 16*NNInt(42)/(cof(7)*cof(4)*cof(2))*cof(118)*cof(101)*cof(66)&
       + 16*NNInt(43)/(cof(7)*cof(4)*cof(2))*cof(113)*cof(101)*cof(64)&
       + 8*NNInt(44)/(cof(7)*cof(3)*cof(2))*cof(33)&
       + 16*NNInt(45)/(cof(7)*cof(4)*cof(3))*cof(101)*cof(86)*cof(79)&
       + 16*NNInt(46)/(cof(7)*cof(4)*cof(2))*cof(115)*cof(101)*cof(66)&
       + 16*NNInt(47)/(cof(7)*cof(4)*cof(2))*cof(112)*cof(101)*cof(64)&
       - 16*NNInt(48)/(cof(7)*cof(4)*cof(3))*cof(101)*cof(82)*cof(70)&
       + 16*NNInt(49)/(cof(7)*cof(4)*cof(3))*cof(101)*cof(91)*cof(86)&
       - 16*NNInt(50)/(cof(7)*cof(4)*cof(2))*cof(101)*cof(96)*cof(66)&
       + 16*NNInt(51)/(cof(7)*cof(4)*cof(3))*cof(101)*cof(75)*cof(70)&
       - 16*NNInt(52)/(cof(7)*cof(4)*cof(2))*cof(119)*cof(101)*cof(96)&
       + 16*NNInt(53)/(cof(7)*cof(3)*cof(2))*cof(82)*cof(80)*cof(4)&
       - 16*NNInt(54)/(cof(7)*cof(3)*cof(2))*cof(81)*cof(79)*cof(4)&
       + 16*NNInt(55)/(cof(7)*cof(3)*cof(2))*cof(91)*cof(76)*cof(4)&
       + 16*NNInt(56)/(cof(7)*cof(3)*cof(2))*cof(75)*cof(72)*cof(4)&
       - 16*NNInt(57)/(cof(7)*cof(4)*cof(3))*cof(117)*cof(116)*cof(101)&
       - 16*NNInt(58)/(cof(7)*cof(3)*cof(2))*cof(80)*cof(79)*cof(4)&
       + 16*NNInt(59)/(cof(7)*cof(3)*cof(2))*cof(82)*cof(81)*cof(4)&
       + 16*NNInt(60)/(cof(7)*cof(3)*cof(2))*cof(76)*cof(75)*cof(4)&
       + 16*NNInt(61)/(cof(7)*cof(3)*cof(2))*cof(91)*cof(72)*cof(4)&
       + 16*NNInt(62)/(cof(7)*cof(4)*cof(3))*cof(114)*cof(101)*cof(70)&
       + 16*NNInt(63)/(cof(7)*cof(3)*cof(2))*cof(95)*cof(76)*cof(4)&
       - 16*NNInt(64)/(cof(7)*cof(3)*cof(2))*cof(100)*cof(80)*cof(4)&
       + 16*NNInt(65)/(cof(7)*cof(3)*cof(2))*cof(92)*cof(81)*cof(4)&
       + 8*NNInt(66)/(cof(7)*cof(3)*cof(2))*cof(32)&
       + 16*NNInt(67)/(cof(7)*cof(3)*cof(2))*cof(72)*cof(71)*cof(4)&
       - 8*NNInt(68)/(cof(7)*cof(3)*cof(2))*cof(31)&
       - 8*NNInt(73)/(cof(7))*cof(99)*cof(98)&
       - 8*NNInt(74)/(cof(7))*cof(74)*cof(73)&
       - 8*NNInt(75)/(cof(7))*cof(83)*cof(73)&
       - 16*NNInt(77)/(cof(7))*cof(61)&
       - 16*NNInt(78)/(cof(7))*cof(62)&
       - 16*NNInt(79)/(cof(7))*cof(73)*cof(3)&
       - 32*MNInt(1)/(cof(4)*cof(3)**2*cof(2)**2)*cof(27)&
       + 4*MNInt(2)/(cof(4)*cof(3)**2*cof(2)**2)*cof(29)&
       + 4*MNInt(3)/(cof(4)*cof(3)**2*cof(2))*cof(60)&
       - 4*MNInt(4)/(cof(4)*cof(3)*cof(2)**2)*cof(59)&
       + 64*MNInt(5)/(cof(4)*cof(3)**2*cof(2)**2)*cof(27)&
       + 4*MNInt(6)/(cof(4)*cof(3)*cof(2))*cof(57)&
       + 4*MNInt(7)/(cof(4)*cof(3)*cof(2))*cof(58)&
       - 32*MNInt(8)/(cof(4)*cof(3)**2*cof(2)**2)*cof(10)&
       - 16*MNInt(9)/(cof(4)*cof(3)*cof(2)**2)*cof(28)&
       + 16*MNInt(10)/(cof(4)*cof(3)**2*cof(2))*cof(34)&
       + 16*MNInt(11)/(cof(4)*cof(3)*cof(2)**2)*cof(55)&
       - 16*MNInt(12)/(cof(4)*cof(3)**2*cof(2))*cof(53)&
       + 16*MNInt(13)/(cof(4)*cof(3)*cof(2)**2)*cof(30)&
       + 16*MNInt(14)/(cof(4)*cof(3)**2*cof(2))*cof(22)&
       - 16*MNInt(15)/(cof(4)*cof(3)**2*cof(2))*cof(25)&
       - 16*MNInt(16)/(cof(4)*cof(3)*cof(2)**2)*cof(26)&
       - 4*MNInt(17)/(cof(4)*cof(3)**2*cof(2))*cof(46)&
       - 4*MNInt(18)/(cof(4)*cof(3)**2*cof(2))*cof(45)&
       + 4*MNInt(19)/(cof(4)*cof(3)*cof(2)**2)*cof(42)&
       + 4*MNInt(20)/(cof(4)*cof(3)*cof(2)**2)*cof(43)&
       - 16*MNInt(21)/(cof(4)*cof(3)*cof(2))*cof(23)&
       - 16*MNInt(22)/(cof(4)*cof(3)*cof(2))*cof(24)&
       - 16*MNInt(23)/(cof(4)*cof(3)*cof(2))*cof(56)&
       + 16*MNInt(24)/(cof(4)*cof(3)*cof(2))*cof(54)&
       - 4*MNInt(25)/(cof(4)*cof(3)*cof(2))*cof(49)&
       - 4*MNInt(26)/(cof(4)*cof(3)*cof(2))*cof(48)&
       + 16*MNInt(27)/(cof(4)*cof(3)**2*cof(2))*cof(19)&
       + 16*MNInt(28)/(cof(4)*cof(3)**2*cof(2))*cof(20)&
       - 16*MNInt(29)/(cof(4)*cof(3)**2*cof(2))*cof(14)&
       - 16*MNInt(30)/(cof(4)*cof(3)**2*cof(2))*cof(17)&
       - 16*MNInt(31)/(cof(4)*cof(3)*cof(2)**2)*cof(1)&
       - 16*MNInt(32)/(cof(4)*cof(3)*cof(2)**2)*cof(5)&
       + 16*MNInt(33)/(cof(4)*cof(3)*cof(2)**2)*cof(13)&
       + 16*MNInt(34)/(cof(4)*cof(3)*cof(2)**2)*cof(15)&
       - 16*MNInt(35)/(cof(4)*cof(3)*cof(2))*cof(9)&
       - 16*MNInt(36)/(cof(4)*cof(3)*cof(2))*cof(8)&
       + 16*MNInt(37)/(cof(4)*cof(3)*cof(2))*cof(50)&
       + 16*MNInt(38)/(cof(4)*cof(3)*cof(2))*cof(51)&
       - 4*MNInt(39)/(cof(4)*cof(2))*cof(63)&
       - 4*MNInt(40)/(cof(4)*cof(2))*cof(65)&
       + 8*MNInt(41)/(cof(4))*cof(98)&
       - 32*MNInt(42)/(cof(3)**2*cof(2)**2)*cof(27)&
       - 32*MNInt(43)/(cof(3)**2*cof(2)**2)*cof(27)&
       + 4*MNInt(44)/(cof(4)*cof(2))*cof(67)&
       + 4*MNInt(45)/(cof(4)*cof(3)**2*cof(2))*cof(84)*cof(83)&
       - 8*MNInt(46)/(cof(4))*cof(73)&
       - 4*MNInt(47)/(cof(4)*cof(3)*cof(2)**2)*cof(68)*cof(59)&
       - 4*MNInt(48)/(cof(4)*cof(3)*cof(2)**2)*cof(68)*cof(59)&
       - 4*MNInt(49)/(cof(4)*cof(3)**2*cof(2))*cof(84)*cof(83)&
       + 8*MNInt(50)/(cof(3)*cof(2)**2)*cof(59)&
       + 8*MNInt(51)/(cof(3)*cof(2)**2)*cof(59)&
       + 8*MNInt(52)/(cof(3)**2*cof(2))*cof(60)&
       + 4*MNInt(53)/(cof(4)*cof(3)**2*cof(2))*cof(74)*cof(60)&
       + 16*MNInt(54)/(cof(4)*cof(3))*cof(91)*cof(86)&
       - 16*MNInt(55)/(cof(4))*cof(66)&
       + 16*MNInt(56)/(cof(4)*cof(3))*cof(75)*cof(70)&
       + 16*MNInt(57)/(cof(4))*cof(64)&
       - 4*MNInt(58)/(cof(4)*cof(3)*cof(2))*cof(40)&
       - 4*MNInt(59)/(cof(4)*cof(3)*cof(2))*cof(39)&
       + 16*MNInt(60)/(cof(4)*cof(3))*cof(86)*cof(85)&
       + 16*MNInt(61)/(cof(4)*cof(3))*cof(70)*cof(69)&
       - 16*MNInt(62)/(cof(4)*cof(2))*cof(78)*cof(66)&
       + 16*MNInt(63)/(cof(4)*cof(2))*cof(78)*cof(64)&
       - 16*MNInt(64)/(cof(3)*cof(2))*cof(82)*cof(80)&
       - 16*MNInt(65)/(cof(3)*cof(2))*cof(82)*cof(80)&
       + 16*MNInt(66)/(cof(3)*cof(2))*cof(81)*cof(79)&
       + 16*MNInt(67)/(cof(3)*cof(2))*cof(81)*cof(79)&
       + 16*MNInt(68)/(cof(3)*cof(2))*cof(94)*cof(91)&
       + 16*MNInt(69)/(cof(3)*cof(2))*cof(94)*cof(91)&
       - 16*MNInt(70)/(cof(3)*cof(2))*cof(75)*cof(72)&
       - 16*MNInt(71)/(cof(3)*cof(2))*cof(75)*cof(72)&
       + 16*MNInt(72)/(cof(4)*cof(3))*cof(96)*cof(86)&
       - 16*MNInt(73)/(cof(4)*cof(2))*cof(77)*cof(66)&
       + 16*MNInt(74)/(cof(3)*cof(2))*cof(80)*cof(79)&
       + 16*MNInt(75)/(cof(3)*cof(2))*cof(80)*cof(79)&
       - 16*MNInt(76)/(cof(3)*cof(2))*cof(82)*cof(81)&
       - 16*MNInt(77)/(cof(3)*cof(2))*cof(82)*cof(81)&
       - 16*MNInt(78)/(cof(3)*cof(2))*cof(76)*cof(75)&
       - 16*MNInt(79)/(cof(3)*cof(2))*cof(76)*cof(75)&
       - 16*MNInt(80)/(cof(3)*cof(2))*cof(91)*cof(72)&
       - 16*MNInt(81)/(cof(3)*cof(2))*cof(91)*cof(72)&
       + 16*MNInt(82)/(cof(4)*cof(3))*cof(97)*cof(96)&
       - 16*MNInt(83)/(cof(4)*cof(2))*cof(93)*cof(64)&
       + 16*MNInt(84)/(cof(3)*cof(2))*cof(95)*cof(94)&
       + 16*MNInt(85)/(cof(3)*cof(2))*cof(95)*cof(94)&
       + 16*MNInt(86)/(cof(3)*cof(2))*cof(100)*cof(80)&
       + 16*MNInt(87)/(cof(3)*cof(2))*cof(100)*cof(80)&
       - 16*MNInt(88)/(cof(3)*cof(2))*cof(92)*cof(81)&
       - 16*MNInt(89)/(cof(3)*cof(2))*cof(92)*cof(81)&
       - 4*MNInt(90)/(cof(4)*cof(3)*cof(2))*cof(37)&
       - 4*MNInt(91)/(cof(4)*cof(3)*cof(2))*cof(38)&
       - 16*MNInt(92)/(cof(3)*cof(2))*cof(72)*cof(71)&
       - 16*MNInt(93)/(cof(3)*cof(2))*cof(72)*cof(71)&
       + 4*MNInt(94)/(cof(4)*cof(3)*cof(2))*cof(35)&
       + 4*MNInt(95)/(cof(4)*cof(3)*cof(2))*cof(36)&
       + 8*MNInt(106)/(cof(4))*cof(99)*cof(98)&
       + 8*MNInt(107)/(cof(4))*cof(99)*cof(98)&
       + 8*MNInt(108)/(cof(4))*cof(74)*cof(73)&
       + 8*MNInt(109)/(cof(4))*cof(74)*cof(73)&
       + 8*MNInt(110)/(cof(4))*cof(83)*cof(73)&
       + 8*MNInt(111)/(cof(4))*cof(83)*cof(73)&
       + 16*MNInt(115)/(cof(4))*cof(61)&
       + 16*MNInt(116)/(cof(4))*cof(61)&
       + 16*MNInt(117)/(cof(4))*cof(62)&
       + 16*MNInt(118)/(cof(4))*cof(62)&
       + 16*MNInt(119)/(cof(4))*cof(73)*cof(3)&
       + 16*MNInt(120)/(cof(4))*cof(73)*cof(3)&
       )&

       + CONJG(Fq)* & !FF(q) *
        ( 4*NNInt(1)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(174)*&
         cof(87)&
       - 16*NNInt(2)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3)*cof(2))*&
         cof(141)*cof(101)&
       + 4*NNInt(3)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3)*cof(2))*&
         cof(134)*cof(101)&
       + 4*NNInt(4)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(163)*&
         cof(101)&
       + 4*NNInt(5)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(162)*&
         cof(101)&
       + 16*NNInt(6)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3)*cof(2))*&
         cof(141)*cof(4)&
       + 4*NNInt(7)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(194)*cof(101)&
       + 4*NNInt(8)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(197)*cof(101)&
       + 16*NNInt(9)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(172)*cof(87)&
       + 16*NNInt(10)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(173)*cof(87)&
       - 16*NNInt(11)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3)*cof(2))*&
         cof(177)*cof(4)&
       - 16*NNInt(12)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(189)*&
         cof(101)&
       + 16*NNInt(13)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(142)*&
         cof(101)&
       - 16*NNInt(14)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(193)*&
         cof(101)&
       - 16*NNInt(15)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(157)*&
         cof(101)&
       + 16*NNInt(16)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(139)*&
         cof(101)&
       + 16*NNInt(17)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(135)*&
         cof(101)&
       - 16*NNInt(18)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(133)*&
         cof(101)&
       - 16*NNInt(19)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(136)*&
         cof(101)&
       - 4*NNInt(20)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(183)*&
         cof(4)&
       + 4*NNInt(21)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(185)*&
         cof(4)&
       - 16*NNInt(22)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(188)*cof(101)&
       + 16*NNInt(23)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(190)*cof(101)&
       - 16*NNInt(24)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(191)*cof(101)&
       + 16*NNInt(25)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(192)*cof(101)&
       - 4*NNInt(26)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(186)*cof(4)&
       + 16*NNInt(27)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(179)*&
         cof(4)&
       + 16*NNInt(28)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(180)*&
         cof(4)&
       - 16*NNInt(29)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(176)*&
         cof(4)&
       + 16*NNInt(30)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(178)*&
         cof(4)&
       + 16*NNInt(31)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(175)*cof(4)&
       - 16*NNInt(32)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(187)*cof(4)&
       + 4*NNInt(33)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(195)*cof(101)&
       + 4*NNInt(34)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(101)*&
         cof(98)&
       - 16*NNInt(35)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3)*cof(2))*&
         cof(141)*cof(4)**2&
       + 4*NNInt(36)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(196)*cof(101)&
       - 4*NNInt(37)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(101)*&
         cof(73)&
       + 4*NNInt(38)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(162)*&
         cof(68)*cof(4)&
       + 4*NNInt(39)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(163)*&
         cof(83)*cof(4)&
       - 8*NNInt(40)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(162)*&
         cof(4)**2&
       + 4*NNInt(41)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(163)*&
         cof(74)*cof(4)&
       - 16*NNInt(42)/(cof(121)*cof(82)*cof(7))*cof(118)*cof(101)*cof(66)&
       + 16*NNInt(43)/(cof(121)*cof(79)*cof(7))*cof(113)*cof(101)*cof(64)&
       - 4*NNInt(44)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(182)*cof(4)&
       + 16*NNInt(45)/(cof(121)*cof(7))*cof(101)*cof(86)&
       - 16*NNInt(46)/(cof(121)*cof(82)*cof(7))*cof(115)*cof(101)*cof(66)&
       + 16*NNInt(47)/(cof(121)*cof(79)*cof(7))*cof(112)*cof(101)*cof(64)&
       + 16*NNInt(48)/(cof(121)*cof(7))*cof(101)*cof(70)&
       + 16*NNInt(49)/(cof(121)*cof(79)*cof(7))*cof(101)*cof(91)*cof(86)&
       + 16*NNInt(50)/(cof(121)*cof(82)*cof(7))*cof(101)*cof(96)*cof(66)&
       - 16*NNInt(51)/(cof(121)*cof(82)*cof(7))*cof(101)*cof(75)*cof(70)&
       - 16*NNInt(52)/(cof(121)*cof(79)*cof(7))*cof(119)*cof(101)*cof(96)&
       - 16*NNInt(53)/(cof(121)*cof(79)*cof(7)*cof(3))*cof(140)*cof(4)&
       + 16*NNInt(54)/(cof(121)*cof(82)*cof(7)*cof(3))*cof(158)*cof(4)&
       - 16*NNInt(55)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(171)*&
         cof(91)*cof(4)&
       - 16*NNInt(56)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(170)*&
         cof(75)*cof(4)&
       - 16*NNInt(57)/(cof(121)*cof(79)*cof(7))*cof(117)*cof(116)*cof(101)&
       + 16*NNInt(58)/(cof(121)*cof(82)*cof(7)*cof(3))*cof(140)*cof(4)&
       - 16*NNInt(59)/(cof(121)*cof(79)*cof(7)*cof(3))*cof(158)*cof(4)&
       - 16*NNInt(60)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(171)*&
         cof(75)*cof(4)&
       - 16*NNInt(61)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(170)*&
         cof(91)*cof(4)&
       - 16*NNInt(62)/(cof(121)*cof(82)*cof(7))*cof(114)*cof(101)*cof(70)&
       - 16*NNInt(63)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(171)*&
         cof(95)*cof(4)&
       + 16*NNInt(64)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(140)*&
         cof(100)*cof(4)&
       - 16*NNInt(65)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(3))*cof(158)*&
         cof(92)*cof(4)&
       - 4*NNInt(66)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(184)*cof(4)&
       - 16*NNInt(67)/(cof(121)*cof(82)*cof(79)*cof(7)*cof(2))*cof(170)*&
         cof(71)*cof(4)&
       + 4*NNInt(68)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(181)*cof(4)&
       + 4*NNInt(73)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(99)*&
         cof(98)*cof(4)&
       + 4*NNInt(74)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(74)*&
         cof(73)*cof(4)&
       + 4*NNInt(75)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(83)*&
         cof(73)*cof(4)&
       + 8*NNInt(77)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(61)*&
         cof(4)&
       + 8*NNInt(78)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(62)*&
         cof(4)&
       + 8*NNInt(79)/(cof(121)*cof(82)*cof(79)*cof(7))*cof(169)*cof(73)*&
         cof(4)*cof(3)&
       + 16*MNInt(1)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(141)&
       - 4*MNInt(2)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(134)&
       - 4*MNInt(3)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(163)&
       - 4*MNInt(4)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(162)&
       - 32*MNInt(5)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(141)&
       - 4*MNInt(6)/(cof(121)*cof(82)*cof(79))*cof(165)&
       - 4*MNInt(7)/(cof(121)*cof(82)*cof(79))*cof(167)&
       + 16*MNInt(8)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(125)&
       + 16*MNInt(9)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(137)&
       - 16*MNInt(10)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(142)&
       - 16*MNInt(11)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(160)&
       + 16*MNInt(12)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(157)&
       - 16*MNInt(13)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(139)&
       - 16*MNInt(14)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(135)&
       + 16*MNInt(15)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(133)&
       + 16*MNInt(16)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(136)&
       + 4*MNInt(17)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(147)&
       + 4*MNInt(18)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(152)&
       - 4*MNInt(19)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(151)&
       - 4*MNInt(20)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(150)&
       + 16*MNInt(21)/(cof(121)*cof(82)*cof(79))*cof(132)&
       - 16*MNInt(22)/(cof(121)*cof(82)*cof(79))*cof(138)&
       + 16*MNInt(23)/(cof(121)*cof(82)*cof(79))*cof(161)&
       - 16*MNInt(24)/(cof(121)*cof(82)*cof(79))*cof(159)&
       + 4*MNInt(25)/(cof(121)*cof(82)*cof(79))*cof(154)&
       + 4*MNInt(26)/(cof(121)*cof(82)*cof(79))*cof(153)&
       - 16*MNInt(27)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(127)&
       - 16*MNInt(28)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(128)&
       - 16*MNInt(29)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(130)&
       - 16*MNInt(30)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(131)&
       + 16*MNInt(31)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(123)&
       + 16*MNInt(32)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(124)&
       - 16*MNInt(33)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(126)&
       - 16*MNInt(34)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(129)&
       - 16*MNInt(35)/(cof(121)*cof(82)*cof(79))*cof(122)&
       - 16*MNInt(36)/(cof(121)*cof(82)*cof(79))*cof(120)&
       + 16*MNInt(37)/(cof(121)*cof(82)*cof(79))*cof(155)&
       + 16*MNInt(38)/(cof(121)*cof(82)*cof(79))*cof(156)&
       + 4*MNInt(39)/(cof(121)*cof(82)*cof(79))*cof(164)&
       + 4*MNInt(40)/(cof(121)*cof(82)*cof(79))*cof(168)&
       - 4*MNInt(41)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(98)&
       + 16*MNInt(42)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(141)*&
         cof(4)&
       + 16*MNInt(43)/(cof(121)*cof(82)*cof(79)*cof(3)*cof(2))*cof(141)*&
         cof(4)&
       - 4*MNInt(44)/(cof(121)*cof(82)*cof(79))*cof(166)&
       + 4*MNInt(45)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(163)*cof(83)&
       + 4*MNInt(46)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(73)&
       - 4*MNInt(47)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(162)*cof(68)&
       - 4*MNInt(48)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(162)*cof(68)&
       - 4*MNInt(49)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(163)*cof(83)&
       + 8*MNInt(50)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(162)*cof(4)&
       + 8*MNInt(51)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(162)*cof(4)&
       - 8*MNInt(52)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(163)*cof(4)&
       - 4*MNInt(53)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(163)*cof(74)&
       + 16*MNInt(54)/(cof(121)*cof(79))*cof(91)*cof(86)&
       + 16*MNInt(55)/(cof(121)*cof(82))*cof(66)*cof(2)&
       - 16*MNInt(56)/(cof(121)*cof(82))*cof(75)*cof(70)&
       + 16*MNInt(57)/(cof(121)*cof(79))*cof(64)*cof(2)&
       + 4*MNInt(58)/(cof(121)*cof(82)*cof(79))*cof(146)&
       + 4*MNInt(59)/(cof(121)*cof(82)*cof(79))*cof(145)&
       + 16*MNInt(60)/(cof(121)*cof(79))*cof(86)*cof(85)&
       - 16*MNInt(61)/(cof(121)*cof(82))*cof(70)*cof(69)&
       + 16*MNInt(62)/(cof(121)*cof(82))*cof(78)*cof(66)&
       + 16*MNInt(63)/(cof(121)*cof(79))*cof(78)*cof(64)&
       + 16*MNInt(64)/(cof(121)*cof(79)*cof(3))*cof(140)&
       + 16*MNInt(65)/(cof(121)*cof(79)*cof(3))*cof(140)&
       - 16*MNInt(66)/(cof(121)*cof(82)*cof(3))*cof(158)&
       - 16*MNInt(67)/(cof(121)*cof(82)*cof(3))*cof(158)&
       + 16*MNInt(68)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(91)&
       + 16*MNInt(69)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(91)&
       + 16*MNInt(70)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(75)&
       + 16*MNInt(71)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(75)&
       + 16*MNInt(72)/(cof(121)*cof(79))*cof(96)*cof(86)&
       + 16*MNInt(73)/(cof(121)*cof(82))*cof(77)*cof(66)&
       - 16*MNInt(74)/(cof(121)*cof(82)*cof(3))*cof(140)&
       - 16*MNInt(75)/(cof(121)*cof(82)*cof(3))*cof(140)&
       + 16*MNInt(76)/(cof(121)*cof(79)*cof(3))*cof(158)&
       + 16*MNInt(77)/(cof(121)*cof(79)*cof(3))*cof(158)&
       + 16*MNInt(78)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(75)&
       + 16*MNInt(79)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(75)&
       + 16*MNInt(80)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(91)&
       + 16*MNInt(81)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(91)&
       - 16*MNInt(82)/(cof(121)*cof(82))*cof(97)*cof(96)&
       - 16*MNInt(83)/(cof(121)*cof(79))*cof(93)*cof(64)&
       + 16*MNInt(84)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(95)&
       + 16*MNInt(85)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(171)*cof(95)&
       - 16*MNInt(86)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(140)*cof(100)&
       - 16*MNInt(87)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(140)*cof(100)&
       + 16*MNInt(88)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(158)*cof(92)&
       + 16*MNInt(89)/(cof(121)*cof(82)*cof(79)*cof(3))*cof(158)*cof(92)&
       + 4*MNInt(90)/(cof(121)*cof(82)*cof(79))*cof(148)&
       + 4*MNInt(91)/(cof(121)*cof(82)*cof(79))*cof(149)&
       + 16*MNInt(92)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(71)&
       + 16*MNInt(93)/(cof(121)*cof(82)*cof(79)*cof(2))*cof(170)*cof(71)&
       - 4*MNInt(94)/(cof(121)*cof(82)*cof(79))*cof(143)&
       - 4*MNInt(95)/(cof(121)*cof(82)*cof(79))*cof(144)&
       - 4*MNInt(106)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(99)*cof(98)&
       - 4*MNInt(107)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(99)*cof(98)&
       - 4*MNInt(108)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(74)*cof(73)&
       - 4*MNInt(109)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(74)*cof(73)&
       - 4*MNInt(110)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(83)*cof(73)&
       - 4*MNInt(111)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(83)*cof(73)&
       - 8*MNInt(115)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(61)&
       - 8*MNInt(116)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(61)&
       - 8*MNInt(117)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(62)&
       - 8*MNInt(118)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(62)&
       - 8*MNInt(119)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(73)*cof(3)&
       - 8*MNInt(120)/(cof(121)*cof(82)*cof(79))*cof(169)*cof(73)*cof(3) )


end subroutine AmpMNFSR