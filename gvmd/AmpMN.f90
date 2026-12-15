subroutine AmpMN(amp, NNInt, MNInt, m12, m32, m52, s14, s15, s23, s24, s35)


 implicit none

 double complex :: cof(1:197), NNInt(1:80), MNInt(1:119)
 double complex :: m12, m32, m52, amp
 double complex :: s14, s15, s23, s24, s35
 complex*32 Fs,Fq
 common/fsfq/Fs,Fq
 call cofMN(cof, m12, m32, m52, s14, s15, s23, s24, s35)

 ! Should be multiplied by appropiate tree level FF
 amp =         + CONJG(Fq) &
       * (  - 16*NNInt(1)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(93)*&
         cof(90)&
       + 16*NNInt(2)/(cof(7)*cof(4)**2*cof(3)**2*cof(2))*cof(96)*cof(45)&
       - 16*NNInt(4)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(96)*cof(67)&
       + 16*NNInt(5)/(cof(7)*cof(4)**2*cof(3)*cof(2))*cof(96)*cof(68)&
       - 16*NNInt(6)/(cof(7)*cof(4)**2*cof(3)**2)*cof(44)&
       + 16*NNInt(7)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(101)*cof(96)&
       + 16*NNInt(8)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(102)*cof(96)&
       + 16*NNInt(9)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(91)*cof(90)&
       - 16*NNInt(10)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(92)*cof(90)&
       - 8*NNInt(11)/(cof(7)*cof(4)**2*cof(3)*cof(2))*cof(96)*cof(49)&
       - 8*NNInt(12)/(cof(7)*cof(4)**2*cof(3)**2*cof(2))*cof(96)*cof(26)&
       + 8*NNInt(13)/(cof(7)*cof(4)**2*cof(3)**2*cof(2))*cof(96)*cof(43)&
       + 8*NNInt(14)/(cof(7)*cof(4)**2*cof(3)*cof(2))*cof(96)*cof(62)&
       + 16*NNInt(15)/(cof(7)*cof(4)**2*cof(3)**2)*cof(17)&
       - 16*NNInt(16)/(cof(7)*cof(4)**2*cof(3))*cof(61)&
       + 8*NNInt(17)/(cof(7)*cof(4)**2*cof(3)**2)*cof(14)&
       + 16*NNInt(18)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(96)*cof(55)&
       - 16*NNInt(19)/(cof(7)*cof(4)*cof(3)**2*cof(2))*cof(96)*cof(56)&
       - 16*NNInt(20)/(cof(7)*cof(4)**2*cof(3)*cof(2))*cof(96)*cof(57)&
       + 16*NNInt(21)/(cof(7)*cof(4)**2*cof(3)*cof(2))*cof(96)*cof(54)&
       - 16*NNInt(22)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(97)*cof(96)&
       + 16*NNInt(23)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(98)*cof(96)&
       + 16*NNInt(24)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(100)*cof(96)&
       - 16*NNInt(25)/(cof(7)*cof(4)*cof(3)*cof(2))*cof(99)*cof(96)&
       - 16*NNInt(26)/(cof(7)*cof(4)*cof(3))*cof(48)&
       - 8*NNInt(27)/(cof(7)*cof(4)**2*cof(3)**2)*cof(6)&
       - 8*NNInt(28)/(cof(7)*cof(4)**2*cof(3)**2)*cof(10)&
       + 8*NNInt(29)/(cof(7)*cof(4)**2*cof(3))*cof(22)&
       + 8*NNInt(30)/(cof(7)*cof(4)**2*cof(3))*cof(29)&
       - 16*NNInt(31)/(cof(7)*cof(4)*cof(3))*cof(25)&
       - 16*NNInt(32)/(cof(7)*cof(4)*cof(3))*cof(39)&
       + 16*NNInt(33)/(cof(7)*cof(4)*cof(2))*cof(96)*cof(69)&
       - 16*NNInt(34)/(cof(7)*cof(3)*cof(2))*cof(96)*cof(72)&
       - 16*NNInt(35)/(cof(7)*cof(4)*cof(2))*cof(96)*cof(87)*cof(86)&
       - 16*NNInt(36)/(cof(7)*cof(3)*cof(2))*cof(96)*cof(88)*cof(77)&
       + 16*NNInt(37)/(cof(7)*cof(4)**2*cof(3)**2)*cof(18)&
       + 16*NNInt(38)/(cof(7)*cof(4)**2*cof(3))*cof(50)&
       - 16*NNInt(40)/(cof(7)*cof(4)**2*cof(3)**2)*cof(12)&
       + 16*NNInt(41)/(cof(7)*cof(4)**2*cof(3))*cof(53)&
       - 16*NNInt(42)/(cof(7)*cof(4)*cof(3))*cof(83)*cof(76)&
       - 16*NNInt(43)/(cof(7)*cof(2))*cof(96)*cof(71)&
       + 16*NNInt(44)/(cof(7)*cof(2))*cof(96)*cof(78)&
       - 16*NNInt(45)/(cof(7)*cof(2))*cof(96)*cof(82)&
       + 16*NNInt(46)/(cof(7)*cof(2))*cof(96)*cof(70)&
       - 8*NNInt(47)/(cof(7)*cof(4)**2*cof(3))*cof(19)&
       + 8*NNInt(48)/(cof(7)*cof(4)**2*cof(3))*cof(41)&
       - 8*NNInt(49)/(cof(7)*cof(4)**2*cof(3))*cof(13)&
       + 8*NNInt(50)/(cof(7)*cof(4)**2*cof(3))*cof(30)&
       + 16*NNInt(51)/(cof(7)*cof(3)*cof(2))*cof(96)*cof(94)*cof(82)&
       + 16*NNInt(52)/(cof(7)*cof(4)*cof(2))*cof(96)*cof(94)*cof(71)&
       + 16*NNInt(53)/(cof(7)*cof(4)*cof(2))*cof(96)*cof(94)*cof(80)&
       + 16*NNInt(54)/(cof(7)*cof(3)*cof(2))*cof(96)*cof(95)*cof(94)&
       - 16*NNInt(55)/(cof(7)*cof(4)*cof(3))*cof(76)*cof(74)&
       - 16*NNInt(56)/(cof(7)*cof(4)*cof(3))*cof(77)*cof(76)&
       - 8*NNInt(57)/(cof(7)*cof(4)**2*cof(3))*cof(34)&
       - 8*NNInt(58)/(cof(7)*cof(4)**2*cof(3))*cof(32)&
       - 8*NNInt(59)/(cof(7)*cof(4)**2*cof(3))*cof(42)&
       + 8*NNInt(60)/(cof(7)*cof(4)**2*cof(3))*cof(31)&
       - 16*NNInt(61)/(cof(7)*cof(4)**2*cof(3))*cof(33)&
       + 16*NNInt(62)/(cof(7)*cof(4)**2*cof(3))*cof(40)&
       + 16*NNInt(63)/(cof(7)*cof(3)*cof(2))*cof(105)*cof(104)*cof(96)&
       - 16*NNInt(64)/(cof(7)*cof(4)*cof(2))*cof(106)*cof(96)*cof(71)&
       - 16*NNInt(65)/(cof(7)*cof(4)**2*cof(3))*cof(35)&
       - 16*NNInt(66)/(cof(7)*cof(4)**2*cof(3))*cof(36)&
       - 16*NNInt(67)/(cof(7)*cof(4)*cof(2))*cof(103)*cof(96)*cof(78)&
       - 16*NNInt(68)/(cof(7)*cof(3)*cof(2))*cof(96)*cof(73)*cof(70)&
       - 16*MNInt(1)/(cof(4)**2*cof(3)**2*cof(2))*cof(45)&
       + 16*MNInt(3)/(cof(4)*cof(3)**2*cof(2))*cof(67)&
       - 16*MNInt(4)/(cof(4)**2*cof(3)*cof(2))*cof(68)&
       + 32*MNInt(5)/(cof(4)**2*cof(3)**2*cof(2))*cof(44)&
       - 16*MNInt(6)/(cof(4)*cof(3)*cof(2))*cof(65)&
       - 16*MNInt(7)/(cof(4)*cof(3)*cof(2))*cof(66)&
       + 8*MNInt(8)/(cof(4)**2*cof(3)*cof(2))*cof(49)&
       + 8*MNInt(9)/(cof(4)**2*cof(3)**2*cof(2))*cof(26)&
       - 8*MNInt(10)/(cof(4)**2*cof(3)**2*cof(2))*cof(43)&
       - 8*MNInt(11)/(cof(4)**2*cof(3)*cof(2))*cof(62)&
       - 16*MNInt(12)/(cof(4)**2*cof(3)**2*cof(2))*cof(15)&
       - 16*MNInt(13)/(cof(4)**2*cof(3)**2*cof(2))*cof(16)&
       + 16*MNInt(14)/(cof(4)**2*cof(3)*cof(2))*cof(59)&
       + 16*MNInt(15)/(cof(4)**2*cof(3)*cof(2))*cof(60)&
       - 4*MNInt(16)/(cof(4)**2*cof(3)**2*cof(2))*cof(11)&
       - 16*MNInt(17)/(cof(4)*cof(3)**2*cof(2))*cof(55)&
       + 16*MNInt(18)/(cof(4)*cof(3)**2*cof(2))*cof(56)&
       + 16*MNInt(19)/(cof(4)**2*cof(3)*cof(2))*cof(57)&
       - 16*MNInt(20)/(cof(4)**2*cof(3)*cof(2))*cof(54)&
       + 16*MNInt(21)/(cof(4)*cof(3)*cof(2))*cof(52)&
       - 16*MNInt(22)/(cof(4)*cof(3)*cof(2))*cof(58)&
       - 16*MNInt(23)/(cof(4)*cof(3)*cof(2))*cof(64)&
       + 16*MNInt(24)/(cof(4)*cof(3)*cof(2))*cof(63)&
       + 16*MNInt(25)/(cof(4)*cof(3)*cof(2))*cof(51)&
       + 16*MNInt(26)/(cof(4)*cof(3)*cof(2))*cof(47)&
       + 8*MNInt(27)/(cof(4)**2*cof(3)**2*cof(2))*cof(5)&
       + 8*MNInt(28)/(cof(4)**2*cof(3)**2*cof(2))*cof(1)&
       + 8*MNInt(29)/(cof(4)**2*cof(3)**2*cof(2))*cof(9)&
       + 8*MNInt(30)/(cof(4)**2*cof(3)**2*cof(2))*cof(8)&
       - 8*MNInt(31)/(cof(4)**2*cof(3)*cof(2))*cof(21)&
       - 8*MNInt(32)/(cof(4)**2*cof(3)*cof(2))*cof(20)&
       - 8*MNInt(33)/(cof(4)**2*cof(3)*cof(2))*cof(28)&
       - 8*MNInt(34)/(cof(4)**2*cof(3)*cof(2))*cof(27)&
       + 16*MNInt(35)/(cof(4)*cof(3)*cof(2))*cof(23)&
       + 16*MNInt(36)/(cof(4)*cof(3)*cof(2))*cof(24)&
       + 16*MNInt(37)/(cof(4)*cof(3)*cof(2))*cof(38)&
       + 16*MNInt(38)/(cof(4)*cof(3)*cof(2))*cof(37)&
       - 16*MNInt(39)/(cof(4)*cof(2))*cof(69)&
       + 16*MNInt(40)/(cof(3)*cof(2))*cof(72)&
       + 16*MNInt(41)/(cof(4)*cof(2))*cof(87)*cof(86)&
       + 16*MNInt(42)/(cof(3)*cof(2))*cof(88)*cof(77)&
       - 16*MNInt(43)/(cof(4)**2*cof(3)**2*cof(2))*cof(18)&
       - 16*MNInt(44)/(cof(4)**2*cof(3)**2*cof(2))*cof(18)&
       - 16*MNInt(45)/(cof(4)**2*cof(3)*cof(2))*cof(50)&
       - 16*MNInt(46)/(cof(4)**2*cof(3)*cof(2))*cof(50)&
       + 4*MNInt(47)/(cof(4)**2*cof(3)**2)*cof(46)&
       + 4*MNInt(48)/(cof(4)**2*cof(3)**2)*cof(46)&
       + 4*MNInt(49)/(cof(4)**2*cof(3)**2)*cof(46)&
       + 16*MNInt(50)/(cof(4)**2*cof(3)**2*cof(2))*cof(12)&
       + 16*MNInt(51)/(cof(4)**2*cof(3)**2*cof(2))*cof(12)&
       - 16*MNInt(52)/(cof(4)**2*cof(3)*cof(2))*cof(53)&
       - 16*MNInt(53)/(cof(4)**2*cof(3)*cof(2))*cof(53)&
       + 16*MNInt(54)/(cof(3)*cof(2))*cof(94)*cof(82)&
       - 16*MNInt(55)/(cof(2))*cof(71)&
       + 16*MNInt(56)/(cof(4)*cof(2))*cof(94)*cof(80)&
       + 16*MNInt(57)/(cof(4)*cof(3)*cof(2))*cof(83)*cof(75)&
       - 16*MNInt(58)/(cof(4)*cof(3)*cof(2))*cof(84)*cof(83)&
       + 16*MNInt(59)/(cof(4)*cof(2))*cof(80)*cof(79)&
       + 16*MNInt(60)/(cof(3)*cof(2))*cof(82)*cof(81)&
       - 16*MNInt(61)/(cof(2))*cof(70)&
       + 8*MNInt(62)/(cof(4)**2*cof(3)*cof(2))*cof(19)&
       + 8*MNInt(63)/(cof(4)**2*cof(3)*cof(2))*cof(19)&
       - 8*MNInt(64)/(cof(4)**2*cof(3)*cof(2))*cof(41)&
       - 8*MNInt(65)/(cof(4)**2*cof(3)*cof(2))*cof(41)&
       + 8*MNInt(66)/(cof(4)**2*cof(3)*cof(2))*cof(13)&
       + 8*MNInt(67)/(cof(4)**2*cof(3)*cof(2))*cof(13)&
       - 8*MNInt(68)/(cof(4)**2*cof(3)*cof(2))*cof(30)&
       - 8*MNInt(69)/(cof(4)**2*cof(3)*cof(2))*cof(30)&
       - 16*MNInt(70)/(cof(4)*cof(2))*cof(79)*cof(71)&
       - 16*MNInt(71)/(cof(3)*cof(2))*cof(95)*cof(94)&
       + 16*MNInt(72)/(cof(4)*cof(3)*cof(2))*cof(87)*cof(84)&
       + 16*MNInt(73)/(cof(4)*cof(3)*cof(2))*cof(75)*cof(74)&
       + 16*MNInt(74)/(cof(4)*cof(3)*cof(2))*cof(77)*cof(75)&
       + 16*MNInt(75)/(cof(4)*cof(3)*cof(2))*cof(89)*cof(84)&
       + 8*MNInt(76)/(cof(4)**2*cof(3)*cof(2))*cof(34)&
       + 8*MNInt(77)/(cof(4)**2*cof(3)*cof(2))*cof(34)&
       + 8*MNInt(78)/(cof(4)**2*cof(3)*cof(2))*cof(32)&
       + 8*MNInt(79)/(cof(4)**2*cof(3)*cof(2))*cof(32)&
       + 8*MNInt(80)/(cof(4)**2*cof(3)*cof(2))*cof(42)&
       + 8*MNInt(81)/(cof(4)**2*cof(3)*cof(2))*cof(42)&
       - 8*MNInt(82)/(cof(4)**2*cof(3)*cof(2))*cof(31)&
       - 8*MNInt(83)/(cof(4)**2*cof(3)*cof(2))*cof(31)&
       + 16*MNInt(84)/(cof(4)**2*cof(3)*cof(2))*cof(33)&
       + 16*MNInt(85)/(cof(4)**2*cof(3)*cof(2))*cof(33)&
       - 16*MNInt(86)/(cof(4)**2*cof(3)*cof(2))*cof(40)&
       - 16*MNInt(87)/(cof(4)**2*cof(3)*cof(2))*cof(40)&
       + 16*MNInt(88)/(cof(3)*cof(2))*cof(87)*cof(82)&
       + 16*MNInt(89)/(cof(4)*cof(2))*cof(85)*cof(71)&
       + 16*MNInt(90)/(cof(4)**2*cof(3)*cof(2))*cof(35)&
       + 16*MNInt(91)/(cof(4)**2*cof(3)*cof(2))*cof(35)&
       + 16*MNInt(92)/(cof(4)**2*cof(3)*cof(2))*cof(36)&
       + 16*MNInt(93)/(cof(4)**2*cof(3)*cof(2))*cof(36)&
       + 16*MNInt(94)/(cof(4)*cof(2))*cof(78)*cof(77)&
       + 16*MNInt(95)/(cof(3)*cof(2))*cof(73)*cof(70)&
       )&

        + CONJG(Fs) &
       * ( 16*NNInt(1)/(cof(109)*cof(108)*cof(7))*cof(174)*cof(90)&
       - 16*NNInt(2)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(140)&
       + 16*NNInt(4)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(3))*cof(163)*&
         cof(96)&
       + 16*NNInt(5)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(164)*&
         cof(96)&
       + 16*NNInt(6)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(194)*cof(2)&
       + 16*NNInt(7)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(181)*cof(96)&
       - 16*NNInt(8)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(182)*cof(96)&
       - 16*NNInt(9)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(172)*cof(90)&
       + 16*NNInt(10)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(173)*cof(90)&
       + 8*NNInt(11)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(144)*&
         cof(96)&
       + 8*NNInt(12)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(129)*cof(96)&
       - 8*NNInt(13)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(139)*cof(96)&
       - 8*NNInt(14)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(157)*&
         cof(96)&
       - 16*NNInt(15)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(187)*cof(2)&
       + 16*NNInt(16)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(195)*&
         cof(2)&
       + 8*NNInt(17)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(188)*cof(2)&
       - 16*NNInt(18)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(3))*cof(151)*&
         cof(96)&
       + 16*NNInt(19)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(3))*cof(152)*&
         cof(96)&
       + 16*NNInt(20)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(153)*&
         cof(96)&
       - 16*NNInt(21)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(150)*&
         cof(96)&
       + 16*NNInt(22)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(177)*cof(96)&
       + 16*NNInt(23)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(178)*cof(96)&
       - 16*NNInt(24)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(180)*cof(96)&
       + 16*NNInt(25)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(179)*cof(96)&
       - 16*NNInt(26)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(196)*cof(2)&
       + 8*NNInt(27)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(185)*cof(2)&
       + 8*NNInt(28)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(186)*cof(2)&
       - 8*NNInt(29)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(189)*&
         cof(2)&
       - 8*NNInt(30)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(191)*&
         cof(2)&
       + 16*NNInt(31)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(190)*cof(2)&
       + 16*NNInt(32)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(192)*cof(2)&
       - 16*NNInt(33)/(cof(109)*cof(108)*cof(7))*cof(168)*cof(96)&
       - 16*NNInt(34)/(cof(109)*cof(108)*cof(7))*cof(167)*cof(96)&
       + 16*NNInt(35)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(171)*cof(96)*&
         cof(87)&
       - 16*NNInt(36)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(170)*cof(96)*&
         cof(77)&
       - 16*NNInt(37)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(121)*cof(2)&
       - 16*NNInt(38)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(142)*&
         cof(2)&
       + 16*NNInt(40)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(123)*cof(2)&
       - 16*NNInt(41)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(146)*&
         cof(2)&
       - 16*NNInt(42)/(cof(109)*cof(108)*cof(7))*cof(197)*cof(2)&
       + 16*NNInt(43)/(cof(109)*cof(83)*cof(7))*cof(96)*cof(71)*cof(4)&
       - 16*NNInt(44)/(cof(109)*cof(108)*cof(7))*cof(96)*cof(78)*cof(4)&
       - 16*NNInt(45)/(cof(109)*cof(108)*cof(7))*cof(96)*cof(82)*cof(3)&
       + 16*NNInt(46)/(cof(109)*cof(83)*cof(7))*cof(96)*cof(70)*cof(3)&
       - 8*NNInt(47)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(111)*cof(2)&
       + 8*NNInt(48)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(118)*cof(2)&
       + 8*NNInt(49)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(122)*&
         cof(2)&
       - 8*NNInt(50)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(132)*&
         cof(2)&
       + 16*NNInt(51)/(cof(109)*cof(108)*cof(7))*cof(96)*cof(94)*cof(82)&
       - 16*NNInt(52)/(cof(109)*cof(83)*cof(7))*cof(96)*cof(94)*cof(71)&
       - 16*NNInt(53)/(cof(109)*cof(108)*cof(7))*cof(96)*cof(94)*cof(80)&
       + 16*NNInt(54)/(cof(109)*cof(83)*cof(7))*cof(96)*cof(95)*cof(94)&
       - 16*NNInt(55)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(197)*cof(74)*&
         cof(2)&
       - 16*NNInt(56)/(cof(109)*cof(108)*cof(83)*cof(7))*cof(197)*cof(77)*&
         cof(2)&
       - 8*NNInt(57)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(116)*cof(2)&
       - 8*NNInt(58)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(114)*cof(2)&
       + 8*NNInt(59)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(138)*&
         cof(2)&
       - 8*NNInt(60)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(133)*&
         cof(2)&
       - 16*NNInt(61)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(115)*cof(2)&
       + 16*NNInt(62)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4)*cof(3))*&
         cof(117)*cof(2)&
       + 16*NNInt(63)/(cof(109)*cof(108)*cof(7))*cof(105)*cof(104)*cof(96)&
       + 16*NNInt(64)/(cof(109)*cof(83)*cof(7))*cof(106)*cof(96)*cof(71)&
       + 16*NNInt(65)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(134)*&
         cof(2)&
       + 16*NNInt(66)/(cof(109)*cof(108)*cof(83)*cof(7)*cof(4))*cof(135)*&
         cof(2)&
       + 16*NNInt(67)/(cof(109)*cof(108)*cof(7))*cof(103)*cof(96)*cof(78)&
       - 16*NNInt(68)/(cof(109)*cof(83)*cof(7))*cof(96)*cof(73)*cof(70)&
       + 64*NNInt(69)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(2)&
       + 64*NNInt(70)/(cof(108)*cof(83)*cof(7))*cof(176)*cof(169)*cof(2)&
       + 16*NNInt(71)/(cof(108)*cof(83)*cof(7))*cof(175)*cof(169)*cof(2)&
       + 16*NNInt(72)/(cof(108)*cof(83)*cof(7))*cof(184)*cof(169)*cof(2)&
       + 16*NNInt(73)/(cof(108)*cof(7))*cof(169)*cof(83)*cof(2)&
       + 16*NNInt(74)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(74)**2*cof(2)&
       + 16*NNInt(75)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(77)**2*cof(2)&
       - 16*NNInt(76)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(81)*cof(2)&
       + 32*NNInt(77)/(cof(108)*cof(7))*cof(169)*cof(74)*cof(2)&
       + 32*NNInt(78)/(cof(108)*cof(7))*cof(169)*cof(77)*cof(2)&
       + 32*NNInt(79)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(77)*cof(74)*&
         cof(2)&
       - 32*NNInt(80)/(cof(108)*cof(83)*cof(7))*cof(169)*cof(2)&
       + 16*MNInt(1)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(141)&
       - 16*MNInt(3)/(cof(109)*cof(108)*cof(83)*cof(3))*cof(163)&
       - 16*MNInt(4)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(164)&
       - 32*MNInt(5)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(160)&
       - 16*MNInt(6)/(cof(109)*cof(108)*cof(83))*cof(165)&
       + 16*MNInt(7)/(cof(109)*cof(108)*cof(83))*cof(166)&
       - 8*MNInt(8)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(144)&
       - 8*MNInt(9)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(129)&
       + 8*MNInt(10)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(139)&
       + 8*MNInt(11)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(157)&
       + 16*MNInt(12)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(120)&
       + 16*MNInt(13)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(119)&
       - 16*MNInt(14)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(143)&
       - 16*MNInt(15)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(149)&
       - 4*MNInt(16)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(128)&
       + 16*MNInt(17)/(cof(109)*cof(108)*cof(83)*cof(3))*cof(151)&
       - 16*MNInt(18)/(cof(109)*cof(108)*cof(83)*cof(3))*cof(152)&
       - 16*MNInt(19)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(153)&
       + 16*MNInt(20)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(150)&
       - 16*MNInt(21)/(cof(109)*cof(108)*cof(83))*cof(148)&
       - 16*MNInt(22)/(cof(109)*cof(108)*cof(83))*cof(145)&
       + 16*MNInt(23)/(cof(109)*cof(108)*cof(83))*cof(159)&
       - 16*MNInt(24)/(cof(109)*cof(108)*cof(83))*cof(158)&
       + 16*MNInt(25)/(cof(109)*cof(108)*cof(83))*cof(154)&
       + 16*MNInt(26)/(cof(109)*cof(108)*cof(83))*cof(156)&
       - 8*MNInt(27)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(110)&
       - 8*MNInt(28)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(107)&
       - 8*MNInt(29)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(113)&
       - 8*MNInt(30)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(112)&
       + 8*MNInt(31)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(125)&
       + 8*MNInt(32)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(124)&
       + 8*MNInt(33)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(131)&
       + 8*MNInt(34)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(130)&
       - 16*MNInt(35)/(cof(109)*cof(108)*cof(83))*cof(127)&
       - 16*MNInt(36)/(cof(109)*cof(108)*cof(83))*cof(126)&
       - 16*MNInt(37)/(cof(109)*cof(108)*cof(83))*cof(137)&
       - 16*MNInt(38)/(cof(109)*cof(108)*cof(83))*cof(136)&
       + 16*MNInt(39)/(cof(109)*cof(108))*cof(168)&
       + 16*MNInt(40)/(cof(109)*cof(108))*cof(167)&
       - 16*MNInt(41)/(cof(109)*cof(108)*cof(83))*cof(171)*cof(87)&
       + 16*MNInt(42)/(cof(109)*cof(108)*cof(83))*cof(170)*cof(77)&
       + 16*MNInt(43)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(121)&
       + 16*MNInt(44)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(121)&
       + 16*MNInt(45)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(155)&
       + 16*MNInt(46)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(142)&
       - 4*MNInt(47)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(193)*&
         cof(2)&
       - 4*MNInt(48)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(193)*&
         cof(2)&
       - 4*MNInt(49)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(193)*&
         cof(2)&
       - 16*MNInt(50)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(123)&
       - 16*MNInt(51)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(123)&
       + 16*MNInt(52)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(146)&
       + 16*MNInt(53)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(147)&
       + 16*MNInt(54)/(cof(109)*cof(108))*cof(94)*cof(82)&
       + 16*MNInt(55)/(cof(109)*cof(83))*cof(71)*cof(4)&
       - 16*MNInt(56)/(cof(109)*cof(108))*cof(94)*cof(80)&
       + 16*MNInt(57)/(cof(109)*cof(108))*cof(161)&
       + 16*MNInt(58)/(cof(109)*cof(108))*cof(162)&
       - 16*MNInt(59)/(cof(109)*cof(108))*cof(80)*cof(79)&
       + 16*MNInt(60)/(cof(109)*cof(108))*cof(82)*cof(81)&
       - 16*MNInt(61)/(cof(109)*cof(83))*cof(70)*cof(3)&
       + 8*MNInt(62)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(111)&
       + 8*MNInt(63)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(111)&
       - 8*MNInt(64)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(118)&
       - 8*MNInt(65)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(118)&
       - 8*MNInt(66)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(122)&
       - 8*MNInt(67)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(122)&
       + 8*MNInt(68)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(132)&
       + 8*MNInt(69)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(132)&
       + 16*MNInt(70)/(cof(109)*cof(83))*cof(79)*cof(71)&
       - 16*MNInt(71)/(cof(109)*cof(83))*cof(95)*cof(94)&
       - 16*MNInt(72)/(cof(109)*cof(108)*cof(83))*cof(162)*cof(87)&
       + 16*MNInt(73)/(cof(109)*cof(108)*cof(83))*cof(161)*cof(74)&
       + 16*MNInt(74)/(cof(109)*cof(108)*cof(83))*cof(161)*cof(77)&
       - 16*MNInt(75)/(cof(109)*cof(108)*cof(83))*cof(162)*cof(89)&
       + 8*MNInt(76)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(116)&
       + 8*MNInt(77)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(116)&
       + 8*MNInt(78)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(114)&
       + 8*MNInt(79)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(114)&
       - 8*MNInt(80)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(138)&
       - 8*MNInt(81)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(138)&
       + 8*MNInt(82)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(133)&
       + 8*MNInt(83)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(133)&
       + 16*MNInt(84)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(115)&
       + 16*MNInt(85)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(115)&
       - 16*MNInt(86)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(117)&
       - 16*MNInt(87)/(cof(109)*cof(108)*cof(83)*cof(4)*cof(3))*cof(117)&
       + 16*MNInt(88)/(cof(109)*cof(108))*cof(87)*cof(82)&
       - 16*MNInt(89)/(cof(109)*cof(83))*cof(85)*cof(71)&
       - 16*MNInt(90)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(134)&
       - 16*MNInt(91)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(134)&
       - 16*MNInt(92)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(135)&
       - 16*MNInt(93)/(cof(109)*cof(108)*cof(83)*cof(4))*cof(135)&
       - 16*MNInt(94)/(cof(109)*cof(108))*cof(78)*cof(77)&
       + 16*MNInt(95)/(cof(109)*cof(83))*cof(73)*cof(70)&
       - 64*MNInt(96)/(cof(108)*cof(83))*cof(169)&
       - 64*MNInt(97)/(cof(108)*cof(83))*cof(169)&
       - 64*MNInt(98)/(cof(108)*cof(83))*cof(176)*cof(169)&
       - 64*MNInt(99)/(cof(108)*cof(83))*cof(176)*cof(169)&
       - 16*MNInt(100)/(cof(108)*cof(83))*cof(175)*cof(169)&
       - 16*MNInt(101)/(cof(108)*cof(83))*cof(175)*cof(169)&
       - 16*MNInt(102)/(cof(108)*cof(83))*cof(183)*cof(169)&
       - 16*MNInt(103)/(cof(108)*cof(83))*cof(184)*cof(169)&
       - 16*MNInt(104)/(cof(108))*cof(169)*cof(83)&
       - 16*MNInt(105)/(cof(108))*cof(169)*cof(83)&
       - 16*MNInt(106)/(cof(108)*cof(83))*cof(169)*cof(87)**2&
       - 16*MNInt(107)/(cof(108)*cof(83))*cof(169)*cof(74)**2&
       - 16*MNInt(108)/(cof(108)*cof(83))*cof(169)*cof(77)**2&
       - 16*MNInt(109)/(cof(108)*cof(83))*cof(169)*cof(89)**2&
       + 16*MNInt(110)/(cof(108)*cof(83))*cof(169)*cof(79)&
       + 16*MNInt(111)/(cof(108)*cof(83))*cof(169)*cof(81)&
       - 32*MNInt(112)/(cof(108))*cof(169)*cof(74)&
       + 32*MNInt(113)/(cof(108))*cof(169)*cof(89)&
       + 32*MNInt(114)/(cof(108))*cof(169)*cof(87)&
       - 32*MNInt(115)/(cof(108))*cof(169)*cof(77)&
       - 32*MNInt(116)/(cof(108)*cof(83))*cof(169)*cof(77)*cof(74)&
       - 32*MNInt(117)/(cof(108)*cof(83))*cof(169)*cof(89)*cof(87)&
       + 32*MNInt(118)/(cof(108)*cof(83))*cof(169)&
       + 32*MNInt(119)/(cof(108)*cof(83))*cof(169) )

end subroutine AmpMN