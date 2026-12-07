#-
* Pentagon + box (two-photon exchange) contribution to e+e- -> mu+mu- gamma,
* interfered separately with the ISR and FSR tree amplitudes.
*
* Physical momenta: e-(pa) e+(pb) -> mu-(pc) mu+(pd) gamma(pg),  pd = pa+pb-pc-pg
* Electron line  vbar(pb) ... u(pa),  muon line  ubar(pc) ... v(pd).
* P_e : real photon on the electron line (diagrams E1..E6)
* P_m : real photon on the muon line     (diagrams M1..M6)
* Loop integrals in PJFry convention: propagators (k+R_i)^2-m_i^2, R_1=0,
*   int k^mu = sum_i R_{i+1}^mu X(i), etc.  (local chord index i=1..N-1)
*
* Output: for PIECE in {EI,EF,MI,MF} (E/M = real photon from the electron/
* muon line, I/F = ISR/FSR tree)
*   sum_spins sum_pol  struct(P_x) * struct(T_y)^*
* where struct() is the Dirac structure with fermion propagators
* (p+m)/(p^2-m^2), photon propagators g/k^2 and vertices gamma^mu; all
* diagrams share the same overall phase, so the sum is the interference
* up to a real constant.  That constant is 1 in the normalisation of the
* original eemmgloop5 (checked numerically: EI+EF+MI+MF reproduces
* eemmgloop5 to ~1e-8, finite and pole parts).
*
* Regenerate eemmg5/sqampeemmg5vp.f with
*   for P in EI EF MI MF; do form -d PIECE=$P penta.frm; done
*   python3 gen_fortran.py > ../sqampeemmg5vp.f
#:WorkSpace 2G
#:MaxTermSize 1M
Off Statistics;

#ifndef `PIECE'
  #message Define PIECE = EI, EF, MI or MF
  #terminate
#endif

Symbol d;
Dimension d;
Symbols n, f, i, j, ep, me, mm, me2, mm2, ab, ac, ag, bg, cg, iDa, iDb, iDc, iDd, iQ, iS;
Vectors k, pa, pb, pc, pd, pg, r1, r2, r3, r4;
Indices al, be, nu, nup, ro;
Tensor KT;
CFunction X(symmetric), XI, FAM;
AutoDeclare Symbols tmp;

* ---------------------------------------------------------------- diagrams
* EPS = electron-line string, MUS = muon-line string, CH = chords R2..RN,
* EXT = external propagator factor, NC = number of chords

#define EPSE1 "g_(1,be)*(g_(1,pa)-g_(1,k)-g_(1,pg)+me)*g_(1,nu)*(g_(1,pa)-g_(1,k)+me)*g_(1,al)"
#define MUSE1 "g_(2,al)*(g_(2,pc)-g_(2,k)+mm)*g_(2,be)"
#define CHE1 "id r1=-pa; id r2=-pa+pg; id r3=-pa-pb+pg; id r4=-pc;"
#define EXTE1 "1"
#define NCE1  "4"

#define EPSE2 "g_(1,al)*(g_(1,pa)-g_(1,k)-g_(1,pg)+me)*g_(1,nu)*(g_(1,pa)-g_(1,k)+me)*g_(1,be)"
#define MUSE2 "g_(2,al)*(g_(2,k)-g_(2,pd)+mm)*g_(2,be)"
#define CHE2 "id r1=-pa; id r2=-pa+pg; id r3=-pa-pb+pg; id r4=-pd;"
#define EXTE2 "1"
#define NCE2  "4"

#define EPSE3 "g_(1,be)*(g_(1,pa)-g_(1,pg)-g_(1,k)+me)*g_(1,al)*(g_(1,pa)-g_(1,pg)+me)*g_(1,nu)"
#define MUSE3 "g_(2,al)*(g_(2,pc)-g_(2,k)+mm)*g_(2,be)"
#define CHE3 "id r1=-pa+pg; id r2=-pa-pb+pg; id r3=-pc; id r4=0;"
#define EXTE3 "(-1/2*iDa)"
#define NCE3  "3"

#define EPSE4 "g_(1,al)*(g_(1,pa)-g_(1,pg)-g_(1,k)+me)*g_(1,be)*(g_(1,pa)-g_(1,pg)+me)*g_(1,nu)"
#define MUSE4 "g_(2,al)*(g_(2,k)-g_(2,pd)+mm)*g_(2,be)"
#define CHE4 "id r1=-pa+pg; id r2=-pa-pb+pg; id r3=-pd; id r4=0;"
#define EXTE4 "(-1/2*iDa)"
#define NCE4  "3"

#define EPSE5 "g_(1,nu)*(g_(1,pg)-g_(1,pb)+me)*g_(1,be)*(g_(1,pa)-g_(1,k)+me)*g_(1,al)"
#define MUSE5 "g_(2,al)*(g_(2,pc)-g_(2,k)+mm)*g_(2,be)"
#define CHE5 "id r1=-pa; id r2=-pa-pb+pg; id r3=-pc; id r4=0;"
#define EXTE5 "(-1/2*iDb)"
#define NCE5  "3"

#define EPSE6 "g_(1,nu)*(g_(1,pg)-g_(1,pb)+me)*g_(1,al)*(g_(1,pa)-g_(1,k)+me)*g_(1,be)"
#define MUSE6 "g_(2,al)*(g_(2,k)-g_(2,pd)+mm)*g_(2,be)"
#define CHE6 "id r1=-pa; id r2=-pa-pb+pg; id r3=-pd; id r4=0;"
#define EXTE6 "(-1/2*iDb)"
#define NCE6  "3"

* muon-line emission: electron line fixed as vbar(pb) g^be S(pa-k) g^al u(pa)
#define EPSM "g_(1,be)*(g_(1,pa)-g_(1,k)+me)*g_(1,al)"

#define EPSM1 "`EPSM'"
#define MUSM1 "g_(2,be)*(g_(2,k)-g_(2,pd)-g_(2,pg)+mm)*g_(2,nu)*(g_(2,k)-g_(2,pd)+mm)*g_(2,al)"
#define CHM1 "id r1=-pa; id r2=-pa-pb; id r3=-pd-pg; id r4=-pd;"
#define EXTM1 "1"
#define NCM1  "4"

#define EPSM2 "`EPSM'"
#define MUSM2 "g_(2,al)*(g_(2,pc)-g_(2,k)+mm)*g_(2,nu)*(g_(2,pc)+g_(2,pg)-g_(2,k)+mm)*g_(2,be)"
#define CHM2 "id r1=-pa; id r2=-pa-pb; id r3=-pc-pg; id r4=-pc;"
#define EXTM2 "1"
#define NCM2  "4"

#define EPSM3 "`EPSM'"
#define MUSM3 "g_(2,be)*(g_(2,k)-g_(2,pd)-g_(2,pg)+mm)*g_(2,al)*(-g_(2,pd)-g_(2,pg)+mm)*g_(2,nu)"
#define CHM3 "id r1=-pa; id r2=-pa-pb; id r3=-pd-pg; id r4=0;"
#define EXTM3 "(1/2*iDd)"
#define NCM3  "3"

#define EPSM4 "`EPSM'"
#define MUSM4 "g_(2,al)*(g_(2,pc)-g_(2,k)+mm)*g_(2,be)*(-g_(2,pd)-g_(2,pg)+mm)*g_(2,nu)"
#define CHM4 "id r1=-pa; id r2=-pa-pb; id r3=-pc; id r4=0;"
#define EXTM4 "(1/2*iDd)"
#define NCM4  "3"

#define EPSM5 "`EPSM'"
#define MUSM5 "g_(2,nu)*(g_(2,pc)+g_(2,pg)+mm)*g_(2,be)*(g_(2,k)-g_(2,pd)+mm)*g_(2,al)"
#define CHM5 "id r1=-pa; id r2=-pa-pb; id r3=-pd; id r4=0;"
#define EXTM5 "(1/2*iDc)"
#define NCM5  "3"

#define EPSM6 "`EPSM'"
#define MUSM6 "g_(2,nu)*(g_(2,pc)+g_(2,pg)+mm)*g_(2,al)*(g_(2,pc)+g_(2,pg)-g_(2,k)+mm)*g_(2,be)"
#define CHM6 "id r1=-pa; id r2=-pa-pb; id r3=-pc-pg; id r4=0;"
#define EXTM6 "(1/2*iDc)"
#define NCM6  "3"

* family numbers for the Fortran side
#define FAME1 "1"
#define FAME2 "2"
#define FAME3 "3"
#define FAME4 "4"
#define FAME5 "5"
#define FAME6 "6"
#define FAMM1 "7"
#define FAMM2 "8"
#define FAMM3 "9"
#define FAMM4 "10"
#define FAMM5 "11"
#define FAMM6 "12"

* ---------------------------------------------------------------- trees (conjugated)
* ISR: vbar(pb)[g^ro S(pa-pg) g^nu + g^nu S(pg-pb) g^ro]u(pa) * 1/Q^2 * ubar(pc) g_ro v(pd)
#define EBARI "(g_(1,nup)*(g_(1,pa)-g_(1,pg)+me)*g_(1,ro)*(-1/2*iDa)+g_(1,ro)*(g_(1,pg)-g_(1,pb)+me)*g_(1,nup)*(-1/2*iDb))"
#define MBARI "g_(2,ro)"
#define SCALI "iQ"
* FSR: vbar(pb) g^ro u(pa) * 1/s * ubar(pc)[g^nu S(pc+pg) g_ro + g_ro S(-pd-pg) g^nu]v(pd)
#define EBARF "g_(1,ro)"
#define MBARF "(g_(2,ro)*(g_(2,pc)+g_(2,pg)+mm)*g_(2,nup)*(1/2*iDc)+g_(2,nup)*(-g_(2,pd)-g_(2,pg)+mm)*g_(2,ro)*(1/2*iDd))"
#define SCALF "iS"

#if ( ( `PIECE' == EI ) || ( `PIECE' == EF ) )
  #define LINE "E"
#else
  #define LINE "M"
#endif
#if ( ( `PIECE' == EI ) || ( `PIECE' == MI ) )
  #define TREE "I"
#else
  #define TREE "F"
#endif

#do DIA = 1,6
#define DD "`LINE'`DIA'"
Local R`DIA' = FAM(`FAM`DD'')*`EXT`DD''*`SCAL`TREE''*(-d_(nu,nup))
   * `EPS`DD''*(g_(1,pa)+me)*`EBAR`TREE''*(g_(1,pb)-me)
   * `MUS`DD''*(g_(2,pd)-mm)*`MBAR`TREE''*(g_(2,pc)+mm);
#enddo

id pd = pa+pb-pc-pg;
.sort
Tracen,1;
Tracen,2;
.sort

* ---------------------------------------------------------------- tensor reduction
totensor k,KT;
id KT = 1;
id KT(al?) = r1(al)*X(1)+r2(al)*X(2)+r3(al)*X(3)+r4(al)*X(4);
id KT(al?,be?) = d_(al,be)*X(0,0)
   #do i = 1,4
     #do j = 1,4
       + r`i'(al)*r`j'(be)*X(`i',`j')
     #enddo
   #enddo
   ;
id KT(al?,be?,ro?) =
   #do i = 1,4
       + (d_(al,be)*r`i'(ro)+d_(al,ro)*r`i'(be)+d_(be,ro)*r`i'(al))*X(0,0,`i')
     #do j = 1,4
       #do l = 1,4
         + r`i'(al)*r`j'(be)*r`l'(ro)*X(`i',`j',`l')
       #enddo
     #enddo
   #enddo
   ;
if ( count(KT,1) );
  exit "rank > 3 tensor left";
endif;
.sort

* chords of each diagram
#do DIA = 1,6
Skip;
NSkip R`DIA';
`CH`LINE'`DIA''
.sort
#enddo

id pd = pa+pb-pc-pg;
.sort
id pa.pa = me^2;
id pb.pb = me^2;
id pc.pc = mm^2;
id pg.pg = 0;
id pa.pb = ab;
id pa.pc = ac;
id pa.pg = ag;
id pb.pg = bg;
id pc.pg = cg;
id pb.pc = me^2+ab-ac-ag-bg+cg;
* Scheme of the original eemmg5 library: the coefficients of the tensor
* integrals are taken at d=4 (no eps*pole rational terms).  Keeping
* d=4-2*ep here gives the CDR result instead.
id d = 4;
.sort
id ep^n?{>2} = 0;
if ( count(X,1) == 0 ) Multiply X;
id FAM(f?)*X = XI(f,0,5,5,5);
id FAM(f?)*X(i?) = XI(f,0,i,5,5);
id FAM(f?)*X(i?,j?) = XI(f,0,i,j,5);
id FAM(f?)*X(i?,j?,n?) = XI(f,0,i,j,n);
id ep^n?*XI(f?,0,?a) = XI(f,n,?a);
.sort
Drop;
Local RES`PIECE' = R1+R2+R3+R4+R5+R6;
Bracket XI;
.sort
#write <res`PIECE'.frmres> "%E", RES`PIECE'
Format DoubleFortran;
Format O1,stats=on;
ExtraSymbols,array,w;
.sort
#optimize RES`PIECE'
#write <res`PIECE'.f> "      nw = `optimmaxvar_'"
#write <res`PIECE'.f> "%O"
#write <res`PIECE'.f> "      res = %e", RES`PIECE'
.end
