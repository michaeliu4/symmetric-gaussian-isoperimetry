# V66 optional replay

Two independent Python 3 snippets; first standard library, second SymPy required. Exact signs tested using fractions or integers. No optimization flags. This checks only scalar rational arithmetic, not geometry, the spectral gate, or analytic transfer. The second snippet can take several minutes; the displayed diagnostic numbers are floating approximations, not used for sign decisions.

```python
if not __debug__:raise RuntimeError("Use Python without -O")
from fractions import Fraction as Fr
from math import factorial,isqrt

def q0(a):
    return Fr(str(a))

def atan(n):
    return sum(Fr((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(35))
p0=16*atan(5)-4*atan(239)
p1=p0-Fr(1,10**44)
p2=p0+Fr(1,10**44)
def sq(x):
    y=isqrt((10**110*x.numerator)//x.denominator)
    return Fr(y,10**55),Fr(y+1,10**55)
c0,c1=sq(2/p2)[0],sq(2/p1)[1]
def chi(n,x,N=210):
    z=-x*x/2
    terms=[Fr(1)]
    for k in range(1,N+2):terms.append(terms[-1]*z/k)
    out=[]
    for j,c in ((N+1,c0),(N,c1)):
        t=Fr(1,2) if n==4 else c/3
        F=t*x**n*sum(v/(n+2*i) for i,v in enumerate(terms[:j+1]))
        out.append((t*sum(terms[:j+1]),F))
    return out
R=q0("2.266449363199976077080786644676")
eps=Fr(1,10**36)
for idx in [0,1]:
 r=R+Fr(idx,10**30)
 a=q0("2.012212569191499423758474634924940531")+Fr(idx,10**30)
 ar=chi(5,r,58); lo=chi(4,a-eps,58);hi=chi(4,a+eps,58)
 assert lo[1][1]<ar[0][1]<ar[1][1]<hi[0][1]
 if idx==0:assert ar[1][0]*r**4-hi[0][0]*(a+eps)**3<Fr(-44,10**34)
 else:assert ar[0][0]*r**4-lo[1][0]*(a-eps)**3>Fr(61,10**34)
for t,mass,b0,p in [("2.01317979659696893",.6011051,.523,.5377039),("2.02296882089260097",.6063551,.540,.5349136),("2.03279821404159063",.6115989,.557,.5320374)]:
 l=q0(t)-Fr(1,10**16);u=q0(t)+Fr(1,10**16)
 lo=chi(4,l,58);hi=chi(4,u,58)
 assert lo[1][1]<q0(mass)<hi[0][1]
 assert lo[1][0]*l**3<q0(p)
 assert q0(b0)-Fr(1,10**6)<l-3/l<u-3/u<q0(b0)
rlo,rhi=chi(5,R,58)
for y,line in enumerate(["353086731312203539905683619 -14714490866919423413439401 359939776754587013003761336 45058404864721976739416886","28983123853879151204781843 28482284094172275901671824 29545656079586714504015685 89093584205022763873223991","875214503792134177371489 38509671361316409943264472 892201505099235678493830 99315592607757956900093935","9722754892846276607839 39167379936506629637256438 9911463431561984719388 99986066620881437382610522","39734676999270923397 39180954859430023939129743 40505885665488569913 99999905018910013749206775","59738670721008387 39181047814435068907187031 60898136055763956 99999999778074822248242035","33040525069198 39181048031957700197403221 33681807223579 99999999999819341094070130"],2):
 aa,ww,bb,ff=map(int,line.split())
 for g,F in chi(5,Fr(y)):
  assert abs(g*10**28-bb)<1 and abs(F*10**26-ff)<1
  for sr,sf in [rlo,rhi]:
   assert abs(g/(50*sr)*10**28-aa)<1
   assert abs((F-sf)/(50*sr)*10**26-ww)<1
print("anchor and seed check PASS")
```

```python
"""Optional exact rational V66 check (Python 3.10+, SymPy).
Printed decimals via Fraction(str); tab and msg floats for diagnostics only.
Does not check geometric hypotheses or analytic estimates.
"""
if not __debug__: raise RuntimeError("Assertions required: do not use -O.")
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import factorial as fac, lcm
from fractions import Fraction
Rx, x = ring('x', QQ)

def q(v):
    a = Fraction(str(v))
    return QQ(a.numerator, a.denominator)

def check(idx, params, coef):
    n=5
    knot=idx<2
    b0,b1,M,h,tau=map(q,params[:5])
    ph=list(map(q,params[5]))
    mass,p,R=map(q,params[6:])
    zmax=q(.617635)-mass
    z=q(2.06);N=84
    c=[QQ(v,10**12) for v in coef]
    Yc=c[:14];Ec=c[14:28];v=c[28:34];k,d0,d1=c[34:]
    C=QQ(1)
    if knot:
        R=q("2.266449363199976077080786644676")
        M+=q(.000001)
        br=R-4/R
        p=R**4/50
        C=ph[0]*3/(R+2)/p
        slope=Yc[1]*3/(R+2)/p
        d0=br+slope*(b0-br);d1=br+slope*(b1-br)
        zmax=q(.017)
    tab=[1e9]*5
    count=neg=zero=0
    data=["200000000000000000000000000 0 203881791545615418660120804 60058488662867615704137504","353086731312203539905683619 -14714490866919423413439401 359939776754587013003761336 45058404864721976739416886","28983123853879151204781843 28482284094172275901671824 29545656079586714504015685 89093584205022763873223991","875214503792134177371489 38509671361316409943264472 892201505099235678493830 99315592607757956900093935","9722754892846276607839 39167379936506629637256438 9911463431561984719388 99986066620881437382610522","39734676999270923397 39180954859430023939129743 40505885665488569913 99999905018910013749206775","59738670721008387 39181047814435068907187031 60898136055763956 99999999778074822248242035","33040525069198 39181048031957700197403221 33681807223579 99999999999819341094070130"]
    T=[[fac(i)//fac(i-j)*fac(N-j) for j in range(i+1)] for i in range(N+1)]
    def bern(p):
        assert p.degree()<=N
        a,b=p.clear_denoms()
        u=[int(b.get((j,),0)) for j in range(N+1)]
        return (int(a)*fac(N),[sum(u[j]*y for j,y in enumerate(m)) for m in T])
    first=[(R,h,R,0),(R,q(2.5),R,0)] if knot else [(h,q(2.5),2,1)]
    for l,w,y,locrow in first+[(j-q(.5),min(j+q(.5),M),j,j-1) for j in range(3,9) if j-q(.5)<M]:
        a0,f0,a1,f1=map(int,data[locrow].split())
        if not knot: a0,f0=a1,f1
        r = l + (w - l) * x
        t = r * r
        D = (r + 2) / 3
        J = D ** 14

        def diff(p):
            return p.diff(x) / (w - l)

        def take(Cs):
            p = sum((a * (r - R) ** i * D ** (13 - i) for i, a in enumerate(Cs)))
            return (D * p, D * diff(p) - QQ(13, 3) * p)
        E, E1 = take(Ec)
        F = sum((a * (r - R) ** (i + 1) * D ** (5 - i) for i, a in enumerate(ph)))
        Fp = D * diff(F) - 2 * F
        Vc,Vp=take([a for val in v for a in (val,0)]+[0,0])
        a = [QQ(a0, 10 ** 28), -y * QQ(a0, 10 ** 28)]
        for j in range(2, 24):
            a.append((-y * a[-1] - a[-2]) / j)
        g = sum((v * (r - y) ** j for j, v in enumerate(a)))
        L = r ** n * g
        W = QQ(f0, 10 ** 26) - mass + sum((v * QQ(fac(n - 1), fac(jj) * fac(n - 1 - jj)) * y ** (n - 1 - jj) * (r - y) ** (i + jj + 1) / (i + jj + 1) for i, v in enumerate(a) for jj in range(n)))
        Z = [r / (h * z * z) * v for v in [(r + h) * z * z + 2 * h * z * r, -z * z - 2 * z * (r + h) - r * h, r + h + 2 * z, -1]]
        Z[1] -= 1
        dtJ, tJB = bern(t * J)
        for b, d in [(b0, d0), (b1, d1)]:
            Y, Y1 = take([Yc[0] - k * (b - b0)] + Yc[1:])
            A0 = t * E - r * t * E1
            A1 = -t * b * E
            A2 = (t - n) * E + r * E1
            for K,ell in [(QQ(0),QQ(1,3)),(QQ(1,16),QQ(7,24)),(QQ(3,16),QQ(1,4)),(QQ(1),QQ(1,4))]:
                for o in [0, zmax]:
                    c0 = t * (Y - r * Y1) + r * A0 - r * t * E - t * t * K * b * E + t * J * (L - (q(2e-5)*((r-R)**2+t) if knot else q(2e-5)))
                    c1 = -t * b * Y + r * A1 - A0 + t * t * K * E + t * J * (d * W - p - 2 * n * tau * W ** 2 + 4 * n * tau * o * C * W - k * (b1 - b0) ** 2 / 4) + 4 * n * t * tau * F * D ** 8 * (W - o)
                    c2 = (t - n) * Y + r * Y1 + r * A2 - A1 + r * E + t * b * K * E
                    c3 = -A2 - t * K * E
                    a=t*L*Vc; g1=-r*Vp*L*K
                    c0+=b*a-t*g1*b
                    c1+=(ell*(b*b-(b1-b0)**2/4)-1)*a+t*g1
                    c2+=-2*ell*b*a+g1*b + (q(2e-5)*t*J if knot else 0)
                    c3+=ell*a-g1
                    a0, a1, a2, a3 = [v - t * t * tau * Fp ** 2 * zz for v, zz in zip([c0, c1, c2, c3], Z)]
                    P0=a0+r*a1+r*r*a2+r**3*a3
                    P1=(h-r)*(a1+2*r*a2+3*t*a3)
                    P2=(h-r)**2*(a2+3*r*a3)
                    P3=(h-r)**3*a3
                    Ls = [bern(u) for u in [P0, 3 * P0 + P1, 3 * P0 + 2 * P1 + P2, P0 + P1 + P2 + P3]]
                    Dp = lcm(*(de for de, ar in Ls))
                    for i, (aa, bb, cc, dd) in enumerate(zip(*[[v0 * (Dp // de) for v0 in ar] for de, ar in Ls])):
                        U = tJB[i] * Dp
                        V = dtJ
                        assert U > 0
                        loc = (y, float(b), K, float(o), i)
                        msg = lambda: [v0 * V / U for v0 in [aa, bb, cc, dd]]
                        count += 1
                        if locrow==0 and i<2:
                            assert aa==0 and min(bb,dd)>0,(loc,msg())
                            assert cc>=0 or 4*bb*dd>cc*cc,(loc,msg())
                            tab[3]=min(tab[3],bb*V/U,dd*V/U)
                            if cc<0:tab[4]=min(tab[4],(4*bb*dd-cc*cc)*V*V/U**2)
                            zero+=1
                            continue
                        assert min(aa,dd)>0, (loc,msg())
                        tab[0] = min(tab[0], aa * V / U)
                        tab[1] = min(tab[1], dd * V / U)
                        if min(bb, cc) >= 0:
                            continue
                        disc = bb * bb * cc * cc - 4 * aa * cc ** 3 - 4 * bb ** 3 * dd + 18 * aa * bb * cc * dd - 27 * aa * aa * dd * dd
                        assert -disc>0, (loc, msg())
                        tab[2] = min(tab[2], -disc * V ** 4 / U ** 4)
                        neg += 1
    print(idx + 1, 'PASS', count, neg, zero, tab, flush=True)
for idx,(B,C) in enumerate(zip([[0.5015,0.515,7.9,1.875,0.0333,[0.7785,-0.4244,-0.1473,0.3872,-0.22865,0.04615],0,0,0],[0.515,0.523,7.75,1.83,0.0352,[0.7706,-0.39,-0.1566,0.3313,-0.174,0.0317],0,0,0],[0.523,0.54,7.65,1.82,0.0401,[0.76893,-0.36016,-0.20381,0.35756,-0.17745,0.03092],0.6011051,0.5377039,2.27],[0.54,0.557,7.45,1.81,0.04348,[0.75372,-0.36283,-0.14523,0.27968,-0.13752,0.02359],0.6063551,0.5349136,2.28],[0.557,0.577,7.2,1.81,0.04477,[0.74472,-0.36113,-0.1202,0.2413,-0.11589,0.01925],0.6115989,0.5320374,2.28]],[[0,296965373119,52196282208,-356636125200,-161020749396,143435968223,-1217956817928,2636051715170,6380298704005,-24840293710806,31706280261895,-20227287367716,6540329146394,-856038297473,3440710671,52839388361,47052654903,-165864272577,146420708301,314619801683,1329881685770,-12483208516132,30898625716503,-38682444662684,27827731130050,-11658786555684,2644335634620,-250519446396,0,15829197333,134989116894,232359911437,181536753471,0,0,0,0],[0,294048347661,50554775619,-347417301294,-188103961060,67337367752,-559337170444,2243333669483,1777502512658,-12463937012235,17717391517469,-12036253215520,4097371487675,-562117863653,3689645783,51729939483,35202921391,-119510617506,116361559447,283729032250,127046619890,-6171460688128,17597655859945,-23660124847841,17981233862923,-7915934191667,1882465687023,-186812576620,0,16350310524,128349490516,0,263278177893,513889496960,0,0,0],[-721333513,289737185564,57423568324,-338107804469,-263753223056,91066170004,-102553608143,2103345571130,-332071047583,-8605773945616,14791514696583,-10990285523087,3956931814281,-564366035677,4505602549,47139738849,22316987801,-44110054823,16950960311,276974873748,-387569037012,-4070340299806,14662852814452,-21906515711822,17802175704260,-8225607889322,2031802798594,-208221778993,12708610,7951844565,207548064830,0,0,475023399573,0,516165176607,522999000000],[200167856,284586230414,60543886124,-366054253088,-291579093955,308481974602,118627607204,690432612252,101239427333,-4896426921769,8696178838948,-6831087679574,2609337436483,-394462910598,5043127429,42664324970,22615496401,4962375631,-53819856155,-188381960565,984911403999,-4242506079962,10668122876415,-15007225189797,12296207063038,-5850440132849,1497718543421,-159205367889,0,0,221257272006,0,0,589635021504,39130797853,531255722585,539999000000],[-1839777966,284995556030,64557075947,-363392262883,-256642984846,107082758834,213577143661,1448413962776,-1472658527283,-4092122840279,9715149215082,-8447614012451,3430563541431,-542288244807,4346371271,40975834644,26766492685,-44819714242,31711826566,247558916009,-923608267089,-1188454135868,8828696201884,-16030792148675,14757332629109,-7533309728273,2027884440289,-224338559851,0,3467177287,143201744697,0,0,837513776903,66432930474,544903456481,556999000000]])):
    check(idx,B,C)
```

Trace: row number, PASS, cubic count, negative discriminant count, structural zero count, then approximate minima of A, D1, −discriminant for the tested cubics and B or D1 for special zeros (sentinel 1e9 if not tested). Last diagnostic is reserved for zeros with negative C1, which do not occur.

```
anchor and seed check PASS
1 PASS 10880 3991 64 [4.4366000879043767e-08, 1.0184344555480557e-05, 4.830044857154547e-15, 0.000142212147148109, 1000000000.0]
2 PASS 10880 4943 64 [3.476787615396341e-08, 8.634025063575443e-06, 6.78657753273667e-15, 9.760733996873116e-05, 1000000000.0]
3 PASS 9520 5032 0 [4.6811438662970724e-05, 4.6811713559496365e-05, 1.3835923798889993e-14, 1000000000.0, 1000000000.0]
4 PASS 8160 3798 0 [0.00015277265652310798, 0.00015277174081701432, 1.6339948768146042e-12, 1000000000.0, 1000000000.0]
5 PASS 8160 4662 0 [0.0002312243158771088, 0.00022594122645221067, 1.0436987828627212e-11, 1000000000.0, 1000000000.0]

```
