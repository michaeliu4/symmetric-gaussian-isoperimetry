# V63 optional exact replay

Two self-contained Python 3.10+ blocks. The first uses standard-library rational arithmetic on the Taylor enclosures for all seeds, both mass anchors and the lower pressure gate (using the knot lower bound from V61 by monotonicity, not reproving the knot). The second uses SymPy for the seven Bernstein sign tests, asserting the quoted rational lower bounds by integer comparison. Run without -O in either case. Neither block substitutes for the geometric arguments or independently proves the R-series inputs.

```python
if not __debug__: raise RuntimeError("Assertions required.")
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
def chi(n,x,N=240):
    z=-x*x/2
    terms=[Fr(1)]
    for k in range(1,N+2):
        terms.append(terms[-1]*z/k)
    out=[]
    for j,c in ((N+1,c0),(N,c1)):
        rho=c*x**(n-1)*sum(terms[:j+1])/(n-2)
        F=c*x**n*sum(t/(n+2*i) for i,t in enumerate(terms[:j+1]))/(n-2)
        out.append((rho,F))
    return out
seeds=["3599397767545870130038 4505840486472197674","295456560795867145040 8909358420502276387","8922015050992356785 9931559260775795690","99114634315619847 9998606662088143738","405058856654886 9999990501891001375","608981360558 9999999977807482225","336818072 9999999999981934109","68532 9999999999999994817","5 9999999999999999999"]
for y,pair in enumerate(seeds,2):
    x=Fr(y)
    a0,F0=map(int,pair.split())
    for rho,F in chi(5,x):
        assert abs(rho*10**23/x**4-a0)<1
        assert abs(F*10**19-F0)<1
for a,p,d,lo,hi in [('.6176348','.5286163','.60627','1.74947728','1.74947730'),('.622','.52593986','.61994','1.757755971','1.757755973')]:
    a,p,d,lo,hi=map(q0,[a,p,d,lo,hi])
    pl,fl=chi(3,lo,70)[1]
    ph,fh=chi(3,hi,70)[0]
    assert fl<a<fh and pl<p and lo-2/lo>d
    if a==q0('.622'):assert hi-2/hi<q0('.620')
    else:assert ph/(1-a)>q0('1.38248')
b=q0('.5567')
lo,hi=[(b+t)/2 for t in sq(b*b+16)]
pl=chi(5,lo,70)[1][0]
fh=chi(5,hi,70)[1][1]
assert pl/(1-fh)<q0('1.38246')
print("seeds, two anchors, and lower hazard PASS")
```

```python
"""Optional V63 §3 exact rational check (Python 3.10+, SymPy).
Printed decimals via Fraction(str); tab and msg floats for diagnostics only.
Does not by itself check analytic bounds or applications of R91a.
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
    b0, b1, M, gam = map(q, params)
    h = q(1.65)
    R = q(2.3)
    z = q(2.05)
    N = 68
    gam /= q(0.15)
    p, mass, zmax = map(q, [0.52593986, 0.622, 0.006] if idx == 3 else [0.5286163, 0.6176348, 0.010366])
    tau = q([0.052, 0.052, 0.052, 0.055, 0, 0, 0.055][idx])
    C = [QQ(v, 10 ** 11) for v in coef]
    Yc = C[:14]
    Ec = C[14:28]
    k, d0, d1 = C[28:31]
    sg = C[31] if gam else 0
    ph = list(map(q, [0.735, -0.39, -0.073, 0.22, -0.116, 0.021] if idx < 4 else [0.69, -0.373, -0.035, 0.16, -0.08, 0.013]))
    T = [[fac(i) // fac(i - j) * fac(N - j) for j in range(i + 1)] for i in range(N + 1)]

    def bern(p):
        assert p.degree() <= N
        a, b = p.clear_denoms()
        u = [int(b.get((j,), 0)) for j in range(N + 1)]
        return (int(a) * fac(N), [sum((u[j] * y for j, y in enumerate(m))) for m in T])
    floors = [(161, 161, 36740), (366, 966, 2733), (1600, 4320, 435900), (3200, 3200, 2223000), (96240, 96240, 10750000000000), (12830, 12830, 1050000000), (4260, 4260, 8873000)][idx]
    tab = [1000000000.0] * 3
    count = 0
    neg = 0
    for y, line in enumerate(['3599397767545870130038 4505840486472197674', '295456560795867145040 8909358420502276387', '8922015050992356785 9931559260775795690', '99114634315619847 9998606662088143738', '405058856654886 9999990501891001375', '608981360558 9999999977807482225', '336818072 9999999999981934109', '68532 9999999999999994817', '5 9999999999999999999'], 2):
        l = max(h, y - QQ(1, 2))
        w = min(M, y + QQ(1, 2))
        if l >= w:
            continue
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
        a0, f0 = map(int, line.split())
        a = [QQ(a0, 10 ** 23), -y * QQ(a0, 10 ** 23)]
        for j in range(2, 20):
            a.append((-y * a[-1] - a[-2]) / j)
        g = sum((v * (r - y) ** j for j, v in enumerate(a)))
        L = t * t * r * g
        W = QQ(f0, 10 ** 19) - mass + sum((v * QQ(fac(4), fac(jj) * fac(4 - jj)) * y ** (4 - jj) * (r - y) ** (i + jj + 1) / (i + jj + 1) for i, v in enumerate(a) for jj in range(5)))
        Z = [r / (h * z * z) * v for v in [(r + h) * z * z + 2 * h * z * r, -z * z - 2 * z * (r + h) - r * h, r + h + 2 * z, -1]]
        Z[1] -= 1
        dtJ, tJB = bern(t * J)
        for b, d in [(b0, d0), (b1, d1)]:
            Y, Y1 = take([Yc[0] - k * (b - b0)] + Yc[1:])
            A0 = t * E - r * t * E1
            A1 = -t * b * E
            A2 = (t - 5) * E + r * E1
            for K in [0, QQ(1, 8), 1] if gam else [0, 1]:
                ell = QQ(1, 3) if K == 0 else QQ(1, 4)
                for o in [0, zmax] if tau else [0]:
                    c0 = t * (Y - r * Y1) + r * A0 - r * t * E - t * t * K * b * E + t * J * (L - q(2e-05))
                    c1 = -t * b * Y + r * A1 - A0 + t * t * K * E + t * J * (d * W - p - 10 * tau * W ** 2 + 20 * tau * o * W - k * (b1 - b0) ** 2 / 4) + 20 * t * tau * F * D ** 8 * (W - o)
                    c2 = (t - 5) * Y + r * Y1 + r * A2 - A1 + r * E + t * b * K * E
                    c3 = -A2 - t * K * E
                    c0 += sg * L * t * J * (q(0.157) - z * z + gam * (ell * (b * b - (b1 - b0) ** 2 / 4) - q(0.5)))
                    c1 += sg * L * t * J * (2 * z - 2 * gam * b * ell)
                    c2 += sg * L * t * J * (gam * ell - 1)
                    a0, a1, a2, a3 = [v - t * t * tau * Fp ** 2 * zz for v, zz in zip([c0, c1, c2, c3], Z)]
                    P0 = a0 + h * a1 + h ** 2 * a2 + h ** 3 * a3
                    P1 = (r - h) * (a1 + 2 * h * a2 + 3 * h ** 2 * a3)
                    P2 = (r - h) ** 2 * (a2 + 3 * h * a3)
                    P3 = (r - h) ** 3 * a3
                    Ls = [bern(u) for u in [P0, 3 * P0 + P1, 3 * P0 + 2 * P1 + P2, P0 + P1 + P2 + P3]]
                    Dp = lcm(*(de for de, ar in Ls))
                    for i, (aa, bb, cc, dd) in enumerate(zip(*[[v0 * (Dp // de) for v0 in ar] for de, ar in Ls])):
                        U = tJB[i] * Dp
                        V = dtJ
                        assert U > 0
                        loc = (y, float(b), K, float(o), i)
                        msg = lambda: [v0 * V / U for v0 in [aa, bb, cc, dd]]
                        count += 1
                        assert aa * V * 10 ** 7 > U * floors[0] and dd * V * 10 ** 7 > U * floors[1], (loc, msg())
                        tab[0] = min(tab[0], aa * V / U)
                        tab[1] = min(tab[1], dd * V / U)
                        if min(bb, cc) >= 0:
                            continue
                        disc = bb * bb * cc * cc - 4 * aa * cc ** 3 - 4 * bb ** 3 * dd + 18 * aa * bb * cc * dd - 27 * aa * aa * dd * dd
                        assert -disc * V ** 4 * 10 ** 17 > U ** 4 * floors[2], (loc, msg())
                        tab[2] = min(tab[2], -disc * V ** 4 / U ** 4)
                        neg += 1
    print(['A', 'B', 'C', 'D', 'A+', 'B+', 'C+'][idx], 'PASS', count, neg, flush=True)
for idx, (B, C) in enumerate(zip([[0.5567, 0.58, 8.3, 0], [0.58, 0.605, 7.9, 0], [0.605, 0.62, 7.6, 0], [0.62, 0.639, 7.8, 0], [0.5567, 0.58, 9.7, 0.105], [0.58, 0.605, 9.7, 0.109], [0.605, 0.62, 8.4, 0.113]], [[-179778122, 27274254129, 8900849966, -36777862561, -24191300473, 12452907107, 25776140992, 99589248195, -148017373323, -131210931351, 402206722548, -334827351499, 124829777575, -17916739403, 438646348, 2718885145, 2498031449, -4123275657, 5606591052, 8256861719, -69484572860, 28704873641, 272518790543, -572202702644, 526108775024, -257721205523, 65586127996, -6825051040, 7587029876, 57027733531, 58462555332], [-414983984, 27453256787, 9143899463, -37520251152, -27814307096, 25158444645, 51396925366, -7870151632, -101992377746, 61149683864, 87962740892, -130101080964, 62079177713, -10478496525, 349598053, 2420033272, 3333005833, -3434089422, 2873878244, -6242569595, -45917920643, 111412136869, -1246273890, -238798358488, 317243563094, -189016879480, 55313122725, -6455046783, 9733944645, 58688791910, 60420961301], [-494185597, 27670697709, 9233067345, -37935222446, -27780468572, 27504490881, 54502702144, -13210463377, -117965985588, 82102052203, 105697083588, -171699107085, 86128274914, -15115050331, 266089342, 2163901543, 3838455946, -3162790153, -1276538103, -2365774185, -42855348752, 103786076282, 20151777750, -290463079594, 380044757601, -227996129583, 67295523913, -7901095169, 3268548668, 59912315800, 60627000000], [-670790218, 27031650456, 10191291150, -36800650786, -29081080741, 20926019740, 57951162847, 11290983326, -143001549379, 56752596462, 159527946637, -203212945635, 92832048956, -15310936049, 270446703, 2013051098, 3034987940, -3102229834, 4079489778, -3373181342, -62687578451, 120865387687, 45502291198, -340759952277, 411240621645, -234811977803, 66798670261, -7616326107, 3686325127, 61085055963, 61994000000], [16696396106, 40395482266, -11041013412, -44416499599, -33606129792, 21608563701, 101921229737, 25550091087, -196029496554, -84223936160, 462042586558, -411933049541, 153728115966, -21429096831, 1706323021, 5215210219, 2597132352, -7995323115, 51624126583, -103813883725, 23356718029, -10965533005, 384012538906, -786901328049, 707742234695, -334470510799, 81360164026, -8050346871, 0, 0, 14591370, 5827621513], [17187784558, 40569339405, -10587981517, -36515639002, -41212734060, -38429708428, 175017466927, 173166210757, -468289813395, -100197444746, 774101263785, -676826352656, 245879904213, -33419213640, 1461245913, 5339646732, 1791251684, -20164066055, 89500476855, -68739155249, -202745581891, 177371582992, 619212184772, -1359636524073, 1189062671373, -543201033539, 128104337244, -12333933620, 0, 0, 45413133, 6553416333], [-308674288, 29066790801, 10585550184, -40464172817, -34369742814, 29897114830, 77225836705, -20804769977, -145671311567, 82781671738, 139439665389, -189740196408, 85295812590, -13586851197, 211593911, 1567285600, 2515117882, 1186512179, 8896846823, -36671627332, -23549802217, 122811373058, -6081663105, -262123092461, 336576323766, -190767800186, 52736055346, -5785980722, 13264726496, 59472649785, 60627000000, 635251917]])):
    check(idx, B, C)
```

Replay output (row, status, cubic rows, discriminants needed):

```
seeds, two anchors, and lower hazard PASS
A PASS 3864 2104
B PASS 3864 2274
C PASS 3864 2315
D PASS 3864 2274
A+ PASS 3726 1656
B+ PASS 3726 1783
C+ PASS 5796 2861
```
