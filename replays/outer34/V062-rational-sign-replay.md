# V62 §2 optional replay

Copy this Python block and run without optimization. The printed PASS checks all strict rational inequalities in the sign table by integer comparison, giving total cubic rows and number of rows needing the discriminant test. This is a replay aid, not a check of the geometric argument or the analytic estimates.

```python
"""Optional exact integer replay of V62's sign table (Python 3.10+, SymPy).
Decimal input quotes via Fraction(str); tab/msg floats diagnostic only.
Does not check analytic estimates or hypotheses.
"""
if not __debug__: raise RuntimeError("Assertions required: run without -O.")
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import factorial as fac, lcm
from fractions import Fraction
Rx, x = ring('x', QQ)

def q(v):
    a = Fraction(str(v))
    return QQ(a.numerator, a.denominator)

def check(params, coef):
    b0, b1, M = map(q, params)
    h = q(1.65)
    R = q(2.32)
    p = q(0.522163786)
    mass = q(0.628)
    z = q(2.35)
    tau = q(0.055)
    N = 68
    C = [QQ(v, 10 ** 11) for v in coef]
    Yc = C[:14]
    Ec = C[14:28]
    k, d0, d1 = C[28:]
    ph = list(map(q, [0.71, -0.385, -0.045, 0.175, -0.09, 0.015]))
    T = [[fac(i) // fac(i - j) * fac(N - j) for j in range(i + 1)] for i in range(N + 1)]

    def bern(p):
        assert p.degree() <= N
        a, b = p.clear_denoms()
        u = [int(b.get((j,), 0)) for j in range(N + 1)]
        return (int(a) * fac(N), [sum((u[j] * y for j, y in enumerate(m))) for m in T])
    floors = [2810, 2810, 319700] if M > 8 else [383, 1010, 1127]
    tab = [1000000000.0] * 3
    count = 0
    neg = 0
    for y, line in enumerate(['3599397767545870130038 4505840486472197674', '295456560795867145040 8909358420502276387', '8922015050992356785 9931559260775795690', '99114634315619847 9998606662088143738', '405058856654886 9999990501891001375', '608981360558 9999999977807482225', '336818072 9999999999981934109', '68532 9999999999999994817'], 2):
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
            for K in [0, 1]:
                for o in [0, q(0.01)]:
                    c0 = t * (Y - r * Y1) + r * A0 - r * t * E - t * t * K * b * E + t * J * (L - q(2e-05))
                    c1 = -t * b * Y + r * A1 - A0 + t * t * K * E + t * J * (d * W - p - 10 * tau * W ** 2 + 20 * tau * o * W - k * (b1 - b0) ** 2 / 4) + 20 * t * tau * F * D ** 8 * (W - o)
                    c2 = (t - 5) * Y + r * Y1 + r * A2 - A1 + r * E + t * b * K * E
                    c3 = -A2 - t * K * E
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
                        assert -disc * V ** 4 * 10 ** 16 > U ** 4 * floors[2], (loc, msg())
                        tab[2] = min(tab[2], -disc * V ** 4 / U ** 4)
                        neg += 1
    print(params, 'PASS', count, neg, flush=True)
for B, C in zip([[0.589, 0.62, 8.6], [0.62, 0.671, 8]], [[338265844, 27141046718, 7653386434, -38191998929, -22771747856, 13869023623, 36679784708, 78679587909, -156340393631, -71477346519, 322897630447, -281520520560, 106175938593, -15232825296, 538096337, 2478620671, 2584840284, -3856973998, 5406472077, 9168096319, -82641443011, 78141777800, 175757029652, -457219053815, 440873685028, -219484350556, 56146673939, -5846545300, 2754827311, 59030411591, 60265099848], [164191092, 27619955229, 7972756129, -38940689516, -22374235653, 25927335155, 36827146955, -1500580877, -77357878858, 37362662848, 77833677425, -107170893528, 51079636995, -8723428278, 293058167, 2134439718, 3246564440, -3661018484, -376972669, 2537930311, -35030749708, 66028699320, 23510662116, -193463222665, 241707438703, -141840070147, 41254510758, -4787957681, 7599054905, 60786749469, 63875000000]]):
    check(B, C)
```

Output:
```
[0.589, 0.62, 8.6] PASS 4416 2429
[0.62, 0.671, 8] PASS 3864 2252
```
