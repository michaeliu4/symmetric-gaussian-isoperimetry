# V57 optional rational reconstruction of the coefficient trace

Python 3 and SymPy; run the following block without optimization flags. It checks the scalar signs only, not the geometric proof or aperture inputs. All assertions use exact integers or rationals; the printed minima are rounded for readability. Decimal inputs are converted by their displayed decimal strings.

```python
"""V57 optional rational replay. Requires Python 3 and SymPy. Do not run with -O.
Asserts every polynomial bound in the displayed trace using exact arithmetic.
Printed minima are rounded for readability only. This does not check geometric
inputs or the separately proved Taylor remainder.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import factorial as fac, lcm
from fractions import Fraction
R, x = ring('x', QQ)

def q(v):
    a = Fraction(str(v))
    return QQ(a.numerator, a.denominator)

def check(B, C, bounds, n=12, N=44, den=10 ** 10, c=QQ(1, 10000), c0=QQ(9, 10 ** 6)):
    b0, b1, h, M = map(q, B)
    r0 = q('1.44157')
    F0 = q('.353786367')
    C = [QQ(a, den) for a in C]
    k, lam = C[-2:]
    assert k >= 0 and lam <= b0 and (b1 - lam < r0 - 1 / r0)
    E = list(map(q, [1.375, 1.5, 2, 2.5, 3, 3.5, 4.5, 5.5, 6.5, 7.5]))
    Y = list(map(q, [1.5, 2, 2, 3, 3, 4, 5, 6, 7]))
    D0 = [3246524673583497, 1353352832366127, 1353352832366127, 111089965382423, 111089965382423, 3354626279025, 37266531721, 152299797, 228973]
    T = [[fac(i) // fac(i - j) * fac(N - j) for j in range(i + 1)] for i in range(N + 1)]


    # Normalized Bernstein coefficients, with a shared integer denominator.
    def bern(p):
        assert p.degree() <= N
        a, b = p.clear_denoms()
        u = [int(b.get((j,), 0)) for j in range(N + 1)]
        return (a * fac(N), [sum((u[j] * y for j, y in enumerate(m))) for m in T])
    tab = [1000.0] * 5
    neg = 0
    count = 0
    for ll, rr, y, d0 in zip(E, E[1:], Y, D0):
        l = max(ll, h)
        w = min(rr, M)
        if l >= w:
            continue
        r = l + (w - l) * x
        t = r * r
        D = (r + 2) / 3
        J = D ** (n + 1)

        def diff(p):
            return p.diff(x) / (w - l)


        # Clear the powers of D in J times f, f-prime and f-double-prime.
        def take(C):
            m = len(C) - 1
            P0 = sum((a * (r - q(2.5)) ** i * D ** (m - i) for i, a in enumerate(C)))
            P1 = D * diff(P0) - QQ(m, 3) * P0
            P2 = D * diff(P1) - QQ(m + 1, 3) * P1
            return (P0 * D ** (n + 1 - m), P1 * D ** (n - m), P2 * D ** (n - 1 - m) if n - 1 >= m else None)
        Y0, Y1, _ = take(C[:n + 1])
        e, e1, _ = take(C[n + 1:2 * n + 2])
        v, v1, v2 = take(C[2 * n + 2:-2])
        dJ, JB = bern(J)
        for i, p in enumerate([e, v]):
            dp, pB = bern(p)
            assert all((aa * dJ > c0 * bb * dp for aa, bb in zip(pB, JB))), ('ev', l, w, i)
            tab[i] = min(tab[i], min((aa * dJ / (bb * dp) for aa, bb in zip(pB, JB))))
        dtJ, tJB = bern(t * J)
        cc = [QQ(d0, 10 ** 16), -y * QQ(d0, 10 ** 16)]
        for j in range(2, 18):
            cc.append((-y * cc[-1] - cc[-2]) / j)
        G = sum((a * (r - y) ** j for j, a in enumerate(cc)))
        for sign in [-1, 1]:
            g = G + QQ(sign, 10 ** 12)
            L = t * t * g / 2
            for b in [b0, b1]:
                d = b - lam
                Z = (r0 - d) * F0 + d * (1 + t / 2) * g
                z = Y0 - k * (b - b0) * J
                T0 = t * (e - r * e1)
                T1 = -b * t * e
                T2 = (t - 4) * e + r * e1
                for K in [QQ(0), QQ(1, 6)]:
                    a = QQ(1, 2) - K
                    # Cubic in u after scaling by t * J and deducting the strict margin.
                    c0p = t * J * (L - c) + t * (z - r * Y1) + 2 * T0 - b * t * t * K * e + b * t * L * v
                    c1 = -t * J * Z - b * t * z + 2 * T1 - T0 + t * t * K * e + t * L * (a * b * b - 1) * v + (2 - t) * r * L * v1 + t * L * v2 - t * (k * J + a * L * v) * (b1 - b0) ** 2 / 4
                    c2 = (t - 4) * z + r * Y1 + 2 * T2 - T1 + t * K * b * e + b * (r * L * v1 - 2 * t * L * a * v)
                    c3 = -T2 - t * K * e + L * (t * a * v - v2) + r ** 3 * g * v1 / 2
                    # Change u to h + (r - h) z before taking Bernstein coefficients in r.
                    P0 = c0p + h * c1 + h * h * c2 + h ** 3 * c3
                    P1 = (r - h) * (c1 + 2 * h * c2 + 3 * h * h * c3)
                    P2 = (r - h) ** 2 * (c2 + 3 * h * c3)
                    P3 = (r - h) ** 3 * c3
                    # Homogenize p(z) by w = z/(1-z).
                    Ls = [bern(p) for p in [P0, 3 * P0 + P1, 3 * P0 + 2 * P1 + P2, P0 + P1 + P2 + P3]]
                    Dp = lcm(*(de for de, ar in Ls))
                    for i, (a1, b2, c2p, d2) in enumerate(zip(*[[v0 * (Dp // de) for v0 in ar] for de, ar in Ls])):
                        assert a1 * dtJ > bounds[0] * tJB[i] * Dp and d2 * dtJ > bounds[1] * tJB[i] * Dp, (l, w, b, K, i, a1 * dtJ / (tJB[i] * Dp), d2 * dtJ / (tJB[i] * Dp))
                        tab[2] = min(tab[2], a1 * dtJ / (tJB[i] * Dp))
                        tab[3] = min(tab[3], d2 * dtJ / (tJB[i] * Dp))
                        count += 1
                        if min(b2, c2p) >= 0:
                            continue
                        disc = b2 * b2 * c2p * c2p - 4 * a1 * c2p ** 3 - 4 * b2 ** 3 * d2 + 18 * a1 * b2 * c2p * d2 - 27 * a1 * a1 * d2 * d2
                        assert -disc * dtJ ** 4 > bounds[2] * (tJB[i] * Dp) ** 4, (l, w, b, K, i, [v0 * dtJ / (tJB[i] * Dp) for v0 in [a1, b2, c2p, d2]])
                        tab[4] = min(tab[4], -disc * dtJ ** 4 / (tJB[i] * Dp) ** 4)
                        neg += 1
    print(B, tab, count, neg)

if not __debug__:
    raise RuntimeError("Use normal Python without optimization flags.")
strips = [[0.6665,0.71,1.6,7.4],[0.71,0.73,1.5,6.2],[0.73,0.745,1.425,5.85],[0.745,0.774,1.38,5.5]]
rows = [
    [1424629466, 3423184587, -3625070285, -1896264696, 2105871871, -2814511923, 6824913732, 998813194, -9821129296, 3134754242, 4733183761, -3558735894, 699836202,
     84998931, 389878214, -120410252, -1881127764, 1358972526, 5990786426, -5496056494, -8341277074, 10197668613, 2020344066, -6488659692, 2742329196, -334181501,
     116008361, 799177393, 1699180344, 1343331181, 1473759964, 1567197367, 1344330524, 512266988],
    [1207829397, 3699771013, -2711533397, -2687268839, -2059829777, -354279117, 12824686957, -2981523626, -12800413771, 5422055894, 4252046334, -2712682488, 265306586,
     57805117, 248795272, -164862165, -857961181, 2215861402, 1292345404, -8191323209, 1486556968, 10647048852, -6007158235, -3392133552, 3301430729, -630349069,
     70623956, 623976679, 1801175496, 2316552722, 3061128105, 2274866676, 1529962891, 307722104],
    [1163938777, 3724089030, -2931338571, -3003173943, -1277628916, 1199040352, 9669628227, -3241774768, -9825755393, 4121653134, 3521071222, -1870480128, 15859854,
     53005356, 249564731, -56535039, -818488162, 1488664449, 1069761760, -6098676901, 860806390, 8183994337, -3567590372, -3264390271, 2033072958, -129344793,
     58336514, 571836617, 1780323047, 2162009620, 2585794679, 1700433259, 1491005866, 371526902],
    [1056623728, 3779571870, -3040711658, -3426583216, -469412967, 2386975322, 6962297830, -3348222734, -7281950640, 2987246130, 2813081396, -1027600653, -255430529,
     42427512, 229546496, 77325364, -691376231, 636198199, 528494957, -3880105201, 1244292423, 5669404467, -2587955898, -2598725502, 1064451343, 271959928,
     40368239, 474562261, 1720870579, 2031818002, 2162595040, 1253802070, 1379022067, 261191317],
]
bounds = [
    [".0000862",".0000859","3.40e-11"],
    [".0002304",".0002304","4.27e-10"],
    [".0000418",".0000418","1.34e-10"],
    [".0001663",".0001663","1.88e-9"],
]
for strip, row, lower in zip(strips, rows, bounds):
    check(strip, row, list(map(q, lower)))
```

Output: strip, minima for eta, v, A, E, negative discriminant where used, number of cubic rows, number needing the discriminant.

```text
[0.6665, 0.71, 1.6, 7.4] [9.999230200138176e-06, 9.99999482421875e-06, 8.624877195278822e-05, 8.592876243779373e-05, 3.4018500691468704e-11] 2880 2350
[0.71, 0.73, 1.5, 6.2] [1.0000023393073834e-05, 1.0000010483727018e-05, 0.0002304100243271975, 0.0002304100243271975, 4.2758211343753394e-10] 2520 2432
[0.73, 0.745, 1.425, 5.85] [1.000001623355918e-05, 1.0000006578883227e-05, 4.18422318220942e-05, 4.184186035824815e-05, 1.348116702331691e-10] 2880 2480
[0.745, 0.774, 1.38, 5.5] [9.999954642624813e-06, 1.0000027088739081e-05, 0.00016633005732309152, 0.00016633005732309152, 1.8814124053801485e-09] 2520 2112
```
