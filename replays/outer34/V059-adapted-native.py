# Exact native FLINT ring execution; unchanged Bernstein and sign checks.
"""V059 adaptation of the V057 exact replay, using V059 explicit rows and envelope. Requires Python 3 and SymPy. Do not run with -O.
Asserts every polynomial bound in the displayed trace using exact arithmetic.
Printed minima are rounded for readability only. This does not check geometric
inputs or the separately proved Taylor remainder.
"""
from flint_ring import ring
from flint_ring import QQ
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
    kap=q('.14') if b0==q('.638') else QQ(0)
    assert k>=kap and lam<=b0
    E = list(map(q, [1.375, 1.5, 2, 2.5, 3, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5]))
    Y = list(map(q, [1.5, 2, 2, 3, 3, 4, 5, 6, 7, 8]))
    D0 = [3246524673583497, 1353352832366127, 1353352832366127, 111089965382423, 111089965382423, 3354626279025, 37266531721, 152299797, 228973, 127]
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
                env=q('.522163786')-q('.372')*d if b0==q('.609') else (q('.284827877') if b==b0 else q('.263418825'))
                Z=env+d*(1+t/2)*g
                z = Y0 - k * (b - b0) * J
                T0 = t * (e - r * e1)
                T1 = -b * t * e
                T2 = (t - 4) * e + r * e1
                for K in [QQ(0), QQ(1, 6)]:
                    a = QQ(1, 2) - K
                    # Cubic in u after scaling by t * J and deducting the strict margin.
                    c0p = t * J * (L - c) + t * (z - r * Y1) + 2 * T0 - b * t * t * K * e + b * t * L * v
                    c1 = -t * J * Z - b * t * z + 2 * T1 - T0 + t * t * K * e + t * L * (a * b * b - 1) * v + (2 - t) * r * L * v1 + t * L * v2 - t * ((k-kap) * J + a * L * v) * (b1 - b0) ** 2 / 4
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


if not __debug__:raise RuntimeError('assertions required')
rows=[
[13916135340,33509340367,-42942525039,-20435451830,63541618561,-31248089268,-10688451371,24634488201,-19003254541,3215763869,5120084921,-3075058945,489183115,794188100,4406840556,3214481694,-13441758940,-3086465995,32143869605,-16607735082,-27508324298,31987296941,-15261902661,10932285026,-7139725522,1663520924,1041904514,7458349136,15182530626,5152619899,-1040696914,7424743146,15352769316,1461006818],
[13173401624,33967439314,-39157663385,-20657295664,43152261136,-26635272161,27518444204,6769297183,-50716870940,29905150309,6198279238,-9378941804,2023571329,851872588,4095487873,645604422,-15289775612,6894911068,39964157058,-39902629182,-31512740970,61426093306,-35370582329,16156611246,-7942808170,1840277702,1133565492,7812694973,16030430942,9115122349,6264216542,11312200994,14751875770,0]]
for B,C,bd in zip([['.609','.638','1.65','8.35'],['.638','.697','1.65','8']],rows,[['.000002327','.000002327','1.055e-12'],['.00003445','.00003409','1.895e-11']]):
 check(B,C,list(map(q,bd)),N=48,den=10**11,c=q('.00001'))
