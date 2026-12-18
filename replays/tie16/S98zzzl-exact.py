from exact_backend import divide as _audit_divide
from exact_backend import Q as Q

def f(x):
    return Q(str(x))
hh = Q(5, 6) ** 4

def mono(L0, L1, p0, p1, gam, jj=None, chi=None):
    if p0 ** 2 > uT + L1:
        return ('empty',)
    l, u = (max(0, L0), max(0, L1))
    om, op = (1 - hh * u ** 4, 1 - hh * l ** 4)
    r = 1 + _audit_divide(min(H0 * L0, H1 * L0), 4)
    R = 1 + _audit_divide(max(H0 * L1, H1 * L1), 4)
    p, P = (p0, min(p1, f(1.336)))
    D = uT + L1 - p * p
    j = f(0.25) if p >= f(1.156) else f(0.17)
    if L1 <= 0 and D < f(0.1):
        j = f(0.33)
    if L1 <= 0 and D < f(0.04):
        j = f(0.5)
    if L1 > 0 and P < f(1.05):
        j = f(0.12)
    if p > f(1.24):
        j = f(0.42)
    if jj is not None:
        j = jj
    A0 = f(0.17) + f(0.581) * min(0, L1) ** 2 - f(0.10168) * min(0, L1) ** 4 - _audit_divide(j * P ** 4 * D, r ** 6)
    if A0 <= 0:
        return (A0,)
    c = _audit_divide(H1 ** 2, 4 * A0)
    xA = max(0, -L1)
    xB = max(0, -L0)
    d = _audit_divide(f(0.01606), f(0.2599) + _audit_divide(f(0.05), P) - _audit_divide(f(0.01606), j) + f(0.2905) * (f(0.92) * xA ** 2 - f(1.2243) * xB ** 4) - (f(1.162) * f(0.04727) * (1 - f(0.35) * xA ** 2) * (2 * D + H1 * xB * max(0, 1 - p)) if L0 < 0 else 0))
    assert d > 0
    E, F = (2 * (f(0.9) - _audit_divide(1, r ** 2)), 2 * (f(0.9) - _audit_divide(1, R ** 2)))
    a = f(1.15) + min(E * p ** 2, E * P ** 2) - _audit_divide(c, H1 ** 2) * max(E ** 2, F ** 2) * P ** 4 - _audit_divide(d * f(0.9) ** 2 * P ** 6, gam)
    if a <= 0 and (L1 > 0 or p <= R):
        return (a,)
    Z = _audit_divide(1 + _audit_divide(R, p), 2 * r * r)
    z = _audit_divide(1 + _audit_divide(r, P), 2 * R ** 2)
    T = _audit_divide(2, p) + _audit_divide(_audit_divide(2 * P, r), P + r)
    t = _audit_divide(2, P) + _audit_divide(_audit_divide(2 * p, R), p + R)
    X = _audit_divide(D, 4 * a) if a > 0 else 0
    c0 = max(abs(f(0.68) * om * r ** 3 - f(0.225) * H1 ** 2 * (1 + R + R ** 2)), abs(f(0.68) * op * R ** 3 - f(0.225) * H0 ** 2 * (1 + r + r ** 2)))
    c0hi = f(0.68) * op * R ** 3 - f(0.225) * H0 ** 2 * (1 + r + r ** 2)
    bh = max(f(42.31), _audit_divide(2 * H0 ** 2, f(0.25342) ** 2)) + f(1.25) * H0 ** 2 - _audit_divide(H1, p)
    bl = 20 - 10 * H0 + _audit_divide(2 * H1 * (uT - 1), p)

    def W(l):
        return l * l * (l * (bh * l - bl) - 20 * (uT - 1))

    def Wp(l):
        return l * (4 * bh * l * l - 3 * bl * l - 40 * (uT - 1))
    W0 = min(W(l), W(u), W(l) + _audit_divide((u - l) * Wp(l), 4), W(u) - _audit_divide((u - l) * Wp(u), 4), W(l) + _audit_divide((u - l) * Wp(l), 2) + _audit_divide((u - l) ** 2 * (12 * bh * l * l - 6 * bl * l - 40 * (uT - 1)), 12))
    G = f(0.17) * p * om * H1 * (1 - _audit_divide(H1, 2)) - f(0.04) + f(0.17) * hh * min(p * p * W0, P * P * W0)
    y = f(0.85) * (max(f(42.31), _audit_divide(2 * H0 ** 2, f(0.25342) ** 2)) - _audit_divide(H1, p)) - D * T * T * (c + d * P ** 2 * gam + _audit_divide(f(0.85) * H1 ** 2, 4))
    H = max(abs(_audit_divide(-f(0.34) * H1 * P * op, z) + f(6.8) * hh * p ** 3 * r ** 2 * l * l * l), abs(_audit_divide(-f(0.34) * H0 * p * om, Z) + f(6.8) * hh * P ** 3 * R ** 2 * u * u * u))
    hhi = _audit_divide(-f(0.34) * H0 * p * om, Z) + f(6.8) * hh * P ** 3 * R ** 2 * u * u * u
    Emin = f(0.9) * H0 - f(0.68) * max(L1 * om, L1 * op)
    Emax = f(0.9) * H1 - f(0.68) * min(L0 * om, L0 * op)
    Z0 = _audit_divide(-(2 * H1), p) + f(0.85) * H0 * t - _audit_divide(Emax * (P * P + P * R + R * R), z) - 2 * c * max(0, F) * T * P ** 2 - 2 * d * f(0.9) * P ** 4 * T
    Z1 = _audit_divide(-(2 * H0), P) + f(0.85) * H1 * T - _audit_divide(Emin * (p * p + p * r + r * r), Z) - 2 * c * min(0, E) * T * P ** 2
    c1 = max(abs(Z0), abs(Z1))
    if chi is not None and L1 <= 0 and (L0 < 0) and (p > R) and (D < f(0.13)):
        zm = z * (p - R)
        rL = _audit_divide(-L0, zm)
        g0 = f(1.673) - _audit_divide(H1, 2 * p)
        g1 = f(1.673) - _audit_divide(H0, 2 * P)
        for chi in [chi]:
            ap = a + chi * p ** 2
            if ap <= 0 or A0 <= chi * D:
                continue
            ex = (chi * g0 * g0 - _audit_divide(chi * A0, A0 - chi * D) * f(1.505) ** 2) * D
            fp = y + min(G, 0) * rL ** 2 - H * rL + _audit_divide(ex, zm ** 2) - _audit_divide(D * (c1 + c0 * rL + _audit_divide(2 * chi * P * g1, zm)) ** 2, 4 * ap)
            if fp > 0:
                return (ap, fp, fp, fp)
    if chi is not None:
        return (-1,)
    if a <= 0:
        return (a,)
    v = y - X * c1 ** 2
    g = G - X * c0 ** 2
    det = 4 * g * v - (H + 2 * X * c0 * c1) ** 2
    if L0 >= 0 and P <= r and (c0hi <= 0) and (Z1 <= 0) and (hhi <= 0) and (v > 0) and (g > 0):
        return (a, g, v, 4 * g * v)
    if L1 > 0 and L0 >= 0 and (P < r) and (v > 0):
        zL = _audit_divide(z * (r - P), L1)
        fr = v - _audit_divide(H + 2 * X * c0 * c1, zL) + _audit_divide(min(g, 0), zL ** 2)
        if fr > 0:
            return (a, fr, v, fr)
    if L1 <= 0 and L0 < 0 and (p > R) and (v > 0):
        zL = _audit_divide(z * (p - R), -L0)
        fr = v - _audit_divide(H + 2 * X * c0 * c1, zL) + _audit_divide(min(g, 0), zL ** 2)
        if fr > 0:
            return (a, fr, v, fr)
    if L1 <= 0 and L0 < 0 and (P < r) and (v > 0):
        zL = _audit_divide(z * (r - P), -L0)
        fr = v - _audit_divide(H + 2 * X * c0 * c1, zL) + _audit_divide(min(g, 0), zL ** 2)
        if fr > 0:
            return (a, fr, v, fr)
    if L0 > 0 and g > 0:
        zL = _audit_divide(Z * max(abs(p - R), abs(P - r)), L0)
        fr = g - (H + 2 * X * c0 * c1) * zL + min(v, 0) * zL ** 2
        if fr > 0:
            return (a, g, fr, fr)
    return (a, g, v, det)

def rec(a, b, c, d, depth=0):
    for jj in [None] + ([f(v) for v in [0.225, 0.235, 0.245, 0.265, 0.28, 0.29, 0.3, 0.315, 0.215, 0.195, 0.155, 0.135, 0.18, 0.115, 0.205, 0.25, 0.4, 0.55]] if depth >= 13 else []):
        for chi in [None, f(0.16), f(0.31), f(0.06)] if b <= 0 and c > 1 + _audit_divide(H0 * b, 4) and (uT + b - c * c < f(0.13)) else [None]:
            out = [mono(a, b, c, d, gam, jj, chi) for gam in [_audit_divide(1, f(2.33) ** 2), f(3.0) ** 2]]
            if out[0][0] == 'empty':
                return
            vals = tuple((min(x) for x in zip(*out)))
            if len(vals) == 4 and min(vals) > 0:
                break
        if len(vals) == 4 and min(vals) > 0:
            break
    if vals[0] == 'empty':
        return
    if len(vals) == 4 and min(vals) > 0:
        good.append((a, b, c, d, *vals))
        return
    assert depth < 24, tuple(map(float, (a, b, c, d, *vals)))
    if b - a > 2 * (d - c):
        rec(a, _audit_divide(a + b, 2), c, d, depth + 1)
        rec(_audit_divide(a + b, 2), b, c, d, depth + 1)
    else:
        rec(a, b, c, _audit_divide(c + d, 2), depth + 1)
        rec(a, b, _audit_divide(c + d, 2), d, depth + 1)
for H0, H1, uT in [(f(1.1537), f(1.16), f(1.284)), (f(1.16), f(1.165), f(1.284)), (f(1.165), f(1.17), f(1.284)), (f(1.17), f(1.18), f(1.275)), (f(1.18), f(1.19), f(1.254)), (f(1.19), f(1.2), f(1.234)), (f(1.2), f(1.21), f(1.214)), (f(1.21), f(1.22), f(1.194)), (f(1.22), f(1.24), f(1.175)), (f(1.24), f(1.26), f(1.138)), (f(1.26), f(1.271), f(1.103))]:
    for a, b in [(-0.24, 0), (0, 0.29), (0.29, 0.38), (0.38, 0.5)]:
        good = []
        rec(f(a), f(b), f(1.015 if a >= 0.29 else 0.83), f(1.15 if a >= 0.38 else 1.336))
        print(len(good))
        if good:
            print([float(min((v[j] for v in good))) for j in range(4, 8)])
from exact_backend import Q as Q

def f(x):
    return Q(str(x))
from math import comb

def value(s, p):
    r = s + f(0.288425)
    r1 = s + f(0.31775)
    m = f(4.015) - _audit_divide(f(2.98) * s ** 2, r1 ** 2)
    d = 1 + s * (f(1.284) - p * p)
    rt = _audit_divide(d + C * C * s, 2 * C)
    t = f(0.2295) * p + f(0.05)
    val = (f(8.99) - _audit_divide(f(0.271), p)) * (s * (1 - _audit_divide(p * p * s * s, r ** 2))) ** 2 + p ** 4 * (f(7.192) - _audit_divide(f(0.319), p) - f(0.68) * s * d) - f(0.04) * p * p
    val -= f(1.913) * s * rt + _audit_divide((f(0.145) if b <= f(0.04) else f(0.116)) * p * d * s, t)
    val -= _audit_divide(_audit_divide(f(1.616) * p ** 4 * d * s ** 7, r ** 6) + f(2.924) * p * p * m * s * rt + p ** 6 * m * m * s * s, f(4.6))
    return p * val * t * r ** 6 * r1 ** 4

def mat(n):
    a = [[Q(comb(n, j) * i ** j * (n - i) ** (n - j), n ** n) for j in range(n + 1)] + [Q(i == j) for j in range(n + 1)] for i in range(n + 1)]
    for i in range(n + 1):
        c = a[i][i]
        assert c != 0
        a[i] = [_audit_divide(v, c) for v in a[i]]
        for k in range(n + 1):
            if k != i:
                m = a[k][i]
                a[k] = [x - m * y for x, y in zip(a[k], a[i])]
    return [r[n + 1:] for r in a]

def mm(A, B):
    return [[sum((x * y for x, y in zip(r, s))) for s in B] for r in A]
for a, b, C in [(0, f(0.04), 6), (f(0.04), f(0.125), f(3.3)), (f(0.125), f(0.2), f(2.8)), (f(0.2), f(0.45), 2), (f(0.45), Q(5, 6), f(1.5))]:
    m = min(map(min, mm(mm(mat(10), [[value(a + (b - a) * Q(i, 14), f(0.264) + f(0.736) * Q(j, 10)) for j in range(11)] for i in range(15)]), mat(14))))
    print(m, float(m))
    assert m > 0
