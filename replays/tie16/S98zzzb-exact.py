from exact_backend import divide as _audit_divide
from exact_backend import Q as Q

def f(x):
    return Q(str(x))

def mono(L0, L1, p0, p1):
    if p0 ** 2 > f(1.041) + L1:
        return ('empty',)
    l, u = (max(0, L0), max(0, L1))
    om, op = (1 - u ** 3, 1 - l ** 3)
    r = 1 + _audit_divide(min(L0, f(1.05) * L0), 4)
    R = 1 + _audit_divide(max(L1, f(1.05) * L1), 4)
    p, P = (p0, min(p1, f(1.242)))
    D = f(1.041) + L1 - p * p
    j = f(0.25) if p >= f(1.12) else f(0.17)
    A0 = f(0.17) - _audit_divide(j * P ** 4 * D, r ** 6)
    if A0 <= 0:
        return (A0,)
    c = _audit_divide(f(1.1025), 4 * A0)
    d = _audit_divide(f(0.01723), f(0.24002) + _audit_divide(f(0.0585), P) - _audit_divide(f(0.01723), j))
    E, F = (2 * (f(0.88) - _audit_divide(1, r ** 2)), 2 * (f(0.88) - _audit_divide(1, R ** 2)))
    a = f(1.15) + min(E * p ** 2, E * P ** 2) - c * max(E ** 2, F ** 2) * P ** 4 - d * f(0.88) ** 2 * P ** 6 * f(2.2) ** 2
    if a <= 0:
        return (a,)
    Z = _audit_divide(1 + _audit_divide(R, p), 2 * r * r)
    z = _audit_divide(1 + _audit_divide(r, P), 2 * R ** 2)
    T = _audit_divide(2, p) + _audit_divide(_audit_divide(2 * P, r), P + r)
    t = _audit_divide(2, P) + _audit_divide(_audit_divide(2 * p, R), p + R)
    X = _audit_divide(D, 4 * a)
    c0 = max(abs(f(0.68) * om * r ** 3 - f(0.22) * f(1.05) ** 2 * (1 + R + R ** 2)), abs(f(0.68) * op * R ** 3 - f(0.22) * (1 + r + r ** 2)))
    bh = 33 - _audit_divide(f(1.05), p)
    bl = 8 + _audit_divide(f(0.0861), p)

    def W(l):
        return l * (l * (bh * l - bl) - f(0.656))

    def Wp(l):
        return 3 * bh * l * l - 2 * bl * l - f(0.656)
    W0 = min(W(l), W(u), W(l) + _audit_divide((u - l) * Wp(l), 3), W(u) - _audit_divide((u - l) * Wp(u), 3))
    G = f(0.17) * p * om * f(0.49875) - f(0.019) + f(0.17) * min(p * p * W0, P * P * W0)
    y = f(0.85) * (32 - _audit_divide(f(1.05), p)) - D * T * T * (c + d * P ** 2 * f(2.18) ** 2 + _audit_divide(f(0.85) * f(1.1025), 4))
    H = max(abs(_audit_divide(-f(0.34) * f(1.05) * P * op, z) + f(5.44) * p ** 3 * r ** 2 * l * l), abs(_audit_divide(-f(0.34) * p * om, Z) + f(5.44) * P ** 3 * R ** 2 * u * u))
    Emin = f(0.88) - f(0.68) * max(L1 * om, L1 * op)
    Emax = f(0.924) - f(0.68) * min(L0 * om, L0 * op)
    Z0 = _audit_divide(-f(2.1), p) + f(0.85) * t - _audit_divide(Emax * (P * P + P * R + R * R), z) - 2 * c * max(0, F) * T * P ** 2 - 2 * d * f(0.88) * P ** 4 * T
    Z1 = _audit_divide(-2, P) + f(0.8925) * T - _audit_divide(Emin * (p * p + p * r + r * r), Z) - 2 * c * min(0, E) * T * P ** 2
    c1 = max(abs(Z0), abs(Z1))
    v = y - X * c1 ** 2
    g = G - X * c0 ** 2
    det = 4 * g * v - (H + 2 * X * c0 * c1) ** 2
    return (a, g, v, det)

def rec(a, b, c, d, depth=0):
    vals = mono(a, b, c, d)
    if vals[0] == 'empty':
        return
    if len(vals) == 4 and min(vals) > 0:
        good.append((a, b, c, d, *vals))
        return
    assert depth < 18, (a, b, c, d, *vals)
    if b - a > 2 * (d - c):
        rec(a, _audit_divide(a + b, 2), c, d, depth + 1)
        rec(_audit_divide(a + b, 2), b, c, d, depth + 1)
    else:
        rec(a, b, c, _audit_divide(c + d, 2), depth + 1)
        rec(a, b, _audit_divide(c + d, 2), d, depth + 1)
for a, b in [(-0.37, 0), (0, 0.5)]:
    good = []
    rec(f(a), f(b), f(0.82), f(1.242))
    print(len(good))
    if good:
        print([float(min((v[j] for v in good))) for j in range(4, 8)])
from math import comb

def value(s, p):
    r = s + f(0.25)
    r1 = s + f(0.2625)
    m = f(2.946) - _audit_divide(f(2.06) * s ** 2, r1 ** 2)
    d = 1 + s * (f(1.041) - p * p)
    rt = _audit_divide(d + 4 * s, 4)
    t = f(0.199) * p + f(0.0585)
    val = f(6.1) * (s * (1 - _audit_divide(p * p * s * s, r ** 2))) ** 2 + p ** 4 * (f(4.83) - f(0.68) * s * d) - f(0.019) * p * p
    val -= f(1.082) * s * rt + _audit_divide(f(0.082) * p * d * s, t)
    val -= _audit_divide(_audit_divide(f(1.103) * p ** 4 * d * s ** 7, r ** 6) + f(2.415) * p * p * m * s * rt + p ** 6 * m * m * s * s, f(4.6))
    return val * t * r ** 6 * r1 ** 4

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
m = min(map(min, mm(mm(mat(9), [[value(Q(i, 14), f(0.32) + f(0.68) * Q(j, 9)) for j in range(10)] for i in range(15)]), mat(14))))
assert m > Q(68, 10 ** 10)
print(m, float(m))
assert m > 0, ('Independent required tail sign failed', m)
