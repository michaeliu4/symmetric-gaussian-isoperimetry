from projection_backend import divide as _audit_divide
from projection_backend import Q as F
from functools import cache
from itertools import product
from math import factorial, isqrt
Z = 10 ** 10

def rd(x):
    return int(-(-Z * x.numerator // x.denominator))

def dn(x):
    return int(x.numerator * Z // x.denominator)

@cache
def loglo(x):
    assert F(2, 100) <= x <= 5
    t = _audit_divide(x - 1, x + 1)
    if x < F(1, 2):
        return loglo(2 * x) - F(693147180560, 10 ** 12)
    if x > 2:
        return loglo(_audit_divide(x, 2)) + F(693147180559, 10 ** 12)
    return F(dn(2 * sum((_audit_divide(t ** (2 * i + 1), 2 * i + 1) for i in range(14)))), Z) - F(1, 10 ** 12)

def explow(t):
    if t > 22 * Z:
        return 0
    if t < 0:
        return Z - t
    h = Z
    for j in range(8, 0, -1):
        h = Z - -t * h // (256 * j * Z)
    h += 1
    for j in range(8):
        h = -(-h * h // Z)
    return Z ** 2 // h
from math import prod
N = 64
D = 10 ** 8
H = 2000

def edges(x):
    return zip(x, x[1:])

def gauss():
    C = [165, -3960, 36036, -168168, 450450, -720720, 680680, -350064, 75582]

    def J(t):
        return sum((c * t ** k for k, c in enumerate(C)))

    def Ng(t):
        return sum((c * sum((t ** i * F(4, 3 + k - i) for i in range(k))) for k, c in enumerate(C)))

    def Dg(t):
        return sum((k * c * t ** (k - 1) for k, c in enumerate(C) if k))
    xs = [F(i, 10 ** 29) for i in [9900175771007289230753400520, 22124350734979603600491152352, 36912390001216506920434221604, 52854543120190478298710064104, 68399324843161881465385616670, 82028394967855488122838118281, 92409371289890233080235109651, 98529344008540624544310211551]]
    h = F(1, 10 ** 28)
    ws = F(0)
    cs = [0]
    for ii, t in enumerate(xs):
        assert J(t - h) * J(t + h) < 0 and abs(Dg(t)) > 1
        w = _audit_divide(Ng(t), Dg(t))
        assert 0 < w < 1
        ws += w
        if ii < 7:
            assert int((ws - F(1, 10 ** 15)) * D) == int((ws + F(1, 10 ** 15)) * D)
            cs.append(int(ws * D))
    return ([int(x * D) for x in xs], cs + [D])
nodes, cums = gauss()

def signed(y):
    j = int(y < 0)
    ns = [(x + 1 - j) * y for x in nodes]
    w = [0] + [v + j for v in cums[1:-1]] + [D]
    return (ns, [v - u for u, v in edges(w)])

def raw(param, y):
    x, m, q = param
    k = N * 2 * D * H
    return [(k + x * t) * max(0, k * k + k * (x + m) * t + q * m * t * t) for t in signed(y)[0]]

def recipe(center, y):
    ds = raw(center, y)
    ws = signed(y)[1]
    if min(ds) == 0:
        j = ds.index(0)
        return [D * Z // ws[j] + 1 if i == j else 0 for i in range(8)]
    v = [w * (prod(ds) // d) for d, w in zip(ds, ws)]
    return [-(-D * Z * n * n // (sum(v) ** 2 * w)) for n, w in zip(v, ws)]

def Q(v, k, t):
    x, m, q = v
    d = -(-sum((a * b for a, b in zip(raw(v, t), k))) // (N * 2 * D * H) ** 3)
    e = -(-m * (x - q) * t ** 4 * Z // (4 * (2 * N) ** 4 * H * H))
    if not d:
        return e
    p = e * Z // d
    h = Z
    for i in range(17, 1, -1):
        h = Z + p * h // (Z * i)
    return e - -Z * d // h

@cache
def A(x, j):
    x = F(x, H)
    y = F(j, N)
    return rd(_audit_divide(x * y - loglo(1 + x * y), x ** 2))

@cache
def geom(j):
    a = F(j, N)
    b = F(j + 1, N)
    dm = _audit_divide(b ** 5 - a ** 5, 5)
    y1 = _audit_divide(b ** 6 - a ** 6, 6 * dm)
    y2 = _audit_divide(b ** 7 - a ** 7, 7 * dm)
    r = (y1 - a) * N
    return (dn(dm), y1, y2, r.numerator, r.denominator)

@cache
def tilt(u, b, j):
    _, y1, y2, t, d = geom(j)
    u = F(u, H)
    b = F(b, H)
    sg = 1 if j >= 0 else -1
    C = F(57020639, D) + _audit_divide(F(25212748 if sg > 0 else -25212797, D), 2)
    return rd(_audit_divide(u * u * y2, 2) + b * u * y1 - loglo(C))

def K(v, u):
    x, m, q = [F(i, H) for i in v]
    w = F(u, H)
    if w > F(105, 100):
        return rd(F(29, 100) + F(7, 10) * (F(13, 10) - w))
    a = x - F(1, 2)
    c = m - F(35, 100)
    g = q - F(1, 5)
    d = w - F(65, 100)
    return rd(_audit_divide(1607 - 2128 * a + 690 * c + 543 * g - 2170 * d - 6076 * a * c - 4873 * a * g + 4698 * a * d + 6142 * c * g + 1086 * c * d - 1401 * g * d, 1000))

def test(X, M, Qq, us, short):
    corners = list(product(X, M, Qq))
    center = tuple(((v[0] + v[1]) // 2 for v in (X, M, Qq)))
    items = []
    for j in range(-(98 * N * H // (100 * X[1])), 5 * N):
        dm, _, _, t, d = geom(j)
        k = recipe(center, 2 * j + 1)

        def terms(v):
            a = -(-(A(v[0], j) * (d - t) + A(v[0], j + 1) * t) // d)
            q = -(-(Q(v, k, 2 * j) * (d - t) + Q(v, k, 2 * j + 2) * t) // d)
            return (a, q)
        a, q = terms(center)
        q = max(q, Z // 250)
        items.append((dm, a, q, j, [i - -Z * o // q for i, o in map(terms, corners)]))
    bad = 10 ** 20
    for u, U in edges(us):
        A0 = [0] * len(corners)
        T0 = {(s, b): 0 for s in (u, U) for b in (500, 508)}
        for dm, a, q, j, w in items:
            r = a + tilt((u + U) // 2, 504, j)
            L = dm * explow(r) // q
            for i, c in enumerate(w):
                A0[i] += L * (2 * Z + r - c)
            for key in T0:
                T0[key] += L * tilt(*key, j)
        for s in (u, U):
            T = max((T0[s, b] for b in (500, 508)))
            for val, v in zip(A0, corners):
                k = rd(F(29, 100) + F(7, 10) * (F(13, 10) - F(s, H))) if short else K(v, s)
                num = val - T - Z * k
                bad = min(bad, num * 10 ** 7 // Z ** 2 + (0 if short else 0 if X[1] <= 1360 else 560000))
    return bad

def bands(a):
    return list(edges([i * 2 for i in a]))

def main():
    for short in [False]:
        if short:
            x = [380, 405, 430, 455, 480, 500]
            m = [0, 120, 250, 350, 440]
            q = [140, 175, 220, 275, 340]
            u = [1050, 1180, 1300]
        else:
            x = [460, 470, 480, 490, 500]
            m = [350, 360, 370, 380, 390, 400, 410, 420, 430]
            q = [220, 230, 235, 240, 245, 250, 255, 260, 270]
            u = [560, 580, 600, 620, 640, 660, 680, 700, 720]
        for X in bands(x):
            lo = min(((test(X, M, Q, [2 * t for t in u], short), M, Q) for M, Q in product(bands(m), bands(q))))
            print(short, X, lo, flush=True)
            assert lo[0] > 0
if __name__ == '__main__':
    main()
