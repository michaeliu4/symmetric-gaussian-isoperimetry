from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(a):
    return R(str(a))

def sqrtup(a):
    return R(1 + isqrt(int(a * 10 ** 24)), 10 ** 12)

def check(a, b, p, t):
    D = q(1.041) + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, 1 + a - t * t)
    B = q(1.05)
    s = q(0.88)
    d = q(0.082)
    rl = 1 + _audit_divide(min(a, B * a), 4)
    rh = 1 + _audit_divide(max(b, B * b), 4)
    il = 1 - _audit_divide(t, rl) ** 3
    ih = 1 - _audit_divide(p, rh) ** 3
    if il < 0:
        return (-1, -1)
    jl = 1 - _audit_divide(t, rl) ** 2
    P = 2 * q(1.03) * t ** 3 * max(abs(s - rl ** (-2)), abs(s - rh ** (-2)))
    A = q(1.15) - d * s * s * t ** 6 * q(2.2) ** 2
    tl = a - max(0, a) ** 4
    th = b - max(0, b) ** 4
    cl = 1 + q(0.15) * il + t ** 5 * (q(0.68) * tl - s * B) + 2 * d * s * p ** 4 * il
    ch = B * (1 + q(0.15) * ih) + p ** 5 * (q(0.68) * th - s) + 2 * d * s * t ** 4 * ih
    K = _audit_divide(il * (q(0.5) - q(0.2125) * il), t ** 2) - (d * q(2.18) ** 2 * ih * ih + q(2.72) * t ** 4 * max(0, b) ** 3)
    z = a - 2 * (t - 1)
    Z = b - 2 * (p - 1)
    T = min(tl * z, tl * Z, th * z, th * Z)
    W = (32 - _audit_divide(B, p)) * a - _audit_divide(2 * B * q(0.041), p)
    E = _audit_divide(q(0.85), 4) * (32 - _audit_divide(B, p)) * jl ** 2 + min(D0 * K, D * K) + q(0.17) * min(p ** 3 * T, B * t ** 3 * T)
    E += q(0.17) * min(p ** 4 * max(0, a) ** 4 * W, t ** 4 * max(0, b) ** 4 * W) - q(0.019) * t * t * max(a * a, b * b) - q(1.03) * B * ih * sqrtup(D)
    return (A, 4 * A * E - (P + _audit_divide(max(abs(cl), abs(ch)) * sqrtup(D), p)) ** 2)

def run(a, b, p, t, dep=0):
    A, J = check(a, b, p, t)
    if A > q(0.0001) and J > q(0.0001):
        return (1, dep, A, J)
    assert dep < 25, [float(x) for x in (a, b, p, t, A, J)]
    if b - a > 3 * (t - p):
        m = _audit_divide(a + b, 2)
        lhs = (a, m, p, t)
        rhs = (m, b, p, t)
    else:
        m = _audit_divide(p + t, 2)
        lhs = (a, b, p, m)
        rhs = (a, b, m, t)
    y, z = [run(*box, dep + 1) for box in (lhs, rhs)]
    return (y[0] + z[0], max(y[1], z[1]), min(y[2], z[2]), min(y[3], z[3]))
for a, b in [(-0.94, 0), (0, 0.5)]:
    n, d, A, J = run(q(a), q(b), q(0.32), q(0.82))
    print(a, b, n, d, float(A), float(J))
