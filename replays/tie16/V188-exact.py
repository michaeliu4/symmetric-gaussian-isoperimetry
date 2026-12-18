from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(a):
    return R(str(a))

def sqroot(a):
    return R(1 + isqrt(int(a * 10 ** 24)), 10 ** 12)

def check(a, b, p, t, U, V):
    B = q(1.05)
    s = q(0.88)
    d = q(0.082)
    c = 0 if U == 1 else q(0.85)
    D = q(1.041) + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, 1 + a - t * t)
    rl = 1 + _audit_divide(a, 4)
    rh = 1 + _audit_divide(B * b, 4)
    hl = _audit_divide(1, t ** 2) - _audit_divide(t, rl ** 3)
    hh = _audit_divide(1, p ** 2) - _audit_divide(p, rh ** 3)
    z = _audit_divide(max(0, _audit_divide(p, rh ** 2) - _audit_divide(1, p), _audit_divide(1, t) - _audit_divide(t, rl ** 2)), 2)
    th = s - rl ** (-2)
    TH = s - rh ** (-2)
    tap = min(a - a ** 4, b - b ** 4)
    TAP = min(b - a ** 4, q(0.473))
    K = (1 - V) * s
    A = q(1.15) + (1 - U) * 2 * th * p * p - c * 4 * TH ** 2 * t ** 4 - d * K ** 2 * t ** 6 * q(2.2) ** 2
    P = t * t * (q(2.06) * U * TH + q(1.225) * B * s * V)

    def lo(x):
        return min(x, B * x)

    def hi(x):
        return max(x, B * x)
    m0 = q(0.15) + U + _audit_divide(4 * c * th * p * p, B) + 2 * d * K * p ** 4
    m1 = B * (q(0.15) + U) + 4 * c * TH * t * t + 2 * d * K * t ** 4
    corr0 = min(hl * m0, hl * m1)
    corr1 = max(hh * m0, hh * m1)
    cl = lo(_audit_divide(p, rh ** 3) - K * t ** 3 + (1 - U) * th) + q(0.68) * p ** 3 * tap + corr0
    ch = hi(_audit_divide(t, rl ** 3) - K * p ** 3 + (1 - U) * TH) + q(0.68) * t ** 3 * TAP + corr1
    h = max(abs(hl), abs(hh))
    eD = _audit_divide(min(hl, hl * B * B) * U, 2 * (t * t if hl >= 0 else p * p)) - h * h * (c + d * t * t * q(2.18) ** 2 + _audit_divide(q(0.85) * B * B, 4)) - q(0.17) * 16 * t * t * b ** 3
    mix = a - 2 * (t - 1)
    E = q(0.85) * (32 - _audit_divide(B, p)) * z * z + min(D * eD, D0 * eD) + q(0.17) * min(p * tap * mix, B * t * TAP * mix)
    E += q(0.17) * p * p * a ** 4 * ((32 - _audit_divide(B, p)) * a - _audit_divide(2 * B * q(0.041), p)) - q(0.019) * b * b - q(1.03) * B * U * h * sqroot(D)
    return (A, 4 * A * E - (P + max(abs(cl), abs(ch)) * sqroot(D)) ** 2)

def run(a, b, p, t, U, V, dep=0):
    A, J = check(a, b, p, t, U, V)
    if A > q(0.0001) and J > q(0.0001):
        return (1, dep, A, J)
    assert dep < 20, [float(x) for x in (a, b, p, t, U, V, A, J)]
    if b - a > 2 * (t - p):
        m = _audit_divide(a + b, 2)
        lhs = (a, m, p, t)
        rhs = (m, b, p, t)
    else:
        m = _audit_divide(p + t, 2)
        lhs = (a, b, p, m)
        rhs = (a, b, m, t)
    y, z = [run(*box, U, V, dep + 1) for box in (lhs, rhs)]
    return (y[0] + z[0], max(y[1], z[1]), min(y[2], z[2]), min(y[3], z[3]))
for a, b, u, v in [(0.32, 0.82, 1, 0), (0.82, 1.17, 0.5, 0), (1.17, 1.285, 0.5, 0.2), (1.285, 1.43, 0.5, 0.5)]:
    n, d, A, J = run(q(0.5), q(1), q(a), q(b), q(u), q(v))
    print(a, b, n, d, float(A), float(J))
