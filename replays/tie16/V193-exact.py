from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(x):
    return R(str(x))

def sqrup(x):
    return R(1 + isqrt(int(x * 10 ** 24)), 10 ** 12)

def check(a, b, p, t, m, B, U, V):
    emx = min(q(0.05892), _audit_divide(q(0.25342) ** 2, m ** 2))
    Emax = min(q(0.122), _audit_divide((18 + m) * q(0.25342) ** 2, m ** 2) - 1)
    D = 1 + Emax + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, _audit_divide((18 + B) * q(0.25083) ** 2, B ** 2) - 1) + 1 + a - t * t
    D0 = max(0, D0)
    s = q(0.88)
    rl = 1 + _audit_divide(min(m * a, B * a), 4)
    ru = 1 + _audit_divide(max(m * b, B * b), 4)
    h0 = _audit_divide(1, t ** 2) - _audit_divide(t, rl ** 3)
    h1 = _audit_divide(1, p ** 2) - _audit_divide(p, ru ** 3)
    z0 = _audit_divide(max(0, _audit_divide(p, ru ** 2) - _audit_divide(1, p), _audit_divide(1, t) - _audit_divide(t, rl ** 2)), 2)
    v = s - _audit_divide(1, rl ** 2)
    w = s - _audit_divide(1, ru ** 2)
    R0 = max(-v, w)
    aa = max(0, a)
    bb = max(0, b)
    T = min(a - aa ** 5, b - bb ** 5)
    J = min(b - aa ** 5, q(0.535))
    d = _audit_divide(q(0.01606), q(0.2533) + _audit_divide(q(0.052), t) - q(0.06424))
    c = _audit_divide((B * (1 - U)) ** 2, 4 * max(q(0.077), q(0.17) - _audit_divide(D * t ** 4, 4 * rl ** 6)))
    K = s * (1 - V)
    A = q(1.15) + 2 * (1 - U) * min(v * p * p, v * t * t) - 4 * c * _audit_divide(R0 * t * t, m) ** 2 - d * K * K * t ** 6 * q(2.33) ** 2
    P = t * t * (q(2.56) * U * R0 + q(1.301) * B * s * V)
    l0 = m * (q(0.15) + U) + 4 * c * min(_audit_divide(v * p * p, B), _audit_divide(v * t * t, m)) + 2 * d * K * p ** 4
    l1 = B * (q(0.15) + U) + 4 * c * max(_audit_divide(w * t * t, m), _audit_divide(w * p * p, B)) + 2 * d * K * t ** 4
    C0 = _audit_divide(p, ru ** 3) - K * t ** 3 + (1 - U) * v
    C1 = _audit_divide(t, rl ** 3) - K * p ** 3 + (1 - U) * w
    c0 = min(m * C0, B * C0) + q(0.68) * min(T * p ** 3, T * t ** 3) + min(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    c1 = max(m * C1, B * C1) + q(0.68) * max(J * p ** 3, J * t ** 3) + max(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    h = max(-h0, h1)
    cost = _audit_divide(U * min(_audit_divide(h0 * m * m, t ** 2), _audit_divide(h0 * B * B, p ** 2)), 2) - h * h * (c + d * t * t * q(2.56) ** 2 + q(0.2125) * B * B)
    L0 = a - 2 * (t - 1)
    L1 = b - 2 * (p - 1)
    Y = min(T * L0, T * L1, J * L0, J * L1)
    F = _audit_divide(2, emx) - _audit_divide(B, p)
    j = 10 + _audit_divide(B * Emax, p)
    v = max(aa, min(bb, _audit_divide(j, F)))
    Q = F * v * v - 2 * j * v - 20 * (1 + Emax - p * p)
    E = q(0.85) * F * z0 * z0 + min(D * cost, D0 * cost) + q(0.17) * min(m * p * Y, B * t * Y)
    E += q(0.17) * min(p * p * aa ** 4 * Q, t * t * bb ** 4 * Q) - q(0.017) * max(a * a, b * b) - q(1.28) * B * U * h * sqrup(D)
    return (A, 4 * A * E - (P + max(-c0, c1) * sqrup(D)) ** 2)

def run(a, b, p, t, m, B, U, V, dep=0):
    A, J = check(a, b, p, t, m, B, U, V)
    if A > q(0.0001) and J > q(0.0001):
        return (1, dep, A, J)
    assert dep < 26, [float(x) for x in (a, b, p, t, m, B, U, V, A, J)]
    if b - a > 2 * (t - p):
        i = _audit_divide(a + b, 2)
        lhs = (a, i, p, t)
        rhs = (i, b, p, t)
    else:
        i = _audit_divide(p + t, 2)
        lhs = (a, b, p, i)
        rhs = (a, b, i, t)
    y, z = [run(*box, m, B, U, V, dep + 1) for box in (lhs, rhs)]
    return (y[0] + z[0], max(y[1], z[1]), min(y[2], z[2]), min(y[3], z[3]))
rows = [(-1.034, 1, 0.3, 0.74, 1, 0), (-1.034, 1, 0.74, 0.82, 0.62, 0), (0.38, 1, 0.82, 0.978, 0.56, 0), (0.38, 1, 0.978, 1.015, 0.45, 0), (0.5, 1, 1.015, 1.105, 0.2, 0), (0.5, 1, 1.105, 1.175, 0.325, 0), (0.5, 1, 1.175, 1.225, 0.41, 0.09), (0.5, 1, 1.225, 1.265, 0.425, 0.2), (0.5, 1, 1.265, 1.31, 0.5, 0.32), (0.5, 1, 1.31, 1.457, 0.7, 0.55)]
for row in rows:
    a, b, p, t, u, v = row
    for m, B in [(1.033, 1.045), (1.045, 1.06), (1.06, 1.108)]:
        n, l, A, J = run(*map(q, [a, b, p, t, m, B, u, v]))
        print(p, m, n, l, float(A), float(J))
