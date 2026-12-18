from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(x):
    return R(str(x))

def sqrup(x):
    return R(1 + isqrt(int(x * 10 ** 24)), 10 ** 12)

def check(a, b, p, t, m, B, U, V, J0):
    emx = min(q(0.05636), _audit_divide(q(0.25342) ** 2, m ** 2))
    Emax = min(q(0.188), _audit_divide((20 + m) * q(0.25342) ** 2, m ** 2) - 1)
    D = 1 + Emax + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, _audit_divide((20 + B) * q(0.25083) ** 2, B ** 2) - 1) + 1 + a - t * t
    D0 = max(0, D0)
    s = q(0.9)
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
    Rho = _audit_divide(q(8), 9) ** 4
    T = min(a - Rho * aa ** 5, b - Rho * bb ** 5)
    J = min(b - Rho * aa ** 5, q(0.602))
    d = _audit_divide(q(0.01606), q(0.26575) + _audit_divide(q(0.0545), t) - _audit_divide(q(0.01606), J0))
    R1 = q(0.17) - min(q(0.42), _audit_divide(D * t ** 4, rl ** 6)) * J0
    if R1 <= 0:
        return (-1, -1)
    c = _audit_divide((B * (1 - U)) ** 2, 4 * R1)
    K = s * (1 - V)
    A = q(1.15) + 2 * (1 - U) * min(v * p * p, v * t * t) - 4 * c * _audit_divide(R0 * t * t, m) ** 2 - d * K * K * t ** 6 * q(2.28) ** 2
    P = t * t * (q(2.78) * U * R0 + q(1.24) * B * s * V)
    l0 = m * (q(0.15) + U) + 4 * c * min(_audit_divide(v * p * p, B), _audit_divide(v * t * t, m)) + 2 * d * K * p ** 4
    l1 = B * (q(0.15) + U) + 4 * c * max(_audit_divide(w * t * t, m), _audit_divide(w * p * p, B)) + 2 * d * K * t ** 4
    C0 = _audit_divide(p, ru ** 3) - K * t ** 3 + (1 - U) * v
    C1 = _audit_divide(t, rl ** 3) - K * p ** 3 + (1 - U) * w
    c0 = min(m * C0, B * C0) + q(0.68) * min(T * p ** 3, T * t ** 3) + min(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    c1 = max(m * C1, B * C1) + q(0.68) * max(J * p ** 3, J * t ** 3) + max(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    h = max(-h0, h1)
    cost = _audit_divide(U * min(_audit_divide(h0 * m * m, t ** 2), _audit_divide(h0 * B * B, p ** 2)), 2) - h * h * (c + d * t * t * q(2.7) ** 2 + q(0.2125) * B * B)
    L0 = a - 2 * (t - 1)
    L1 = b - 2 * (p - 1)
    Y = min(T * L0, T * L1, J * L0, J * L1)
    F = _audit_divide(2, emx) - _audit_divide(B, p)
    j = 10 + _audit_divide(B * Emax, p)
    v = max(aa, min(bb, _audit_divide(j, F)))
    Q = F * v * v - 2 * j * v - 20 * (1 + Emax - p * p)
    E = q(0.85) * F * z0 * z0 + min(D * cost, D0 * cost) + q(0.17) * min(m * p * Y, B * t * Y)
    E += Rho * q(0.17) * min(p * p * aa ** 4 * Q, t * t * bb ** 4 * Q) - q(0.033) * max(a * a, b * b) - q(1.39) * B * U * h * sqrup(D)
    Z = max(-c0, c1) * sqrup(D)
    G = P + Z
    H = 4 * A * E - G * G
    if A <= 0 or H > q(0.0001) or Z <= 0:
        return (A, H)
    w0 = h * h * d * t * t * (q(2.7) ** 2 - _audit_divide(1, q(2.28) ** 2))
    E1 = 4 * A * (min(D * (cost + w0), D0 * (cost + w0)) - min(D * cost, D0 * cost))
    A1 = d * K * K * t ** 6 * (q(2.28) ** 2 - _audit_divide(1, q(2.7) ** 2))
    return (A, H + min(E1, _audit_divide(Z * G * G * A1, A * Z + G * A1)))

def run(a, b, p, t, m, B, U, V, J0, dep=0):
    A, J = check(a, b, p, t, m, B, U, V, J0)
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
    y, z = [run(*box, m, B, U, V, J0, dep + 1) for box in (lhs, rhs)]
    return (y[0] + z[0], max(y[1], z[1]), min(y[2], z[2]), min(y[3], z[3]))
rows = [[-1.096, 1.125, 0.304, 0.74, 1, 0, 0.25], [-1.096, 1.125, 0.74, 0.82, 0.4, 0, 0.25], [-1.096, -0.28, 0.82, 0.853, 0.18, 0, 0.25], [0.38, 1.125, 0.82, 0.978, 0.56, 0, 0.25], [-1.096, -0.28, 0.853, 0.872, 0.089, 0, 0.27], [-1.096, -0.28, 0.872, 0.91, 0.034, 0, 0.36], [0.38, 1.125, 0.978, 1.015, 0.25, 0, 0.15], [0.5, 1.125, 1.015, 1.038, 0.16, 0, 0.14], [0.5, 1.125, 1.038, 1.065, 0.12, 0, 0.15], [0.5, 0.83, 1.065, 1.152, 0.06, 0, 0.185], [0.83, 1.125, 1.065, 1.152, 0.32, 0.05, 0.2], [0.5, 0.78, 1.152, 1.19, 0.05, 0.073, 0.18], [0.78, 0.82, 1.152, 1.19, 0.25, 0.14, 0.18], [0.82, 1.125, 1.152, 1.228, 0.5, 0.25, 0.22], [0.5, 0.82, 1.19, 1.228, 0.17, 0.173, 0.215], [0.5, 0.765, 1.228, 1.265, 0.12, 0.265, 0.22], [0.765, 0.82, 1.228, 1.323, 0.28, 0.33, 0.19], [0.82, 1.125, 1.228, 1.32, 0.56, 0.47, 0.18], [0.5, 0.765, 1.265, 1.323, 0.14, 0.36, 0.25], [0.82, 1.125, 1.32, 1.521, 0.48, 0.64, 0.18], [0.5, 0.82, 1.323, 1.42, 0.25, 0.56, 0.25]]
for row in rows:
    a, b, p, t, u, v, j = row
    for m, B in [(1.056, 1.067), (1.067, 1.078), (1.078, 1.096), (1.096, 1.122), (1.122, 1.166)]:
        n, l, A, J = run(*map(q, [a, b, p, t, m, B, u, v, j]))
        print(p, m, n, l, float(A), float(J))
