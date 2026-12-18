from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(x):
    return R(str(x))

def sqrup(x):
    return R(1 + isqrt(int(x * 10 ** 24)), 10 ** 12)

def check(a, b, p, t, m, B, U, V, J0):
    emx = min(q(0.05401), _audit_divide(q(0.25342) ** 2, m ** 2))
    Emax = min(q(0.248), _audit_divide((22 + m) * q(0.25342) ** 2, m ** 2) - 1)
    D = 1 + Emax + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, _audit_divide((22 + B) * q(0.25083) ** 2, B ** 2) - 1) + 1 + a - t * t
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
    Rho = _audit_divide(q(4), 5) ** 4
    T = min(a - Rho * aa ** 5, b - Rho * bb ** 5)
    J = min(b - Rho * aa ** 5, q(0.669))

    def pol(z):
        return q(0.052) * z + q(0.209) * z * z - q(0.263) * z ** 4
    d = _audit_divide(q(0.01606), q(0.2948) + _audit_divide(q(0.0535), t) - _audit_divide(q(0.01606), J0) - (q(0.108) * max(0, q(1.248) - p * p) if a < 0 else 0) + min(pol(max(-a, 0)), pol(max(-b, 0))))
    R1 = q(0.17) + q(0.498) * min(b, 0) ** 2 - q(0.0747) * min(b, 0) ** 4 - min(q(0.453), _audit_divide(D * t ** 4, rl ** 6)) * J0
    if R1 <= 0 or d <= 0:
        return (-1, -1)
    c = _audit_divide((B * (1 - U)) ** 2, 4 * R1)
    K = s * (1 - V)
    A = q(1.15) + 2 * (1 - U) * min(v * p * p, v * t * t) - 4 * c * _audit_divide(R0 * t * t, m) ** 2 - d * K * K * t ** 6 * q(2.344) ** 2
    P = t * t * (q(2.74) * U * R0 + q(1.172) * B * s * V)
    if v >= 0 and U * V > 0:
        P = t * t * sqrup((q(2.74) * U * R0) ** 2 + (q(1.172) * B * s * V) ** 2 + q(2.2) * U * R0 * B * s * V)
    l0 = m * (q(0.15) + U) + 4 * c * min(_audit_divide(v * p * p, B), _audit_divide(v * t * t, m)) + 2 * d * K * p ** 4
    l1 = B * (q(0.15) + U) + 4 * c * max(_audit_divide(w * t * t, m), _audit_divide(w * p * p, B)) + 2 * d * K * t ** 4
    C0 = _audit_divide(p, ru ** 3) - K * t ** 3 + (1 - U) * v
    C1 = _audit_divide(t, rl ** 3) - K * p ** 3 + (1 - U) * w
    c0 = min(m * C0, B * C0) + q(0.68) * min(T * p ** 3, T * t ** 3) + min(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    c1 = max(m * C1, B * C1) + q(0.68) * max(J * p ** 3, J * t ** 3) + max(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    h = max(-h0, h1)
    cost = _audit_divide(U * min(_audit_divide(h0 * m * m, t ** 2), _audit_divide(h0 * B * B, p ** 2)), 2) - h * h * (c + d * t * t * q(2.78) ** 2 + q(0.2125) * B * B)
    L0 = a - 2 * (t - 1)
    L1 = b - 2 * (p - 1)
    Y = min(T * L0, T * L1, J * L0, J * L1)
    F = _audit_divide(2, emx) - _audit_divide(B, p)
    j = 10 + _audit_divide(B * Emax, p)
    v = max(aa, min(bb, _audit_divide(j, F)))
    Q = F * v * v - 2 * j * v - 20 * (1 + Emax - p * p)
    E = q(0.85) * F * z0 * z0 + min(D * cost, D0 * cost) + q(0.17) * min(m * p * Y, B * t * Y)
    E += Rho * q(0.17) * min(p * p * aa ** 4 * Q, t * t * bb ** 4 * Q) - q(0.042) * max(a * a, b * b) - q(1.37) * B * U * h * sqrup(D)
    Z = max(-c0, c1) * sqrup(D)
    G = P + Z
    H = 4 * A * E - G * G
    if A <= 0 or H > q(0.0001) or Z <= 0:
        return (A, H)
    w0 = h * h * d * t * t * (q(2.78) ** 2 - _audit_divide(1, q(2.344) ** 2))
    E1 = 4 * A * (min(D * (cost + w0), D0 * (cost + w0)) - min(D * cost, D0 * cost))
    A1 = d * K * K * t ** 6 * (q(2.344) ** 2 - _audit_divide(1, q(2.78) ** 2))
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
rows = [[-1.166, 0, 0.288, 0.715, 1, 0, 0.26], [-1.166, 0, 0.715, 0.77, 0.46, 0, 0.26], [-1.166, 0, 0.77, 0.808, 0.23, 0, 0.27], [-1.166, 0, 0.808, 0.82, 0.125, 0, 0.26], [-1.166, -0.28, 0.82, 0.834, 0.09, 0, 0.27], [-1.166, -0.28, 0.834, 0.852, 0.04, 0, 0.26], [-1.166, -0.28, 0.852, 0.91, 0.009, 0, 0.31], [0, 1.25, 0.288, 0.74, 1, 0, 0.25], [0, 1.25, 0.74, 0.82, 0.59, 0, 0.25], [0.38, 1.25, 0.82, 0.978, 0.56, 0, 0.25], [0.38, 1.25, 0.978, 1.015, 0.25, 0, 0.15], [0.5, 1.25, 1.015, 1.038, 0.16, 0, 0.14], [0.5, 0.681, 1.038, 1.065, 0.12, 0, 0.15], [0.681, 1.25, 1.038, 1.065, 0.33, 0, 0.18], [0.5, 0.672, 1.065, 1.152, 0.03, 0, 0.145], [0.672, 0.82, 1.065, 1.152, 0.205, 0, 0.155], [0.82, 1.25, 1.065, 1.152, 0.32, 0, 0.2], [0.4, 0.5, 1.15, 1.19, 0, 0.074, 0.22], [0.5, 0.78, 1.152, 1.19, 0.05, 0.073, 0.18], [0.78, 0.82, 1.152, 1.19, 0.25, 0.113, 0.18], [0.82, 1.25, 1.152, 1.19, 0.5, 0.203, 0.2], [0.4, 0.5, 1.19, 1.23, 0, 0.16, 0.24], [0.5, 0.7, 1.19, 1.228, 0.04, 0.15, 0.215], [0.7, 0.77, 1.19, 1.228, 0.21, 0.13, 0.18], [0.77, 1.25, 1.19, 1.228, 0.5, 0.203, 0.22], [0.5, 0.7, 1.228, 1.265, 0.12, 0.2, 0.22], [0.7, 0.765, 1.228, 1.265, 0.19, 0.17, 0.18], [0.765, 0.82, 1.228, 1.323, 0.288, 0.267, 0.19], [0.82, 1.25, 1.228, 1.32, 0.56, 0.381, 0.18], [0.4, 0.5, 1.23, 1.272, 0, 0.26, 0.3], [0.5, 0.705, 1.265, 1.323, 0.12, 0.302, 0.23], [0.705, 0.765, 1.265, 1.323, 0.3, 0.283, 0.2], [0.4, 0.5, 1.272, 1.325, 0, 0.39, 0.32], [0.82, 1.25, 1.32, 1.409, 0.48, 0.518, 0.18], [0.5, 0.82, 1.323, 1.44, 0.34, 0.48, 0.22], [0.82, 1.25, 1.409, 1.581, 0.61, 0.73, 0.21]]
for row in rows:
    a, b, p, t, u, v, j = row
    for m, B in [(1.079, 1.088), (1.088, 1.096), (1.096, 1.103), (1.103, 1.119), (1.119, 1.144), (1.144, 1.18), (1.18, 1.187)]:
        n, l, A, J = run(*map(q, [a, b, p, t, m, B, u, v, j]))
        print(p, m, n, l, float(A), float(J))
