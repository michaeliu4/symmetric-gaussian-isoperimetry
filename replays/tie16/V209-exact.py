from exact_backend import divide as _audit_divide
from exact_backend import Q as R
from math import isqrt

def q(x):
    return R(str(x))

def sqrup(x):
    return R(1 + isqrt(int(x * 10 ** 24)), 10 ** 12)

def check(a, b, p, t, m, B, U, V, J0, Y=0, b0=0):
    emx = min(q(0.04727), _audit_divide(q(0.25342) ** 2, m ** 2))
    Emax = min(q(0.284), _audit_divide((26 + m) * q(0.25342) ** 2, m ** 2) - 1)
    D = 1 + Emax + b - p * p
    if D < 0:
        return (1, 1)
    D0 = max(0, _audit_divide((26 + B) * q(0.25083) ** 2, B ** 2) - 1) + 1 + a - t * t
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
    Rho = _audit_divide(q(5), 6) ** 4
    T = min(a - Rho * aa ** 5, b - Rho * bb ** 5)
    J = min(b - Rho * aa ** 5, q(0.643))
    x = max(-a, 0)
    y = max(-b, 0)
    g = q(0.35)
    f = q(0.83) * g

    def pol(z):
        return f * z * z * (q(0.92) - q(3.498) * g * z * z)
    u0 = q(0.2599) + _audit_divide(q(0.05), t) - _audit_divide(q(0.01606), J0) + min(pol(x), pol(y)) - 4 * f * emx * (1 - g * y * y) * (2 * D + B * x * max(0, 1 - p)) * (a < 0)
    R1 = q(0.17) + q(0.581) * min(b, 0) ** 2 - q(0.10168) * min(b, 0) ** 4 - min(q(0.47), _audit_divide(D * t ** 4, rl ** 6)) * J0
    if R1 <= 0 or u0 <= 0:
        return (-1, -1)
    d = _audit_divide(q(0.01606), u0)
    c = _audit_divide((B * (1 - U)) ** 2, 4 * R1)
    K = s * (1 - V)
    A = q(1.15) + 2 * (1 - U) * min(v * p * p, v * t * t) - _audit_divide(((1 - U) * R0 * t * t) ** 2, R1) - d * K * K * t ** 6 * q(2.33) ** 2
    P = t * t * (q(2.98) * U * R0 + q(1.165) * B * s * V)
    if v >= 0 and U * V > 0:
        P = t * t * sqrup((q(2.98) * U * R0) ** 2 + (q(1.165) * B * s * V) ** 2 + q(0.726) * U * R0 * B * s * V)
    l0 = m * (q(0.15) + U) + _audit_divide((1 - U) ** 2 * min(v * p * p * m, v * t * t * B), R1) + 2 * d * K * p ** 4
    l1 = B * (q(0.15) + U) + _audit_divide((1 - U) ** 2 * max(w * t * t * B, w * p * p * m), R1) + 2 * d * K * t ** 4
    C0 = _audit_divide(p, ru ** 3) - K * t ** 3 + (1 - U) * v
    C1 = _audit_divide(t, rl ** 3) - K * p ** 3 + (1 - U) * w
    c0 = min(m * C0, B * C0) + q(0.68) * min(T * p ** 3, T * t ** 3) + min(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    c1 = max(m * C1, B * C1) + q(0.68) * max(J * p ** 3, J * t ** 3) + max(h0 * l0, h0 * l1, h1 * l0, h1 * l1)
    h = max(-h0, h1)
    cost = _audit_divide(U * min(_audit_divide(h0 * m * m, t ** 2), _audit_divide(h0 * B * B, p ** 2)), 2) - h * h * (c + d * t * t * q(3) ** 2 + q(0.2125) * B * B)
    L0 = a - 2 * (t - 1)
    L1 = b - 2 * (p - 1)
    YT = min(T * L0, T * L1, J * L0, J * L1)
    F = _audit_divide(2, emx) - _audit_divide(B, p)
    j = 10 + _audit_divide(B * Emax, p)
    v = max(aa, min(bb, _audit_divide(j, F)))
    Q = F * v * v - 2 * j * v - 20 * (1 + Emax - p * p)
    E = q(0.85) * F * z0 * z0 + min(D * cost, D0 * cost) + q(0.17) * min(m * p * YT, B * t * YT)
    E += Rho * q(0.17) * min(p * p * aa ** 4 * Q, t * t * bb ** 4 * Q) - q(0.04) * max(a * a, b * b) - q(1.49) * B * U * h * sqrup(D)
    if a < q(-0.15) and U == V == Y == 0 and (c0 > 0) and (A > 0):
        u = _audit_divide(B, 2 * p) - q(0.43)
        Y0 = min(_audit_divide(c0 + c1, p + t), max(0, _audit_divide(p * c1 - 2 * A * u, p * p + _audit_divide(A * D, R1))))
        E -= D * Y0 * (max(0, u) + _audit_divide(Y0 * D, 4 * R1))
        c0 -= Y0 * t
        c1 -= Y0 * p
    if Y > 0:
        if R1 <= Y * D:
            return (-1, -1)
        g = q(1.673)
        g0 = g - _audit_divide(B, 2 * p)
        g1 = g - _audit_divide(m, 2 * t)
        T0 = _audit_divide(Y * R1, R1 - Y * D)
        if b0 > 0:
            u = _audit_divide(B, 2 * p) - q(0.43)
            E -= D * b0 * (max(0, u) + _audit_divide(b0 * D, 4 * R1))
            c0 -= b0 * t
            c1 -= b0 * p
            g0 -= _audit_divide(b0 * D, 2 * R1)
            g1 -= _audit_divide(b0 * D0, 2 * R1)
            if g0 <= 0:
                return (-1, -1)
        A += Y * p * p
        c0 -= 2 * Y * t * g1
        c1 -= 2 * Y * p * g0
        E += D * (Y * g0 * g0 - T0 * q(1.505) ** 2)
    Z = max(-c0, c1) * sqrup(D)
    G = P + Z
    H = 4 * A * E - G * G
    if A <= 0 or H > q(1e-05) or Z <= 0:
        return (A, H)
    w0 = h * h * d * t * t * (q(3) ** 2 - _audit_divide(1, q(2.33) ** 2))
    E1 = 4 * A * (min(D * (cost + w0), D0 * (cost + w0)) - min(D * cost, D0 * cost))
    A1 = d * K * K * t ** 6 * (q(2.33) ** 2 - _audit_divide(1, q(3) ** 2))
    return (A, H + min(E1, _audit_divide(Z * G * G * A1, A * Z + G * A1)))

def run(a, b, p, t, m, B, U, V, J0, dep=0):
    params = [(U, V, J0, 0)]
    if a < q(-0.19) and p >= q(0.785) and (dep >= 5):
        params += [(0, 0, q(0.22), q(y), q(b0)) for y, b0 in [(0.024, 0.11), (0.044, 0.095), (0.059, 0.074), (0.075, 0.044), (0.085, 0.012)]]
    if a < q(-0.4) and p > q(0.68) and (dep >= 4):
        params += [(q(0.54), 0, q(0.29), 0), (q(0.29), 0, q(0.3), 0)]
    if a < q(-0.75) and dep >= 4:
        params += [(1, 0, q(v), 0) for v in (0.5, 1, 2, 5, 12)]
    if a < q(-0.1) and p >= q(0.69) and (dep >= 5):
        params += [(0, 0, q(0.2), 0), (0, 0, q(0.235), 0), (0, 0, q(0.225), q(0.045)), (0, 0, q(0.26), q(0.072)), (0, 0, q(0.255), q(0.1)), (0, 0, q(0.31), q(0.14)), (0, 0, q(0.4), q(0.25)), (q(0.16), 0, q(0.32), q(0.1)), (q(0.14), 0, q(0.42), q(0.4)), (q(0.39), 0, q(0.3), q(0.05))]
    if a >= 0 and p >= q(1.15) and (dep > 5):
        params += [(0, q(v), q(j), 0) for v, j in [(0.075, 0.19), (0.12, 0.18), (0.18, 0.17), (0.235, 0.17), (0.29, 0.17)]]
        params += [(q(0.19), q(0.19), q(0.18), 0), (q(0.75), 1, q(0.145), 0)]
    if a >= 0 and p >= q(1.14) and (dep > 5):
        params += [(q(0.38), q(0.39), q(0.25), 0), (q(0.14), q(0.318), q(0.18), 0), (q(0.05), q(0.26), q(0.22), 0), (q(0.23), q(0.3), q(0.15), 0)]
    for param in params:
        A, J = check(a, b, p, t, m, B, *param)
        if A > q(1e-05) and J > q(1e-05):
            return (1, dep, A, J)
    assert dep < 31, [float(x) for x in (a, b, p, t, m, B, U, V, A, J)]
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
rows = [[-1.215, 0, 0.264, 0.68, 1, 0, 0.26], [-1.215, 0, 0.68, 0.755, 0.46, 0, 0.26], [-1.215, 0, 0.755, 0.808, 0.23, 0, 0.264], [-1.215, 0, 0.808, 0.82, 0.125, 0, 0.26], [-1.215, -0.24, 0.82, 0.834, 0.09, 0, 0.264], [-1.215, -0.24, 0.834, 0.849, 0.04, 0, 0.26], [-1.215, -0.24, 0.849, 1.023, 0.009, 0, 0.31], [0, 1.2, 0.264, 0.74, 1, 0, 0.25], [0, 1.2, 0.74, 0.83, 0.59, 0, 0.25], [0.29, 1.2, 0.82, 0.978, 0.56, 0, 0.25], [0.29, 1.2, 0.978, 1.015, 0.25, 0, 0.15], [0.5, 1.2, 1.015, 1.038, 0.16, 0, 0.14], [0.5, 0.681, 1.038, 1.065, 0.12, 0, 0.15], [0.681, 1.2, 1.038, 1.065, 0.33, 0, 0.18], [0.5, 0.672, 1.065, 1.152, 0.03, 0, 0.145], [0.672, 0.82, 1.065, 1.152, 0.205, 0, 0.155], [0.82, 1.2, 1.065, 1.152, 0.29, 0, 0.2], [0.38, 0.5, 1.15, 1.19, 0, 0.074, 0.22], [0.5, 0.67, 1.152, 1.19, 0.05, 0.073, 0.18], [0.67, 0.82, 1.152, 1.19, 0.29, 0.113, 0.18], [0.82, 1.2, 1.152, 1.19, 0.5, 0.203, 0.2], [0.38, 0.5, 1.19, 1.23, 0, 0.16, 0.24], [0.5, 0.67, 1.19, 1.228, 0.04, 0.15, 0.215], [0.67, 0.77, 1.19, 1.228, 0.29, 0.13, 0.18], [0.77, 1.2, 1.19, 1.228, 0.5, 0.203, 0.22], [0.5, 0.635, 1.228, 1.265, 0.12, 0.25, 0.22], [0.635, 0.765, 1.228, 1.265, 0.245, 0.24, 0.18], [0.765, 0.82, 1.228, 1.337, 0.4, 0.35, 0.19], [0.82, 1.2, 1.228, 1.32, 0.56, 0.381, 0.18], [0.38, 0.5, 1.23, 1.272, 0, 0.26, 0.3], [0.5, 0.635, 1.265, 1.337, 0.12, 0.352, 0.23], [0.635, 0.765, 1.265, 1.337, 0.245, 0.353, 0.18], [0.38, 0.5, 1.272, 1.337, 0, 0.39, 0.29], [0.82, 1.2, 1.32, 1.409, 0.48, 0.518, 0.18], [0.5, 0.82, 1.337, 1.451, 0.34, 0.53, 0.22], [0.82, 1.2, 1.409, 1.58, 0.61, 0.73, 0.21], [-1.215, 0, 0.82, 0.83, 0.09, 0, 0.27]]
for row in rows:
    a, b, p, t, u, v, j = row
    for m, B in [(1.1537, 1.158), (1.158, 1.162), (1.162, 1.166), (1.166, 1.17), (1.17, 1.178), (1.178, 1.19), (1.19, 1.208), (1.208, 1.23), (1.23, 1.255), (1.255, 1.271)]:
        n, l, A, J = run(*map(q, [a, b, p, t, m, B, u, v, j]))
        print(p, m, n, l, float(A), float(J))
