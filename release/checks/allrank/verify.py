"""Exact arithmetic for pressure.tex. Run python3 verify.py (no dependencies)."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

# A coefficient list is in ascending powers. The following three operations
# suffice to verify the polynomial expansions without any numerical sampling.
def add(*polys):
    out = [F(0)] * max(map(len, polys))
    for p in polys:
        for i, x in enumerate(p):
            out[i] += x
    return out


def mul(*factors):
    out = [F(1)]
    for p in factors:
        if not isinstance(p, list):
            p = [p]
        new = [F(0)] * (len(p) + len(out) - 1)
        for i, x in enumerate(out):
            for j, y in enumerate(p):
                new[i + j] += x * y
        out = new
    return out


def minus(x, y):
    return add([x], mul(-1, y))


# ODE for xi'. Substitute g = 2h/5 and multiply by v^3.
h = [0, 1]
g = mul(F(2, 5), h)
v = minus(3, g)
c = F(8, 135)
q = [1, -F(1, 7), -F(".18")]
dq = [q[1], 2 * q[2]]
assert q[0] + 2*q[1] + 4*q[2] < 0
assert F(4, 3) * q[1] == -F(4, 21) and F(16, 9) * q[2] == -F(".32")
diff = add(mul(4, minus(2, g), minus(1, g)),
           mul(-c, v, v, v, minus(2, g), h, dq),
           mul(-c, v, v, add(mul(5, v), mul(4, g, h)), q))
lower = [0, 0, F("1.22"), -F(".78"), F(".327"), -F(".058"), 0]
assert len(diff) == len(lower) and all(a >= b for a, b in zip(diff, lower))
assert F(".327") - 2*F(".058") >= F(".21")
assert F(".78")**2 < 4*F("1.22")*F(".21")
print("ODE coefficients after multiplication by v^3:", *diff)

# B(y)/y = 1/12 - y^2/720 + y^4/30240 + O(y^6).
# Check by multiplying by y^2(e^y-1) and matching through degree seven.
B = [F(1, 12), 0, -F(1, 720), 0, F(1, 30240)]
ex = [0] + [F(1, factorial(i)) for i in range(1, 8)]
assert mul(h, h, B, ex)[:8] == add(h, mul([-1, F(1, 2)], ex))[:8]
L = [4 * 2**i * factorial(i + 1) * a for i, a in enumerate(B)]
assert L == [F(1, 3), 0, -F(2, 15), 0, F(16, 63)]
z = F(1, 9)
assert L[2] + L[4] * z**2 <= -F(".13")
L_min = L[0] + L[2] * z**2

# Integrate the lower polynomial for xi' against s^i exp(-s).
def moment(i):
    return [c*a*factorial(i+j) for j, a in enumerate([1, -F(4, 21), -F(".32")])]


assert moment(0) == mul(c, [1, -F(4, 21), -F(".64")])
assert moment(1) == mul(c, [1, -F(8, 21), -F("1.92")])
beta = add(mul([1, -F(1, 3)], [F(1, 3)] + moment(0)), mul(2, h, moment(1)))
assert beta[:3] == [F(1, 3), F(1, 15), -F(8, 105)]
assert len(beta) == 5 and beta[3] >= -F(".262") and beta[4] > 0
assert -beta[2] + F(".262")*z < F(".11")
assert 3*c - L_min/3 < F(".068")
assert F(1, 15) - F(".11")*z > F(".05")
assert (1-z/6)/3 > F(".327") and F(1, 3) + F(".068")*z < F(".343")
assert F(".13") - F(".11") == F(".02")
assert F(".02")*(1-z/6) > F(1, 15)/6
assert F(".068") + F(2, 15)*z < F(".083")
print("Lower polynomial for beta:", *beta)

# Strip length, displacement, continuation and mixed derivative at z <= 1/9.
assert 1+z < (1/F(".46") - 1 - z)**2 and 1/F(".46") - 1 - z > 0
assert F(".2") + F(".343")/2 < F(".372")
assert F(".372")/F(".97") < F(".384")
assert 1 - z/6 - F(".372")*z**2*(1 + F(".768")*z) > F(".97")
assert F(".372")*(F(".083") + F("1.7")*F(".372"))/F(".97")**2 < F(".30")
max_Zw = F(1, 3) + F(".068")*z + F(".30")*z**3
assert max_Zw < F(".35")
assert 1 - F(".384")**2*z**3 - 2*F(".384")*z**2 - 2*max_Zw > F(".305")
assert F(1, 3) - 2*F(".05") == F(7, 30)
assert F(7, 30) + F(".05")*z + F(".60")*z**2 < F(1, 4)

# Trial masses and signs. The first bracket decreases in z.
assert F(".97")/2 > F(".343")
assert 1/(2-z) < F(".327") + 2*F(".2")
m0 = F(2, 15) - (F(1, 3) + z/4)*(1/(2-z) - F(".327")/2)
m1 = F(".305")*(F(".2") + F(".327")*F(".46")/2) - F(".083")
assert m0 > 0 and m1 > 0
print("Lower margins in the two average signs (units Delta, u^3):", m0, m1)

# T(u)/sqrt(pi), pressure magnitude and difference.
assert F(".327")**2 > F(22, 7) * F(".184")**2
assert F(".4")/F(".97") < F(".413")
assert 2*F(".48") + F(".48")**2*z < 1
assert F(1, 3) < F(".17")*2 and F(1, 4) < F(".17")*F("1.48")
print("All rational inequalities passed.")
