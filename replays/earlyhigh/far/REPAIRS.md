# Private corrections and reconstructed interfaces

Source: base-edition. Original files remain in
`original/`. These changes do not alter accepted claims or the archived trial.

## 1. Missing longitudinal factor in both dual certificates

In B197-dual.py and B199-dual.py, let

J(s) = 28(1+s) − (1/15)/.00288.

R194b's longitudinal price for s<=2.4 is
s² d²/[28−(1/15)/(.00288(1+s))] = s²(1+s)d²/J(s),
where d=x−chi. Both original scripts instead use the cleared term s²d².
Their original positive outputs therefore prove a weaker inequality.

In `B197-dual-corrected.py` and `B199-dual-corrected.py`, the sole mathematical
change is

`(q(.19)*J-t*t)*D` -> `(q(.19)*J-t*t*(1+t))*D`.

All 28 exact Bernstein tests in **each** corrected file pass, on the same
seven s intervals, both d² endpoints, and both angular-supremum arms. No
subdivision, new physical field, larger price allowance, or new hypothesis
is needed. Least controls are respectively greater than
.172821033219753 and .0842357810873007. The original files must not be used
as the sole certificate for the stated longitudinal price.

## 2. Recover the missing R251 carrier argument from the actual code

`R251.md` is absent at the frozen commit (404). `R251-contraction.md` is an
unrelated small-pressure result. The polynomial rows in B197, B199 and
B197-carrier are identical to one another and to the R177 integer-angle
rows. R177 supplies the general nodal ODE, which follows by integration
by parts independently of its earlier small-pressure numerical bounds.

Put p=1+s², R=b/p+2xs/p², q_j=1/j, and

L f = −q_j(s² f'/p)' + [p/s+xb(s²−1)/p]f' + (1+bR)f.

For an independent verification, set x²=1/j and, on the positive-product
interval, K(t,s)=exp(−t²/2−bt)(1+stx)^j exp(−jstx). With p=1+s²,
put Q=N/(1+stx), where

N=(xs³/p)t² + [1−2x²s²/p²−bxs/p]t − R.

Then L_s K = partial_t(Q K), and Q(0)=−R.
`carrier-identity.py` verifies this rational identity exactly. At the inward
cutoff t0=−1/(sx), QK vanishes for j>1. At j=1 its nonzero limit is canceled
exactly by the boundary term in the second s derivative of the moving
integral: K_s(t0)=−exp(−t0²/2−bt0−jst0x)/s and t0'=1/s². Thus the positive
and negative half integrals satisfy L Y_+=R and L Y_−=−R, including j=1.
Their fixed nonnegative weights give L Y_j=gamma R. No focal-boundary term
has been discarded.

For F_j=4(1−Y_j), L F_j=4[1+(b−gamma)R]. Thus V174's
|gamma/b−1|<.005325 gives the lower right-hand side
4(1−.005325 bR). The B197-carrier code tests precisely

4(1−.005325 bR) − L Ptilde_j > 0,

where

Ptilde_j(s) = P_j(s) + (2/9)b²/(1+s²) − .15b².

To see the otherwise undocumented correction, its variable `delta` is
actual b; the loop variable named b is beta=b/.065. The coefficient
`c=.005*delta²/.0225` equals (2/9)b². The expression named `r0` is
p⁴ L(1/p) on the left chart; its right-chart counterpart is
v(v²+y²)⁴ L(1/p), with v=1+z and y=1−z. Subtracting c*r0 and adding the final
.15b² L(1) term gives exactly the preceding residual. Multipliers cleared
in both charts are positive.

All eight nodal/side residual controls pass, with minimum
.038465983473444945. The printed output was checked independently because
the original carrier script prints minima without asserting positivity.
The interval beta in [25083/6500,12671/3250] is exactly
b in [.25083,.25342]. The tiny x intervals contain each 1/sqrt(j), while
q_j remains exact.

The rows join in value and first s derivative at s=1; `interfaces.py`
checks both beta coefficients exactly. Adding the smooth correction
preserves the joins. At infinity Ptilde_j<4=F_j(infinity). At zero,
V174's C upper envelope and gamma lower bound give
Y_j(0)<=1.414214−.027b². Hence

F_j(0)>=4(1−1.414214)+.108b²
          > −1.659+(2/9−.15)b²=Ptilde_j(0).

`interfaces.py` verifies this anchor with a positive exponential-series
upper bound, directed rational normalization constants, and Machin bounds
for pi. Since the zeroth-order coefficient 1+bR is positive, the maximum
principle on each chart, with the C1 join and endpoint inequalities,
proves F_j>=Ptilde_j on the full half-line. No upper enclosure for F_j is
claimed here.

Finally Ptilde_j>=P_j−.0043 for 0<=s<=1 and
Ptilde_j>=P_j−.0106 for 1<=s<=2.4, by the monotonic correction and b<=.25342.
These are exactly the carrier debits consumed by B197/B199. T137's
**primal product** chord, valid for both normal signs and through cutoffs,
then supplies the nodal interpolation. Its conjugate chord is not used.

## 3. B197 support ceiling used by derivative owners

R195-CODAZZI-WEAK-AXIS-RANK-APERTURE gives M=d a²<1.302 for
16<=d<=47; R184 gives the stronger affine tiers used at larger a/b.
The actual contact has .125<a<.25 because a>=b/2 and
b<.25342, a/b<.98614. For fixed a,z the maximal third moment is bounded by

X0(M,z,a) = [a z(3M−2z²)
 +(M−2a²)(M−z²)^(3/2)/sqrt(M−a²)]/M².

This is the one-large-coordinate maximum (the real unconstrained moment
maximum is sufficient for an upper bound). It increases with M and
decreases with z on the applicable domain z>=a, M>=z² and M/a²>=2.
These follow from the actual nonnegative normalized spectrum; extra
formal boxes outside them are never interpreted as spectra. The two polynomial tests are

T=M² U−a z(3M−2z²)>0,
T²(M−a²)−(M−2a²)²(M−z²)³>0.

`B197-caps-only.py` reproduces all 20 boxes / 40 signs. The least squared
margin is .004210839954113164. The a tiers are legitimate because each
following R184 tier is lower than the continuation of its predecessor;
using a/.25342 below the actual a/b only enlarges the upper bound.

For x>=.74, monotonicity first excludes z>.752 and then gives
x<=.607+1.24(.80−z). Thus z>=.65 implies x<=.793<.80.
For x<.74 the same conclusion is automatic. This is valid for effective
n=d+1=17–48, conditional on the stated R195/R184 inputs, not only n>=28.
Consequently the T202 addition vanishes on every high-support sector.
Also x>=.74 implies z<.694, covering every high-angle far-tail support.

## 4. Exact rational replay acceleration

B193's original tensor phase completed, but its Fraction Taylor integrals
were slow. The partial original log is retained and not treated as a full
pass. The `*-flint.py` copies use exact `flint.fmpq` instead of Python
`Fraction`. No rounding or tolerance was introduced. In B194 the same
degree-300 Taylor polynomial is also rearranged as

sum_{r+j<=300} Y^r Z^j t^(r+2j)/(r! j!),

which is identical to sum_{m<=300}(Yt+Zt²)^m/m!. All integrals and comparison
bounds remain exact rational values. The remainder and infinite-tail
bounds are separately checked in `interfaces.py`.


## 5. Endpoint logic is applied before clearing the pressure denominator

For a fixed nodal carrier and fixed radius/support variables, the reduced
B197/B199 score is affine in b apart from the adverse term
−b s³ x h²/(1−c b), where c=s below 1.40 and c=1 thereafter. It is
therefore concave in b on the full interval. The constant carrier debits
.0043/.0106, rather than the quadratic corrected carrier itself, preserve
this property. Only **after** choosing either b endpoint is the positive
denominator multiplied through. The cleared polynomial need not be
concave in b; no such claim is used.

At fixed b, every x term is affine except the negative .19(x−.258198)²
charge. The support lower bound A is affine in x on each support piece,
and the added-pressure loss is bounded independently of x. Hence the
same endpoint argument applies in x. Each neighboring nodal carrier is
tested separately, so the primal positive-weight chord is legitimate.
An endpoint outside the feasible spectrum domain is just an extra
algebraic test, never a new assumed geometric configuration.

On the finite shoulders, the remaining score is likewise concave in x
(the native mode is affine; the longitudinal mode subtracts a positive
multiple of a square). Pressure has already been bounded adversely,
using a positive P upper envelope and positive clipping denominators.
The support caps apply only where Z equals the actual support; clipped
and low-angle regions use the unconditioned x endpoints instead.
