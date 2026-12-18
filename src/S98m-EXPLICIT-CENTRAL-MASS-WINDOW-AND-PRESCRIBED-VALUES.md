# S98m. An explicit central mass window and its prescribed-dimensional implication

Use the probability Gaussian normalization, let \(c=\pi^{-1/2}\), and put
\[
 P(x)=I_\infty(1/2+x),\qquad b_0=\exp(-10^{10000}),\qquad x_*=\frac{b_0}{40000}.
\]
In addition to B053 at half, the following hold.

* At **every** \(0<x\le10^{-5}\), each pressure \(b=-\lambda\) of a dimension-free winner in the larger-side orientation satisfies \(3x\le b<34000x\). The sharper precursor \(c-P(x)+.000082\,P(x)b^2<1.5 b x\) holds there. In particular the right pressure at half vanishes.
* At **every** \(0<x\le x_*\), every dimension-free winner is a centered round cylinder. Thus \(P(x)=\min_{k\ge1}j_k(1/2+x)\); the minimizing ranks and only those ranks give the equality cases, modulo rotations and Gaussian-null changes.
* In every prescribed integer dimension \(N>1+4/(9x_*^2)\) and for **every** \(0\le x\le x_*\),
\[
 I_N(1/2+x)=\min_{1\le k\le N}j_k(1/2+x).
\]
The corresponding lower-side values follow by complementation. This last item claims values only. It does not treat moderate \(N\) not otherwise covered, or assert that an arbitrary prescribed winner admits a spare Gaussian line.

These are internally derived implications of the campaign inputs below, not an unrestricted solution. The constants in the latter two items are extremely small/large.

## 1. The initial pressure aperture persists up to \(10^{-5}\)

Write \(B=.06454,\ D=\tau_{78}-1/2,\ p=P(D)\), and \(\beta=-P'_+\). In B049 shift the comparison origin to \(e=10^{-5}\). If \(\beta(e)\ge B\), in the variable \(t=x-e\) one still has \(\beta(x)\ge B+3t\) on \(0\le t<D-e\) by B048/T120. Symmetry and concavity give \(P(e)\le c\); the upper endpoint remains \(P(D)=p\). Use precisely the B049 directed \(c_\pm,p_0,D_1\), but take \(D_0=.0742837409585\) as a lower bound for **\(D-e\)**. Integrating gives
\[
 L(t)=p_0+B D_0+\tfrac32D_0^2-Bt-\tfrac32t^2
 \ \le P(e+t)\le\ c_+-Bt-\tfrac32 t^2=M(t).
\]
At differentiability masses the numerator \(1-2x=1-2e-2t\le1-2t\) in the exterior-normal inequality, so B049's logarithmic estimate with this \(L\) is valid without any other change. Use the unchanged
\(g(t)=B+3.5165t-.4875t^2+3.5t^3,\ y=2-.0001-g'M\).
The univariate signs of B049 follow by substituting only the new \(D_0\) in its rational coefficient formula (in B049-curved-half-pressure-check.py change the first endpoint from .0742937409585 to .0742837409585). On the original interval \([0,D_1]\), the Bernstein minima of \(L,c_+-L,g,y,g-y,W\) are respectively at least
\[
 .5497307,\ .0013846,\ .06454,\ .0159273,\ .0486126,\ .00008850.
\]
Here \(W\) is the same degree-16 comparison with the new \(L\); the final margin \(p_0+\int_0^{D_0}g-c_+\) exceeds \(4.5471\cdot10^{-7}\).

Consequently where \(\beta(e+t)\le g(t)\), one has \(1/U<y/g\) a.e., whence the same dilation bound \(\beta'(e+t)>(2-y)/M>g'\) a.e. on that set. The nonnegative singular derivative and initial \(\beta(e)\ge g(0)\) imply \(\beta(e+t)\ge g(t)\); equivalently the negative part cannot increase. This would give \(P(e)\ge p+\int_0^{D-e}g>c\), a contradiction. Hence \(\beta(e)<B\). Every actual positive-pressure winner at \(0<x\le e\) satisfies \(3x\le b\le\beta(x)\le\beta(e)\) by concavity, the volume first variation and T129 §1. Here and below the off-half finite attainment and smooth compact convex core are G029's dimension-free results. Rank one is impossible: its pressure is the positive Gaussian slab radius, already larger than .5 at half.

## 2. Reuse the strict margin of T127 off half

By T129 §4, T124–126 apply with the original low-pressure constants. In particular, with \(s=|A|,\ U=E u,\ q=s^2\), we have
\[
 Es>.94,\quad bU\le2,\quad
 \frac bU(.35 Es+.455)^2>.307328\,b^2.
\]
The last step uses \((.35\cdot.94+.455)^2/2=.307328\). All gradient cancellations and the scalar inequality (127.1) in T127, proved in the B053 package, therefore apply unchanged; no half-mass volume is involved there. With \(\alpha_i=\kappa_i/s\) and \(Y_\alpha\) exactly as in T127 (weight \(c+.75 b\,\operatorname{sgn}t\)), retaining the .307328 versus .307 difference gives
\[
 4E\sum_i\alpha_i^2\bigl(Y_{\alpha_i}(s)-1\bigr)
 \ <\ -.000328\,b^2 .
\]
Indeed the averaged \(\Xi\) is nonnegative, and the expectation of \(\Xi+4(Y-1)\) is bounded above by \(.307b^2-(b/U)(.35 Es+.455)^2\).

Only the last normal-volume comparison changes. The exterior mass is \(1/2-x\), interior mass \(1/2+x\). Their positive weights \(c+.75b,c-.75b\) and the nearest-foot tube formula with weighted AM–GM give
\[
 \frac{c-1.5b x}{P(x)}
 \le E\sum_i\alpha_i^2Y_{\alpha_i}(s)
 <1-.000082 b^2 .
\]
Since \(c\ge P(x)\ge c-bx>.55\) by B053 and the supergradient, this proves the sharper precursor and \(b<34000x\) as claimed. The pressure bound at zero follows by monotonicity, or \(0\le c-P(x)\le34000x^2\).

## 3. From pressure to the two value statements

For \(0<x\le x_*\) the bound gives \(b<b_0\). Apply S98l to every actual dimension-free winner. This supplies roundness and hence the exact value and equality description on that interval; the half value itself has no finite dimension-free winner by B053.

Fix \(N>1+4/(9x_*^2)\). Every dimension-free winning rank \(k\) at \(x_*\) has \(k-1\le4/b^2\le4/(9x_*^2)\) by R27. Thus all such ranks are \(<N\). By the ordered consecutive radial crossings (Rank R6), \(a=\tau_{N-1,N}\) lies in \((1/2,1/2+x_*]\). At \(a\) the rank-\(N\) ball realizes the dimension-free value, and therefore \(I_N(a)=j_N(a)\). For larger masses through \(1/2+x_*\) a dimension-free winning rank fits in \(N\) by the same ordering. For \(1/2\le m\le a\), B038's **ordinary fixed-dimensional** hazard barrier propagates this exact ball contact to \(I_N(m)=j_N(m)\), the lowest allowed round value. Only the dimension-free step used G029.

**Internal check.** The coordinator independently reconstructed the shifted Bernstein test with exact integer fractions, including the final integral margin (4.5471796975cdot10^{-7}), and checked the off-half change of signed tube weights. Rank independently replayed the shift and checked the dimension-uniform ordered crossings and the B038 value implication. No usable numerical threshold and no moderate-dimension case follow.
