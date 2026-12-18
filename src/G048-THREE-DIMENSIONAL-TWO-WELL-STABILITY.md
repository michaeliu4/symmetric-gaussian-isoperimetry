# G48. A quantitative two-well inequality near the three-dimensional center

**Strengthening and simplification of G47.** No flow or regularity argument is needed. Write \(B_m\) for the centered ball of Gaussian mass \(m\), \(J_n(m)=P(B_m)\), where \(P\) is Gaussian probability perimeter; \(d_\gamma(E,F)=\gamma(E\triangle F)\). Conditional on V29's half-mass value and equality statement in \(\mathbb R^3\), there are \(c,\varepsilon>0\) such that every origin-symmetric measurable set of mass \(|m-1/2|<\varepsilon\) satisfies
\[
 P(E)\ \ge\ \min\left\{
    J_3(m)+c\,d_\gamma(E,B_m)^2,\quad
    J_3(1-m)+c\,d_\gamma(E,B_{1-m}^c)^2\right\}.                 \tag{48.1}
\]
In particular at half this gives a global quadratic inequality with distance to the two extremizers. Nearby it gives the exact value and equality cases of G47, retaining the correct cost for the losing orientation. The constants are existential; the proof does not give the size of the neighborhood or a full profile.

## 1. Quantitative shell comparison from G2

For \(n\ge2\) and \(r_0^2<n+1,\ r_0>0\), choose \(\eta>0\) small with \(\eta<r_0/4\) so the hypotheses of G2 hold **strictly** on \([\alpha,\beta]=[r_0-\eta,r_0+\eta]\). Fix its optimizing parameter \(t>0\) and field \(Z=t\nabla\psi\). The bound \(L t<1\) in G2 is uniform over the trapped sets under consideration. In the notation of that proof, every symmetric finite-perimeter set \(F\) with \(B_{\alpha}(0)\subset F\subset B_{\beta}(0)\) modulo null sets, where these two subscripted radii are Euclidean, satisfies at its own mass \(\mu\)
\[
 P(F)-J_n(\mu)\ge c_1\,\operatorname{Var}(v)+c_2\,\sigma(M).
\]
Here \(v\) is the radial sectional Gaussian mass, \(\sigma\) the probability angular measure and \(M\) the directions with three or more radial jumps. Indeed the optimized variance coefficient is strictly positive. On multiple-jump directions the first bound of G2 has the additional surplus at least
\[
 c_2=\big(3\min_{[\alpha,\beta]} f_n-\max_{[\alpha,\beta]} f_n\big)\sqrt{1-L^2t^2}>0,
\]
since one uses only \(J_n(v)\sqrt{1-\beta^2|Z|^2}\) as the radial reference. On all other directions the radial section is an initial interval, so its difference in radial measure from the centered ball of mass \(\mu\) is \(|v-\mu|\). On \(M\) bound that difference by one. Cauchy and \(\sigma(M)\le1\) now give
\[
 P(F)-J_n(\mu)\ge c_0\, d_\gamma(F,B_\mu)^2,\qquad
 c_0=\tfrac12\min(c_1,c_2)>0 .                                   \tag{48.2}
\]

## 2. Clearing by cutting, with no volume correction

In the notation of G47 take \(r_\pm=r_0\pm5\eta/8,\ R=\eta/8\) and \(A_r(t)=\{x:||x|-r|<t\}\), \(0<t<R\). For an arbitrary finite-perimeter symmetric \(E\) sufficiently close in Gaussian \(L^1\) to \(B_{r_0}(0)\), set \(f(t)=\gamma(A_r(t)\cap D)\) where \(D=E^c\) at \(r_-\) and \(D=E\) at \(r_+\). Thus \(f(R)\le\delta=d_\gamma(E,B_{r_0}(0))\). For almost every \(t\), the sum of the trace measures of \(D\) on the two cutting spheres is \(f'(t)\) by coarea, and the slicing spheres charge no perimeter. Euclidean isoperimetry on \(A_r(t)\cap D\) and comparability on the fixed compact region give, uniformly,
\[
 c_* f(t)^{(n-1)/n}\le P(E;A_r(t))+f'(t).
\]

There exists a regular cut \(t\in(R/2,R)\) such that \(f'(t)\le c_*f(t)^{(n-1)/n}/4\). Otherwise \(f>0\) throughout the open interval (an initial zero interval would supply such a cut), and \((f^{1/n})'\ge c_*/(4n)\) almost everywhere there. Integrating first on compact subintervals contradicts the smallness of \(f(R)\). Erase the wrong phase throughout this annulus: this costs \(f'(t)\) on the two new seams and removes \(P(E;A_r(t))\), for a net perimeter **decrease** at least \(c_* f(t)^{(n-1)/n}/2\). If \(f(t)=0\) no change is needed. The two disjoint radial cuts preserve symmetry.

Fix any large constant \(K\). For small enough \(\delta\), the preceding decrease is at least \(K\) times the measure changed. After both cuts we have two clean open collars at \(r_\pm\), so fill all remaining holes below \(r_-\) and erase all remaining satellites above \(r_+\). These operations involve no seams. Their perimeter decrease is again at least \(K\) times the changed measure, by the small-volume bound in G47 (ordinary Gaussian isoperimetry also suffices). All modifications only change the wrong phase to the right phase, in disjoint regions. The result \(F\) lies in the shell of §1. In particular
\[
 \Delta=d_\gamma(E,F)\le\delta,\qquad P(E)\ge P(F)+K\Delta .
\]
Let \(L_0\) be a fixed Lipschitz constant for \(J_n\) near \(F_n(r_0)\) and choose \(K=L_0+1\), taking \(\delta\) small enough for all prior bounds and the mass neighborhood. Apply (48.2):
\[
 P(E)\ge J_n(m)+\Delta+c_0d_\gamma(F,B_\mu)^2,\qquad
 \mu=\gamma(F),\quad m=\gamma(E).
\]
As \(d_\gamma(E,B_m)\le 2\Delta+d_\gamma(F,B_\mu)\) by nested balls, and \(0\le\Delta\le1\), we conclude
\[
 P(E)\ge J_n(m)+\min\{1/8,c_0/2\}\ d_\gamma(E,B_m)^2.            \tag{48.3}
\]
This is a Gaussian \(L^1\)-local statement in every dimension \(n\ge2\) at every strict subcritical ball, for **all** symmetric sets in its neighborhood, not just minimizers. The analogous exterior estimate follows by complementation. No historical priority is asserted for qualitative or quantitative local minimality.

## 3. Uniform neighborhood of the seed

At \(m=1/2\) in \(n=3\), G47 checks the strict radius bound \(r_0^2<4\). Apply (48.3) inside the resulting two fixed open Gaussian \(L^1\) neighborhoods of the half-mass ball and exterior. Off their union there exist \(\varepsilon,\tau>0\) such that
\[
 P(E)\ge \min(J_3(m),J_3(1-m))+\tau\qquad (|m-1/2|<\varepsilon).
\]
Otherwise take a sequence with \(m\to1/2\) and gap tending to zero or negative. The bounded-perimeter compactness and exhaustion argument of G47 produces a Gaussian \(L^1\) limit at half with perimeter at most \(J_3(1/2)\), necessarily one of the two winners by V29. This is impossible on the closed complement of their neighborhoods. Taking \(c\) no larger than \(\tau\) and the two local constants, (48.1) follows, since both Gaussian distances are at most one.

The orientation near half follows from \(J_3'(1/2)<0\) as checked in G47. In particular a replacement of (48.1) by a uniform positive coefficient times distance squared to only the currently winning orientation would be false: the opposite spherical orientation remains far from it while its perimeter gap tends to zero at half.


Audit: local closure and tail trimming were independently recovered by Geometry, Stability and the coordinating proof audit; the quadratic gain retains separate multi-jump surplus in G2. No historical priority or quantitative mass interval is claimed.
