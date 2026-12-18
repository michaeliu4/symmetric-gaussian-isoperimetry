# T190. Two scalar quadratics eliminate all subthreshold slots

This is an analytic continuation of T187–189. It requires neither knot-specific constants nor a search over spectra. The result is exact for the stated **relaxation**: a nonnegative counting measure of prescribed mass and first three moments, not a collection with integral multiplicities. It is sufficient for every actual singleton in that family. It does not of itself settle any new pressure interval.

## 1. Isolate the low slots

Use (188.1)–(188.2), assuming the positive diagonal and one-positive/one-negative factor hypotheses there. The tested slot t is above the hinge onset \(r_0\), e.g. .18. Fix it and, if present, any other slots above onset. The remaining, low slots have nonnegative counting measure \(m\) on \(0\le r\le R_0\le r_0<t\). Fix the moments
\[
 m(1)=n,\qquad m(r)=S,\qquad m(r^2)=p,\qquad m(r^3)=U .
\]
All coefficients, including the actual H in T188, are now fixed, because these slots contribute nothing to Q. If G208 gives a smaller upper slot bound for physical counting spectra, one may take the minimum of that bound and \(r_0\) before relaxing. Vanishing S, \(np=S^2\) or \(SU=p^2\) is already a one-positive-level law, possibly plus zeros. Assume henceforth \(np>S^2,\ SU>p^2\).

For each low slot (187.1) gives, writing \(H'\) for the actual post-hinge coefficient,
\[
 D(r)=L+B r+\frac{J}{t-r},\quad
 L=3H'-\mu t^2-6j_0t,\quad
 B=4\mu t-12j_0,\quad J=2\nu g(t).
\]
Require \(B>0,\ J>0,\ D(0)>0\); in particular this is automatic for B,J when \(j_0=0,\ \mu,\nu>0,\ g(t)>0\). The numerator in (188.2), before squaring, is a quadratic \(q(r)\) linear in \(Z=(w,h,q_{\rm rad},p_{\rm dual})\), and \(C_r=-6j_0r^3\). Every other part is fixed.

Let \(\alpha<0<t<\beta\) be the roots of \((L+Br)(t-r)+J\). They have exactly this order by the signs at 0 and t and the negative leading coefficient. Thus
\[
 \frac1{D(r)}=\frac{A}{r-\alpha}-\frac{E}{\beta-r},\qquad
 A=\frac{t-\alpha}{B(\beta-\alpha)},\qquad E=\frac{\beta-t}{B(\beta-\alpha)} .
\]
In particular both A,E are positive. Polynomial division gives
\[
 m(q(r)^2/D(r))=P(Z)+Aq(\alpha)^2\,m((r-\alpha)^{-1})
                       -E q(\beta)^2\,m((\beta-r)^{-1}),                 \tag{190.1}
\]
where P is a fixed quadratic form in Z, using only the four prescribed moments. The opposite sign of the second pole prevents simply replacing m by G208's maximum-spike law.

## 2. A common worst quadrature without estimating the poles separately

For any m as above there is a measure \(m'\) supported on \(0,h_0,R\) in the low interval, with the same four moments, such that
\[
 m'((\beta-r)^{-1})=m((\beta-r)^{-1}),\qquad
 m'((r-\alpha)^{-1})\ge m((r-\alpha)^{-1}).
\]
In particular the same \(m'\) increases (190.1) **simultaneously for all Z**. The change decreases the T188 dual objective, even before maximizing over its two dual coordinates. Thus if the quadratic criterion fails for m then it fails for \(m'\).

To see this, reweight to \(d\tilde m=dm/(\beta-r)\). If m already has at most two positive nodes, keep it. Otherwise take the monic quadratic P₂ orthogonal to \(1,r\) for \(r\,d\tilde m\). Its roots \(0<h_0<R\) are simple in the interior of the positive support hull: with fewer than two interior sign changes multiply P₂ by the product of the sign-change factors to contradict orthogonality. Interpolate \(\tilde m\) by quadrature at \(0,h_0,R\), exact up to degree 2. It is actually exact through degree 4 by division by \(rP₂\), with positive weights by testing squares of the cardinal polynomials. The quartic Hermite interpolant to \(1/(r-\alpha)\) at \(0,h_0,h_0,R,R\) majorizes the function: function minus interpolant is
\[
 \frac{rP₂(r)^2}{\alpha P₂(\alpha)^2(r-\alpha)}\le0 .
\]
Hence the quadrature increases its integral. Multiply the quadrature measure by \(\beta-r\); this preserves the original moments and claimed second-pole integral, and increases the first by \((\beta-r)/(r-\alpha)=(\beta-\alpha)/(r-\alpha)-1\). This proves the assertion without assuming an optimizer with finitely many curvature levels.

## 3. Two scalar quadratic signs

All the measures \(m'\) are parametrized by \(u=h_0+R\) in the interval
\[
 \boxed{\quad \frac{nU-pS}{np-S^2}\ \le u\le\
                  \frac{R_0^2-U/S}{R_0-p/S}.\quad}                     \tag{190.2}
\]
Indeed \(k=h_0R=(pu-U)/S\), \(P₂(y)=y^2-uy+k\), \(P₂(p/S)<0\). The lower endpoint makes the zero weight vanish, since the total positive mass is \((uS-p)/k\). It is strictly larger than \(U/p\), so k is positive. The upper endpoint is exactly \(P₂(R_0)\ge0\), since \(R_0>p/S\). Conversely every u here has distinct positive roots on opposite sides of \(p/S\), and the two positive weights are \((RS-p)/(h_0(R-h_0)),(p-h_0S)/(R(R-h_0))\); the remaining zero weight is nonnegative. These weights have all required moments.

For either pole \(\xi\), the resolvent is fractional affine:
\[
 m'((\xi-r)^{-1})=\frac{(\xi^2-u\xi+k)n+(\xi-u)S+p}{\xi P₂(\xi)} .
\]
This follows by subtracting \(rP₂(r)\) from \(\xi P₂(\xi)\). Both \(P₂(\alpha),P₂(\beta)\) are positive.

Write \(\mathcal M(u)\) for the symmetric four-by-four matrix of the dual saddle objective in (188.2), in the stated order Z, using \(m'\). Its lower-right two-by-two block is negative definite. Consequently the primal requirement is precisely positive semidefiniteness of its Schur complement. For each of the two principal three-by-three minors containing the dual block, and for the full determinant, multiply the determinant by
\[
                        P₂(\alpha)P₂(\beta)>0.
\]
Every result is a polynomial of degree at most **two**, since each variable pole term is rank one in Z and affects a determinant only affinely, even when the other is held fixed. Thus check three ordinary quadratic polynomials for nonnegativity on (190.2). For a strict proof, just two are needed: the first such three-by-three determinant and the full determinant. Their strict positivity is equivalent to positive definiteness of the reduced two-by-two form. Minima require endpoints and, only for positive leading coefficient with interior vertex, that vertex. Pole radicals are optional: their product multiplier is symmetric in the roots and one can reconstruct each polynomial by three rational evaluations for rational input data. For example invert \((L+Br)(t-r)+J\) modulo \(rP₂(r)\), multiply by \((t-r)q(r)^2\) and integrate its polynomial remainder to obtain the exact matrix at each evaluation.

This proves the advertised test. It handles **all** jet coordinates, including zero radial velocity. In the single-active regime no high off-slots need be fixed. For several high slots they may be conditioned on first, and the same two scalar quadratics still replace every remaining low slot. As with T188, this is a comparison against the signed Gauss density under one global integration by parts, not an integration on restricted slot families.