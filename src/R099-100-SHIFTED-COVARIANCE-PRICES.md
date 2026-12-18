# R097–102. Mixed angular observables and shifted covariance prices

Use [S091](S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md), [R096](R096-CHI4-ANGULAR-COVARIANCE-PRICES.md), and [G089](G089-CHI4-CONTACT-EXCLUSION-RANK-THIRTEEN-AND-RANK-TWELVE-UPPER.md). Geometry and the coordinator independently checked the 17 R099 rows; the coordinator also replayed the 31 R100 rows with their recorded endpoints. R101–102 are structural options, not additional pressure exclusions. [Replay](R099-rational-shifted-price-replay.py) · [Output](R099-rational-shifted-price-replay.out).

# Rank. Mixed angular normal moment and the spectral price

## R97. The exact mixed observable

Use a compact smooth strictly star-shaped stationary core in rank \(n\), \(H=u-b\), with the polar notation of G77. Write \(T=E x\nu^\top,\ M=E\nu\nu^\top,\ P\) for probability-normalized Gaussian perimeter, \(L=r\rho_n(r),\ t=r^2,\ \theta=x/r\), and \(E_\sigma\) for angular mean. For any real constants \(c_1,c_2,\zeta\), put
\[
 f=F_{n+2}(r)-c_1,\quad g=\frac{Lt}{nu}-c_2,\qquad f_\zeta=(1-b\zeta) f-\zeta g .
\]
The key point is that \(g\) measures an **angular boundary** moment complementary to the **angular interior** moment in \(f\). They may be combined without knowing a single individual angular projection:
\[
 \Pi_2 f_\zeta= -\frac{n+2}2P\, \theta^\top(T-\zeta M)^\circ\theta,\qquad
 \|\Pi_2 f_\zeta\|_{L^2(\sigma)}^2=\frac{n+2}{2n}P^2\|(T-\zeta M)^\circ\|_F^2 .              \tag{97.1}
\]
Here the circle denotes traceless part. Indeed, \(E_\sigma[\theta\theta^\top F_{n+2}(r)]=(mI-PT)/n\) by the interior second moment identity. Radial projection \(E_\sigma h=P E[uh/L]\) and coordinate drift give
\(E_\sigma[\theta\theta^\top(g+c_2)]=P E xx^\top/n=P(I-M+bT)/n\).
The combination cancels the \(bT\) term, giving (97.1) by the degree-two angular norm.

Thus G79 holds verbatim with \(f_\zeta\) replacing f and \(a_\zeta=\|(T-\zeta M)^\circ\|^2\) replacing a. No derivative of g enters G79. In the scalar numerator \(u(\phi-\alpha f_\zeta)^2\), any reciprocal u can be majorized via \(1/u=(u+G/u)/t\) and G84's cubic \(G/u\le J_3\); for b-affine \(\phi\) this negative square contributes only concavity in b. Unlike a bare degree-two moment price this permits explicit alignment between curvature and concentration of the angular displacement.

## R98. Price of the mixed observable; no sign assumption on the shifted matrix

Assume in addition S80's hypotheses. For any real \(\eta,\zeta\) and the notation of S80, a sufficient condition for
\[
 a_\zeta+(U-\zeta-n\eta)^2/n=\|T-\zeta M-\eta I\|_F^2\le A
\]
is the scalar test
\[
 n[(g(1-\zeta z)-\eta)^2-\gamma(D)gz+\delta gz^2]+\gamma(D)-\delta D\le A,       \tag{98.1}
\]
with S80's parameter interval and definitions \(z=\beta,\ g=(z+1/z-b_1)^{-1}\), \(D=(C-2)/b,\ \delta\ge0,\ \gamma\) affine, S80 (80.4).

To prove this, let \(B=T^{-1/2}MT^{-1/2}\), \(K=I-\zeta B\), \(L_0,G_0\) the S80 Loewner bounds on T. In a B eigenbasis with entries \(K_i\), 
\[
 \mathrm{tr}(T-\zeta M)^2=\sum_{ij} K_i K_j T_{ij}^2
 \le\sum_{ij}|K_i K_j|T_{ij}^2 .
\]
Apply the trace interpolation of S80 to \(|K|^{1/2}T|K|^{1/2}\) between \(|K|L_0\) and \(|K|G_0\). The sum on the right is at most \(\sum_i K_i^2[(l_i+g_i)T_{ii}-l_i g_i]\). The linear trace term is exactly \(-2\eta\sum K_i T_{ii}\). Thus only the endpoints \(l,g\) of (80.2) are needed. At \(l=(D+2/b_0-2z)^{-1}\), \(l(1-\zeta z)\) is affine in l, so the l-test is convex in l as before (the other non-affine term is \(n\delta/(4l)\)); at its endpoints l=g. This proves (98.1), including singular or indefinite K. In the polynomial test of S81/R96 replace \(z-\eta J\) by \(z(1-\zeta z)-\eta J\) and make no other change.

These are angular bounds, not a classification or a claim that the mixed trial suffices.

## R99. Explicit shifted angular prices at ζ=2/5

Take exactly the hypotheses of R96. The following table certifies the conclusion of R98 with ζ=2/5. Columns have the same meanings and order as R96, omitting \(y_*\).

    n b₀ b₁ C* η γ₀ δ γ₁ A β₀ β₁
    10 0.455 0.47 2.522 0.2475 0.15386 0.05191 -0.02908 0.072 0.182 1.823
    10 0.47 0.49 2.484 0.25153 0.15934 0.05665 -0.03127 0.066 0.191 1.734
    10 0.49 0.5 2.43 0.2565 0.16447 0.06338 -0.0352 0.056 0.205 1.615
    10 0.5 0.52 2.401 0.2595 0.1701 0.06782 -0.03704 0.053 0.212 1.562
    10 0.52 0.58 2.343 0.26631 0.18567 0.07813 -0.03978 0.048 0.226 1.47
    11 0.455 0.47 2.458 0.2425 0.1661 0.05864 -0.03006 0.066 0.187 1.77
    11 0.47 0.49 2.415 0.2465 0.17281 0.06498 -0.03304 0.06 0.197 1.679
    11 0.49 0.5 2.353 0.2515 0.17737 0.07202 -0.03686 0.049 0.213 1.554
    11 0.5 0.52 2.322 0.2545 0.18257 0.07638 -0.03834 0.045 0.221 1.5
    11 0.52 0.578 2.261 0.2605 0.20057 0.08899 -0.04236 0.039 0.236 1.406
    12 0.455 0.47 2.393 0.2375 0.17786 0.06489 -0.03097 0.06 0.193 1.717
    12 0.47 0.49 2.344 0.2415 0.18514 0.07245 -0.03446 0.053 0.204 1.621
    12 0.49 0.5 2.278 0.2465 0.18862 0.07901 -0.03775 0.04 0.222 1.495
    12 0.5 0.52 2.247 0.2495 0.19537 0.08546 -0.04031 0.036 0.23 1.441
    12 0.52 0.555 2.193 0.2555 0.20971 0.09732 -0.05137 0.026 0.247 1.344
    11 0.52 0.555 2.261 0.2595 0.19599 0.08766 -0.04352 0.037 0.237 1.397
    11 0.555 0.578 2.182 0.2705 0.22356 0.10837 -0.09731 0.017 0.269 1.234

For the first fifteen rows \(C_*\) is unchanged from R96; row 16 uses it by inclusion. For row 17 the R96 quartic at \(y_*=.08055\) has strictly positive coefficients and \(2/(1-10a(y_*)-a(1-10y_*))<2.182\). For each row the spectral bracket and S81 test are the same as in R96: \(d_- -d_+>.0035\) at both endpoints and the vertex lies strictly between. In the polynomial replace \(z-\eta J\) by \(z(1-.4z)-\eta J\); all degree-16 Bernstein coefficients on the same pieces exceed .000035 (minimum .0000351204… on row 13, \(d_+\)). This proves the prices; it does not assert scalar angular feasibility on its own.

## R100. Additional shifted prices for χ₄ ranks 6–9

With the same hypotheses (compact, convex, smooth, stationary \(H=u-b\), centrally symmetric, ordinarily even volume-stable) and ζ=2/5, the following prices of R98 are valid. The proof is exactly R96 followed by R99, using each row's own spectral cutoffs and \(y_*\).

    n b₀ b₁ y* C* η γ₀ δ γ₁ A β₀ β₁
    6 0.487 0.49 0.0348 2.714 0.2775 0.10492 0.0276 -0.02916 0.072 0.18 1.841
    6 0.49 0.5 0.03538 2.71 0.27928 0.10646 0.02874 -0.02983 0.072 0.181 1.829
    6 0.5 0.51 0.03738 2.697 0.28382 0.1063 0.03081 -0.0308 0.069 0.186 1.782
    6 0.51 0.515 0.0395 2.683 0.28768 0.10699 0.03303 -0.03244 0.066 0.191 1.734
    6 0.515 0.526 0.0406 2.676 0.29017 0.10906 0.03485 -0.03355 0.066 0.193 1.714
    6 0.526 0.55 0.04312 2.66 0.29612 0.11213 0.03868 -0.03517 0.065 0.198 1.671
    6 0.55 0.577 0.0492 2.624 0.30729 0.11525 0.04584 -0.03823 0.06 0.211 1.572
    7 0.476 0.48 0.03446 2.667 0.26963 0.1166 0.03462 -0.02914 0.073 0.179 1.849
    7 0.48 0.49 0.03528 2.661 0.27198 0.11695 0.03582 -0.02935 0.073 0.181 1.831
    7 0.49 0.5 0.03742 2.644 0.27624 0.11841 0.03883 -0.03106 0.07 0.186 1.779
    7 0.5 0.51 0.03968 2.628 0.28026 0.12045 0.04198 -0.03287 0.068 0.191 1.731
    7 0.51 0.515 0.04209 2.611 0.28459 0.11983 0.04444 -0.03381 0.064 0.197 1.681
    7 0.515 0.526 0.04336 2.602 0.2865 0.12352 0.04697 -0.03543 0.064 0.199 1.66
    7 0.526 0.55 0.04628 2.582 0.2895 0.12929 0.04974 -0.03664 0.063 0.205 1.614
    7 0.55 0.577 0.05345 2.536 0.2965 0.13893 0.05749 -0.04132 0.057 0.219 1.51
    8 0.467 0.48 0.03441 2.62 0.26366 0.12822 0.04203 -0.02916 0.075 0.179 1.851
    8 0.48 0.49 0.03733 2.596 0.2685 0.12985 0.04585 -0.03107 0.071 0.186 1.78
    8 0.49 0.5 0.03976 2.576 0.27131 0.13229 0.0482 -0.03229 0.068 0.192 1.727
    8 0.5 0.51 0.04235 2.555 0.2735 0.13547 0.05028 -0.03354 0.064 0.198 1.676
    8 0.51 0.515 0.04513 2.534 0.2755 0.13851 0.05267 -0.03534 0.061 0.204 1.624
    8 0.515 0.526 0.0466 2.524 0.2775 0.1403 0.05429 -0.03574 0.06 0.207 1.602
    8 0.526 0.55 0.05003 2.499 0.2805 0.14863 0.05929 -0.03855 0.058 0.213 1.554
    8 0.55 0.577 0.05863 2.443 0.2875 0.15663 0.06677 -0.04211 0.05 0.23 1.443
    9 0.4595 0.48 0.03461 2.574 0.2555 0.14191 0.04737 -0.02889 0.075 0.179 1.848
    9 0.48 0.49 0.03969 2.528 0.2605 0.14559 0.05211 -0.03167 0.066 0.192 1.727
    9 0.49 0.5 0.04246 2.504 0.2635 0.14889 0.05569 -0.03359 0.063 0.198 1.672
    9 0.5 0.51 0.04546 2.48 0.2655 0.15174 0.05749 -0.03454 0.059 0.205 1.619
    9 0.51 0.515 0.04871 2.455 0.2685 0.15407 0.06112 -0.03663 0.055 0.212 1.564
    9 0.515 0.526 0.05044 2.442 0.2695 0.15836 0.06349 -0.03804 0.053 0.215 1.541
    9 0.526 0.55 0.05451 2.413 0.27346 0.16578 0.06982 -0.04082 0.051 0.222 1.49
    9 0.55 0.577 0.06485 2.347 0.2795 0.17679 0.07954 -0.04616 0.042 0.241 1.373

For exact verification, all five ascending coefficients of the R96 quartic in \(s\) exceed .00034 in every row; \(2/[1-da(y_*)-a(1-dy_*)]<C_*\) by substitution. The quadratic \(d_--d_+\) has its vertex strictly inside each spectral interval and is positive at both endpoints. On the S81 partitions the shifted polynomial
\[
 (Az+\delta D'-Y)J^2-nz(z(1-.4z)-\eta J)^2+nYz^2J-n\delta z^4J
\]
has every degree-16 Bernstein coefficient above .000045 for both \(D'=d_-\) and \(D'=d_+\). Here \(Y=\gamma_0 z+\gamma_1D'\), \(J=1-b_1 z+z^2\) as before. Thus no ambient-rank comparison or additional free direction is needed.

## R101. A first-order gauge for the harmonic mismatch, retaining cubic degree

Even with the mixed observable the high spherical harmonics of the mismatch \(Z=\phi-\alpha f_\zeta\) may be costly in G79. Here is a way to reduce the penalty. For **any** scalar radial function \(\psi(r)\) of class \(C^1\) and \(0<\lambda<1\),
\[
 \|\Pi_2 Z\|_2^2
 \le E_\sigma\!\left[\frac{(Z+\mathcal D\psi)^2}{1-\lambda}
                   +\frac{2n}{\lambda}tG\psi^2\right],\qquad
 \mathcal D\psi=r\psi(du-tH)+\frac{G}{u}(2r\psi+t\psi').
\]
Here \(H=u-b,\ G=t-u^2\), and \(\psi'\) differentiates with respect to r. Thus the right-hand integrand may replace the mismatch square in G79, multiplied by its same positive penalty factor.

Indeed on the unit sphere take \(W=u\psi(r)\nabla_\sigma r\). It has \( |W|^2=tG\psi^2\) and \(\operatorname{div}_\sigma W=\mathcal D\psi\). For a coordinate-free verification, write the radial map as \(x(\theta)=r(\theta)\theta\); on the tangent space of the surface \(dx\,dx^\top=t(\Pi+X\otimes X/u^2)\), as follows by pulling back the Euclidean metric or inverting the derivative of radial projection. Since \(\nabla_\Sigma r=X/r\), we get \(dx(W)=rt\psi X/u\). The angular area element is proportional to \(u r^{-n}\) times surface area, so
\[
 \operatorname{div}_\sigma W=\frac{r^n}{u}\operatorname{div}_\Sigma(r^{3-n}\psi X)
 =\frac{r^3}{u}\left[\psi(d-uH)+\left(\frac{3-n}{t}\psi+\frac{\psi'}{r}\right)G\right]
 =\mathcal D\psi .
\]
For any unit \(L^2\) harmonic \(Y\) of degree two,
\[
 E_\sigma ZY=E_\sigma[(Z+\operatorname{div}W)Y+W\cdot\nabla_\sigma Y].
\]
Weighted Cauchy with \(E_\sigma|\nabla Y|^2=2n\) proves the assertion by duality. The choice of W cancels all directional curvature, which would otherwise appear in the spherical divergence. In the inequality after projection back to Gaussian surface measure, \(u(Z+\mathcal D\psi)^2\) is cubic in u plus a nonnegative coefficient times \(1/u=(u+G/u)/t\), so G84's majorant of \(G/u\) still suffices. For b-independent \(\phi,\psi\) the signed additional term is concave in b.

## R102. Same-pressure cancellation at the target sphere

For any \(R>0\) with \(2R>b\), set \(\zeta=(R^2-1)/(2R-b)\). The coordinate drift yields the exact residual identity
\[
 (2R-b)(T-\zeta M)=I-E[(x-R\nu)(x-R\nu)^\top].
\]
The last matrix inside the expectation is positive semidefinite, and its expectation has trace \(d+R^2-(2R-b)U\). Consequently
\[
 \|(T-\zeta M)^\circ\|_F^2\le (1-1/n)\left(\frac{d+R^2}{2R-b}-U\right)^2 .
\]
For \(R^2=d+bR\) this is a **quadratic** angular-price vanishing in \(R-U\). In that case \(\frac{d}{dr}f_\zeta(r,r)|_{r=R}=\rho_n(R)R(2-bR)/(n(2R-b))\), obtained by differentiating the explicit expression of R97. At the resonance \(bR=2\) the radial derivative vanishes too; the price gain alone is therefore not a rigidity argument.

### R101a. Simultaneous scalar and vector gauge

More generally, choose arbitrary \(C^1\) functions \(\Psi,\psi\) and use
\[
 \|\Pi_2 Z\|_2^2\le E_\sigma\left[
 \frac{(Z+2n\Psi+\mathcal D\psi)^2}{1-\lambda}
 +\frac{2ntG}{\lambda u^2}(u\psi-\Psi')^2\right].
\]
This follows from R101 by replacing \(W\) in the dual pairing with \(W-\nabla_\sigma\Psi\) and using \(E_\sigma[\nabla_\sigma\Psi\cdot\nabla_\sigma Y]=2nE_\sigma[\Psi Y]\). It is again cubic after multiplication by u, plus a nonnegative coefficient times \(1/u\). The natural choice \(\psi=\Psi'/r\) for \(\Psi\in C^2\) yields a gradient loss proportional to \(G(r-u)^2\) before angular denominators, vanishing cubically at \(u=r\). The shifted mismatch then reads
\[
 Z+2n\Psi+(du-tH)\Psi'+(G/u)(\Psi'+r\Psi'').
\]
On \(u=r\) the gauge reduces to the action \(2n\Psi+r(d-r^2+br)\Psi'\); at the same-pressure sphere the first-derivative coefficient of this action is \(2-bR\), explaining the sensitivity near the stability edge.
