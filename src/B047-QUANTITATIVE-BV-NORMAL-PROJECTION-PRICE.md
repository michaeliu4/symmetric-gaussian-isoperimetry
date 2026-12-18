# B047. Quantitative BV price for concentrating the normal on a low-dimensional subspace

Let \(E=-E\) be a Gaussian finite-perimeter set of mass \(m\in(0,1)\), with probability-normalized perimeter \(P\). For a fixed subspace \(L\) of dimension \(1\le\ell\le N\) with orthogonal complement \(L^\perp\), write
\[
 e=\int_{\partial^*E}|\nu_{L^\perp}|\,dP_\gamma,\qquad I_\ell
 =\text{the true symmetric Gaussian profile on }L.
\]
Then
\[
 \boxed{\quad \sqrt{P^2-e^2}\ \ge\
    I_\ell(m)\left(1-\frac{\sqrt{\pi/8}}{m(1-m)}e\right).\quad}      \tag{47.1}
\]
No stationarity, convexity, regular curvature, or ambient-to-effective-rank relation is needed. In particular if \(P<I_\ell(m)\) then the mass-weighted omitted first moment satisfies
\[
 e\ge \sqrt{8/\pi}\,m(1-m)\bigl(1-P/I_\ell(m)\bigr);
\]
the normalized omitted second moment is at least \((e/P)^2\).

**Proof.** Let \(p(z)=\gamma_{L^\perp}(E_z)\) be the conditional slice mass for \(z\in L\). It is even. Projection of the Gauss–Green measure gives \(|D_\gamma p|(L)\le\int_{\partial^*E}|\nu_L|\,dP_\gamma\). By the triangle inequality on the two-vector \((|\nu_L|,|\nu_{L^\perp}|)\) this upper bound is at most \(\sqrt{P^2-e^2}\). Slicing perpendicular to \(L\) gives integral fiber perimeter \(e\). By ordinary Gaussian isoperimetry each fiber costs at least \(\sqrt{8/\pi}\,p(1-p)\): for \(p=\Phi(a)\),
\[
 4p(1-p)=1-\Pr(|G|\le |a|)^2\le e^{-a^2/2}
\]
because the centered disk of radius \(|a|\) lies inside \([-|a|,|a|]^2\) for the independent standard Gaussian pair, and its outside mass is \(e^{-a^2/2}\). Therefore \(\int p(1-p)d\gamma_L\le\sqrt{\pi/8}\,e\).

For \(0<t<1\) put \(m_t=\gamma_L(p>t)\). Gaussian BV coarea and central symmetry give
\(|D_\gamma p|(L)\ge\int_0^1 I_\ell(m_t)\,dt\).
The layer-cake identity gives \(\int m_t\,dt=m\), and Jensen and integration in t give
\[
 \int_0^1|m_t-m|\,dt
 \le \int\int_0^1 |\mathbf1_{p(z)>t}-p(z)|\,dt\,d\gamma_L(z)
 =2\int p(1-p)\,d\gamma_L.
\]
By the two chord bounds from concavity and the vanishing endpoint values, the loss \(I_\ell(m)-I_\ell(m_t)\) is at most \(I_\ell(m)(m-m_t)_+/m+I_\ell(m)(m_t-m)_+/(1-m)\). The positive and negative deviations have equal integrals, so the integrated loss is at most \(I_\ell(m)\int p(1-p)d\gamma_L/[m(1-m)]\). Combining gives (47.1).

**Example and scope.** At half, Milman's planar theorem gives \(I_2(1/2)=\sqrt{2\log2}/2>1/\sqrt\pi\). Thus if \(P\le1/\sqrt\pi\), for every two-plane the average omitted squared normal is bounded below by the explicit positive constant
\[
   \tfrac12\left(1-\sqrt{\tfrac{2}{\pi\log2}}\right)^2.
\]
The same method gives a positive uniform constant on any closed mass range with \(I_2(m)\) strictly above the assumed perimeter budget. This is a direct near-half quantitative alternative to qualitative projected-indicator compactness. It complements the stationary all-mass methods in [T117](T117-SIGNED-PLANAR-PROJECTION-BY-INVARIANT-NORMAL-TRANSPORT.md) and [Rank R126](RANK-R126-PLANAR-PROJECTION-EXCLUSION.md), rather than replacing them away from the relevant perimeter gap. The result is an elementary reduction, not a new bound on the full profile.

**Internal review.** Transport independently checked the disintegration, disk-inside-square constant, balanced chord deviations, and half-mass constant.
