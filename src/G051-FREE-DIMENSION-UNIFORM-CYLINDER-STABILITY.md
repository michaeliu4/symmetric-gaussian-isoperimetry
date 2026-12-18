# G51. Uniformity in the entire free Gaussian dimension

**Claim.** In G50 for a fixed positive integer \(k\), the constants \(c,\varepsilon\) can be chosen simultaneously in **all** dimensions \(n\ge\max(k,2)\), for radii in a fixed compact subinterval of \(\sqrt{k-1}<\rho<\sqrt{k+1}\) when \(k\ge2\), or \(0<\rho<\infty\) when \(k=1\). There is no claimed uniformity as the active rank grows or as a spectral threshold is approached. This uniformity follows equally from Stability S51, with fewer ingredients there. We give the details for both methods.

The proof again uses arbitrary sequences, now allowing the number \(\ell=n-k\) of free coordinates to vary. Pass to a converging subsequence of radii when needed. The following points justify every dimension-dependent passage in G49–50 or S51.

1. **Alignment.** With \(\Delta=E\triangle K\), the operator norm of the moment perturbation is at most \(\sqrt{3\gamma(\Delta)}\). Indeed test against \((v\cdot x)^2\) for an arbitrary unit vector \(v\) and use its fourth Gaussian moment. By the gap \(\rho F/k\), each unit eigenvector \(v\) of the lower \(k\)-cluster has free component of norm at most \(2\sqrt{3\gamma(\Delta)}/(\rho F/k)\) for small enough \(\gamma(\Delta)\): project the eigenvector equation onto the original free plane. Hence the difference of active projections tends to zero also in Hilbert–Schmidt norm since its squared norm is twice the sum of the squared free components of a lower orthonormal eigenbasis. For projections \(P_1,P_2\) the expectation of \(|(P_1-P_2)x|^2\) is this squared norm. Thus the two cylinder indicators agree in measure asymptotically by the triangle inequality, Markov's inequality and the uniform bounded density of \(|P_1 x|\) near \(\rho\). All these estimates use \(k\), not \(\ell\).

2. **Mixed eigenspace removal.** Instead of summing a dimension-dependent collection of individual estimates, test the entire mixed block against \(\theta^\top B y\) for an arbitrary \(k\times\ell\) matrix of Frobenius norm one. The \(L^2(\mu)\) norm of this probe is \(1/\sqrt k\), since \(E_\theta\,\theta\theta^\top=I/k\). Conditional on \(\theta\), the probe is Gaussian with variance at most one. Thus the residual in G49's Cauchy estimate is bounded by
\[
 C_{\zeta}\left(\int_\Delta (1+r)^2|\theta^\top B y|^2\,d\gamma\right)^{1/2}
 \ \le\ C'_{\zeta,k}\gamma(\Delta)^{1/4}
\]
after extracting \(\sqrt G\). This controls the entire orthogonal projection in (49.1) up to the fixed factor \(\sqrt k\). The mean bound is unchanged. For S51 one can instead use the corresponding \(o(\sqrt N)\) estimate with \(\Phi\), again using the entire probe.

3. **Base gradient and spectra.** Bochner's short-time gradient estimate is dimension-independent. Alternatively, for the Mehler derivative use the supremum over unit directional derivatives and the absolute first moment of the one-dimensional standard Gaussian; no norm of a full \(\ell\)-dimensional Gaussian is needed. The compact sphere and its constants have fixed dimension \(k-1\). All product spectral gaps depend on \(k,\rho\) only. The smooth finite-time fields are used separately in each ambient dimension, and the \(t\)-limits inside (50.3) or S51 are taken at each fixed set. No uniform estimates on higher derivatives are needed.

4. **S51 tails and remaining estimates.** Ordinary Gaussian isoperimetry has dimension-independent profile, so S51's \(\int_\Delta\Phi=o(N)\) is uniform. All radial Taylor comparisons, BV slicing, orientation-defect estimates and the quadratic inequalities are scalar and have constants depending only on the rank and compact radius interval. This proves the claim directly via S51.

5. **Replacing G50's compactness for a separate proof.** The only further issue in G50 is (50.2). Here \(h\) satisfies \(\|h\|_1\le C_\delta G,\ \|h\|_2\le C\sqrt G\), with \(G\to0\). For a fixed eigenvalue cutoff \(R\), the product subspace with eigenvalues \(\le R\) has a uniform \(L^2\)-to-\(L^4\) norm bound, despite varying dimension. Indeed expand in a fixed finite angular orthonormal system up to the largest required degree. Every coefficient is a Gaussian polynomial of degree at most \(\lfloor R\rfloor\) in the free variables, satisfying the standard Gaussian hypercontractive inequality \(\|p\|_4\le3^{\deg(p)/2}\|p\|_2\). Sum by triangle and Cauchy over the fixed angular basis. By duality the norm of the low-frequency projection of \(h\) is therefore at most \(C_{R,k}\|h\|_{4/3}\le C'_{R,k,\delta}G^{3/4}\). On the remaining modes the heat operator at time \(\tau>0\) has norm at most \(e^{-\tau R}\). It follows that
\[
 \limsup_{G\to0} \frac{\langle h,P_\tau h\rangle}{G}
               \le C e^{-\tau R}.
\]
Send \(R\) to infinity after taking this limit. This proves (50.2) uniformly. The remaining radial small-set isoperimetry in G50 is in fixed dimension \(k\), which completes the second proof.

The strict-gap quantitative result for \(k=n\) is already a theorem of D. A. La Manna, [Local minimality of the ball for the Gaussian perimeter](https://cvgmt.sns.it/media/doc/paper/3335/local@minimality@of@the@ball.pdf), Theorem 1. The extension and uniformity here concern noncompact cylindrical factors; no claim of historical priority is made.

**Consequence for the infinite-dimensional infimum.** If a cylindrical winner of fixed rank and strict gap at one mass is under consideration, any sequence of symmetric sets (even in growing dimension) whose masses approach that mass and whose perimeters lie strictly below the same-mass branch must stay a definite Gaussian \(L^1\) distance away from the entire rotation orbit. This is an isolation statement, not a compactness theorem forcing convergence toward such an orbit.

