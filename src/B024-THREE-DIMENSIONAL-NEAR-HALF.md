# B024. The exact three-dimensional ball profile holds in an open interval about half mass

**Statement (probability Gaussian perimeter).** There is an \(\epsilon>0\) such that in \(\mathbb R^3\), for every \(|m-\tfrac12|<\epsilon\), the minimum perimeter of an origin-symmetric set of Gaussian mass \(m\) is \(j_3(\max(m,1-m))\). The unique minimizer modulo null sets is the centered ball of mass \(m\) for \(m>\tfrac12\), and the exterior of the centered ball of mass \(1-m\) for \(m<\tfrac12\). At half mass both orientations minimize. Neither the size of this interval nor the entire three-dimensional profile is established. This uses V29/B023 at the seed, not Viana or Chen.

## 1. A BV continuation principle for compact ball seeds

Let \(f_n\) and \(F_n\) be the density and distribution function of \(\chi_n\); write \(j_n=f_n\circ F_n^{-1}\). Suppose an origin-symmetric minimum-perimeter problem at some seed mass has only centered balls or their complements as minimizers, and each corresponding ball has radius \(\rho\) with \(\rho^2<n+1\). A sequence of minimizers at masses tending to the seed can have no nonball/nonexterior terms arbitrarily close to the seed.

Indeed, the centered ball and exterior competitors show the appropriate limsup bound on perimeter. Uniform Gaussian BV bounds, local Euclidean BV compactness and Gaussian tightness give a subsequence converging in Gaussian measure, with perimeter no greater than the liminf. The limit is a minimum at the seed. After passing to a subsequence and complementing every term if necessary, the limit is the centered ball \(B_\rho\). Denote the resulting sequence by \(E_j\) and its masses by \(m_j\). Perimeters are uniformly bounded.

Fix an odd, smooth, compactly supported radial field \(X(x)=\eta(|x|)x\), with \(\eta\ge0\), positive at \(\rho\), supported in a narrow annulus near \(\rho\). Its flow preserves origin symmetry. The derivative of Gaussian mass at time zero for \(B_\rho\) is the positive flux \(\eta(\rho)\rho f_n(\rho)\). For \(E_j\), the derivative is \(\int_{E_j}\operatorname{div}_{\gamma}X\,d\gamma\), which converges to that flux. In fact the same positive lower bound holds uniformly for small flow times and all large \(j\): pull back the time derivative of the smooth weighted Jacobian and use compact support and uniform continuity in time. For any modified set agreeing with \(E_j\) on the support neighborhood of the flow, the mass change under that flow is identical. Thus a sufficiently small change in mass made elsewhere can be corrected with time and extra perimeter bounded by a constant times the mass change. The perimeter bound follows from the tangential Jacobian and density change on the compact support, where the modified set has exactly the bounded original perimeter. These estimates hold also after complementing the sequence.

## 2. Clearing two collars

Choose thin fixed radial collars, one strictly inside the limiting sphere and one outside, both disjoint from the correcting flow. In a collar with middle radius \(r\), put \(A_t=\{x:||x|-r|<t\}\) for \(0<t<T\), with \(A_T\) contained in that collar. Let \(D_j=E_j^c\) in the inner collar and \(D_j=E_j\) in the outer collar, and \(v_j(t)=\gamma(D_j\cap A_t)\). By convergence \(v_j(T)\to0\). Remove the wrong phase in \(A_t\), then correct the volume by the fixed flow. This operation preserves symmetry because \(A_t=-A_t\). For almost every \(t\), weighted BV slicing gives
\[
 P_\gamma(D_j;A_t)\le v_j'(t)+C v_j(t).
\]
Here the new boundary is at the two collar faces, with total weighted trace \(v_j'(t)\) by coarea, and \(C v_j(t)\) pays the volume correction. For the same \(t\), \(P_\gamma(D_j\cap A_t)=P_\gamma(D_j;A_t)+v_j'(t)\). Euclidean isoperimetry on the compact annulus, with upper and lower Gaussian density bounds there, then gives
\[
 c\,v_j(t)^{(n-1)/n}\le 2v_j'(t)+C v_j(t)
\]
for a fixed \(c>0\). For large \(j\), absorb the last term into half the left side, uniformly in \(t\). If \(v_j(T/2)>0\), the derivative of \(v_j(t)^{1/n}\) on \((T/2,T)\) is bounded below by a strictly positive \(j\)-independent constant. This contradicts \(v_j(T)\to0\). Thus the narrower inner collar is full and the narrower outer collar empty, modulo null sets.

## 3. Trimming cannot improve on a trapped ball

Take radii \(a<\rho<b\) in the two cleared collars. Form \(E_j^\sharp\) by filling holes \(H_j=B_a\setminus E_j\) and deleting satellites \(S_j=E_j\setminus B_b\). If \(h_j=\gamma(H_j)\), \(s_j=\gamma(S_j)\), then both tend to zero, \(m_j^\sharp=m_j+h_j-s_j\), and
\[
 P_\gamma(E_j)=P_\gamma(E_j^\sharp)+P_\gamma(H_j)+P_\gamma(S_j).
\]
There are no new interface terms, since each trim is made strictly inside a clean collar. All sets here are interpreted modulo null sets and have finite perimeter. With \(a,b\) sufficiently close to \(\rho\), the G2 strict thin-annulus comparison gives \(P_\gamma(E_j^\sharp)\ge j_n(m_j^\sharp)\), with equality only for the centered ball. Its sufficient inequality reduces in the zero-width limit to \((\rho^2+n-1)/(2n)<1\), exactly the assumed bound. Ordinary Gaussian isoperimetry gives \(P_\gamma(H_j)\ge\varphi(\Phi^{-1}(h_j))\) and the same for \(S_j\), increasing in ratio to their masses without bound as those masses tend to zero. Local Lipschitz continuity of \(j_n\) absorbs the change \(m_j^\sharp-m_j\):
\[
 P_\gamma(E_j)\ge j_n(m_j)-L(h_j+s_j)+P_\gamma(H_j)+P_\gamma(S_j).
\]
If either defect volume is positive, this is strictly greater than \(j_n(m_j)\) for large \(j\), which contradicts the same-mass centered ball competitor. If both vanish, the strict G2 equality case forces \(E_j\) itself to be a centered ball. This rules out any offending sequence.

## 4. Apply the principle in three dimensions

At \(m=\tfrac12\), V29/B023 classifies both orientations, with median radius \(\rho=F_3^{-1}(\tfrac12)\). The elementary Gaussian tail estimates \(x\varphi(x)/(1+x^2)<\overline\Phi(x)<\varphi(x)/x\) in the identity \(F_3(r)=1-2\overline\Phi(r)-2r\varphi(r)\) give \(\sqrt2<\rho<2\). Thus the local comparison is strict. Also \(j_3'(\tfrac12)=2/\rho-\rho<0\). After shrinking the interval, \(j_3\) is decreasing there; between the two orientations, the one coming from the larger-mass ball has strictly smaller perimeter unless \(m=\tfrac12\). This establishes the statement, with no computer proof, smooth convergence, stability argument or implicit-function theorem in the continuation.

**Audit and limitation.** Geometry and Stability independently checked the volume-correction and collar-clearing argument (both localized balls and radial-annulus variants), strict trimming, and the orientation. The compactness of the seed sphere is essential to the uniform collar argument as stated. No automatic extension to noncompact cylinder seeds or across a transition to a competing shape is asserted.
