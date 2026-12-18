# B182. A geometric dual for the odd Jacobi test

**Scope.** This note supplies a density-free lower bound on the translation-free part of the odd fields in V186. It does not exclude a remaining pressure, dimension, or curvature profile. The idea is to compare the square of a support function to ambient quadratic forms on the Gauss sphere, with an intrinsic version that cancels the skew part exactly.

Let \(M=\partial K\) be a compact smooth centrally symmetric strictly convex stationary Gaussian boundary with positive definite outward shape operator \(A\), tangent dimension \(d\), support \(u=\langle Y,\nu\rangle>0\), and \(H=u-b\). Write \(X=Y-u\nu\) and let \(E\) be the normalized Gaussian area. Functions on the Gauss sphere may also be viewed as functions on \(M\). For a smooth \(F\) on the range of \(u\), let \(f=F(u)\), \(h=F'\), and use the V186 field \(W=h(u)X+2F(u)\nu\).

## 1. The projection to translations is a support-function regression

On the Gauss sphere, \(\nabla_S u=X\). Hence
\[
 W=\nabla_S f+2f\nu=\nabla_{\mathbb R^{d+1}}\big[\,|z|^2 f(z/|z|)\,\big]_{\lvert z\rvert=1}.
\]
An arbitrary matrix \(C=S+T\) decomposes into its symmetric and skew parts. For \(Q(\nu)=\tfrac12\nu^\top S\nu\),
\[
 W-C\nu=\nabla_S(f-Q)-T\nu+2(f-Q)\nu.                 \tag{182.1}
\]
In particular a quadratic \(f\) is absorbed exactly into the translation projection, and if \(f=u^2/2\) this means the core is an ellipsoid. The normal part alone gives
\[
 \inf_C E|W-C\nu|^2\ge 4\inf_Q E(f-Q)^2 .
\]

If the Gauss-map pushforward of \(E\) has lower density \(m>0\) against normalized spherical area \(d\omega\), there is also the uniform-sphere estimate
\[
 \inf_C E|W-C\nu|^2\ge
 4(d+4)m\,\|\Pi_{\ge4} f\|^2_{L^2(d\omega)} .        \tag{182.2}
\]
Indeed \(T\nu\) is divergence-free against \(d\omega\), while the eigenvalue of \(-\Delta_{S^d}\) on degree four is \(4(d+3)\). Since \(f\) is even and the \(Q\)'s contain exactly degrees zero and two, apply the spherical spectral inequality to (182.1). The density floor in (182.2) need not be uniform in a family.

## 2. Intrinsic dual without a density floor

With derivatives on \(M\), put
\[
 \langle g,\psi\rangle_1=E[\nabla_M g\cdot\nabla_M\psi+4g\psi],\qquad
 D(\psi)=E[|A\nabla_M\psi|^2+4\psi^2].
\]
For every nonzero smooth \(\psi\) satisfying \(\langle Q,\psi\rangle_1=0\) for all the above quadratics,
\[
 \boxed{\displaystyle
 \inf_C E|W-C\nu|^2\ge
 \frac{\langle f,\psi\rangle_1^2}{D(\psi)} .}        \tag{182.3}
\]
The skew cancellation (S98zzh, also rederived by Variations) is \(\operatorname{div}_\gamma(A T\nu)=0\). In fact Codazzi and stationarity give \(\operatorname{div} A=\nabla H=AX\); the remaining derivative contributes \(\operatorname{tr}(ATA)=0\); the Gaussian drift cancels \(\nabla H\cdot T\nu\). Pair (182.1) with \(A\nabla_M\psi+2\psi\nu\), use \(\nabla_M(f-Q)=A\nabla_S(f-Q)\), integrate the skew part to zero, and apply Cauchy. These steps neither invert \(A\) in the integral nor compare the density to the uniform sphere.

Choose \(\psi=f-P_1f\), with \(P_1\) the \(\langle\cdot,\cdot\rangle_1\)-orthogonal projection onto the quadratic span. Unless \(\psi=0\), (182.3) is
\[
 \inf_C E|W-C\nu|^2\ge
 \frac{\|\psi\|_1^4}{E[|A\nabla_M\psi|^2+4\psi^2]}.
\]
For example a pointwise cap \(A\preceq L I\) makes this at least \(\|\psi\|_1^2/\max(1,L^2)\), but the actual denominator permits an averaged curvature price with no cap assumption.

## 3. The resulting condition on a near-ellipsoidal defect

Under the spare-line and odd-gap hypotheses of V186 with gap \(\mu>0\), take \(F(u)=u^2/2\), so \(W=uY\), and use its residual \(\mathcal J_1 W=(bI-2A)X\). The above test gives
\[
 \mu\,\frac{\langle u^2/2,\psi\rangle_1^2}{D(\psi)}
 \le E[u\,\langle(bI-2A)X,X\rangle]
 \le \mu^{-1}E|(bI-2A)X|^2.                        \tag{182.4}
\]
This relates the balance of weak and strong curvature to a measurable nonquadratic support defect. The identity and upper bound in (182.4) are from V186; the new ingredient here is the intrinsic lower bound (182.3). No estimate yet makes (182.4) inconsistent with the localized weak-axis condition of V185. In particular, a numerical comparison using an assumed positive uniform Gauss density floor would not suffice.

Checks: the spherical projection and harmonic constant were cold-read by Variations. Stability independently checked the intrinsic denominator and the skew cancellation, including the the zero-residual case quadratic case, where the product inequality is interpreted without division. The result is an analytic identity and inequality, with no enumeration or scalar replay.
