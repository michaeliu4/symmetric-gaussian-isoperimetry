# R125. A coercive pressure inequality by discrete normal compression and a relative drift cutoff

**Theorem (under the stated assumptions; constants absolute but non-effective).** Under the V43 assumptions — smooth compact centrally symmetric convex body in dimension \(d+1\), stationary \(H=u-b\) and stable against even volume-preserving variations — there are \(b_0,\eta>0\) and \(d_0\) such that when \(0<b<b_0,\ d\ge d_0\),
\[
  P+b(\gamma(K)-1/2) \ \ge\ C+\eta P\,\mathcal B,\qquad
  \mathcal B=E\left[(1+s)(s-s_*(x))^2+V+
                 \operatorname{lin}_x(C_j-C)\right].          \tag{125.1}
\]
Here all symbols except \(\mathcal B\) are R124's: \(s=|A|,\ q=s^2,\ a=A/s,\ x=\operatorname{tr}a^3,\ V=\operatorname{tr}a^4-x^2,\ s_*^2+bxs_*=1\), \(C=\min_{j\le d} C_j(b)\) over positive integers and \(\operatorname{lin}_x\) interpolates at adjacent nodes \(v_j=1/\sqrt j\). In particular the relative bound remains valid through ties, at arbitrarily fast approach to a round spectrum, and for arbitrarily small \(b\sqrt d\). It includes a cubic curvature tail. Equality with the value C forces a sphere at the minimizing rank: all principal curvatures are then pointwise either zero or the same positive constant (rank locally constant), and a compact convex hypersurface has an elliptic point by tangency to a containing sphere.

This strengthens the pressure comparison in V43 in large dimensions and gives a different proof. No rate extraction, alignment, lower bound on the scaled pressure, trichotomy at a geometric threshold, or eigenmode instability argument is required. The only earlier large-dimension compactness input used below is the *qualitative* V41 §§1–2 / V42 stationary-projection argument. The normal test is R116/R120/R124. The relative high-curvature hinge is joint with Variations. This is a small-pressure statement, not a moderate-pressure or arbitrary-profile theorem.

## 1. Qualitative input

Suppose (125.1) fails with \(d\to\infty,\ b\downarrow0,\ \eta\downarrow0\). We use \(E\) for the normalized Gaussian boundary expectation, \(m=Es,\ U=Eu,\ z=u/U-1,\ K_0=|\nabla A|^2-|\nabla s|^2\), with intrinsic differentiation. By the maximum principle as in V41, \(s>0\). For \(D=\Delta_\Sigma-X^\top\cdot\nabla\), \(L=D+1+q\) and \(Q(g)=-Eg Lg\), ordinary even stability says \(Q_c(g)=Q(g-(Eg)u/U)\ge0\). The equations are
\[
 DA=(1-q)A-bA^2,\quad Ds=-s\delta+K_0/s,\quad
 \delta=q-1+b s x,\qquad Du=(1-q)u-b.
\]
In particular
\[
 \begin{split}
 L_u:=1-Eq-b/U&=E(q-1)z,\quad Q_c(1)=L_u-2Ez^2,\\
 Q_c(1,g)&=E(1-q)g-(Eg)b/U+2E[(g-(Eg)u/U)z],\\
 Q_c(s)+2E(s-mu/U)^2+E K_0&=b E x s^3-m^2 b/U .
 \end{split}                                                   \tag{125.2}
\]
Hence \(Eq\le1,\ Es^3=O(1)\) already, since polarization with \(s\) gives \(Es^3\le m+O(\sqrt{b Es^3})\). Thus \(\mathcal B=O(1)\) and by the assumed failure
\(P\le 1/\sqrt\pi+o(1)\), using \(C\to1/\sqrt\pi\) by the peak formula and Stirling (V43 §1).

V42 §§1–2 therefore provides the projection exclusion used by V41 §§1–2. In detail V42 first has \(\max(\gamma(K),1-\gamma(K))\le1/\sqrt2+o(1)\); by the supporting-slab inclusion \(\Pr(|Z|\le u)\ge\gamma(K)\) for a scalar standard Gaussian Z, this also gives a uniform positive lower bound for the inradius and hence \(U\), so \(b/U=o(1)\). These support bounds are needed only after obtaining \(Es^3=O(1)\) and the perimeter upper bound. Now projection to one or two dimensions with vanishing omitted normal energy would give a positive-mass proper convex stationary zero-pressure limit with perimeter at most \(1/\sqrt\pi\), impossible there. These arguments require only the stated limiting upper bound, not a strict inequality at individual indices. V41 §§1–2 now give \(m\to1,\ Es^3\to1\); in particular \(s\to1\) in \(L^3\). Also \(x\to0\) in probability. Indeed for the actual-product Y of R124,
\[
                 E(1-Y)\le o(\mathcal B).                       \tag{125.3}
\]
Weighted arithmetic-geometric means bound Y above by the weighted sum, with weights \(a_i^2\), of V43's scalar factors with \(1/\sqrt\pi\) replaced by C. The factors are uniformly bounded and at \(s=1,b=0,C=1/\sqrt\pi\) are at most one, strictly below for every parameter \(a_i>0\) by V43 §1. Thus \(E\sum a_i^2 1_{a_i>\epsilon}\to0\) for every fixed \(\epsilon>0\), proving the assertion. It follows that \(\mathcal B\to0\); it is strictly positive for a failure by the equality observation above.

## 2. Relative Kato and support costs

We prove
\[
         E K_0+\operatorname{Var}s+\operatorname{Var}x+L_u
                     = O(\mathcal B).                           \tag{125.4}
\]
Write \(\bar x=Esx/m\), with \(Esx=E(sx)\). Since \(s^2|\nabla x|^2\le9 K_0\), ordinary stability on \(s(x-\bar x)\) gives by the ground-state transform
\[
 E[(2s^2-bxs^3+K_0)(x-\bar x)^2]\le9E K_0.
\]
All \(E[s^3;s>2]\) and \(\Pr(s<1/2)\) are \(O(\mathcal B)\) by definition. Consequently
\[
 \operatorname{Var}x=O(E K_0+\mathcal B),\qquad
 \operatorname{Var}s=O(\mathcal B+b^2 E K_0)
\]
by the \(O(b)\) Lipschitz bound on \(s_*\). We also have the directly centered identity
\[
 0\le Q(s-m)=b E x s^3-E K_0-2\operatorname{Var}s
              -m^2(1-Eq)+2m\operatorname{Cov}(q,s).
\]
Here \(\operatorname{Cov}(q,s)=E(s+m)(s-m)^2=O(\mathcal B+b^2 E K_0)\), and
\(E x s^3=m^2 E(sx)+O(\mathcal B+ E K_0)\) by bounding the tail \(s>2\) separately and using Cauchy on \(E[x(s-m)]\). Hence
\[
                       E K_0\le m^2 E\delta+O(\mathcal B+b E K_0).
\]
To bound \(E\delta\), let \(w_0(x)=w(s_*(x),x)=L(x)\) of R124, extended as a uniformly positive bounded Lipschitz function beyond a fixed small x. By (124.3) and (125.3), \(E[w_0\delta]\le O(\mathcal B)\): in the good region the replacement of w costs \(O((s-s_*)^2)\). On the complementary region \(|s-1|\ge\epsilon\) or \(x\ge\epsilon\), \(E[1+s^3;\text{complement}]=O_\epsilon(\mathcal B)\); this uses the positive gap \(C_j-C\) for \(v_j\ge\epsilon/\sqrt2\), by the strict peak inequality. Since \(|\delta|\le C(1+s)|s-s_*|\), splitting at \(s=2\) gives
\[
 |\operatorname{Cov}(w_0,\delta)|
       \le C\mathcal B+C\sqrt{\mathcal B(E K_0+\mathcal B)}.
\]
Young's inequality proves \(E K_0=O(\mathcal B)\), whence both variances are \(O(\mathcal B)\). Conversely \(E s\delta=E K_0/s\ge0\), and \(|\operatorname{Cov}(s,\delta)|\le C\mathcal B\) by the same split. Thus \(|E\delta|=O(\mathcal B)\).

For the last term in (125.4), if \(U\ge\sqrt d/10\), use \(L_u=E(q-Eq)z\) on \(s\le2\) with \(2Ez^2\le L_u\), and \(|z|\le C(1+s)\) elsewhere by \(u\le b+\sqrt d\,s\). This gives \(L_u\le C\sqrt{\mathcal B L_u}+C\mathcal B\). Otherwise R27's trace bound \(U\ge b(d+3)/3\) implies \(b\le d^{-1/2}=:x_0\). In this case
\[
 E(sx)\le4x_0+C\sqrt{\mathcal B}.
\]
Indeed \(C_j-C\ge c v_j^2\) whenever \(v_j\ge4x_0\): use \(C\le C_d\) and \(C_j=\pi^{-1/2}[1+b^2/6+(v_j-b)^2/12+o(v_j^2+b^2)]\) from V43 §1, or the strict fixed-node gap away from zero. Interpolation bounds \(E(x-4x_0)_+^2\), yielding the estimate since \(Eq\le1\). Hence \(L_u=-E\delta+b(E(sx)-1/U)\le C\mathcal B+b(C\sqrt{\mathcal B}-6x_0)=O(\mathcal B)\) by Young. This proves (125.4).

## 3. Rare-event and high-curvature improvement

For every fixed \(\epsilon>0\),
\[
 E[1+s^3;\ |s-1|>\epsilon\ \text{or}\ x>\epsilon]
                     =o_\epsilon(\mathcal B).                  \tag{125.5}
\]

First the probability alone is \(o_\epsilon(\mathcal B)\). In fact take a scalar cutoff f equal to zero if \(|s-1|\le\epsilon/2\) and \(x\le\epsilon/2\), one if either deviation exceeds \(\epsilon\), interpolating as the maximum of the two piecewise linear ramps (it suffices to consider small \(\epsilon\)). Its gradient energy is \(O_\epsilon(\mathcal B)\) by (125.4): where it varies, s is bounded away from zero and \(\|a\|_{\mathrm{op}}\le x^{1/3}\) is small. Thus \(|\nabla s|^2\lesssim K_0\) by Codazzi and \(s^2|\nabla x|^2\le9K_0\). On \(\sqrt2\Sigma\), Brendle's logarithmic Sobolev inequality (arXiv:1908.10360, Cor. 2) applied to the square gives after normalization
\[
 \operatorname{Ent}(f^2)
    \le 2E|\nabla f|^2+[\log(\sqrt{2\pi}P)+b^2/2]Ef^2 .
\]
Use Lipschitz approximation or regularization by a positive constant. The entropy is at least \(Ef^2\log(1/\Pr[f\ne0])\) by Jensen, and this support probability tends to zero. This proves the probability estimate and trivially handles s in any fixed bounded range.

Next let \(M=\|A\|_{\mathrm{op}}\) and \(h=(M-r)_+\) for a fixed small threshold \(r>0\). The weak chain rule for a convex function (or smooth convex approximation, using compactness in each fixed dimension) gives
\[
 Dh\ge 1_{M>r}[(1-q)M-bM^2].
\]
At a multiple top eigenvalue every supporting functional of M gives the same drift, and at a hinge equality the zero subgradient may be used. Thus
\[
 Q(h)\le E[ -2h^2-h r(1-q)+b h M^2;M>r ].
\]
For \(s\le2\) the event \(M>r\) costs \(o_r(\mathcal B)\) by the probability estimate since \(x\ge(M/s)^3\). For \(s>2\) we have \(E[s^3;s>2]=O(\mathcal B)\), and \(E[(1+s^2);s>2]=o(\mathcal B)\) by Hölder. In particular \(E h^2=o_r(\mathcal B)\), \(E h=o_r(\mathcal B)\). By (125.2), correcting h by \((Eh)u/U\) costs \(o_r(\mathcal B)\), as \(L(u/U)=2u/U-b/U\) and \(E(u/U)^2\le 3/2\). Hence
\[
           0\le Q_c(h)\le C r\mathcal B+o_r(\mathcal B)
\]
with C independent of r. Polarize against \(Q_c(1)\le L_u=O(\mathcal B)\). The last term of (125.2)'s mixed formula is \(o_r(\mathcal B)\) since \(Ez^2=O(\mathcal B)\). Therefore
\[
                 E(q-1)h\le C\sqrt r\,\mathcal B+o_r(\mathcal B).
\]
Its negative part is \(o_r(\mathcal B)\). On \(s>2,\ x>\alpha>0\), \(M\ge sx\) and \(h>\alpha s/2\) for \(r<\alpha\). Taking sequence limits then \(r\downarrow0\) gives \(E[s^3;s>2,\ x>\alpha]=o_\alpha(\mathcal B)\).

For the diffuse remainder choose a smooth g equal to one on \(x\le.01\), zero on \(x\ge.02\). Set \(v=g(x)(s-3/2)_+\). Again \(E|\nabla v|^2=O(\mathcal B)\) by Codazzi and (125.4). Stability on \(v-Ev\) gives \(E q v^2=O(\mathcal B)\), since \(Ev^2\le O(\mathcal B)\). Consequently \(E[s^4;s>2,x\le.01]=O(\mathcal B)\); Hölder with the probability estimate yields (125.5).

## 4. Paying for a tensor cutoff without a derivative hypothesis

We record two consequences of (125.5). For any fixed \(\epsilon>0,\ L>1+\epsilon\),
\[
 E[|\nabla A|^2;1+\epsilon\le s\le L]=o_{\epsilon,L}(\mathcal B).
                                                               \tag{125.6}
\]
Indeed apply D to a smooth convex radial function \(\varphi(s)\) with \(\varphi'=0\) below \(1+\epsilon/2\), \(\varphi'\) bounded, and both \(\varphi''\) and \(\varphi'/s\) bounded below by positive constants on the indicated annulus. The radial Hessian is nonnegative everywhere. Its integral is paid for by \(E[|\varphi'|\,s|\delta|]=o_{\epsilon,L}(\mathcal B)\).

Likewise, for each fixed \(r>0\),
\[
 E\left[\sum_{i:\kappa_i>r}\sum_k |\nabla_k A_{ii}|^2;\ s\le2\right]
                       =o_r(\mathcal B)                         \tag{125.7}
\]
in an orthonormal principal frame. Apply D to \(\chi(s)\operatorname{tr}\Phi(A)\), with \(\chi=1\) through 2 and zero above 3, nonnegative, and smooth convex \(\Phi\) vanishing on \((-\infty,r/2]\) with \(\Phi''\ge1\) on \([r,3]\). The spectral Hessian of \(\operatorname{tr}\Phi(A)\) dominates the indicated diagonal square sum, since all off-diagonal divided differences of \(\Phi'\) are nonnegative. Its first two derivatives and its absolute value are dimension-freely bounded on \(s\le3\) for fixed r: at most \(36/r^2\) eigenvalues exceed \(r/2\) and all second divided-difference coefficients are bounded. The derivative errors from \(\chi\) are paid by (125.6) on \([2,3]\), while the drift terms are bounded on the exceptional event \(s\le3,\ M\ge r/2\), of probability \(o_r(\mathcal B)\), or in the same outer annulus. This proves (125.7).

## 5. Extending the potential

For the radial background choose \(F_0(1)=0\), \(F_0'(s)=\tfrac14 s^{-15/8}\) near one, \(F_0'\) a positive constant times s near zero, with \(sF_0''/F_0'\ge-15/8\) throughout \(0<s\le3/2\). This is possible by prescribing the logarithmic derivative and can agree with the power over \([3/4,3/2]\). Extend smoothly to be constant for \(s\ge2\). Set
\[
 \widehat F=F_0(s)\{1+\chi_\epsilon(s,x)
          [4L(x)s_*(x)^{7/8}-1]\}
\]
with a smooth cutoff one on \(|s-1|,x\le\epsilon\), zero if either exceeds \(2\epsilon\), derivatives of orders \(i=1,2\) bounded by \(C\epsilon^{-i}\). On the inner box this is the exact R124 potential. On the cutoff support, the scalar bracket and its first two x derivatives are \(O(\epsilon^2),O(\epsilon),O(1)\) for fixed sufficiently small \(\epsilon\) and all late indices, using \(b=o(1)\) and \(L'(0)=0\) at \(b=0\); \(F_0(s)=O(\epsilon)\). Thus the full curvature Hessian correction has norm \(O(\epsilon)\), with no dependence on dimension, since x has bounded first two curvature derivatives on \(s\ge1/2\).

On \(s\le3/2\) the background fiber Hessian contracted with \(T=\nabla A\) is bounded below by
\[
         (F_0'/s)\left[ |T|^2-\tfrac{23}{8}
                              \sum_k(a:T_k)^2\right].
\]
For \(s\le s_0\) sufficiently small it is simply a positive multiple of the identity. Elsewhere split \(a=a_{\rm lo}+a_{\rm hi}\) at \(\kappa_i=r\). The Codazzi estimate gives
\[
 \sum_k(a_{\rm lo}:T_k)^2\le
          \tfrac{1+2(r/s_0)^2}{3}|T|^2,\qquad
 \sum_k(a_{\rm hi}:T_k)^2\le\sum_{\kappa_i>r,k}|T_{iik}|^2 .
\]
Take r sufficiently small and apply Young with a fixed factor \(1+\xi<24/23\) on the first term. By (125.7), the integrated second part costs \(o_r(\mathcal B)\). Choose \(\epsilon\) sufficiently small to absorb the \(O(\epsilon)\) Hessian correction. On the annulus \(3/2<s<2\) any Hessian errors cost \(o(\mathcal B)\) by (125.6). It follows that
\[
                  E\,D_A^2\widehat F[T,T]\ge-o(\mathcal B).
\]
Integration of \(D\widehat F\), with the drift term on the exceptional set bounded by \(C_\epsilon(1+s^3)\), now gives on the inner box \(\mathcal I\),
\[
 E[w\delta;\mathcal I]\ge-o_\epsilon(\mathcal B)
               - E[3bs F_x V;\mathcal I]\ge-o_\epsilon(\mathcal B),
\]
using \(b\to0\) and \(E V\le\mathcal B\). Insert in (124.3). Since \(s_*(v)\) is \(O(b)\)-Lipschitz and
\(\operatorname{lin}_x (v-x)^2\le V\) by (124.1), the interpolated square and V together control \((s-s_*(x))^2+V\). The relative cost off \(\mathcal I\) is \(o_\epsilon(\mathcal B)\) by (125.5), both for the bounded Y and the entire budget integrand. We conclude \(E(1-Y)\ge c\mathcal B-o_\epsilon(\mathcal B)\) for a fixed \(c>0\), contradicting (125.3). This proves (125.1).

**Limitations.** Uniformity in d at sufficiently small pressure is not an explicit threshold for a given finite branch. There is no pointwise curvature assumption now; regularity, convexity, central symmetry and the even volume stability are still required. The proof gives a deficit in derivatives of the normal map and in disagreement with the discrete spectral nodes, not a classification of unrestricted stable hypersurfaces. Bounded ranks at vanishing pressure can be treated separately by V44.

**Independent internal checks.** The coordinator, Variations and Transport cold-read the proof, including the centered supporting-slab input, relative drift and pressure estimates, entropy normalization, and tail compensation of the discrete normal calibration. The statement is stronger in curvature deficit than the earlier qualitative small-pressure comparison, but gives no numerical threshold usable in the moderate-pressure transition.
