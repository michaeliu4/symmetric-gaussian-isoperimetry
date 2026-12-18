# R141. A geometric lower price for the radial defect, even without stationarity

Here let \(K\) be any smooth star body about zero in rank \(n=d+1\ge2\), with positive support, radial graph \(\ell(\theta)\), even under central reflection. Write \(m=\gamma_n(K)\in(0,1)\), P its Gaussian perimeter, E normalized Gaussian surface probability. Set \(G=|x^\top|^2,\ f(\theta)=F_n(\ell(\theta)),\ j(v)=\rho_n(F_n^{-1}(v)),\ J=\max j=\rho_n(\sqrt d)\) with the \(\chi_n\) distribution F and density \(\rho_n\). Let \(\sigma\) be uniform angular probability. Define
\[
 C=\max\left\{\frac{j(m)-m j'(m)}{m^2},
            \frac{j(m)+(1-m)j'(m)}{(1-m)^2}\right\},
 \qquad
 B=\frac{\pi}{4}\frac{\Gamma(d/2)}{\sqrt{\pi}\Gamma((d+1)/2)}
     \ \le\ \frac{\pi}{4\sqrt d}.
\]
Whenever \(P\le j(m)\), the following **lower**, not upper, bound holds:
\[
     \boxed{\quad EG \ \ge\ \frac{j(m)-P}
                   {C P[J/(2n)+C B^2]}. \quad}                         \tag{141.1}
\]
It applies at half to a hypothetical finite core with \(P\le1/\sqrt\pi<j(1/2)\), giving a positive lower bound using just n. No free coordinate, pressure sign, curvature test, or ordinary stability is needed in this estimate.

Indeed \(j(v)\ge j(m)+j'(m)(v-m)-C(v-m)^2\). To verify this quadratic at every point, note
\(-j''(v)=(1+d/r^2)/\rho_n(r)\), \(r=F_n^{-1}(v)\), first decreasing and then increasing: the derivative in r has the sign of \(r^4-d(d+2)\). On either ray from m towards an endpoint, the quotient of the tangent deficit by squared distance is
\(\int_0^1(1-t)a(ht)\,dt\), with h the positive distance and \(a(s)=-j''(m\pm s)\). Its derivative has the sign of \(\int_0^h s(h-s)a'(s)\,ds\); this changes sign at most once from negative to positive, by integrating the one-sign-change function \(s a'(s)\) twice. The maximum is therefore at the initial or final point. At least one ray has a increasing from the start, so the larger endpoint quotient dominates the initial value as well. In particular \(C=4j(1/2)+2|j'(1/2)|\) at half.

For the mean-zero solution of \(-\Delta_{S^d}g=f-m\), evenness gives \(\int |\nabla g|^2 d\sigma\le\operatorname{Var}_\sigma f/(2n)\) by the degree-two spectral gap. Also \(\|\nabla g\|_\infty\le B\). Here is a direct check. In geodesic polar coordinates from a point, write \(a_d(t)\,dt\) for the angular distance law, proportional to \(\sin^{d-1}(t)\,dt\), with CDF \(F_d^S\). The mean-zero Green kernel has radial derivative \(-(1-F_d^S(t))/a_d(t)\), from integrating its radial equation with unit pole flux. For each directional derivative of g, pair antipodal points \((t,\omega),(\pi-t,-\omega)\) using evenness and subtract \(1/2\) from f. The absolute value is bounded by
\[
 \tfrac12 E_{\omega\in S^{d-1}}|\omega_1|
                \int_0^{\pi/2}(1-2F_d^S(t))\,dt \le B .
\]
The integrable radial derivative justifies the Green integral, including the circle.

In radial coordinates \(E_\sigma f=m\), \(P\,dE=j(f)\ell/u\,d\sigma\), and
\(|\nabla f|=j(f)\ell\sqrt G/u\). Write \(V_f=\operatorname{Var}_\sigma f\). Thus
\[
\begin{split}
 V_f^2
  &=\left(\int\nabla f\cdot\nabla g\,d\sigma\right)^2
    \le P EG\cdot P E|\nabla g|^2\\
  &\le P EG\{J V_f/(2n)+(P-E_\sigma j(f))B^2\}.
\end{split}
\]
The second step is the split of the surface measure into radial flux and nonnegative excess; it avoids any supremum bound on \(\ell/u\). Since \(0\le P-E_\sigma j(f)\le C V_f-(j(m)-P)\), division for \(V_f>0\) proves (141.1); for zero variance the shape is a ball. A variant retaining the excess subtraction is to minimize \(V_f^2/[(J/(2n)+CB^2)V_f-B^2(j(m)-P)]\) over \(V_f\ge(j(m)-P)/C\). This improves (141.1) by a factor \(4B^2 C/(J/(2n)+CB^2)\) if \(CB^2\ge J/(2n)\), and by a factor \(1+2nCB^2/J\) otherwise, with a zero deficit interpreted separately.


## R142. An explicit rank/pressure/perimeter bound on the restricted tilt, including at half

Return to the R138 hypotheses, assume \(0<b\le1\) and \(P\le P_0<j(m)\) where P here denotes perimeter. Write \(r-d/r=b,\ c=1-1/\sqrt2\), and take the following conservative constants:
\[
\begin{gathered}
 h=\max\{b,\Phi^{-1}((1+m)/2)\},\qquad m_0=\frac{b^2}{9(1+br)},\qquad
 L_*^2=\mathcal B=r^2/m_0,\quad \mathcal H=\mathcal B+8/m_0,\\
 D_2=\left[\tfrac34(4/b-b/3)+
       \sqrt{3+\tfrac9{16}(4/b-b/3)^2}\right]^2\frac{2d(d+2)r^2}{h^4},\\
 g_*=\frac{j(m)-P_0}{C P_0[J/(2n)+CB^2]},\qquad
 \Theta=\frac{4g_*^2}{3r^2\mathcal B D_2},\qquad
 H_*=3(8\mathcal B^2+144\mathcal B/b^2+18),\\
 \delta=\min\{c/12,\ bc\Theta/(48\mathcal H^2)\},\qquad
 \tau=\min\{1,\ \delta^2\Theta/(32\mathcal H^2)\},\\
 j_*=\frac1{H_*}
       \left[\frac{\Theta}{2(2\mathcal H^2/c^2+
                      10\mathcal B\delta^{-2}\tau^{-2})}\right]^2 .
\end{gathered}
\]
Here \(\Phi\) is the standard Gaussian CDF and \(C,J,B\) are R141's constants. Then
\[
            J_0\succeq j_* I,\qquad
            a_*\le 3+64/j_* .                                             \tag{142.1}
\]
These are explicit but **very nonsharp**. They convert the strictness result into a uniform inequality at each fixed triple \(n,b,P_0\) given the stated mass; they do not rule out a half cusp.

**Proof, part 1: the curvature variance has to pay for the mass defect.** Recall \(\Pi=I-\nu\nu^\top,\ X_t=x^\top,\ t=|x|^2,\ G=|X_t|^2\). Since \(H=u-b>0\), and a body of support u in any direction is contained in the corresponding symmetric slab, \(u\ge h\). Also \(Et=d+bU,\ U\le r\). Ordinary stability gives
\[
 0\le Q(u-U)=(1-Q_0)U^2-bU-2V,\qquad
 E[(q-Q_0)(u-U)]=(1-Q_0)U-b ,
\]
by \(Lu=2u-b\), where \(V=\operatorname{Var}u\). Thus \(Q_0<1\),
\(V\le U^2\operatorname{Var}q/4\), and
\[
 E|\nabla u|^2=V-E[q(u-U)^2]+U E[(q-Q_0)(u-U)]
                   \le \tfrac34 r^2\operatorname{Var}q.
\]
The R138 bound \(J_0\succeq0\) gives \(bT^{-1}\preceq(3-Q_0)(I+2M)^{-1}\): write the J inequality as a Lyapunov inequality with positive diagonalizable coefficient \(I/2+M\), whose inverse on symmetric matrices is positive by integration against its two-sided exponential. In particular \(T\succeq(b/3)I\). Cauchy, \(E xx^\top=I-M+bT\) and \(U\le r\) give \(M\succeq m_0 I\). At a longest pole \(L v\), \(L|\nu_v|\le u\) on the whole boundary, so \(L^2m_0\le E u^2\le r^2\); in particular \(t,q\le\mathcal B\).

Let \(D=A^{-1}\) on tangent space, zero on the normal. [Reflections R121](REFLECTIONS-R121-WEIGHTED-RECIPROCAL-SIMONS.md) at \(s=1,\theta=1\) gives
\[
 \tfrac23 E u^4\operatorname{tr}D^2
    \le (4/b-b/3) E u^4\operatorname{tr}D + 2d E u^4 .
\]
Using Cauchy and \(E u^4\le E t^2\le2(d+2)r^2\) gives \(E\operatorname{tr}D^2\le D_2\) by the quadratic formula. The t estimate follows from \(Et^2=(d+2)Et+bEut-2Eu^2\) by Young's inequality. Finally \(X_t=D\nabla u\) and R141 imply
\[
 g_*^2\le (EG)^2
  =(E\langle D X_t,\nabla u\rangle)^2
  \le\mathcal B D_2 E|\nabla u|^2,\qquad
                         \operatorname{Var}q\ge\Theta.                    \tag{142.2}
\]

**Part 2: quantitative near-null residual.** Fix unit e, put \(w=T^{-1}e,\ Y_e=e-x_w\nu,\ j_e=e^\top J_0e\), and
\[
 R_e=LY_e-E LY_e=(2+q-Q_0)e-2Aw-b\nu_w\nu-b M w,\quad
 W=\nu\cdot R_e=(q-Q_0)\nu_e+\nu_a,\quad a=2e-b(I+M)w .
\]
Here \(\nu_a=\nu\cdot a\), \(|w|\le3/b,\ |a|\le8\). Testing the centered even vector \(Y_e\) against \(R_e\) gives
\[
   R:=E|R_e|^2\ \le\ \sqrt{j_e H_*}.
\]
Indeed \(R=-Q(Y_e,R_e)\), with components summed, and \(Q(R_e)\le E|dR_e|^2\le H_*\). For the latter bound the Gaussian Simons equation gives \(E|\nabla A|^2=E(q^2-q+b\operatorname{tr} A^3)\le 2\mathcal B\), hence \(E|\nabla q|^2\le8\mathcal B^2\); the ambient derivatives satisfy \(E|dA|^2=E(|\nabla A|^2+2\operatorname{tr}A^4)\le4\mathcal B\), \(E|d(\nu\nu^\top)|^2=2Q_0\). Summing the three pieces with the factor 3 gives \(H_*\).

The Lyapunov bound above and Cauchy imply
\[
 b|e^\top M w|\le(3-Q_0)\sqrt{z(1-z)/2}\le(3-Q_0)/\sqrt8,\qquad
 z=e^\top (I+2M)^{-1}e,
\]
since \(M^2\preceq M\). On the strip \(\{|\nu_e|\le\delta\}\) of probability p we have
\[
 e^\top R_e \ge c-3\delta-2\nabla\nu_e\cdot w .
\]
Moreover \(E[\mathbf1_{\rm strip}\nabla\nu_e\cdot w]\le\delta |w|\): integrate against the function \(\nu_e\) clipped at \(\pm\delta\) using \(D_\gamma x_w=-x_w+b\nu_w\) and \(E(x_w-b\nu_w)^2\le |w|^2\) by the covariance identity and \(b\le1\). Therefore
\[
                    p\le12\delta/(bc)+2R/c^2.                           \tag{142.3}
\]
This uses \(\sqrt{pR}\le cp/4+R/c\). All clip tests may be approximated in \(H^1\); the two intermediate levels have zero surface measure by positive curvature.

**Part 3: angular control without lower Gauss density.** Write
\(F=\operatorname{clip}_{[-1,1]}(\nu_e/\tau)\) and choose
\(\alpha=E(F\nu_a)/E(F\nu_e)\), \(v=a-\alpha e\). Then \(|\alpha|\le8/m_0\) because \(F\nu_e\ge\nu_e^2\). The even test \(F\nu_v\) is centered, so by \(L\nu_v=\nu_v\),
\[
   E F^2\nu_v^2\le E \nu_v^2 |\nabla F|^2 .
\]
On \(|\nu_e|\le\tau\), \(|\nu_v|\le|W|+\mathcal H\tau\), and
\(E[\mathbf1_{|\nu_e|\le\tau}|\nabla\nu_e|^2]=\tau E[q\nu_e F]\le\tau\)
by the drift equation of \(\nu_e\). Because \(|\nabla\nu_e|^2\le\mathcal B\), adding the untested strip contribution gives
\[
 E\nu_v^2\le 4\mathcal B R/\tau^2 +4\mathcal H^2 \tau .
\]
Outside the smaller or larger strip at \(\delta\), use
\((q-Q_0+\alpha)\nu_e=W-\nu_v\). Thus by (142.3)
\[
 \operatorname{Var}q\le E(q-Q_0+\alpha)^2
 \le \frac{12\mathcal H^2\delta}{bc}
    +\frac{8\mathcal H^2\tau}{\delta^2}
    +\left(\frac{2\mathcal H^2}{c^2}
        +\frac{10\mathcal B}{\delta^2\tau^2}\right) R .
\]
The first two terms cost at most \(\Theta/2\) by construction. Using (142.2) proves \(j_e\ge j_*\); (138.1) now implies (142.1).

A practical distinction: (142.1) is a **polynomial** bound in the inverse perimeter margin, the pressure and its inverse, and rank after bounding h from below. It does not rely on a qualitative compactness argument or exponential loss from comparison of all Gauss-map densities. Its powers are still large, and there is no deduction here that the actual profile has a finite second derivative at half.

**Internal review.** The coordinator checked the angular Green gradient, radial excess split and exact tangent-quotient shape. In the second note, the moment closure, Lyapunov inequality, inverse-moment bound, clipped-normal estimates and stability polarization were independently read. The explicit restricted tilt is not a supporting second derivative at half, nor useful yet for a half-profile exclusion.
