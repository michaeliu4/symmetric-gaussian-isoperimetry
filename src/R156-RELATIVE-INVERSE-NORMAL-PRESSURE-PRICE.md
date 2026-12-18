# R156. Relative inverse pressure regression for a vanishing-pressure sequence

This is a **small-pressure asymptotic** result for T125's geometry. It does not use a projective classification, an assumed sharp profile, derivative bounds on the mass profile, or a prescribed rank cap. It is not by itself a profile comparison.

Use smooth compact convex centrally symmetric Gaussian stationary boundaries in possibly varying dimensions with \(H=u-b,\ 0<b\to0\), ordinary even volume stability, Gaussian masses \(m\to1/2\), and perimeters \(\mathcal P\to1/\sqrt\pi\). Write E for normalized Gaussian surface expectation, \(s=|A|>0,\ q=s^2,\ Q=E q,\ X=1-Q,\ U=E u\), and K for \(|\nabla A|^2-|\nabla s|^2\). Set
\[
 \alpha_i=\kappa_i/s,\quad \chi=\sum\alpha_i^3,\quad
 V=\sum\alpha_i^4-\chi^2,\quad r_b(t)^2+b t r_b(t)=1,\quad r_b(t)>0.
\]
Put \(\delta=b^{1/4},\ \gamma=b^{1/8}\), use \(\mathbf1_c\) for \(\{|s-1|\le\gamma,\ \chi\le\gamma\}\), and set
\[
 \mathcal E=E\left[(1+s)(s-r_b(\chi))^2+V+
           \chi^2\mathbf1_{\chi>\delta}+K/s\right].                    \tag{156.1}
\]
All \(o(\mathcal E)\) below are **relative**, including when \(\mathcal E=0\): their absolute values are bounded by a scalar tending to zero times \(\mathcal E\).

Use T125's matrices \(M=EA,\ Z=EA^2,\ S=E\nu\nu^\top,\ T=M+bS,\ B=M-bZ,\ Z_h=E(qh\nu\nu^\top)\). Let \(h=h(s), f=f(s)\) be uniformly Lipschitz real functions, possibly sequence-dependent, with uniformly bounded \(h,\ |f(1)|\), and \(|h'(s)|\le C(1+s)^{-3/2}\) a.e. Assume \(h(1)-|f(1)|\) stays uniformly positive. Then, eventually \(B\succ0\), and for \(J_h=\operatorname{tr}(Z_h B^{-1} Z_h)\),
\[
 \boxed{\quad
 bJ_h-\frac bU(Ef)^2
  \le E\!\left[\mathbf1_{s\le2}\, b(h^2-f^2)\sum_i\frac{\kappa_i^3}{1-b\kappa_i}\right]
            +2 f(1)^2 E[\mathbf1_c V]+o(\mathcal E). \quad}            \tag{156.2}
\]
The principal term has no loss on a round sphere when \(\chi\le\delta\). In particular it is **local** in s; no fixed reference radius is paid in the error. The use of surface variation control for the clipped angular mean is essential here.

## 1. Preliminary bounds

Recall T124's input estimates which apply also at these masses. In particular by ordinary even stability and testing the centered mean support,
\[
  X\ge b/U,\qquad (2+X)T\succeq b(I+2S),\qquad
  E s^3\le(1-b/2)^{-1}.
\]
The last bound follows from the centered pair \(1,s\) in T124.2. The exterior tube Jensen bound in T124.4 before its numerical specialization reads
\[
 3b+3\sqrt\pi\log\frac{2(1-m)}{\sqrt\pi\,\mathcal P}
 \ \ge\ \frac{3\sqrt\pi}4 X + E\sum_i \frac{\kappa_i^3}{1+\kappa_i}.
\]
Indeed apply log-Jensen in the exact exterior tube with density \(2e^{-t^2}/\sqrt\pi\) and use the log remainder
\(R(t\kappa)=(t\kappa)^3\int_0^1 z^2/(1+zt\kappa)\,dz\).
After tilting by \(t^3\) and using density \(3z^2\), \(E(zt)=9\sqrt\pi/16<1\). Thus \(X=o(1)\); \(Q^2\le Es\,Es^3\) then implies \(Es\to1,\ Es^3\to1,\ E(1+s)(s-1)^2\to0\). Consequently \(E\operatorname{tr} A^3=o(1)\): on \(s\le2\) use the preceding exterior bound, on \(s>2\) use \(s^3\le4(1+s)(s-1)^2\). This gives \(E\chi=o(1)\), and \(\|Z\|_{\rm op}\le (E\operatorname{tr}A^3)^{2/3}=o(1)\). Since \(Z=E q\nu\nu^\top\), also \(\|S\|_{\rm op}=o(1)\). In particular
\[
 B=T-b(S+Z)\succeq(1-o(1))T,\qquad
 b B^{-1}\preceq (2+o(1))I,\qquad B^{-1}\preceq(1+o(1))M^{-1}.        \tag{156.3}
\]
These estimates are uniform in the varying ambient rank. For any square matrix Y put \(\|Y\|_b^2=b\operatorname{tr}(Y B^{-1}Y^\top)\). We will use interchangeably the two bounds
\[
 \|E Y\|_b^2\le (2+o(1)) E\|Y\|_F^2,\qquad
 \|E(Y A^{1/2})\|_b^2\le (1+o(1)) b E\|Y\|_F^2
\]
by (156.3) and the matrix Cauchy inequality.

## 2. Relative fluctuation of the spectrum

Let \(s_0=r_b(E\chi)\). Then
\[
 E(1+s)(s-s_0)^2+\operatorname{Var}\chi+
                 E\frac{|\nabla s|^2}{(1+s)^2}=O(\mathcal E).        \tag{156.4}
\]
For the first term use \(|r_b'|\le b/2\), splitting \(s\le2\) from \(s>2\), where the latter is bounded directly by the radial term in (156.1). This gives \(O(\mathcal E+b^2\operatorname{Var}\chi)\). For the gradient integrate the exact identity
\[
 D_\gamma s=(1-s^2-b s\chi)s+K/s
\]
against \((s-s_0)/(1+s)\). The derivative is \((1+s_0)/(1+s)^2\). On \(s\le2\) use \(|1-s^2-bs\chi|\le C|s-s_0|+2b|\chi-E\chi|\), and on \(s>2\) use the \(O(s^3)\) radial bound. This yields the same order.

For the remaining variance set \(\chi_\delta=\sum_i\alpha_i^2\min(\alpha_i,\delta)\). Then
\[
 E(\chi-\chi_\delta)^2\le E\sum_i\alpha_i^2(\alpha_i-\delta)_+^2
     \le 2 E[V+\chi^2\mathbf1_{\chi>\delta}].
\]
The scalar trace derivative of \(t^2\min(t,\delta)\) has magnitude at most \(3\delta t\) for \(t\ge0\), and \(|\nabla(A/s)|^2=K/s^2\) intrinsically. Thus \(|\nabla\chi_\delta|\le3\delta\sqrt K/s\); one can use the Lipschitz chain rule along curves, including repeated eigenvalues. For \(F=\min(2s,1)\chi_\delta\), the difference from \(\chi_\delta\) has mean square at most \(C\delta^2\mathcal E\), since \(s<1/2\) is off the radial center. Ordinary centered even stability gives
\[
 \operatorname{Var}F\le E|\nabla F|^2
    \le C\delta^2 E\left[K/s+|\nabla s|^2/(1+s)^2\right].
\]
Combine and absorb the \(O(\delta^2 b^2\operatorname{Var}\chi)\) term to prove (156.4).

## 3. The centered regression price

We claim
\[
 \min_{a\in\mathbb R}\|Z_h-aB\|_b^2
   \le 2h(1)^2 E[\mathbf1_c V]+o(\mathcal E).                          \tag{156.5}
\]
Choose \(r=\min(s,2),\ g=r h(r)\chi_\delta/(1-b r\chi_\delta),\ a=Eg\).
Then \(|g|\le C\delta\), and the chain rule and §2 give
\[
 \operatorname{Var}g\le E|\nabla g|^2
      \le C\delta^2 E[K/s+|\nabla s|^2/(1+s)^2]=o(\mathcal E).
\]
By the normal drift and integration by parts as in T125,
\[
 Z_h-aB=E[(h+ba)A^2-aA+\nu\otimes A\nabla h].
\]
The gradient term has squared b-norm bounded by \(O(b)E s|\nabla h|^2=o(\mathcal E)\) by the second matrix bound and (156.4). On \(s>2\), the first term has price \(O(b)E[s^3\mathbf1_{s>2}]\) by that same bound, and the second has price \(O(\delta^2)E[s^2\mathbf1_{s>2}]\) by the first. These are both \(o(\mathcal E)\). On \(s\le2\) replace a by g in the first two terms at squared b-cost \(O(\operatorname{Var}g)\) using the first bound. On this region their sum has eigenvalues
\[
 \frac{s^2h(s)}{1-bs\chi_\delta}
 \alpha_i\{[\min(\alpha_i,\delta)-\chi_\delta]+(\alpha_i-\delta)_+\}.
\]
For the tail in this expression apply the second matrix bound; dividing its squared eigenvalues by \(\kappa_i\) gives total price at most
\(C(b/\delta) E\sum \alpha_i^2(\alpha_i-\delta)_+^2=o(\mathcal E)\).
Zero eigenvalues require no division. For the bracketed term apply the first matrix bound; the sum of weighted squares of the bracket is the variance of a clipped variable and is at most \(\min(V,\delta^2)\). Off the central region its cost is \(O(\delta^2/\gamma^2)\mathcal E\), since \(r_b(\chi)=1+O(b)\) and \(\gamma>\delta\). On the central region \(s^4 h(s)^2/(1-bs\chi_\delta)^2=h(1)^2+o(1)\). The triangle inequality for the b-norm therefore gives (156.5), including its relative remainder.

## 4. Localizing and splitting

First T126's completing square with cutoff 2 instead of 4 yields
\[
 bJ_h \le b E\!\left[\mathbf1_{s\le2}h^2\sum_i\frac{\kappa_i^3}{1-b\kappa_i}\right]+o(\mathcal E).
\]
Indeed with \(R=Z_h B^{-1}\),
\[
 J_h=E\sum_i\kappa_i\left[2(R e_i)\cdot(h\kappa_i e_i+\nu\nabla_i h)
                -(1-b\kappa_i)|R e_i|^2\right].
\]
Clip \(\kappa_i\) only in the last parentheses at 2; the completion-square error in \(b J_h\) is at most \(b^2\|R\|_F^2 E[s(s-2)_+]\). By (156.3) and \(\|Z_h\|_F\le E q|h|\le C\), this is a priori \(O(\mathcal E)\), but in fact \(o(\mathcal E)\): \(\|Z_h\|_{\rm op}\le C\|Z\|_{\rm op}=o(1)\) and \(\|Z_h\|_{\rm nuclear}\le C Q\), so \(\|Z_h\|_F=o(1)\). The gradient and high-s contributions in the resulting completed bound cost at most \(C b E[s|\nabla h|^2+\mathbf1_{s>2}s^3]=o(\mathcal E)\).

Now put \(\eta=Q\,Ef/E(h q)\), which is \(f(1)/h(1)+o(1)\); in particular \(\eta^2<1\). Since \(\operatorname{tr}B=U-b(1+Q)\ge U Q^2\) by \(X\ge b/U\), we have exactly
\[
 bJ_h-b(Ef)^2/U
 \le(1-\eta^2)bJ_h+\eta^2\min_a\|Z_h-aB\|_b^2 ,
\]
by subtracting the optimal scalar projection \(b(E h q)^2/\operatorname{tr}B\). Apply the preceding estimates to the two terms. Finally the replacement of \(\eta^2h^2\) by \(f^2\) in the principal term costs \(O(b\mathcal E)\). In detail \(d(s)=f(s)-\eta h(s)\) has \(E d=O(\mathcal E)\) by the covariance of h with q, controlled by (156.4) about \(s_0\) since \(|q-s_0^2|\le C(1+s)|s-s_0|\). Also \(E d^2=O(\mathcal E)\) by Lipschitz continuity and (156.4) (all these variances are bounded). The multiplier
\[
 W=\mathbf1_{s\le2}(f+\eta h)\sum_i\frac{\kappa_i^3}{1-b\kappa_i}
\]
has bounded mean and variance \(O(\mathcal E)\): on \(s\le2\), the sum is
\(s^3\sum_i\alpha_i^2\alpha_i/(1-bs\alpha_i)\), differing in magnitude from \(s^3\chi/(1-bs\chi)\) by at most \(C\sqrt V\), by the uniform Lipschitz bound, and the probability of \(s>2\) is \(O(\mathcal E)\). Apply Cauchy to \(E dW\). This finishes (156.2).

**Simple specialization.** With \(h=1\) in (156.5) and \(X\le b J_1\) by T125, one obtains \(0\le X-b/U\le 2E[\mathbf1_c V]+o(\mathcal E)\), by the same scalar projection (no \(|f(1)|<h(1)\) is needed in this specialization). All identities admit the compact Lipschitz tests used here by smooth approximation. The estimates concern vanishing b with the stated area and mass convergence, not arbitrary positive pressure.
