# G211. A free normal split with an unclipped endpoint

Scope: use only the geometric setup and odd regression (124.0) of T124, **not** its half-window constants. This is a test identity, not a global sign assertion. It applies at k=16. All matrices below are global constants, not pointwise choices.

On the smooth compact convex stationary essential core write \(A=d\nu,\ s=|A|,\ q=s^2,\ \alpha_i=\kappa_i/s,\ x=\sum\alpha_i^3,\ \delta=q-1+bsx,\ M=EA,\ S_j=E j\nu\nu^\top,\ S=S_1,\ H_j=S_{qj},\ Z=H_1=EA^2,\ F=M+bS\). E is normalized Gaussian boundary integration. Let \(\beta,\xi\) be even locally Lipschitz scalars, and fix a constant \(0\le\theta<1\). Put
\[
 h=\beta-\xi,\quad g=\beta-\theta\xi,\quad
 R=S_h[M+b(1-\theta)S]^{-1},\quad t=(1-q)\beta-\xi=h-q\beta.
\]
For any measurable clip level \(\ell>0\) with \(d_i=1-b\theta^2\min(\kappa_i,\ell)>0\) on the **actual pointwise principal spectrum**, write \(\rho_i=\kappa_i/d_i,\ \bar\rho=\sum\alpha_i^2\rho_i\). Put
\[
 N=|(tI-b(1-\theta)R)\nu|^2,\qquad
 C=b^2\theta^2\sum_i\kappa_i(\kappa_i-\ell)_+|Re_i|^2
\]
where the \(e_i\) are principal tangent vectors. Then
\[
 E\{q[(1-q)\beta^2-\xi^2-b\bar\rho g^2]+N-C\}
 \le E\{|\nabla h|^2+b\sum_i\rho_i(\partial_i g)^2\}.              \tag{211.1}
\]
In particular, **at \(\theta=0\)** there is no clipping, no denominator restriction, no averaged Z/M comparison, and no angular Jensen loss:
\[
 E[-q\delta\beta^2-q\xi^2+|(h-q\beta)\nu-bR\nu|^2]
 \le E[|\nabla h|^2+b A(\nabla\beta,\nabla\beta)].                \tag{211.2}
\]

Proof. Use the odd vector \(\varphi=(hI+b\theta R)\nu\) in (124.0) componentwise. Its regression \(m=E\varphi\nu^\top=RF\) has cost \(\mathrm{tr}(mF^{-1}m^\top)=2R:m-\mathrm{tr}(RFR^\top)\). Since \(\mathscr D\nu=-q\nu\), after expanding the gradient and height cross terms one obtains
\[
 0\le E[|\nabla h|^2+(q-1)h^2]+2bR:((1-\theta)S_h+\theta H_h)
  -b\,\mathrm{tr}(R[M+b(1-\theta)^2S-b\theta^2Z]R^\top).
\]
The pairing matrix is exactly
\[
 H_g+(1-\theta)S_t=E[gA^2+\nu\otimes A\nabla g+(1-\theta)t\nu\nu^\top].
\]
The normal column contributes \(Et^2-EN\). In tangent column i the completion of
\(b\kappa_i[2Re_i\cdot(g\kappa_i e_i+\partial_i g\,\nu)-d_i|Re_i|^2]\)
costs \(b\rho_i(g^2\kappa_i^2+(\partial_i g)^2)\), plus the stated C to account for the clipped quadratic. The identity
\((1-q)h^2-t^2=q[(1-q)\beta^2-\xi^2]\)
now proves (211.1). When \(\theta=0,\ \bar\rho=sx\), giving (211.2). In fact (211.1) becomes equality on adding to its left both the nonnegative tangent completion residual and the odd-index slack.

## Scalar and derivative interface

Set \(v=bsx,\ d_x=1-\theta^2 v\). On an **unclipped** region with every \(1-b\theta^2\kappa_i>0\),
\[
 q[(1-q)\beta^2-\xi^2-b\bar\rho g^2]
 =-q\delta\beta^2-\frac{q(\xi-\theta v\beta)^2}{d_x}
 -\frac{b^2\theta^2s^4g^2}{d_x^2}\sum_i\frac{\alpha_i^2(\alpha_i-x)^2}{d_i}.   \tag{211.3}
\]
This follows by completing the square at \(\bar\rho=sx/d_x\) and expanding \(\kappa/(1-b\theta^2\kappa)\) about \(sx\). The right side is still a lower bound for the left if \(sx\le\ell\) and \(b\theta^2\ell<1\). Indeed for \(\kappa_i>\ell\) the upper Taylor envelope with clipped \(d_i\) exceeds the true \(\rho_i\) by
\[
 b\theta^2(\kappa_i-\ell)(\kappa_i-b\theta^2(sx)^2)/(d_x^2d_i)\ge0.
\]
The debit C **remains**. For \(sx>\ell\) retain (211.1) as written, or use \(\bar\rho\le sx/(1-b\theta^2\ell)\) if \(b\theta^2\ell<1\). No positivity of a local denominator follows merely from an averaged spectral bound.

Write \(p=u/Eu,\ B=b/Eu,\ \Lambda=1-B-Eq,\ F_B=(q-1+B)(f^2-f_*^2)-B(f-f_*)^2\) for any constant \(f_*\). By ordinary centered stability on \(f-pEf\) and the zero drift integral for \(s\) as in (94.2), with no angular hinge added yet, we get
\[
 4(1-EY)\ge E[\mathcal L+\mathcal D]-f_*^2\Lambda,
\]
\[
 \begin{split}
 \mathcal L={}&4(1-Y)+q[(1-q)\beta^2-\xi^2-b\bar\rho g^2]+N-C-sP\delta
     +F_B+2(f-pEf)^2+B(Ef-f_*)^2,\\
 \mathcal D={}&PK/s+\nabla P\cdot\nabla s-|\nabla f|^2-|\nabla h|^2
                  -b\sum_i \rho_i(\partial_i g)^2 .
 \end{split}                                                      \tag{211.4}
\]
Here \(K=|\nabla A|^2-|\nabla s|^2\). Any independent zero-integral hinge or support multipliers must enter through their matched scalar and derivative pieces as usual. Equation (211.4) **replaces**, not supplements, the old one-height V94 test; each operator and angular bill is charged once. For \(\theta=0\) the matched contact prescription at \(\delta=0\) is \(\xi=0,\ \beta=h_{\rm old}/q\) if P is unchanged: it gives \(q\beta^2+sP=h_{\rm old}^2/(1-v)+sP\) there. Away from that locus one needs an actual height choice and derivative proof; (211.2) alone does not assert sign. In particular dropping N with bounded heights loses the short-radius floor.

One can add finitely many copies of (211.1) with independent heights and parameters, but then sum their costs on both sides of (211.4), retaining only one ordinary centered test and one drift integral. This allows a split with the old V94 test on a second height, provided its *global* regression and clipping hypotheses are rechecked. No unpriced change of the common field is intended.