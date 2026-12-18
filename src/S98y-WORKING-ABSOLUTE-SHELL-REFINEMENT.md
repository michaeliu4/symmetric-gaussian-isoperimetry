<!-- Author checkpoint; not load-bearing in B079. Independent full audit pending. -->

# S98y. Mixed angular pairing gives an absolute shell

**Analytic refinement, not needed in R147.** Assume (x.1) of S98x and its stationary compact convex even stability hypotheses, without a perimeter, volume or pressure-matching condition. Then
\[
 W=E|x-R\nu|^2\le5\cdot10^9,\qquad W/R^2\le1.1\cdot10^9 b^2,
 \qquad R-d/R=b.                                                    \tag{y.1}
\]
The point here is not the constant. The shell has bounded **absolute** thickness in squared mean as the dimension grows; no prescribed rank gap or angular diffusion is assumed. This is a consequence of retaining simultaneously a clipped Gauss commutator and one percent of its unclipped version. The latter pays for high-curvature leakage of a noncommutative cubic moment.

## 1. A strengthened S98w commutator

Use the notation and conventions of S98w, writing \(\psi=\min(r,\eta)\), \(r_i=\kappa_i/s\), \(\mu_i=r_i^2\), \(0<\eta\le.01\), \(s=|A|\), \(K=|\nabla A|^2-|\nabla s|^2\). We have
\[
 E s^4\operatorname{Var}_\mu\psi + .01 J_0\le(.5+12\eta^2) EK,
 \qquad J_0=E s^4\operatorname{Var}_\mu((r-\eta)_+).                 \tag{y.2}
\]
Indeed apply the drift commutator there to the mixture
\(.99D_{\rm clip}(r)+.01r^2\), \(D_{\rm clip}=r(\psi-\eta)\). On the left the omitted covariance has a positive coefficient and is nonnegative by monotonicity. On the right sum \(-P\) of S98w. Distinct-index terms cost at most \((.99\eta+.01)K\) on their slots. For a singleton \(i\) as in S98w write \(t=r_i,\ v_j=C_{ijj},\ g=\sum_jr_jv_j,\ N_i=v_i^2+3\sum_{j\ne i}v_j^2,\ K_i=N_i-g^2,\ \rho=(1+2t^2)/3\). The exact full part is
\[
 -P_i^{\rm full}=-t^2 v_i^2+\sum_{j\ne i}(t^2-4t r_j)v_j^2+
                g^2+2t g\sum_j r_j(r_j-t)v_j .
\]
If \(t>2\eta\), the S98w large-t estimate for the clip holds with \(1/2\) replacing \(1/9\). Thus \(-P_i^{\rm clip}\le[\eta/2+(\eta+1/2)\sqrt{3/4}]K_i<.447K_i\). For the full part, \(g^2-t^2v_i^2\le2|g|\sqrt{1-t^2}|v_{\ne i}|\), and use the same estimate for the last term, so \(-P_i^{\rm full}\le(.5+4\sqrt{3/4})K_i<4K_i\). The mixture is below \(.5K_i\).

If \(t\le2\eta\), set \(p=\sum_{r_j>4\eta}r_j^2\). The main term in the mixture of \(-P_i\) is
\(g\sum_j r_j(.99\varphi[i,j]+.01)v_j\), using the clipped \(\varphi=\psi-\eta\). The coefficient in parentheses is at most 1 everywhere and .51 on the high part since \(\varphi[i,j]\le1/2\) there. Thus this term is at most
\(\sqrt{\rho(\rho-.24p)}N_i\le(\rho-.12p)N_i\).
The remaining clip terms cost at most
\((4/3+3\rho)\eta^2 N_i\): the first line of P has off-diagonal coefficient at least \(-4\eta^2\), and the last two terms use \(|D'|\le\eta,\ |tD'(t)|\le\eta^2\).
The full remaining terms cost at most
\([4\eta^2/3+4\eta(4\eta+\sqrt{p/3})]N_i\), by dropping \(-2t^2 g^2\) and splitting \(\sum r_j^2v_j\) at \(4\eta\).
Consequently the mixed expression is at most
\[
 (\rho-.12p+3\eta^2+.024\eta\sqrt p)N_i
 \le(\rho+3.01\eta^2)N_i\le(.5+12\eta^2)K_i.
\]
The last bound follows from \(1.5\rho-.5=t^2\le4\eta^2,\ 1-\rho>.66\). This proves (y.2).

## 2. Shape and normal filling

Use S98x §1, R147 §§2–3 through (147.5), with
\[
 \theta=\operatorname{tr}A^3/q,\quad A_*=A+\theta\nu\nu^\top,\quad
 C=EA_*,\quad V=E|A_*-C|^2,\quad v=E\theta,\quad
 \rho=|C|^2,\quad H_C=\operatorname{tr}C=U-b+v,
\]
\[
 D_C=\operatorname{tr} C^3-\rho^2/H_C,\qquad \ell=H_C D_C/\rho^2,
 \quad\theta_C=\operatorname{tr} C^3/\rho,\quad G_C=|C^2-\theta_C C|.
\]
Those estimates do **not** require (147.1), a knot, or pressure matching. They apply unchanged at \(b\le10^{-14}\): \(b\sqrt d\in[.99,2]\), \(\sqrt\Delta\le3b,\ H_C>.48\sqrt d,\ 2400b<10^{-9}\) suffice in the normal filling and clip estimates, with
\(m=Es,\ Q=Eq,\ q=s^2,\ U=Eu,\ \zeta=E\operatorname{tr}A^3,\ \Delta=b(\zeta-m^2/U)\).
In particular
\[
 \begin{gathered}
 V\le75\Delta,\quad\operatorname{Var}\theta\le\Delta,\quad v\le33b,
 \quad\|C\|_{\rm op}\le1.8\sqrt b,\quad |\rho-1|\le1800b^2,\\
 (.5-10b^2)b(1+\ell)D_C\le G_C^2\le\Delta,\quad
 0\le\ell\le40000b,\quad .4 b\ell\le D_C\le3 b\ell,\quad
 \Delta\le1.001 bD_C,\quad
 U\ge(1-5\ell-10^4 b^2)\sqrt d.
 \end{gathered}
\]
The last inequality is the first part of (147.6), using only the spectral floor, not the pressure conclusion.

Now take \(\eta=100b+5\|C\|_{\rm op}\le .01\). Since the discarded eigenvalues on \(s\ge|C|/2\) again exceed \(2\|C\|_{\rm op}\), the very same argument in R147 §3 up to (147.4) gives, by (y.2),
\[
 \begin{split}
 \sqrt{G_C^2+.01J_0}
 &\le \sqrt{(.5+12\eta^2) EK}+850\Delta,\\
 G_C^2+.01J_0+.5\mathcal R
 &\le(.5+12\eta^2+1300\sqrt\Delta)\Delta,\qquad
 \mathcal R=\mathcal P(s)=\Delta-EK\ge0.                       \tag{y.3}
 \end{split}
\]
Indeed the projection error \(850\Delta\) is added only to the first component of the two-component norm.

## 3. Paying the cubic error by the unused terms

Put \(g=s-mu/U\) and recall \(Eg^2\le \mathcal R/2\), \({\cal P}(1)\le61\Delta,\ \operatorname{sd}(s)\le7\sqrt\Delta\) from S98x §1. Since
\(E g(q-m^2)=E s^3-m(1-b/U)=-{\cal P}(s,1)\),
Cauchy gives
\[
 E[s^3;s>10]\le130\sqrt{\mathcal R\Delta}+b^{10}.                   \tag{y.4}
\]
In fact on \(s\le10\) the absolute cost is at most \(11\cdot7\sqrt{\mathcal R\Delta/2}\). On \(s>10,\ |x|\le2\sqrt d\) the product is at least \(.495s^3\), since \(U>.49\sqrt d\). On the omitted radial tail \(|g|(q+m^2)+s^3\le100|x|^3\) using \(s\le H\le |x|\). Its integral there is at most \(b^{12}\). To see this write \(t=|x|^2\). Integrate the drift of \(t^j\) as in S98v to get \(Et^j\le 2d Et^{j-1}\) for \(1\le j\le d/5\), using \(b u\le b\sqrt t\le d/4+b^2t/d\); apply the moment at \(\lfloor d/5\rfloor\) and \(d\ge .98/b^2\). This proves (y.4).

Let \(L=\operatorname{tr}[(A_*-C)^2(A_*+2C)]\). Then
\[
 E L\le1600\eta\Delta+700\sqrt{\Delta(\mathcal R+J_0)}+4b^{10}.     \tag{y.5}
\]
Here is a direct split.
* On \(s>10\), \(L\le3s^3\) by \(|A_*|\le\sqrt2s,\ |C|<1.01\); use (y.4).
* On \(s\le10,\ s\ge2mu/U\), the part with \(A_*\) is at most \(2g|A_*-C|^2\). Since \(|A_*-C|\le16\), this costs at most \(196\sqrt{\mathcal R\Delta}\). On \(s\le10\) the term with \(2C\) always costs at most \(.4\eta V\) in mean.
* On \(s\le10,\ s<2mu/U\), if \(u\le2b\) then \(s<4b/U<\eta\). Otherwise
\[
 H/(s\sqrt d)\ge U/(4m\sqrt d)>.12,\qquad
 \sum_{r_i>\eta}r_i\le1/\eta\le .011\sqrt d.
\]
Thus \(\sum_{r_i\le\eta}r_i^2>.01\). By comparing against this block in the two-copy variance formula,
\(\sum_{\kappa_i>2\eta s}\kappa_i^4\le400s^4\operatorname{Var}_{\mu}((r-\eta)_+)\).
Including the extra eigenvalue \(\theta\) at most doubles this bound as \(\theta\le\kappa_{\max}\). In an \(A_*\)-eigenbasis write \(e_i\) for the eigenvectors, \(\beta_i\) for the eigenvalues, \(d_i=|(A_*-C)e_i|\le\beta_i+.2\eta\). For \(\beta_i\le2\eta s\) use \(\beta_i d_i^2\le20\eta d_i^2\); for the others use
\(\beta_i d_i^2\le .2\eta d_i^2+\beta_i^2 d_i\)
(the latter follows by multiplying \((\beta_i-.2\eta)d_i\le\beta_i^2\) by \(d_i\)). Thus the extra high term in expectation is at most \(\sqrt{800J_0 V}\le245\sqrt{J_0\Delta}\).

These estimates give (y.5), since \(20.4\eta V\le1530\eta\Delta\) and \(\sqrt{586^2+245^2}<700\).

Finally \(Q_*=1-b/U\) obeys \(Q_*-m^2\le110\Delta\). As in R147 §2,
\[
 \rho^2/H_C\le(Q_*+v^2)^2/H_C+3\Delta/H_C
 \le Q_*/U+v^3+3\Delta/H_C
 \le m^2/U+v^3+250b\Delta .
\]
The first inequality uses \(\rho\le Q_*+v^2+\Delta\), and the last uses \(U>.49\sqrt d\). Taking expectations in the cubic trace expansion, \(\zeta+v^3\le \operatorname{tr} C^3+EL\), so by Young
\[
 \Delta\le bD_C+(1610 b\eta+8.2\cdot10^6 b^2)\Delta+
               .015(\mathcal R+J_0)+4b^{11}.                     \tag{y.6}
\]

## 4. Quadratic closure

Insert (y.6) only for the \(.5\Delta\) term of (y.3). The terms \(\mathcal R,J_0\) pay for the entire mixed leakage. Comparing with the spectral floor gives
\[
 (.5-10b^2)b\ell D_C
 \le(12\eta^2+805 b\eta +4.1\cdot10^6 b^2+1300\sqrt\Delta)\Delta+
        10 b^3 D_C+2b^{11}.
\]
Suppose \(\ell\ge10^8 b^2\). Then
\(\|C\|_{\rm op}\le\theta_C+\sqrt{G_C}\le4b+\Delta^{1/4}\),
so \(\eta\le120b+7.1\sqrt b\,\ell^{1/4}\) and
\(\eta^2\le28800b^2+101b\sqrt\ell\). With \(805b\eta\le \eta^2+163000b^2\) and \(\sqrt\Delta\le1.74b\sqrt\ell\), the parenthesis is bounded by
\[
 4.65\cdot10^6 b^2+3600b\sqrt\ell\le .407\ell .
\]
This is impossible since \(\Delta\le1.001 bD_C,\ D_C\ge .4 b\ell\). Thus \(\ell<10^8 b^2\). By §2,
\(U\ge(1-5.001\cdot10^8 b^2)\sqrt d\), and \(R\le(1+2b^2)\sqrt d\). The identity \(W=(2R-b)(R-U)\) yields (y.1).

This absolute bound is for the structural hypotheses (x.1); it does not cover intermediate pressures or the adverse orientation, and is not necessary for the independent R147 maximizing-knot exclusion.
