# V128. One integrated support trial excludes maximizing pressures through .15

**Audit and scope.** Use T133's positive maximizing pair and all of its upstream hypotheses, as in V105 and V115. These include a smooth compact convex centrally symmetric essential winner with \(H=u-b,\ A=d\nu_{\rm nor}\), ordinary even volume stability and the additional moment and mixed-block estimates below. This note checks how the cited local certificates combine. It does not exclude larger pressures, prove rigidity for arbitrary stationary hypersurfaces, or conclude the unrestricted conjecture.

## 1. Global fields

By V115 it remains to consider \(.10<b\le .15\). R139 and S98s give \(l=1/\sqrt k < b\le l+.413l^3\), so \(45\le k\le100\) and \(I=[l,u_*]\), \(u_*=1/\sqrt{k-1}\), satisfies \(.099<l<b<u_*<.151\). At the paired masses \(v>w=\tau_{k,k+1}\), \(P_{\rm G}=I_\infty(v)=\mathfrak h(1-v)\), \(J(w)=\mathfrak h(1-w)\). Use the C and \(\gamma\) of T131 with R179, and Y exactly as in (105.1). Since the two pressure-sphere masses bracket w, the weighted average of their tangent inequalities and the nearest-foot argument of (105.1) give
\[
 P_{\rm G} EY\ge C-\gamma(v-\tfrac12)\ge J(w)-\gamma(v-w)>P_{\rm G}.
\]
Here the last strict inequality uses \(\mathfrak h>\gamma\); no strict estimate in the tests will be necessary.

Use V115 notation: \(s=|A|,\ q=s^2,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ G=s^4(\operatorname{tr}\alpha^4-x^2),\ K=|\nabla A|^2-|\nabla s|^2\); \(a=1/Eu,\ y=a/b,\ B=ab,\ p=au,\ z=(p-B)/s=a\operatorname{tr}\alpha,\ \Lambda=1-Eq-B\). The expectation uses normalized Gaussian surface measure. V116–119 give the needed inputs to T150, T151 and V123, in particular \(1/2\le y\le1,\ da^2<1.38,\ x\ge b/2\). Let \(S^2+bx S=1,\ S>0,\ \delta=q-1+bsx,\ {\cal D}=(1+s)(s-S)^2,\ {\cal T}=\min(.02(s-1)_+^4,.11s)\).

Take the **same fields at every point**. The low triple is exactly V120 (delay 1.025, n=.845, D projected to the active knot and frozen above .24). The high fields, with \(t_H=\min(s,2.5), E_H=t_H-.075t_H^2\), are
\[
 h_H=1.28-.335E_H,\qquad f_H=.32+.67s,\qquad P_H=.67^2s+.335^2 E_H.
\]
Take \(\beta=\operatorname{clip}((z-.15)/.78,[0,1]),\ r=\beta^2(1.18-.18\beta)\) and \(f=r f_L+(1-r)f_H\), similarly for h and P. Take \(f_*=.49+.22(\sqrt{1-B}-1)\). V123 proves \(Ef<.517572\) and its tabulated conditional refinements. In pointwise **lower** bounds on \(2(f-pEf)^2\) we may use \(2(f-mp)_+^2\) for any applicable \(m\ge Ef\); this allows the slightly larger uniform .51758 or .5211 used in some sectors. The underlying mean in stability never changes.

The hinge of T151 uses \(\nu=\min(s,.95)\) and \(g(t)=2.4(t-.32)_+^3+10(t-.60)_+^3\) through .73, continued by \(g(.73)(t/.73)^2\). Write \(J_F=\sum_i\alpha_i g(\alpha_i)(\alpha_i-x)\). This is the covariance of \(t\) and the increasing \(g(t)/t\) under masses \(\alpha_i^2\), so \(0\le J_F\le .352x(x^{1/3}-x)\). Thus a stronger debit using \(\nu=1\) and .355 in R200a is legitimate.

## 2. Accounting for the two integrated costs

T150 gives, with no charge other than those shown,
\[
 .49^2\Lambda\le E\mathscr P,\qquad
 \mathscr P=(W+.012)G+.006K+.003{\cal D}+N+{\cal T},
 \qquad N=c\,\operatorname{dist}(x,I)^2.
\]
Here \(c=.135\) through .50, .19 strictly above it. The multiplier \(W=w_0\mathcal B_\theta\) is T150's, with \(\mathcal B_\theta=(2/(1+q))^{5/2}\) through \(s=1\), \(s^{-5}\exp(\theta(1-1/q))\) thereafter. The triples (upper x endpoint, \(w_0,\theta\)) in first-applicable order are
~~~
 .152 .700 1       .180 .700 .92      .200 .685 .86
 .220 .655 .84     .240 .605 .90      .270 .545 .89
 .300 .505 .90     .350 .455 .87      .400 .409 .80
 .450 .366 .74     .500 .323 .68      1/√2 .100 .30
 1    0    0
~~~
In particular \(W\ne0\) just above .50. On \(x>.152\) the price \(c(x-b)^2\) always suffices for N.

In (102.1) take \(R=-2.4s(.93-z)_+\). Denote all the derivative terms there, including \((P-zR)K/s\), by A₁. Thus \(E[A_1-s\delta P-2.4bs^3(.93-z)_+(zx-a)]=0\). For T151's hinge the analogous identity is \(E[\mathcal H-bs^3\nu J_F]=0\). Write \(d_j(t)=1-b\min(j,t),\ L=2.875\). Then V120 §2 and T151 imply
\[
 E\left[A_1+\mathcal H-|\nabla f|^2
 -\sum_i(1+b\kappa_i/d_L(\kappa_i))(\partial_i h)^2\right]\ge .035 EK.
\]
Indeed in (151.1) the **individual** gradient cost with \(d_4\) dominates the one with \(d_L\). To recover actual \(P_x\), add the normalized Simons expression with \(U'=\chi-u_*\), \(\chi=\operatorname{proj}_I x\), of nonpositive expectation. The loss is at most \(.006K\) below \(u_*\) and \(.0025r^2\min(1,s^{-4})|\nabla s|^2\) on I. These are covered by T151's .041 instead of .035 and its .0025 reserve on \(x\le.152\); outside that strip there is **no** such loss. No primitive is added twice. Thresholds cause no terms: all fields are continuous and locally Lipschitz and the derivative of a scalar vanishes a.e. on each fixed level.

## 3. Scalar partition and the short-radius clip

By V127 and B110 (or B114), the h regression gives
\[
 E\left[(1-q)h^2-\sum_i(1+b\kappa_i/d_L(\kappa_i))(\partial_i h)^2
 - b h^2x s^3/d_L(sx)-.03477G-.077s(s-L)_+-e_{\rm short}\right]\le0 .
\]
Here \(e_{\rm short}\) is zero on \(s\ge.86\). For \(x\le.38\) V127 §3 bounds it by .0000071 on \(s\le.40\) and zero above .40: the very same proof applies below .152 since the upper bounds on x and on \(\max\alpha_i\) only improve. For \(x>.38\) it is at most .00012. For a direct check of the latter claim use \(V=G/s^4\le1/4\) and the degree-eight polynomial
\[
 (.00048+.03477s^4)(1-.15s)^3-.0225s^4 h_j^2,
 \quad j=L,H.
\]
The ordinary Bernstein coefficients on the intervals cut by \(0,.50,.65,.86\) all exceed .00020 (substitute the two quadratic h fields, expand each interval in the unit coordinate and replace its monomials of degree i by \(\binom mi/\binom8i\) in coefficient m).

Define
\[
 \begin{split}
 \mathscr L={}&4(1-Y)-h^2[q-1+bxs^3/d_L(sx)]-\delta sP
 +(q-1)(f^2-f_*^2)+2Bf_*(f-f_*)+2(f-pEf)^2\\
 &-2.4bs^3(.93-z)_+(zx-a)-bs^3\nu J_F .
 \end{split}
\]
The pointwise certificates imply
\[
 \mathscr L\ge WG+N+.003{\cal D}+{\cal T}+.077s(s-L)_++e_{\rm short}.
\]
The partition, including the small spare costs, is as follows.

* \(x\le.152\). Through 1.70 use T152 for the hinge and the additional projected reserve in (152.1), together with V121–123, V125 and T154 through 1, T153 through 1.10, T155 thereafter. No separate B103 reserve is added. At \(s<.40\), T154 §1 uses no radial reserve, and V121 §3 has at least \(.003|\delta|\) left over since \(\mathcal D\le|\delta|\) here. This pays the short clip. T156 covers every \(s\ge1.70\), using R194's **real** angular estimate rather than a second use of the local chord.
* \(.152<x\le.38\). Through \(s=1.70\) use G169 up to .20, G168 up to .24, G167 through .38, including the small-z correction in G167. The pressure factor \(\delta/(1-bxs)\) is exactly \(q-1+bxs^3/d_L(sx)\) here. V127 §3 checks the spare short cost. Above \(s=1.70\) use V126 with G169a (the .1154 coefficient used for \(x>.30\) only through \(s=1.90\)).
* \(.38<x\le.50\) use R206 at all radii. Strictly above .50 use the **corrected** R200a through infinity. The short-radius cleared minima on the two left branches of R206 exceed .00279 and .00634, and on those of R200a exceed .050 and .0236. The clearing factors below .86 are at most 1.38 and 2 respectively by their formulas, so the absolute .00012 is harmless.

These are pointwise lower bounds on the same expression, not restrictions of integration by parts to separate patches.

## 4. Joining and strictness

The stability estimate on \(f-pEf\), as in V105, gives
\[
 E[(q-1)(f^2-f_*^2)+2Bf_*(f-f_*)+2(f-pEf)^2-|\nabla f|^2]
 \le f_*^2\Lambda-B(Ef-f_*)^2 .
\]
Add the h regression, the identities, and the derivative estimate. Since \(0<f_*\le.49,\ \Lambda\ge0\), we obtain
\[
\begin{split}
 4(1-EY)&\ge E[\mathscr L+.035K-.03477G-.077s(s-L)_+-e_{\rm short}]-f_*^2\Lambda\\
 &\ge E\mathscr P-.49^2\Lambda\ge0,
\end{split}
\]
where \(EG\le.62 EK\) (V93, T23/G32), and \(.006+.62(.012+.03477)=.0349974<.035\). This contradicts the strict paired-hazard bound in §1.

Thus any remaining T133 positive maximizing contact must have \(b>.15\). R27 alone gives \(n+1\le4/b^2<177.778\), hence essential ambient \(n\le176\); S98s already gives \(k\le45\). Any stronger independent restriction is separate. The unrestricted finite alternative is still unresolved.