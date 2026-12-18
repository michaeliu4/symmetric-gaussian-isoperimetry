# G55. Relative rigidity in the vanishing-pressure regime

**Claim.** In Transport T41's notation, let \(\Sigma^d\subset\mathbb R^{d+1}\) be a sequence of connected smooth compact origin-symmetric convex stationary boundaries with ordinary even volume-preserving stability,
\[
 H=u-b,\qquad b>0,\quad \beta=b\sqrt d\to0,\quad
 U/\sqrt d\to1,\quad E q\to1,\quad m=E\sqrt q\to1 .
\]
Then all sufficiently late members of the sequence are spheres. This includes arbitrarily rapid decay of the positive pressures. It is a relative refinement of the T41–44 argument, conditional on the commutator, integration, and regularity inputs used there. It does not itself prove the three macroscopic limits or a numerical rank cutoff. All estimates below are on a putative nonspherical subsequence, and \(E\) denotes Gaussian boundary probability expectation. Use \(A=D\nu,\ q=\operatorname{tr}A^2,\ s=\sqrt q,\ p_j=\operatorname{tr}A^j,\ u=x\cdot\nu,\ X=x-u\nu,\ \Pi=I-\nu\nu^\top\). The compact convex orientation is outward. One can assume \(H>0\) by the usual strict convexity argument of S26; formulas involving \(q/H\) also extend continuously by zero.

## 1. Relative pinching without losing a power of the pressure

Continue T41's notation
\[
 W=A-(H/d)\Pi,\quad w=|W|^2,\quad e=Ew,\quad
 G=p_4-p_3^2/q,\quad K=E(|\nabla A|^2-|\nabla s|^2),\quad
 V=E(s-m\cdot u/U)^2,\quad C_U=1-Eq-b/U,\quad
 \Delta=b(Ep_3-m^2/U),
\]
Nonroundness means \(e>0\) by Codazzi and compact connectedness; \(e=o(1)\) by \(e=Eq-EH^2/d\). The initial part of T41 gives
\[
 K+2V\le\Delta,\quad
 0\le C_U+\operatorname{Var}s+\operatorname{Var}u/d+E[(s-m)^2s]\le O(\Delta).
 \tag{55.1}
\]
No positive lower bound on \(\beta\) enters here: the first estimate is centered stability of \(s\), and the second follows by the trace-gap Kato inequality, centered \(1,s\) polarization and \(Du=(1-q)u-b\) exactly as in T41. In particular \(C_U\ge2\operatorname{Var}u/U^2\), and \(Y=Es^3-m^3\) obeys \(Y=O(C_U+\Delta)\), \(C_U=O(\Delta)+O(Y/\sqrt d)\). Neither a lower bound on \(b\) nor a lower bound on \(\Delta/e\) is used. At any fixed small \(\varepsilon>0\) restrict to
\(\mathcal B=\{|s-1|+|H/\sqrt d-1|\le\varepsilon\}\), where \(w=O(\varepsilon)\); then \(E[(1+s^3)1_{\mathcal B^c}]=O_\varepsilon(\Delta)\).

The key is to recenter the curvature dispersion:
\[
 \Theta=p_3-q^2/H=\sum_i\kappa_i(\kappa_i-q/H)^2,\qquad
 \mathcal E=(q-H/U)^2/H.
\]
By Cauchy,
\[
 \Theta^2\le\Big(\sum_i(\kappa_i-q/H)^2\Big)
             \Big(\sum_i\kappa_i^2(\kappa_i-q/H)^2\Big)
          =\frac{d w q}{H^2}\left(G+\frac{\Theta^2}{q}\right).
\]
Thus on \(\mathcal B\), \(\Theta\le(1+O(\varepsilon))\sqrt{wG}\). Outside it \(\Theta\le s^3\). Also
\[
 E(q^2/H)-m^2/U=E\mathcal E+(\operatorname{Var}s-C_U)/U.          \tag{55.2}
\]
On the bulk \(E[1_{\mathcal B}\mathcal E]=O(\Delta/\sqrt d)\) by (55.1): \(Eq-EH/U=-C_U\), \(C_U=o(1)\), and on the bulk \(|q-m^2|\le C|s-m|\). Off the bulk \(H\ge s,\ H\le\sqrt d\,s\) give \(\mathcal E\le2s^3+2H/U^2\), of expectation \(O_\varepsilon(\Delta)\) there. Consequently, since T23 gives \(EG\le K\),
\[
 \Delta=bE[1_{\mathcal B}\Theta]+O_\varepsilon(b\Delta)
        \le Cb\sqrt{eK}+O_\varepsilon(b\Delta),\qquad
 \boxed{\Delta=O(b^2e)=O(\beta^2 e/d)}.                         \tag{55.3}
\]
The crucial improvement over \(o(e/d)\) remainder estimates is that it holds even when \(\beta\) is much smaller than \(e\).

## 2. The comparison tensor with fixed scale

Let \(B=A-\Pi/U\), as an ambient matrix, and \(C=EB\). Unlike \(W\), the comparison tensor has nonzero trace in general. We have
\[
 E|B|^2=e+O(e^2+\Delta)=(1+o(1))e .
\]
In fact \(E|B|^2=e+\operatorname{Var}u/d+(EH/\sqrt d-\sqrt d/U)^2\), and
\(1/U-(U-b)/d=(e+C_U+\operatorname{Var}u/d)/(U-b)\).
The bulk restriction loses only \(O_\varepsilon(\Delta)\) in this norm squared.

Retain T42's diffuse commutator with its logarithmic cutoff. It gives
\[
 2E[1_{\mathcal B}G]\le(1+o(1))K
\]
with the bulk taken sufficiently slowly shrinking as \(d\to\infty\). Explicitly apply that result with cutoff threshold larger than \(\sup_{\mathcal B} w/q=O(\varepsilon)\), tending to zero with \(\varepsilon\), and then let \(\varepsilon\downarrow0\) diagonally. All \(O_\varepsilon(\Delta)\) terms below multiplied by \(b\) become \(o(\Delta)\), and any \(O_\varepsilon(\Delta)\) lost bulk norm is \(o(e)\). Now
\[
 \operatorname{tr}(A^2B^2)=G+(p_3-q/U)^2/q,\qquad
 \operatorname{tr}(A B^2)=\Theta+\mathcal E .
\]
On the bulk the square remainder in the first identity has expectation \(o(\Delta)\): use \(p_3-q/U=\Theta+(q/H)(q-H/U)\), \(\Theta^2\le O(\varepsilon)G\), and (55.1). Thus
\[
 2E[1_{\mathcal B}\operatorname{tr}(A^2B^2)]\le K+o(\Delta),\qquad
 \Delta=b E[1_{\mathcal B}\operatorname{tr}(A B^2)]+o(\Delta).    \tag{55.4}
\]
The second identity uses (55.2) and the bad-set estimate. The small remainder is relative to \(\Delta\), not merely to \(e/d\).

Further,
\[
                         E\|B-C\|_F^2=O(\Delta).                  \tag{55.5}
\]
For this use a *fixed* smooth cutoff equal to one on a small fixed \(\mathcal B\), zero outside a slightly larger such bulk. The loss in \(L^2\)-norm squared is \(O(\Delta)\). Inside the enlarged bulk the intrinsic derivative of \(B\) is just \(\nabla A\), controlled by \(K\) using the fully symmetric Kato bound from T42 since \(\kappa_{\max}/s\) is small there. The cutoff derivative is bounded by \(C(|\nabla s|+|\nabla H|/\sqrt d)\le C'|\nabla A|\). The two normal slots of the ambient derivative add \(2\operatorname{tr}(A^2B^2)\), again \(O(\Delta)\) by the same fixed-bulk estimate. Apply ordinary even stability to each centered component of the cutoff tensor. This proves (55.5), with a fixed implied constant independent of the shrinking bulk later used.

## 3. Outliers at the relative scale \(\beta/2\)

Write \(S=E\nu\nu^\top,\ T=Ex\nu^\top\). The identity \(T=EA+bS\) and R27 give
\[
 C+I/U=T+(1/U-b)S\succeq \frac{b}{3-Eq} I ,
\]
since \(bU\to0\). In particular, for the increasingly ordered eigenvalues \(c_i\) of \(C\), put \(a_i=\sqrt d(c_i+1/U)\); then \(a_i\ge (1/2-o(1))\beta\) with **relative** error. At each point order the ambient eigenvalues \(v_i\) of \(B\), including the artificial zero eigenvalue, and set \(l_i=\sqrt d(v_i+1/U)\). Terms involving any zero \(v_i\) do not matter in the weighted quantities below.

Hoffman–Wielandt and (55.5) yield
\[
 E[1_{\mathcal B}\sum_i v_i^2(l_i-a_i)^2]=o(\beta^2 e)
\]
because on this bulk \(\max_i v_i^2=o(1)\) and \(d\Delta=O(\beta^2e)\). Therefore \(M_1=E[1_{\mathcal B}\sum l_i v_i^2]\ge(1/2-o(1))\beta e\). Put \(M_2=E[1_{\mathcal B}\sum l_i^2 v_i^2]\). By (55.4),
\[
 2M_1^2/[(1+o(1))e]\le 2M_2\le dK+o(\beta^2e)
      \le\beta M_1-2dV+o(\beta^2 e).
\]
This forces
\[
 V=o(\beta^2e/d),\qquad
 E[1_{\mathcal B}\sum_i v_i^2(l_i-\beta/2)^2]=o(\beta^2e).
\]
Replacing \(l_i\) by \(a_i\) preserves this estimate. It then holds deterministically with \(c_i^2\) in place of the weights: the transfer error is bounded by \(O(\max_i(a_i-\beta/2)^2)\,E\sum_i(v_i-c_i)^2=O(1+de)\,O(\Delta)=o(\beta^2e)\) and the bulk has probability tending to one. Since \(\sum c_i^2=(1+o(1))e\), choose an index set \(\mathcal I\) carrying all but \(o(e)\) of this weight where \(a_i=\beta/2+o(\beta)\) uniformly. Its size \(M\) satisfies
\[
                         1\le M=(1+o(1))de=o(d).
\]
This is because \(d c_i^2\to1\) uniformly there.

## 4. Relative form of T44's final contradiction

Work in the eigenbasis of \(C\) with projection \(P\) onto \(\mathcal I\). Put
\[
 \alpha=\beta/2,\quad \delta=\sqrt M/d,\quad
 h=(H-EH)/\sqrt d,\quad N=|P\nu|^2,\quad t=|x|^2.
\]
By (55.1) and (55.3), \(\|h\|_2=O(\beta\delta)\), \(s-m=h+o_{L^2}(\beta\delta)\), \(1-Eq=\beta(1+o(1))/d\). Consequently
\[
 q-Eq\ge 2h+o_{L^2}(\beta\delta)-O(\beta^2\delta^2),
\]
with the \(L^2\) error centered, by keeping the nonnegative square \((s-m)^2\).

Since \(E q N=E\|AP\|_F^2\),
\[
 E\|(A-\alpha I/\sqrt d)P\|_F^2\le o(\beta^2 M/d)+O(EN/d).
\]
Indeed use \(A=B+I/U-\nu\nu^\top/U\), (55.5), and the chosen eigenvalues of \(C\). The preceding lower bound on \(q-Eq\) gives
\[
 (Eq) EN\le E q N+O(\beta\delta)\sqrt{EN}+O(\beta^2\delta^2).
\]
Combining yields \(EN=O(\beta^2 M/d)\). Substitution back gives \(E q N=(\alpha^2+o(\beta^2))M/d\) and \(EN=(\alpha^2+o(\beta^2))M/d\); the latter equality uses also the upper bound on the covariance by retaining at most \(\operatorname{Var}s\) from the nonnegative square. In particular \(\sqrt d T_{ii}=a_i-(\sqrt d/U-\beta)S_{ii}=\alpha+o(\beta)\) uniformly for \(i\in\mathcal I\).

Write \(\mu_i=E x_i^2=1+bT_{ii}-S_{ii}\) and \(Y_i=\nu_i-\alpha x_i/\sqrt d\). Then
\[
 \sum_{\mathcal I}|\mu_i-1|=O(\beta^2 M/d),\qquad
 \sum_{\mathcal I}E[Y_i^2+|\nabla Y_i|^2+x_i^2Y_i^2]=o(\beta^2 M/d).
\]
The first two squared terms follow by expansion and the preceding matrix estimate (the gradient is the tangential projection). The last follows as in T44 by testing \(-Dx_i=x_i-b\nu_i\) against \(x_iY_i^2\); coordinate moments of any fixed degree remain uniformly bounded.

For completeness take \(Z_j=\sum_{i\in\mathcal I}\mathrm{He}_j(x_i)\), \(j=2,4\), in probabilists' notation. Then \(DZ_j=-jZ_j+R_j\) where
\[
 R_j=jb\sum_{\mathcal I}\nu_i\mathrm{He}_{j-1}(x_i)
       -j(j-1)\sum_{\mathcal I}\nu_i^2\mathrm{He}_{j-2}(x_i).
\]
As in T44, \(\|R_j\|_2=o(\sqrt M)\) since \(N\le1, EN=o(1)\) and coordinate moments are bounded; also \(\|\nabla^{amb}Z_j\|_4=O(\sqrt M)\), \(\|Z_j\|_2=O(\sqrt M)\), \(EZ_j=o(\sqrt M)\), by the equation tested against \(Z_j\). We have \(\|X\|_4=O(\sqrt M)\) as in T44: \(E|X|^2=d+bU-Eu^2=O(M)\), \(\|t-Et\|_2=O(\sqrt M)\) by \(Dt=-2(t-Et)+2b(u-U)\), and \(E(u^2-U^2)^2\le O(d\operatorname{Var}u)+o(1)=O(M)\) by R11's tail estimate above \(2\sqrt d\). Here only an absolute \(o(1)\) tail bound is needed, not a bound in terms of \(\beta\).

The fixed comparison scale now gives
\[
 E\nabla h\cdot\nabla Z_j=(\alpha/d)E X\cdot\nabla Z_j+o(\beta M/d).
\]
Indeed \(\nabla h=A X/\sqrt d=(B+I/U)X/\sqrt d\). Replacing \(B\) by \(C\) in the ambient contraction costs at most \(O(\sqrt\Delta M/\sqrt d)=o(\beta M/d)\) by Hölder and \(M=o(d)\), and the deterministic restriction to \(\mathcal I\) is \((\alpha+o(\beta))/\sqrt d\). We have \(E X\cdot\nabla Z_2=2M+o(M)\) from \(EN=O(\beta^2M/d)\), \(\|u-U\|_2=O(\beta\sqrt{M/d})\), and the coordinate moments. Also \(E X\cdot\nabla Z_4=o(M)\) by \(\operatorname{div}_\gamma X=d-t+bu\) and spectral separation of \(t-Et\) and \(Z_4\) in their drift equations. Since \(|EhR_j|\le o(\beta M/d)\), integration by parts gives \(E h Z_2=\alpha M/d+o(\beta M/d)\), \(E h Z_4=o(\beta M/d)\).

Finally use the individual centered even tests \(f_i=x_i^2-\mu_i\).
\[
 L f_i=(q-1)f_i+2b(x_i\nu_i-T_{ii})-2(\nu_i^2-S_{ii}).
\]
The Hermite identity yields \(\sum f_i^2=2M+4Z_2+Z_4+O_{L^2}(\beta^2M/d)\). In the covariance with \(q-Eq\) use the nonnegative sum of squares before discarding \((s-m)^2\), and pair the centered \(L^2\) errors only with the nonconstant terms. The contribution of \(M\operatorname{Var}s=O(\beta^2 M^2/d^2)\) is negligible. Hence
\[
 E[(q-1)\sum f_i^2]\ge (-2\beta+8\alpha)M/d+o(\beta M/d).
\]
The other two terms in the summed stability test contribute \(O(\beta^2 M/d)=o(\beta M/d)\) by the estimates for \(Y_i\) and the coordinate moments. Thus
\(\sum E f_i L f_i\ge(2+o(1))\beta M/d>0\), contradicting stability. The argument needs \(b>0\) but no positive lower bound on its order of magnitude.


Internal audit: Geometry and Transport independently read the asymptotic, geometric and pressure steps. The result retains smooth compact convexity and ordinary even-volume stability, has no effective small-pressure cutoff, and is not an unrestricted profile theorem.
