# S-OPTION-18. The reciprocal tangent completion closes the two conditional rows

**Ordinary positive T133/T240 core, \(0<b\le B:=.18\).** This is an interior estimate only, not a terminal exclusion. Use S-OPTION-17 row A with its stated chain (S-OPTION-15/16, T259/T260, R256–7). On that same core we prove
\[
 \boxed{\gamma<.575,\quad\lambda<.290,\quad t<.600,\quad D<.200.}
\]
Thus **S-OPTION-17 row B is available**, in particular its joint prices and \(\kappa<.986\). The key gain is to apply T224's reciprocal completion on the *whole fourth-order polar* \(G^\top G\), not its maximal direction: the derivative fit and the linear support term use the very same fluctuation. We also retain the fraction \(\lambda/\gamma\) in the exterior comparison rather than bounding it at small \(D\).

## 1. Uniform polar prices

Take \(\epsilon=b^2D,\ e=.0324(1.087),\ g=.495,\ P_0=.136,\ K=1.111,\ \rho=.316\). We start at \(D<.24,\ y>.80,\ \kappa<1.087,\ \gamma<.604,\ \lambda<.31,\ 1-y>.575\gamma D\). Use \(U,\Sigma,F,N,M,G=NF^{-1}-aI,\ C_0,\ c=\operatorname{tr} C_0,\ B_m,\ L_0=M(I-N)^{-1}\) from S-OPTION-16–17 and \(I(f)=\operatorname{tr}\Sigma f(U)\). Here \(A\) denotes the shape operator; \(P=p-1\). Then
\[
 \begin{array}{rcl}
  gb I\preceq U\preceq(a+P_0)I,\quad
  \|\Sigma^{-1}\|\le K,\quad \|N\|<.111,\quad
  \|L_0\|<.320,\quad \operatorname{Sym}L_0\succ0,\\
  \|G\|<.190,\qquad n:=E|G\nu|^2/D<.0213,\qquad
  E|(L_0-aI)\nu|^2/D<.15^2 .
 \end{array}                                                        \tag{1}
\]
Here \(\|\cdot\|\) is operator norm, \(|\cdot|\) Hilbert–Schmidt. These are the same translated estimates as R257 §§1–2 and S-OPTION-17. Details follow.

* \(\delta\le\gamma-g+(2-g)e<r=.1621\). For the translated cubic take \(\omega=.155\): \(2\omega(g-e)+(g+.575\cdot.604)\omega^2>r\) and \(K(1-.24e)>1+\rho^2\). The two endpoint margins of \((P_0+B(y-g))(P_0-By\omega)^2-(1-g)KB\omega^2\) exceed .000040 and .000225 at \(y=.8,1\), respectively; use log concavity and divide by b as in R257. Also \(1.009\rho^2+.24e<.111\). The Sylvester estimate of S-OPTION-17 yields
\[
 \|L_0-U\|\le 1.009K\rho c/4+bc/(1-.111)<.003,\qquad
 \|L_0-U\|<.02b,
\]
since \(c\le1.087b^2D\).
* The two endpoint prices \(K(.24)e/(2gB), K(.24)e/(2(P_0+.80 B))\) are below \(.053,.017\). As in R257 with \(\alpha=.30\),
\[
 \|G\|^2\le1.009 K(1.30)\max\{.0911^2+.053^2/.30,\ (.136+.017)^2+.017^2/.30\}<.19^2.
\]
R251 §3 gives \(n\le i+e(.19)^2<.0211\) with \(i=g^2 B^2+B(\rho+gB)r\). Similarly \(E|B_m\nu|^2/D\le i+e(.137)^2\) by \(N=F\Sigma^{-1}F+C_0\); use \(L_0-aI=B_m-bC_0(I-N)^{-1}\), adding at most \(B e\sqrt{.24(.111)}/.889\) to the square root.
* \(W=F^{-1/2}NF^{-1/2}\preceq .346 I\) by S-OPTION-16 §1 using \(c_*=.24e\). Thus \(2b\,\operatorname{Sym}G\succeq-\zeta I\), with
\[
 \zeta=\max\{.007,\ .034\, b^2/B^2\}.
\]
Indeed for \(b\le.080\) use the S-OPTION-16/R255 bound with endpoint .080 and \(w=.346,\ \beta=1.009/.488\); it is below .007. For \(b\ge.080\), \(\beta(.346)/b<9\), so \(2b^2(1-1/\beta)\) suffices.

Put \(H=G^\top G\). We need
\[
                           |H|\le.066.                              \tag{2}
\]
Use the R257 §2 decomposition \(J_0=\Sigma^{-1/2}C_0\Sigma^{-1/2}\) and, in the U basis,
\[
 0\preceq V^\top V\preceq (U-aI)^2+W_1,\quad
 V=\Sigma^{-1/2}G\Sigma^{1/2},\qquad
 (W_1)_{ij}=(J_0)_{ij}
 \frac{u_i(u_i-a)+u_j(u_j-a)+Kc}{u_i u_j}.
\]
Retain the diagonal contribution when squaring. As in R257 the absolute fraction times \(b/B\) is at most 2.10: the negative part costs at most \(2(1-g)/g\); for the positive part test low/low, mixed and high/high by \(2(.053-B(.80-g))/(gB),\ (P_0+.034)/(gB),\ 2(P_0+.017)/(P_0+.80 B)\), respectively. On the diagonal the fraction times \(b/B\), **without** absolute value, is at most \(1.10\): the diagonal fraction \(2-2a/u+Kc/u^2\) has no interior maximum, and the high/high price is below 1.093. Moreover
\[
 I((u-a)^4)/D\le b^2(y-g)^2+br[P_0-b(y-g)]\le B^2(1-g)^2+Br[P_0-B(1-g)] .
\]
Use the chord of \((u-a)^2\) on \([gb,a+P_0]\) as in R257, then \(y-g\ge .305>r\). Consequently
\[
 |H|^2\le(1.009 K)^2\left\{
 K(.24)[B^2(1-g)^2+Br(P_0-B(1-g))]
 +2P_0^2(1.10)K(.24)e+[2.10K(.24)e]^2\right\}<.06465^2 ,
\]
since \((B/b)\operatorname{tr}J_0\le K(.24)e\). This proves (2).

## 2. Pay the pressure reciprocal on the same fitted tangent plane

Let \(\widehat M=E(A/p),\ \Delta=\widehat M-M,\ v=EP^2,\ \Psi_2=Eq/p^2,\ Q=Eq,\ \mathcal E=E|A-L_0\Pi|^2\). Take \(s=.0095\). T224 (224.2) gives \(\Psi_2-Q\le\Lambda+.502v\) since \(v\le .31 B^2(.24)/2\); R246 (246.2) gives \(\mathcal E\le c+R\), \(R=(\gamma-\lambda)\epsilon\). Use the T224.3 identity with \(H\) instead of a rank-one projector:
\[
 H:\Delta\le s(\Psi_2-Q+\mathcal E)+\frac{v}{4s}|H-2sL_0|^2
            + E P\,\langle(H-2sL_0)\nu,L_0\nu\rangle.                \tag{3}
\]
Indeed put \(Z=A/p-L_0\Pi\). Then \(E|Z|^2=\Psi_2-Q+\mathcal E-2L_0:\Delta,\ \Delta=-EPZ+L_0 E P\nu\nu^\top\); complete the square against \(H-2sL_0\). By (1), \(H:L_0\ge0\) and \(|L_0|^2\le1/.889\) by the least-squares identity \(E|L_0\Pi|^2\le Q\). Subtract \(a^2\) inside the last \(|L_0\nu|^2\) since \(EP=0\). With (1) and (2) this gives
\[
 \frac{H:\Delta}{bD}\le
 B s[1.087+.604+(.502+1/.889)\lambda/2]+
 \frac{B(.066)^2\lambda}{8s}
 +\sqrt{\lambda/2}\,[.320(.190)\sqrt{.0213}+2s(.18+.320)(.15)] .
                                                                    \tag{4}
\]
The first covariance uses \(E|H\nu|^2\le\|G\|^2 E|G\nu|^2\).

As in G297 use the deterministic predictor \(uG,\ u=.96\) directly in \(p\operatorname{tr}A(A-a\Pi)^2\). Retain the reciprocal instead of bounding \(A/p\) by \(I/a\). Since \(EA^2-aM=GM+\mathcal R,\ \mathcal R\succeq0,\ \operatorname{tr}\mathcal R=R\), this gives
\[
 X=\frac{y(\Xi+\Lambda-v)}D\ \ge\
 u(2-u)(\gamma-n)-u\zeta(\gamma-\lambda)
 -u^2\frac{H:\Delta}{bD}+.4 b^2\lambda .
\]
In the paired charge,
\(u\zeta(.604-\lambda)-.4b^2\lambda\le u(.034)(.604-\lambda)-.4B^2\lambda\).
For \(\zeta=.007\) use \(u(.034-.007)(.604-.31)>.4B^2(.31)\); on the other branch use monotonicity in \(b^2\). Thus (4) gives
\[
 X\ge \gamma-E(\lambda),\qquad E(l)=.04465-.0348l+.00672\sqrt l .     \tag{5}
\]
The three unrounded upper coefficients using \(n\le.0213,\ \gamma\le.604\) are at most .044646, \(-.034810\), .006712 respectively.

## 3. The angular and pressure faces

By T225, if \(\lambda\ge.29\) then \(\lambda\le1.00405/4+E(\lambda)\) (complete the square in X), impossible already at .29 and E decreases there. If \(\gamma\ge.575\), T223.2 gives \(X\le q_0-(\lambda-\gamma/2)^2/(\gamma q_0)\), \(q_0=\sqrt{\gamma/2}\). Tangent E at \(\gamma/2\), using \(|E'|\le.035\) there. Then
\[
 \gamma-q_0\le E(.2875)+.035^2(.604)(.55)/4<.03836,
\]
but \(.575-\sqrt{.575/2}>.03880\). T259 with \(C=.146\) now gives \(t<.600\) by substitution at .600 and monotonicity of the ratio.

Suppose \(D\ge.20\). Then the two \(\delta\) bounds of S-OPTION-17 give
\[
 \gamma\ge g-1.505e+.20(g-e)^2/(1-1.20 g)>.546 .
\]
Substitute \(y\le1-.575(.546)(.20)\) in the denominator to get \(\gamma>.56\). Hence \(z=\lambda/\gamma>.38\): otherwise \(2z(1-z)\le2(.38)(.62)\), whereas by (5) and T223.2 it is at least \((\gamma-.0452)^2/\gamma>2(.38)(.62)\). Here \(E<.0452\) by completing in \(\sqrt l\).

Use the same G in the S-OPTION-13 §1/S-OPTION-16 exterior test. There \(u_{\rm ext}=.0325\) suffices by (13.2) with \(w=.346,\ \gamma_0=.575,\ c_*=.24e\). Retaining z in the linear term and \(\|G\|\) in the quadratic term, one gets
\[
 P_2=\frac{(1-u_{\rm ext}-.017(1-.38))^2}{1+1.14u_{\rm ext}/B}>.7594 .
\]
Indeed \(G:\mathcal R/(\gamma bD)\ge-\zeta(1-z)/2\) and \(\operatorname{tr}G\mathcal R G^\top/(\gamma bD)\le b\|G\|^2(1-z)\); the extra denominator cost is nonpositive by \(1.14B(.19)^2<u_{\rm ext}\). Thus
\[
 1-y>\ell\gamma D,\qquad \ell=.67<\frac{.7594+.18(.38)/.586}{1+.18/.586}.
\]
Finally put \(y_0=1-.134\gamma\). Again by the two unweakened \(\delta\) bounds,
\[
 0\le[\gamma-g+(2y_0-g)e](y_0-1.20g)-.20(g-y_0e)^2 .
\]
This is increasing on \([.56,.575]\) and less than \(-.00081\) at .575. Contradiction. All uses of stability above are separate true upper estimates for the same core; no independent second copy of a slack term is assumed.