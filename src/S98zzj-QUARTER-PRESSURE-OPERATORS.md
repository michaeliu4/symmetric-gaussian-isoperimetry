# S98zzj. Angular and directional inputs through one-quarter pressure

Use hypothetical positive T133 contact geometry and the existing R166 estimates, now with \(.22\le b\le P\le .25\). The following are **necessary bounds**, not an extension of the integrated pressure comparison. The mechanism is to preserve the same scalar \(T-k\) in both terms of the normal compression. No tilt or small angular assumption is needed.

## 1. The upper operator

Write \(M=EA,\ S=E\nu\nu^\top,\ F=M+bS,\ q=s^2,\ Q=Eq,\ Z=EA^2=E q\nu\nu^\top\), so \(F=Ex\nu^\top,\ \Sigma=Exx^\top=I-S+bF\). Then
\[
 .471bI\prec M\preceq I/(2+b)\prec .451I,\qquad
 Z\prec cM,\qquad S\preceq cF,
\]
with the following successive upper endpoints:
\[
\begin{array}{c|rr|rr}
 P&c&\eta& r=0 & r=r_+\\ \hline
 .23&.920&.266&.73879&.99940\\
 .24&.956&.284&.75777&.99895\\
 .25&.994&.304&.77453&.99842
\end{array}
\]
In particular \(Z\prec M\) throughout. For the upper M bound use R170/Reflections' observation
\[
 0\preceq\Sigma-FS^{-1}F=I-(2+b)M-(S-M)S^{-1}(S-M).
\]
The lower M bound is R166. The S estimate follows from \(Z\succeq S-bSF^{-1}S\), on each generalized eigenvector of S against F, since \(M=F-bS\succ0\).

Suppose \(Ze=c_*Me,\ |e|=1,\ c_*\ge c\), and put \(r=|Me|^2/(e^\top Ze)\), \(\xi=\sqrt{T-k}\), \(k=E K/b^2\). By R166 §1 \(c_* r(c_*-a)^2\le bT\). Since \(a/b+T<1.293,\ T<.534\), this gives
\[
 r\le r_+=\frac{.534P}{c(c-.759P)^2}
\]
by monotonicity (\(.534P<c-1.293P\)). Apply the V117 projection as in R172 §2:
\[
 1\le \frac{P N}{.471(.451)}
 \left(\frac{.451+.471P}{c}-r\right)
 +\frac{(.911-P^2v)r/(1-\eta)+P^2 v(1-r)/\eta}{.911-.355}.           \tag{J.1}
\]
Indeed in (95.3) the first term is \(b^2N/(e^\top Z e)\), where \(b^2N\) bounds the squared q-weighted fluctuation of \(W=A/s+\chi\nu\nu^\top\) in one fixed direction about \(E(s W)/Es\). The chord
\(c_*r\le .451+.471b-.451(.471)b/(e^\top M e)\)
gives the first upper bound after replacing b by P. In the second term use
\[
 |E(sA)e|\le\sqrt{Q-b^2 v}|Me|+b\sqrt v\sqrt{e^\top Ze-|Me|^2},
 \qquad v=\operatorname{Var}(s)/b^2,
\]
Young with weights \(1-\eta,\eta\), and R166's \(Q>.911,\ \|Z\|<.355\). The replacement \(b\mapsto P\) increases this upper bound since \(r\le r_+<1-\eta\); the resulting quotient decreases in Q.

We can use \(L=\Lambda/b^2\le1.385T<.740\). In R166 §2 or R165 §2 with the same actual k, R166 and V95/G173 give
\[
 \begin{split}
 N&\le[2.374(.534-\xi^2)+P(.740+\lambda\xi)]/(2-1.25P),\\
 v&\le(.740+2\lambda\xi+\xi^2/(1-P^2))/2,\qquad
 \lambda=\sqrt{.740/(1-P^2)} .
 \end{split}
\]
These bounds use \(H_*\le L+\sqrt{L(T-k)/(1-b^2)}\) and
\(\sqrt{2v}\le\sqrt L+\sqrt{(T-k)/(1-b^2)}\). Substitution makes the right side of (J.1) affine in r and concave quadratic in \(\xi\) at both r endpoints. To reproduce the last two columns, put
\[
 D=\frac{P[(.451+.471P)/c-r]}{.471(.451)(2-1.25P)},\qquad
 E_0=\frac{P^2[(1-r)/\eta-r/(1-\eta)]}{.911-.355},
\]
\[
 I=D[2.374(.534)+.740P]+\frac{.911r}{(1-\eta)(.911-.355)}+.370 E_0,\qquad
 J=(D P+E_0)\lambda,\qquad K_0=2.374D-\frac{E_0}{2(1-P^2)} .
\]
At both endpoints \(K_0>.42\); \(I+J^2/(4K_0)\) is strictly below the displayed entry. These are elementary rational checks since only \(\lambda^2\) occurs. This contradicts (J.1).

## 2. Transfer to the mixed angular test

Apply R245's operator-interval proof with the third row of (245.1), valid by §1. Writing \(C=SF^{-1}\),
\[
 \operatorname{Sym}(SM^{-1})\succeq .471 bI,\qquad
 .471 bI\preceq\operatorname{Sym} C\preceq1.067I .
\]
Thus with \(B=ab,\ \Lambda=b^2L,\ \mathcal R=Z-S+bSF^{-1}S,\ R=\operatorname{tr}\mathcal R\), the inverse-tangent argument of S98zzd §2 gives
\[
 \Lambda+(1-B)^2(1+.471b^2)^2R\le b^2 T/(1-Pc).
\]
Use S98zzf §§1–2 and R244 notation for \(L>0\): \(D_0=1+R/\Lambda,\ p=au,\ l=p-1,\ C_0=C-aI,\ g=\nu^\top C\nu-E\nu^\top C\nu,\ \Gamma=b^2E|C_0\nu|^2/\Lambda,\ v=2E l^2/\Lambda,\ s_g=-b E l g/\Lambda\). Then putting \(\tau=Pc\) (with c from the applicable row),
\[
 \begin{split}
 0\le \Gamma\le\tau D_0,\qquad
 d_g=-bE qg/\Lambda&\le\Gamma+.529P^2(D_0-1)-\Lambda D_0,\\
 b^2(Eg^2+\mathcal Q(g))/\Lambda&\le1.5\tau(D_0-\Gamma),\\
 (2+r)s_g&\le\Gamma+.529P^2(D_0-1)
 +\sqrt{1.5\tau(D_0-\Gamma)[1-(1-r^2/2)v]}\qquad(r\ge0).
 \end{split}
\]
The first line is from the exact identity
\(d_g=\Gamma+B(D_0-1)-\Lambda D_0-b\operatorname{tr}(C\mathcal R)/\Lambda\) and R245. Hence \(d_g<.282D_0\), so \(d_g/2-.875D_0Q<0\) since \(Q>.911\); use (F.1) as before. The last line is R243's same two Cauchy terms. In (G.5) the two intermediate terms are bounded by
\[
 \frac{b E l^2\nu^\top C_0\nu}{\Lambda}
 \le \frac{P(1.067-.11)}2\,v,\qquad
 \frac{ab |E l A:C_0|}{\Lambda}
 \le .153\sqrt{v(D_0-\Gamma)}.
\]
For the first use \(a\ge b/2\ge.11\). For the second use R243 (243.6) with denominator \(2(.471)\), noting \(E|A-M|^2\le 1-B-(1-B)^2/(1.43+.0625)\) by R163. At \(B=.0625\) its upper endpoint times \(.25^2/.942\) is less than \(.153^2\); smaller B help by monotonicity.

## 3. Optional operator rows (conditional on a smaller T range)

For T133 contacts in the **subrange** \(T\le.460,\ \|Z\|_{\rm op}\le.330\), the same argument of §1 gives stronger constants by replacing \(.534,.759,.740,.355\) everywhere by \(.460,.833,.6371,.330\), respectively; here \(1.385\cdot.460=.6371\).
\[
\begin{array}{c|rr|rr}
 P&c&\eta&r=0&r=r_+\\\hline
 .23&.845&.228&.69835&.99935\\
 .24&.875&.244&.71745&.99862\\
 .25&.906&.260&.73645&.99840
\end{array}
\]
Again \(K_0>.42\). These rows do not themselves establish the smaller T and Z hypotheses.
