# R278. One affine price from the fourth trace

**Optional replacement of R272, not a new range.** Use the actual S-OPTION-30 output on its ordinary positive T133 core:
\[
 .22\le b\le B=.25,\quad .76\le y=a/b\le1-\eta\gamma D,\quad
 (D,\gamma,\lambda,k,t)\le(.34,.70,.37,.45,.69),\quad \eta=.583,\quad \sigma=.49.
\]
Here \(k=\kappa\); unlike R272 we have not rounded up k to .46 or rounded down the displacement. Then
\[
 D<.24,\qquad\gamma<.61,\qquad\lambda<.31,\qquad t<.63.
\]
The only varying prices below are the actual variables. In particular the normal and reciprocal estimates use one fixed fit each and no moving interpolation. The point is to spend the fourth *spectral moment* of the regression rather than its largest singular value times the full second moment. A single odd linear combination and the supporting function of a disk then suffice. There is no reliance on R277's numerical inputs.

Use R270 notation, \(\epsilon=b^2D>0,\ c=k\epsilon,\ v_0=v/\epsilon\le\lambda/2,\ J_0=S^{-1}CS^{-1},\ I(f)=\operatorname{tr}\Sigma f(U)\), \(Z=\gamma-X\) as in R271, and \(e=.45/16\).

## 1. A fixed frame

Take \(T=1.016,\ \beta=2.071,\ g=.49\). As in R271 §1,
\[
 gbI\preceq U,\quad \|\Sigma\|\le T,\quad b\|F^{-1}\|\le\beta,\quad
 r=I((x-gb)(x-a)^2)/(bD)\le R=\gamma-g+(2-g)b^2 k.
\]
Indeed use the R27 floor first with .489: \([2+(2+.34(.37))/16](.489)-3(.489)^2/16<.99814\).
With \(r_0=\gamma-g+(2-g)e\), the size bound
\[
 D\le\frac{(1-g)r_0}{(g-e)^2+(g+\eta\gamma)r_0}
\]
increases up to .70 since \((g-e)^2>\eta r_0^2\). It gives \(D<.294525\) at .489, so repeat with .30 in place of .34 to get .49 (test \(<.99964\)), and \(D<.293\).

Set
\[
 \rho=.430,\quad h=.206,\quad K=1.104,\quad m=.245,\quad l=.232 .
\]
We have \(U\preceq\min(\rho,a+h)I,\ \|\Sigma^{-1}\|\le K,\ \|G\|\le m\).
Here are details, to avoid any moving-parameter assumption. For \(\omega\ge0\),
\[
 I((x-gb)(x-a-a\omega)^2)/b
 \le(1-g)\omega^2+
 [r_0-2(g-e)\omega-(g+\eta\gamma)\omega^2]D.
\]
Use \(\omega=.191,\ p_*=\gamma D/.70\); the right side only increases on substituting \(\gamma=.70,\ D=p_*\) since the remaining coefficient of D is negative. If \(x\ge\rho\) is a spectral atom, its contribution alone is at least
\((4\rho-g)(\rho-q_*+q_*\eta(.70)p_*)^2/K,\ q_*=B(1+\omega)\).
Indeed \(\Sigma^{-1}=I-bU+U^2+J_0,\ J_0\preceq c\Sigma^{-1}\), so the diagonal weight is at least \((1-c)/(1+x^2-.22x)\); the quotient increases above \(\rho\) and \((1+\rho(\rho-.22))/(1-e(.30))<K\).
The difference is a quadratic with coefficients \(>.000880,-.007462,.01645\), positive by discriminant. This proves the first cap and K. With \(\omega=.225\) the coefficient of D is now negative. An atom \(x\ge a+h\) costs at least \((4h+y-g)(h-By\omega)^2/K\); by log concavity check \(y=.76,1\), exceeding \((1-g)\omega^2\) by \(>.00059,.00127\).

Use the R265 midpoint on \(S^{-1}GS=U-aI+J_0U^{-1}\), centering \(J_0\) at \(Kc I/2\), with \(\alpha=.06,L_1=.038021,L_2=.011762\) majorizing \(Ke(.30)/(2gB),Ke(.30)/(2(h+.76B))\), respectively. Thus
\[
 \|G\|^2\le TK(1+\alpha)\max\{.1275^2+L_1^2/\alpha,\,
 (1+1/\alpha)L_1^2,\,(h+L_2)^2+L_2^2/\alpha\}<.05913<m^2.
\]
The one-input scalar square \((x-a+Kc/(2x))^2+(Kc/(2x))^2/\alpha\) is convex on the interval (differentiate, with \(a/x\le1/g\)); the first two prices cover the lower endpoint and the last covers \(a+h\).

The normal law \(W_N=F^{-1/2}NF^{-1/2}\) is orthogonally similar to \(U+U^{-1/2}J_0 U^{-1/2}\). Convexity of \(x+Kc/x\) on each of \([gb,\rho],[gb,a+h]\) gives \(W_N\preceq\min(.452,a+l)I\). Thus R255 with \(T\beta(.452)/.22<9\) gives \(\mathrm{Sym}\,G\succeq-b(y-1/(T\beta))I\).
The Sylvester estimate in R271 gives \(\|L-U\|\le TK\rho c/4\), hence \(\|L\|\le.432\).
Also
\[
 S^{-1}\mathrm{Sym}(L) S^{-1}=\mathrm{Sym}(U\Sigma^{-1})
 \succeq(1-B^2/4)U-\rho Kc I/8\succeq .975 U,
 \qquad H:L\ge.975\,\operatorname{tr}(HF)=.975 bD\gamma .
\]
For the product bound, positive contractions P,Q have \(\mathrm{Sym}(PQ)\succeq[(P+Q)^2-(P+Q)]/2\succeq-I/8\).

## 2. Use the fourth trace instead of a worst direction

We claim
\[
 \mathcal N\le N_*:=.01501+.138125(\gamma-.49)+.0159k <.23^2,\qquad
 |H|^2/D\le H_*:=.01795+.02167(\gamma-.49)+.0153k .
\]
In the second line, to cover also \(\gamma<.49\), the constant has been rounded up by more than \(.000004(.49-\gamma)_+\).

For the first bound expand as in G305 (305.3), purely algebraically:
\[
 \mathcal N\le g^2B^2+B(\rho+gB)R+
 [m^2+Ke(.30)-.22^2(g^2+.54g)] b^2 k .
\]
Indeed \(I(x^2(x-a)^2)\le g^2b^2(D-c)+b(\rho+gb)rD\). The cross \(2\operatorname{tr}((L-aI)LC)\) uses
\(x(x-a)\le gb(gb-a)+(\rho+gb-a)(x-gb)\)
with the nonnegative diagonal weights of \(\Sigma J_0\) in the U basis. The second term is covered by replacing r by R since
\(bD(R-r)\ge2\operatorname{tr}(\Sigma J_0(U-gbI))\)
by the expansion of \(bD\gamma\), and \(\rho+gb-a\le \rho+gb\).
The remaining terms cost \(Kc^2+m^2 c\); divide by D and use \(2(y-g)\ge.54\). The total k coefficient is \(<.015843\).

For the second, let \(K_s=\mathrm{skew}\,G,\ T_0=\mathrm{Sym}\,G\). The Sylvester trace bound
\(\|L-U\|_1\le(TK)^{3/2}(\rho-.22g)c/2<.20c\)
uses \([S^2,U]=-S^2[J_0,U]S^2\), multiplication on the right by \(S^{-1}\), and \(\|[J_0,U]\|_1\le(\rho-.22g)\operatorname{tr}J_0\).
Rank-one decomposition of C and the interval variance bound on \(F^{-1}\) give
\[
 |K_s|\le[.20+(\beta/.22-1/(T\rho))/\sqrt8]c<2.72 c.
\]
Use non-strict bounds at \(c=0\). Expand
\[
 |H|^2=\operatorname{tr}G^4+8|T_0K_s|^2.
\]
Put \(E_0=U^{-1/2}J_0U^{-1/2},\ X_t=U+tE_0,\ 0\le t\le1\). The positive-side ratio gives \((X_t-aI)^3\preceq l^3X_t/(l+.22(.76))\).
Since \(G\) is similar to \(X_1-aI\), differentiation under the trace gives
\[
 \operatorname{tr}G^4-\operatorname{tr}(U-aI)^4
 \le \frac{4l^3}{l+.22(.76)}
 [\operatorname{tr}J_0+|E_0|^2/2]
 \le\frac{4l^3c}{l+.22(.76)}
 [K+K^2(.45)(.30)/(2g^2)] .
\]
Finally apply the chord
\((x-a)^2\le(a-gb)^2+(x-gb)(h-(a-gb))\)
against \(I((x-a)^2\,\cdot)\). Raise \(b(y-g)\) to .1275 using \(y-g>R\), then \(b\le B\) in the remaining positive slope. This gives
\[
 \operatorname{tr}(U-aI)^4/D\le K[.1275^2+B R(h-.1275)].
\]
The constant is .0179469, slope in \(\gamma-.49\) is .021666, and the k coefficient including \(8m^2(2.72/16)^2(.45)(.30)\) is \(<.015232\).

## 3. Fixed multiplier

Use \(s=.0348\) in the exact R270 §1 square, before replacing \(H:L\) or \(|H|^2\). V271 as in R271 gives \(\Psi-Q\le\Lambda-1.80v\) since \(3/1.30-.5>1.80\). The polynomial \(f_s(x)=x(x-a)-2s(x+a)\) on this spectrum satisfies
\[
 |f_s|\le\max\{(.25+2s)^2/4+2s(.25),\ \rho h-2s(2\rho-h)\}\le.043062.
\]
For the second endpoint use \(x-a\le h,\ h>4s\). We obtain
\[
\begin{split}
 H:\Delta/(bD)\le Q_*={}&.25s(k+\gamma-.696\lambda/2)
  +.25(.30)(.185)\left[H_* /(4s)-.975(.22)\gamma\right]\\
 &+.04561(N_*+\lambda/8)+.431(.00211+1.104(.30)(.23)/16)k .
\end{split}
\]
Indeed the first term before increasing b is \(bs(k+\gamma-(1.80-K)v_0)\) after discarding the negative C term, with positive bracket. In the fourth trace term the bracket with .22 is positive even at \(\gamma=.70\), so use \(v_0\le.185\) there. For the leading covariance use \(\sqrt{TK}(.043062)<.04561\) and \(\sqrt{v_0\mathcal N}\le N_*+v_0/4\); the remaining cost is bounded by the last term since
\[
 2s(.432+.25)\sqrt{.30(K+\beta^2(.45)(.30))}/16<.00211.
\]
Now \(.04561/4>.25s(.696)\), so raise the remaining \(v_0\) to \(\lambda/2\) only **after** combining.

## 4. Affine cancellation

Use \(u=.96\) in the G297 softened deterministic square as in R271 and let \(\gamma_0=\max(.61,\gamma)\). Exactly as in R272,
\[
 b^2[2u(y-1/(T\beta))(\gamma-\lambda)-y\lambda/2]
 \le .066u(\gamma_0-\lambda)-.03125\lambda ,
\]
by raising gamma first, then y, then b. Consequently
\[
\begin{split}
 Z&\le u(2-u)N_*+(1-u)^2\gamma+u^2 Q_*+.066u(\gamma_0-\lambda)-.03125\lambda\\
 &\le-.05412+.21594\gamma+.0288k-.09214\lambda+.06336(.61-\gamma)_+.
\end{split}
\]
Independently V276.3 at zero shift, as in (272.2), gives
\(.235k\le.225-.3775\gamma+Z\): here \(\rho\le.430,K\le1.104,c\le.30e\), within its stated envelopes. Multiply by \(.0288/.235\) and add to eliminate k:
\[
 \boxed{Z\le-.03024+.1934\gamma-.105\lambda+.0723(.61-\gamma)_+.}
\]
If \(\gamma\ge.61\), maximize \(X-.105\lambda\) on the T223.2 disk \(X^2\le2\lambda(1-\lambda/\gamma)\). This gives
\[
 (.8066+.0525)\gamma+.03024\le\sqrt{\gamma/2+.0525^2\gamma^2},
\]
false by \(>.00109\) at .61 and increasingly false thereafter. Thus \(\gamma<.61\). If \(\lambda\ge.31\), then \(Z\le.055184-.1211(.61-\gamma)\), whence T225 gives
\[
 \lambda\le\gamma-X^2/(1+1/128)\le
 \gamma-[\gamma-.055184+.1211(.61-\gamma)]^2/(1+1/128)<.30457,
\]
by monotonicity through .61, impossible. The size fraction is now \(<.23626\) and T269a gives \(t<.63\) as in R272.

For later geometric uses of R272 §1 one recovers, **after** this conclusion, its zero-parameter constants \(\rho=.403,h=.153,K=1.07,m=.183\). Use the same translation with \(\omega=.156\), and the increasing quotient with denominator \(1+x^2-bx\), at \(x=a+h\) bounded by \(1+\rho h\); then \(L_1=.0305,L_2=.011,\alpha=.077\) in the midpoint test. These are just the single terminal substitutions in R272 §1, not part of any continuation argument.