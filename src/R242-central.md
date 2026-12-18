# R242-central. The same inverse translation works at the two preceding support scales

Optional replacement of **only** the S99v central comparison (545 regions). Use T236 at the positive T133 contact with spare-line stability, \(k=11,12,\ k\le d\le k+2\), R216 and V245 §1. In the notation of S99v the field parameters are exactly
\[
 (\alpha,\beta,\sigma,\rho)=(.85,.16,.90,.17),\quad \eta=(2/3)^3 L_+^4,\quad c_0=.018,
\]
through \(L\le.45\). Take the **zero** divergence multiplier \(\lambda=0\) in V246: the drift of V247/V252 must not be introduced here. Keep \(B=b/a,\ 1.018\le B\le1.16,\ p=au,\ D=1+D_*+L-p^2\). T236 §5 gives \(\operatorname{sym}K\succeq I/2.34\), a genuine hypothesis here, not a consequence of an inverse norm bound alone.

## 1. Retain just one inverse translation

Use V246–a and V252 §1 unchanged except for
\[
 i=2.34,\qquad I=(B/.30731)^2\le 1/\epsilon,\qquad D_+=1.195+L-p^2,\qquad
 \tau=.40187 I+B/p .
\]
The last bound follows from \(\lambda_\perp\ge1.689\), and \(1/\epsilon\) has nonnegative net coefficient (the \(L\eta\) term is also nonnegative). Throughout
\[
 r=1+BL/4,\ R=.17,\ r_1=.45Bp^3,\ d_{\rm aux}=.15p^4,\qquad s_1=t=c=f=0 .
\]
In particular \(\tau-r_1^2/d_{\rm aux}=.40187I+B/p-1.35B^2p^2\). The cancellation \(r_1/p=.45Bp^2\) and V252's four half-coefficients do not depend on the radial taper, pressure aperture or drift. In the scaled quadratic of V246a use the same translation at \(D=0,D_+\), replacing \(D_*\) by \(D-1-L+p^2\) in each. Only the two normal variables and constant survive at zero; \(E(0)\ge0\) and the pivot at \(D_+\) suffice there. As in V252 one asks for \(A'>0\) and \(4A'E'\ge D(C')^2\) at \(D_+\), and no claim of strict positivity at the null point is needed.

## 2. The pressure roof can be imposed before the signs

The aperture \(D_*\le.195\) yields more than enough coverage for \(L\ge0\). For \(L\le0\), keep also
\[
 D_*\le .195-(B-1.06)_+,
\]
since \((13+B)(.30731/B)^2-1\) is \(<.182\) at 1.06, with derivative \(<-1.64\) above that point (S99v). By the tangent to the square root at 1.195, writing \(t=1/(2\sqrt{1.195})\in(.457,.458)\), we get
\[
 \begin{array}{ll}
 p-r\le .094+.167 L-.150(B-1.06),& L\le0,\\
 p-r\le .094+.204 L,& L\ge0.
 \end{array}
\]
Here \(t-B/4>.167\) in the first case and \(t-B/4<.204\) in the second. This pressure refinement restricts only the support interval, **not** \(D_+\) in the chord.

Write \(v\in[0,1]\) and use the following charts for \(p-r\) over the full B interval:
\[
\begin{array}{c|lll}
 L\in[-.28,0]&(.253+.167L-.15B)v&.20Lv&.20L-.08v\\
 L\in[0,.25]&.20Lv&.20L+.109v&-(.08+.29L)v\\
 L\in[.25,.45]&(1.15-r)v&(1.015-r)v&
\end{array}
\]
For each of the first two rows the largest \(p-r\) from the preceding display is covered, since \(.094+.204L\le.109+.20L\) through .25. The smallest reached p is at most .92 by the signs of \(B/4-.29,\ B/4+.20\). The last row covers \([1.015,1.15]\) since then \(1.015\le r\le1.15\). These are all S99v's central regions. Any surplus chart points where \(D_+<0\) impose only surplus polynomial signs and are not used as geometric endpoints.

## 3. Exact coefficient comparison

The script adapts V252.py, with no adaptive subdivision or witness search. The polynomial names, clearings and coefficient check are identical to V252 §3: \(M=p^4r^6\), \(u=Rp^2(\tau-r_1^2/d_{\rm aux})-D_+B^2/4\), and the four polynomials are
\[
 u/B,\quad ME(0)/(pr^2),\quad MuA'/(p^4B),\quad
 M^2u^2[4A'E'-D_+(C')^2]/(p^4 B^2).
\]
The symbol p in the chart substitution becomes v. All coefficients are nonnegative on the unitized boxes, with strict coefficients throughout for the first and third polynomials; the four least **positive** normalized coefficients times \(10^{10}\), rounded down, are \(4323638262,326776,37998634,43703\). R242-central.py takes no arguments, requires Python with SymPy and assertions on, and the eight complete outputs are in R242-central.out. This is still computer-assisted coefficient verification. No other comparison of V245 or S99v is replaced.