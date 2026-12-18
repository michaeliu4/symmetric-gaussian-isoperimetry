# V188. Exceptional positive displacement for S98zzzb

Assume S98zzzb's two-column reduction with its constants and hypotheses. This proves its Schur sign **only** for \(1/2\le L\le1\), across the whole support range. At 1 use \(\eta'=4\), also covering the right-hand choice 1. No field is changed in this patch.

Take \(j=1/4\) constantly. The remaining pointwise Young fractions are
\[
 \begin{array}{c|cc}
   p&U&V\\\hline
   [.32,.82]&1&0\\
   [.82,1.17]&1/2&0\\
   [1.17,1.285]&1/2&1/5\\
   [1.285,1.43]&1/2&1/2
 \end{array}
\]
since \(p^2\le 1+.041+L\le2.041\).
The first completion denominator satisfies
\[
 R\ge .17-\frac1{27}\left(\frac{1.041+L}{(1+L/4)^2}\right)^3>.087
\]
by maximizing \(p^4(1+.041+L-p^2)\); the parenthesized expression increases on \([.5,1]\).
Also \(\tau>.240+.0585/1.43-.0625(1.05)^2>.211\).
Consequently increase the first cost coefficient c to .85 if \(U=1/2\), leaving c zero if \(U=1\), and increase \(d_0\) to \(d=.082\). This is valid before expansion since they are coefficients of nonnegative squares; the K norm replacement in the second square leaves it nonnegative by \(2.18\cdot2.20\ge1\).

For clarity set \(r=1+BL/4,\ v=\sigma-r^{-2}>0,\ K=(1-V)\sigma,\ \eta=L^4\). Here K denotes only the scalar. The exact remaining mixed coefficient becomes
\[
 C=B[p r^{-3}-Kp^3+(1-U)v]+.68p^3(L-L^4)
     +h[B(.15+U)+4cvp^2/B+2dKp^4].
\]
The two other coefficients use \(\epsilon\le1/16,\ \epsilon S<.041\):
\[
\begin{split}
 A&=1.15+2(1-U)v p^2-4cv^2p^4/B^2-dK^2p^6(2.20)^2,\\
 P&=p^2[2.06 Uv+1.225 BV\sigma],\\
 E_0&\ge .85(32-B/p)z^2+D\{UB^2h/(2p^2)-h^2[c+d p^2(2.18)^2+.85B^2/4]-2.72p^2L^3\}\\
 &\hspace{4mm}+.17Bp(L-L^4)(L-2(p-1))+.17p^2L^4[(32-B/p)L-.082B/p]
 -.019L^2-1.03BU|h|\sqrt D.
\end{split}
\]
In the sidecar V188.py use fractions, including decimal conversion from the printed literals. On rectangles \(L\in[a,b],p\in[p,t]\), all B are enclosed in \([1,1.05]\), D in \([\max(0,1+a-t^2),1.041+b-p^2]\), skipping only a negative upper bound. Bound \(L-L^4\) by its endpoint minimum and \(\min(.473,b-a^4)\). In C preserve the mixed coefficient of h, and in \(E_0\) group the affine coefficient of D before taking endpoints. For \(\sqrt D\) round up by integer square root at 12 decimal places. The final bracket of the term in \(L^4\) is positive since even \((32-1.05/.32)/2-.082(1.05)/.32>0\). Bisect L when its width exceeds twice the p-width, otherwise p. Stop when both A and \(4A E_0-(P+|C|\sqrt D)^2\) are greater than .0001. In the four strips respectively the terminal counts, depth, and strict lower bounds are
\[
 (136,10,1.056,.0148),\quad(732,13,.238,.000578),\quad
 (75,16,.068,.000917),\quad(35,13,.072,.0173).
\]
Entries for empty leaves are not lower bounds on any actual point. The first row has no empty leaves. The checked interval does not cover \(L<1/2\) or \(L>1\).