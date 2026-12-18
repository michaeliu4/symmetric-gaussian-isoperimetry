# V193. Two pressure identities stabilize the fifth-order radial taper at n=19

Use the S98zzzb §§1–2 two-column form with \((\alpha,\beta,\sigma,\rho)=(.85,.17,.88,.17)\), \(\eta=\min(L_+^5,L_+)\), and a centering charge \(.017 L^2\). Assume the frame cost \(E|\nabla H_0|^2\ge1.51E|H_0|^2\), V192's norm and column bounds rounded up to \(2.56,2.33,1.28,1.301\) respectively, and
\[
 .052\le\epsilon\le.05892,\quad \epsilon S\le.122,\quad
 .25083\le b\le.25342,\quad 1.033\le B\le1.108,\qquad p\ge .30.
\]
The lower bound on B follows from \(.25083/\sqrt{.05892}>1.033\).
This patch proves the S98zzzb Schur sign precisely on the union
\[
 \{L\le1,\ p\le.82\}\quad\cup\quad
 \{.38\le L\le1,\ .82\le p\le1.015\}\quad\cup\quad
 \{.50\le L\le1\}.
\]
At the seam \(L=1\), the left derivative is again the more costly convention. No global exclusion follows from these regions alone.

### 1. Keep pressure tied to both radial coefficients

In this notation the two identities
\[
                  \epsilon=b^2/B^2,\qquad \epsilon S=(18+B)\epsilon-1
\]
must be kept together: increasing B reduces both denominator uncertainty and the upper bound for D. In particular \(\epsilon B^2\le .06424\).
Let the box be \(L\in[l,u]\), support \(p\in[i,j]\), ratio \(B\in[m,M]\).
Use
\[
 e=\min(.05892,.25342^2/m^2),\quad
 H=\min(.122,(18+m).25342^2/m^2-1),\quad
 h_-=\max(0,(18+M).25083^2/M^2-1).
\]
Then \(\epsilon\le e,\ h_-\le\epsilon S\le H\); in the following \(H\) denotes the local upper bound, not curvature.
Use \(D\in[\max(0,1+h_-+l-j^2),D_+]\), \(D_+=1+H+u-i^2\), skipping negative upper endpoints. The total range is covered by \(L\ge-1.034,\ p\le1.457\) since \(D\ge0\).

Take S98zzzb's Young coefficient \(1/4\). With \(r=1+BL/4,\ r_-\) the interval lower bound on r, use the following upper replacements in the completed squares:
\[
 c=\frac{M^2(1-U)^2}{4\max\{.077,\ .17-j^4 D_+/(4r_-^6)\}},\qquad
 d=\frac{.01606}{.2533+.052/j-.06424}.
\]
Indeed \(R\ge .17-\tfrac1{27}[(1.122+L)/r^2]^3>.077\), by maximizing in support and using the increasing bounds with denominator \((1+L/4)^2\) on \(L\ge0\) or \((1+1.108L/4)^2\) otherwise. Also \(.83(1.51)-1=.2533\). The replacements are made before expanding the nonnegative squares.

### 2. The estimate

Write \(h=p^{-2}-p/r^3,\ z=(p/r^2-1/p)/2,\ v=.88-r^{-2},\ K=.88(1-V),\ T=L-L_+^5\), with K a local scalar in this paragraph. As in V188 use
\[
\begin{split}
 A&=1.15+2(1-U)vp^2-4cv^2p^4/B^2-dK^2p^6(2.33)^2,\\
 P&=p^2[2.56U|v|+1.301 B V(.88)],\\
 C&=B[p/r^3-Kp^3+(1-U)v]+.68 p^3 T+
        h[B(.15+U)+4cv p^2/B+2dKp^4],\\
 E_0&\ge .85F z^2+D\{UB^2h/(2p^2)-h^2[c+dp^2(2.56)^2+.2125B^2]\}\\
   &\qquad +.17BpT(L-2(p-1))+.17p^2 L_+^4 Q-.017L^2-1.28 BU |h|\sqrt D .
\end{split}
\]
Here \(F=2/e-M/i\). The fifth-order taper after collecting the whole adverse derivative term uses the lower bound
\[
 Q=\min_{\lambda\in[l_+,u_+]}
     \left[F\lambda^2-2(10+MH/i)\lambda-20(1+H-i^2)\right],
\]
obtained by clipping the vertex to this interval. This keeps the loss at the same L as its multiplying positive radius. The term vanishes at \(L\le0\). All these bounds use the original variable \(p\), with no rescaling in the Schur determinant \(4A E_0-(P+|C|\sqrt D)^2\).

### 3. Fixed two-dimensional replay

Take ratio cuts \(1.033,1.045,1.060,1.108\), and the following disjoint-interior rows within each band:
\[
\begin{array}{c|rr|r}
p&U&V&L_{\min}\\\hline
[.30,.74]&1&0&-1.034\\
[.74,.82]&.62&0&-1.034\\
[.82,.978]&.56&0&.38\\
[.978,1.015]&.45&0&.38\\
[1.015,1.105]&.20&0&.50\\
[1.105,1.175]&.325&0&.50\\
[1.175,1.225]&.41&.090&.50\\
[1.225,1.265]&.425&.20&.50\\
[1.265,1.31]&.50&.32&.50\\
[1.31,1.457]&.70&.55&.50
\end{array}
\]
All have upper L endpoint 1. Use V188 signed rational endpoints, now also taking v through either sign. Take T between the minimum endpoint and \(\min(.535,u-l_+^5)\); indeed \(\max T=.8/5^{1/4}<.535\). Keep the displayed h coefficient grouped, the non-taper D coefficient grouped and use Q as above. Round \(\sqrt D\) up by integer square root on a \(10^{-12}\) grid. If either sign is not above .0001 bisect on the longer side in \((L,2p)\); break ties in favor of p.

The rational sidecar V193.py, with output V193.out, gives 10590 leaves including empty ones, depth at most 17. Across the thirty rows, A exceeds .04054 and the determinant exceeds .00010537. This is a conditional scalar verification only.
