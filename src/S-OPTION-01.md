# S-OPTION-01. A normal variance square and a tangent support plane, not a search for local witnesses

**Optional replacement of V247 §2 only.** Retain V247 §1, S99z and all their original hypotheses including R337. At the two earliest knots, in the near-core range of B247 only, the following argument avoids the adaptive V247 search over normal/tangent prices. It needs neither the two-column graph of V246 §3 nor a polar alternative. The replacement is still computer-assisted: five whole boxes, three polynomial signs apiece, with 86,324 tensor Bernstein coefficients. These are different units from the baseline 26,093 adaptive leaves. No new contact range or global assertion is made.

Use V246 §§1–2 on
\[
 -.16\le L\le .25,\ .347\le p\le .95
 \quad\text{or}\quad
 .25\le L\le1.60,\ .347\le p\le .90,\qquad 1.022\le B\le1.191.
\]
Here \(D_*\le.228,\ D=1+D_*+L-p^2,\ r=1+BL/4,\ x=r-p>0\).
All parameters defining the differentiated field, and its single centering debit \(.021EL^2\), are unchanged. In particular \(\sigma=.90,\rho=.17,\alpha=.85,\beta=.16,\eta=L_+^4/1.6^3,\lambda=.85\) on this region (left derivative at 1.6).

## 1. Two losses that can be fixed in advance

Take \(j=.18\) for the mixed-gradient Young inequality in (246.3). The remaining gradient price may be lowered to \(R=.110\). Indeed \(p^4D/r^6<1/3\). For \(L\le0\) use \((4/27)(1.228+L)^3/(1+.29775L)^6\), increasing to zero in the L-coordinate. For \(L\ge0\) first replace r by \(1+.2555L\); maximize over \(p^2\) at the smaller of \(2(1.228+L)/3\) and \(.95^2\). Before the crossing at \(L=.12575\) the bound increases. After the crossing it peaks at \(L=(4/1.022-6(1.228-.95^2))/5\) with value \(<.330\).

Write \(P=aH_0,\ T=KX,\ Z=K^{-\top}W\) as there. Substitution of
\(Z\cdot\nu=p(W\cdot X-Z\cdot P)\)
leaves the P price
\[
 \left[\frac{.39108}{\epsilon}+\frac Bp-\frac{B^2}{4j}\right]|P|^2
   +B P\cdot(\sigma p^3 Z-phT).
\]
Thus the debit after completing is at most
\(d_0|\sigma p^3 Z-phT|^2\) with
\[
 d_0=.091>\frac{.02908}{.39108+.0874/.95-.02908/.18}.
\]
Only now expand, using \(Z\cdot T=W\cdot X,\ |Z|\le i|W|,\ i=2.223\). The pure image term is \(-\delta|T|^2\) with \(\delta=d_0p^2h^2\). Here \(h=p^{-2}-p/r^3,\ g=B/(2p^2),\ \psi=Bh/2,\ w=(\sigma-r^{-2})p^2,\ z=(p/r^2-1/p)/2\).

## 2. Geometry of the image and the normal variance

Set \(\kappa=1.375,\ m=1.050,\ M=2.381\). The two balls \(\|K\|\le M,\ \|K-\kappa I\|\le m\) of R335–6 imply, for every \(0\le t\le\delta\),
\[
 -\delta|T|^2\ \ge -(\delta-t)M^2D+t(\kappa^2-m^2)D-2\kappa tX\cdot T.
\]
This replaces the squared norm of the curvature image by a **plane** when \(t=\delta\). The tangent component of T is \(p(W+gX)+(\Pi\nabla H_0)X\). Hence its remaining derivative pairing costs exactly the bound
\[
 R|\Pi\nabla H_0|^2-2\kappa t X\cdot(\Pi\nabla H_0)X\ge -\kappa^2t^2D^2/R.
\]
No division by D is necessary. Orthogonally the normal row \(N=(\nabla H_0)^\top\nu\) satisfies \(N-W-gX=\Pi K^\top\nu\). Insert
\(s(|N-W-gX|^2-m^2)\le0\) and complete in N, with
\[
 (t,s)=
 \begin{cases}
 (0,1.4g-R),&p\le.60,\\
 (\delta,5.8g x^2),&p\ge.60.
 \end{cases}
\]
Both s are nonnegative. The point is to control the large reciprocal slope by the raw ball at low p, but to use its shifted supporting plane higher up, where the normal variance price now vanishes quadratically at \(p=r\). There is no derivative of these prices.

For explicit verification put \(S=R+s,\ v=R-w,\ Z_0=\psi-sg,\ e=(B/.341)^2\) and
\[
\begin{aligned}
 A&=2-\alpha+R-d_0\sigma^2i^2p^6,\\
 C&=B(p^{-2}-\sigma p^3+\sigma-r^{-2})+4\beta p^3(L-\eta)
       +.30\psi+2d_0\sigma p^4h+1.70xp^2-2\kappa pt,\\
 E(0)&=\alpha[(2e-B/p)z^2+(eL-B(p-1))x^2]
       -.021L^2+\beta Bp(L-\eta)(L-2(p-1))\\
     &\qquad+\beta p^2\eta[(2e-B/p)L-2B(.228)/p]-sm^2,\\
 E(D)&=E(0)+D\{sg^2-\alpha\psi^2-4\beta p^2\eta'
             +t(\kappa^2-m^2-2\kappa pg)-(\delta-t)M^2\}
             -\kappa^2 t^2D^2/R .
\end{aligned}
\]
We lowered \(1/\epsilon\) to e and increased the explicit \(D_*\) in the taper to .228. The first change is legal even for negative L: there \(z^2=x^2(p+r)^2/(4p^2r^4)\ge x^2\), so \(2z^2+Lx^2\ge0\). The second uses \(\eta\ge0\).

The resulting lower expression is exactly
\[
  (A-v^2/S)|W|^2+(C-2vZ_0/S)W\cdot X+E(D)-D Z_0^2/S .
\]
For instance the normal completion gives \(-|(w+s)W-Z_0X|^2/S\); use \(w+s=S-v\). This explains the cancellation to \(+.30\psi\) in C. Let
\[
 G=SA-v^2,\quad
 H(D)=4G E(D)-D(S C^2-4CvZ_0+4A Z_0^2),\qquad D_+=1.228+L-p^2 .
\]
The entire control reduces to \(G>0,\ E(0)>0,\ H(D_+)>0\). Indeed H is concave in D if \(G>0\), its value at zero is \(4GE(0)>0\), and \(0\le D\le D_+\). The determinant simplification cancels the apparent extra \(v^2 Z_0^2\) term. No comparison of separate optimized endpoint witnesses is involved.

## 3. Fixed polynomial signs

The companion S-OPTION-01.py (Python 3.9+ with SymPy; run with assertions enabled) forms \(p^2r^4G,\ p^6r^{12}E(0),\ p^8r^{16}H(D_+)\) in that order. It checks the five full boxes obtained by splitting at \(L=0,\ p=.60\), taking the positive-L portion up to p=.90 together and the remaining rectangle \(0\le L\le.25,\ .90\le p\le.95\) separately. B is never split. The minimum three controls on the union exceed .01739, .000520 and .00002111 respectively; exact integer floors and degrees are in S-OPTION-01.out.

For a direct independent reproduction in one coordinate of degree n, substitute \((a+bu)/(1000(1+u))\) for bounds \(a/1000,b/1000\) and multiply by \([1000(1+u)]^n\). Apply in all three coordinates. Every coefficient is positive; endpoints follow by taking the respective constant or leading powers. Equivalently divide by the positive common scale and the three binomial factors to obtain the Bernstein controls printed in the replay. This is one fixed polynomial expansion, not a sample-grid or a floating-point choice of witnesses.
