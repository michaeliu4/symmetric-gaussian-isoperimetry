# R159. Exterior and curvature budgets for the next pressure band

All statements concern T133 hypothetical positive maximizing paired-hazard contacts, with convex smooth even-stable core and free-line tests. They are necessary moment and dimension constraints, not a pressure exclusion. Use T134 and V117 notation without change. In particular \(A=d\nu,\ s=|A|,\ q=s^2,\ x=\mathrm{tr}(A/s)^3,\ u=x_{\rm pos}\cdot\nu,\ a=1/Eu,\ y=a/b\in[.5,1]\). The lower endpoint .5 follows from the R27–S80 trace cap (equivalently \(bEu\le2\)), and the strict upper endpoint follows from T133 and R139. The reference reciprocal radius is denoted by \(x_{\rm ref}\), not by \(x\).

### 1. Damping through .20

For \(0<b\le .20\), the exterior estimate improves to
\[
 .657<\omega<.76,\qquad W(1)/b <1-y+(b/\omega)(1-y-L),\qquad L=\Lambda/b^2.
 \tag{159.1}
\]
Indeed use V106–116 with these modifications. In the T134 §2 lower comparison replace .38 by .20. The indicated formula with \(.7944643131<F(.20)<.7944643132,\ .6510217096<F(.60)<.6510217098\) gives \(>.65776\) by the same Taylor check.

For the upper ratios keep \((j,l)=(3,1),(2,.76)\), reduce to \(b=a\) by monotonicity and use \(J=z^{j+1}/(j+1)-lz^j/j,\ H=z^3/3-z,\ u_0=\log f+z^2,\ v=aH/(1+a)\). For \(0\le t\le z\le4\) put
\[
 K=\int_0^z t^{j-1}(t-l)^2(1.8-.26t)\,dt.
\]
Then \((2+al+at)/(1+at)^2\ge1.8-.26t\), by concavity of the cleared difference in a and checking \(a=.20,l=.76\). There the difference is \(.352-.26t+.032t^2+.0104t^3\), at least \(.043\) (differentiate or expand at 2). Thus \(J-aK\) upper-bounds the scaled inner integral of \((1+al)^2(I_j-lI_{j-1})\) as in V116. The tail beyond 4 is bounded by \(.000027\), since \(f(4)<e^{-13.11},\ -(\log f)'\ge6\) there and the inner integral is at most \(z^4/4\).

We have \(e^{u_0}\ge e^{-2a/3}>.875,\ u_0\le v\le .20z^2\), and \(u_0\ge aH\) on \(J\le0\) by V106. Keep the denominator squared in the V116 chord:
\[
 (J-aK)e^{u_0}\le J(1+aH)-.875 aK
 -\frac{a^2}{1+a}J_+H+\frac{a^2}{6(1+a)^2}J_+ H^2(2+e^{.20z^2}).
\]
All V116 moment entries except K stay fixed; replace its two lower bounds by .05058,.06208 respectively. These follow by the same integration of polynomial times Gaussian on [0,4] (terms 0–89 of the exponential with the next absolute term bounding the error). Multiply the resulting upper bound including the tail by \((1+a)^2\). For \(j=2\) all four coefficients are negative, while for \(j=3\) it is convex on \([0,.2]\) and both endpoint values are \(<-.00047\). Hence \(I_3/I_2<1,\ I_2/I_1<.76\). This proves (159.1) by T134.

### 2. Initial estimates and a cubic shortcut

Henceforth let \(.15\le b\le.20\). We prove
\[
 \begin{gathered}
 0\le k\le T<.610,\quad h<1.26,\quad T+y<1.40,\quad
 L\le1.35T,\quad \zeta/b<1.40,\quad \mathcal Y<3.50,\\
 Q>.934,\quad m>.942,\quad M\succ.478 bI,\quad Z\prec .342 I,
 \quad Z\prec1.28 M,\qquad M-bZ\succ .377 b I .
 \end{gathered}                                                       \tag{159.2}
\]
As in V117, \(k=E(|\nabla A|^2-|\nabla s|^2)/b^2\) intrinsically, \(bT=E\mathrm{tr}\,A(A-a\Pi)^2,\ b^2 h=E(s-1)^2(1+s),\ Q=Eq=1-X=1-b^2(y+L),\ m=Es,\ \zeta=E q sx,\ \mathcal Y=Eqx^2/b^2,\ M=EA,\ Z=EA^2\). Use V117 §1, V119 §1's centering and V93. For \(j=J(sx,sx)/b^2\) their algebra has no .15 restriction:
\[
 \begin{aligned}
 &k\le T,\qquad h\le L+y(1-m)+\sqrt{L(T-k)/(1-b^2)},\\
 &T\le\sqrt{.62(2y-1)k}+b\sqrt{Lj}+b^2yL,\\
 &j\le1.08k+Es^3 x^3/b\le 2.08T+y ,
 \end{aligned}                                                        \tag{159.3}
\]
where the last step uses \(0\le x\le1,\ \zeta/b=T+y-b^2y(y+2L)\).
In the second line we can retain \(1.08k+T+1\) for the crude j bound, instead of \(2.08T+y\).

If \(Z\preceq cM\), \(bc<1\), then T134/T135 and (159.1) give (117.4):
\[
 L\le\frac{1+c}{1-b^4}(1-y),\qquad
 L\le\frac{T}{(1-b^4)(1-bc)}.                                        \tag{159.4}
\]
By S80 and T125, \(M\succeq bI/(2+X/(1-b c))\) in this case (R157 §3). Initially, \(X<b^2+.76 b(1-y)\le.116\) by T134, so \(M\succeq b(1-X)I/(2+X)\succ.417 bI\). Thus \(c=2.6\) works: otherwise (134.2) implies \(W(1)/b\ge.417(2.6-.2)^2/3.6>.667\), exceeding (159.1). Hence \(L\le3.61(1-y)\).

If \(T\ge.93\), (159.3) and Cauchy on \((\sqrt{2y-1},\sqrt{2(1-y)})\) give
\[
 \sqrt T\le\sqrt{.62+.04\cdot3.61(2.08+1/.93)/2}
              +.04\cdot3.61/(4\sqrt{.93})<.959<\sqrt{.93}.
\]
For any floor \(M\succeq gbI\), (134.2) at zero gives \(c=b+\sqrt{T/g}\) as an admissible bound. With \(g=1/(2+.116/(1-.52))\) this gives \(c=1.65\), hence \(L\le1.5T\), and \(1-m\le.02(y+L+h)<.102\) using the first line of (159.3).

Crucially one need not pass through the full fourth moment for the first damping:
\[
                         T\le2.09\,W(1)/b+bh.                       \tag{159.5}
\]
For \(s\le1.09\) this is immediate pointwise; above it \(\mathrm{tr}\, A(A-a\Pi)^2\le s^3-2as^2+a^2H\le s^3\) since \(H\le\sqrt d\,s\le2s/b\) by R27. Use
\[
 \left(1-\frac{2.09}{1+s}\right)s^3\le(s-1)^2(1+s)
\]
since \(2/s-1/s^3\le (4/3)\sqrt{2/3}<1.09\).

### 3. Two scalar comparisons

For an input row take \(L\le lT,\ 1-m\le P,\ j\le A_1 k+A_2 h+A_3+A_4T\). The last two entries below are **outputs** bounding T,h respectively.
\[
\begin{array}{cc|cccc|cc|cc}
 l&P&A_1&A_2&A_3&A_4&\eta&r&T_+&h_+\\\hline
 1.5&.102&1.08&0&1&1&.57&.80&.677&1.59\\
 1.39&.068&1.414&.251&.324&0&.51&.62&.610&1.26
\end{array}
\]
Use \(\sqrt{.62(2y-1)k}\le\eta(2y-1)+.155 k/\eta,\ \sqrt{Lj}\le rL+j/(4r)\). This gives an upper bound for \(1-y\) by (159.3). Substitute into (159.5) with (159.1), writing
\[
 D=2.09(1+b/\omega),\quad e=D/(2\eta),\quad C=e(.155/\eta+b A_1/(4r)),\quad
 F=b+eb A_2/(4r),\quad A=e(br+b^2)-2.09b/\omega .
\]
We obtain
\[
 (1+e-ebA_4/(4r))T < D/2+ebA_3/(4r)+Ck+Fh+AL.
\]
Check only the four corners \(b=.15,.20,\ \omega=.657,.76\), since right minus left is convex in b and affine in \(1/\omega\) **before** eliminating k,h. Put
\[
 \rho=\sqrt{l/.96},\quad g=1+e-ebA_4/(4r)-C-l\max(0,A+F),\quad
 H_1=D/2+ebA_3/(4r)+FP .
\]
For \(u=\sqrt{1-k/T}\) (take zero if \(T=0\)), the first line of (159.3) yields
\[
 T(g+Cu^2-\rho F u)<H_1,\qquad h\le P+(l+\rho u)T .
\]
Completing the square proves the two output bounds: at the four stated corners
\[
 T_+(g-\rho^2F^2/(4C))-H_1>.0011,\qquad
 (h_+-P)g-H_1l-\frac{\rho^2((h_+-P)F+H_1)^2}{4(h_+-P)C}>.0072
\]
in row 1; the margins exceed .0035 and .0081 in row 2. Further (159.1),(159.5) and the estimate of h give
\[
 T+y<1+\left[1-\frac{1-.20/(4\cdot1.75\cdot.96)}{D_+}\right]T_+
             +\frac{.20 P}{D_+},\qquad D_+=2.09(1+.20/.657).
\]
Indeed \(2.09/\omega-1\ge1.75\); maximize in \(\sqrt L\), and use \(b/D\le .20/D_+\) if \(\omega=.657\). To avoid requiring this last ratio inequality at other \(\omega\), first replace the coefficient D of \(1-y\) in \(T<D(1-y)+b(h-2.09L/\omega)\) by \(D_+\). The bounds are respectively \(T+y<1.444,\ 1.40\).

To verify the second input row, the first gives \(X\le .04[1.444+.5\cdot.677]=.07130,\ 1-m<.068\). Thus \(g_0=1/(2+.07130/(1-.2\cdot1.65))>.4747\) is a valid M floor coefficient, and \(.2+\sqrt{.677/.4747}<1.395\). Hence (159.4) gives \(l=1.39\).
As in V117 §2 and V119 §3, use \(\mu=Eqx/Q,\ N_x=Eq(x-\mu)^2/b^2\) and
\[
 N_x\le[(4/3)k+.2h]/1.75,\quad
 (2\sqrt Q-1)\sqrt Q\,\mu/b \le T+y+.2\sqrt{N_x h/Q},
 \quad \mathcal Y=N_x+Q(\mu/b)^2 .
\]
These come from the ground test \(s(x-Esx/m)\) using \(0\le x\le1\), then the centered covariance of V119 with \(\operatorname{Var}s\le b^2h\). Thus \(N_x<.69753,\ \mu/b<1.861\). Expansion about \(\mu\) gives \(Eq x^3\le Q\mu^3+(1+2\mu)b^2N_x\). Hence (117.2) gives
\[
 j\le1.08k+bh+1.25 b[b\cdot1.861^3+(1+2b\cdot1.861)N_x],
\]
as required for row 2.

### 4. Final operators

Row 2 gives \(X\le.04(1.4+.39\cdot.610)=.065516,\ m>.942,\ N_x<.609,\ \mathcal Y<3.50\) by the same formulas. The new M floor is \(g_0=1/(2+.065516/(1-.2\cdot1.4))>.478\). Use V117 §4 with
\[
 (k_+,h_+,Q_-,\overline{\mathcal Y},z,n_0,\mu_0,\epsilon,c)
 =(.610,1.26,.934,3.50,.342,1.391,.478,.30,1.28).
\]
Indeed \(.20(\sqrt{.62 k_+}+\sqrt{\overline{\mathcal Y}z})<.34182\), giving \(Z\prec z I\), and \((3.574 k_++ .20 h_+)/1.75<1.390\) gives the directional variance bound \(n_0 b^2\). The centered projection of V107 §3, V117 §4 now gives \(Z\prec cM\): explicitly
\[
 \frac{.20 n_0}{\mu_0\sqrt z}\left[\frac{\sqrt z+.20\mu_0}c-r\right]
 +\frac{(Q_--.04 h_+)r/(1-\epsilon)+.04 h_+(1-r)/\epsilon}{Q_- - z}
\]
at \(r=0,z/c^2\) is below .813,.991 respectively. By (159.4) this gives \(L\le1.35T\).

Finally use the Young bound at the end of V119 with parameter .8:
\[
 Z\preceq\frac{1.391 b^2 I+1.8 Q_- M^2/(Q_- -z)}
 {1-2.25\cdot .04 h_+/(Q_--z)} .
\]
The resulting quadratic for \(M-bZ\) has derivative \(>.178\) up to \(\sqrt z\), and value \(>.37707 b\) at \(.478 b\). This proves (159.2).
