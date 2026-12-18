# S98zc. Bounded support cannot persist in high dimension; stable convex rigidity

**Theorem (qualitative).** There exists \(d_0\) such that if \(d\ge d_0\), and a smooth compact centrally symmetric convex stationary body in dimension \(d+1\) satisfies \(H=x\cdot\nu-b\) for \(b>0\) and has ordinary Gaussian volume stability for even variations, then it is a centered Euclidean ball.

This statement is independent of the mass, perimeter and pressure, does not require adding any free direction, and is not an assertion that arbitrary prescribed minimizing sets are convex. There is no numerical threshold in this argument. The proof uses S98za for high scaled pressure and S98zb for unbounded mean support. This last part handles collapse towards a bounded-rank cylinder, including a limiting circle. The weak-subspace square test in S98zb remains effective even when the pressure tends arbitrarily rapidly to zero.

**Proof.** Suppose not. Take a countersequence with \(d\to\infty\). By R27, \(b\sqrt{d+2}\le2\). Passing to subsequences and applying S98za and S98zb we may assume \(b\sqrt d\to0\) and \(U=Eu\) bounded; R27 gives \(bd=O(1)\). Use the conventions of S98zb. In particular E is Gaussian perimeter probability, \(A=\nabla\nu\) extended by zero in the normal direction, \(q=s^2=|A|^2,\ m=Es,\ Q=Eq,\ H=u-b,\ u=x\cdot\nu,\ t=|x|^2,\ \Pi=I-\nu\nu^\top\);
\[
 \begin{gathered}
 T=Ex\nu^\top=EA+bN,\quad N=E\nu\nu^\top,\quad
 Z=EA^2=Eq\nu\nu^\top,\quad S=Exx^\top=I-N+bT,\\
 \Lambda=1-Q-b/U,\quad
 \Delta=b(E\operatorname{tr}A^3-m^2/U),\quad B=\Delta+b\Lambda .
 \end{gathered}
\]
Capital B here is a scalar error budget. All matrix error bounds use Frobenius norm. S98zb §1 applies without \(U\to\infty\), so \(m\gtrsim1\), hence \(U\ge m+b\gtrsim1\). Also \(E s^3=O(1),\ B=O(b)\) and, using \(\mathcal P(s)\le\Delta,\ \mathcal P(1)=\Lambda\),
\[
 \operatorname{sd}s\le\sqrt{\Delta/2}+m\sqrt{\Lambda/2},
 \quad \operatorname{Var}(u/U)\le\Lambda/2,\quad
 Q/m^2\le1.5+o(1),\quad E s^3-m^3=O(\Delta+\Lambda).
                                                               \tag{zc.1}
\]
The last bound follows by polarizing \(\mathcal P(s,1)\) as in S98zb.

## 1. A fixed strong projection

Set \(A_*=A+\theta\nu\nu^\top,\ \theta=\operatorname{tr}A^3/q,\ C=EA_*,\ v=E\theta\). The two normalized ground state tests of R147 §2 used in (zb.2) give
\[
 \|A_*-(s/m)C\|_2+\|\theta-(s/m)v\|_2
       +|C^2-vC|=O(\sqrt B).
                                                               \tag{zc.2}
\]
Indeed \(bE[s^3;s>2]=O(b(\Delta+\Lambda))\) by (zc.1), the only altered cost. The third estimate follows as there from \(E|A^2-\theta A|^2\le\Delta\), using (zc.2)'s first two estimates. The budget B is positive: otherwise (zc.1–2) give constant \(A_*=C\) with \(C^2=vC,\ C\succeq EA\succ0\) by convexity, compactness and the Gauss image (or R27 with \(Q>0\)), hence a ball.

By \(H\theta\ge q\) and Cauchy we have \(v\ge m^2/(U-b)\gtrsim1\); also \(\operatorname{tr}C=U-b+v=O(1)\). Let P project onto eigenvalues of C above \(v/2\), and \(W=I-P\). Then \(|C-vP|=O(\sqrt B)\); pass to a subsequence with fixed \(n=\operatorname{rank}P\). Taking squared norms in (zc.2) and using \(|A_*|^2=q+\theta^2\) gives \(|C|^2=m^2+v^2+O(\sqrt B)\). Thus \(n\ge2\), and for \(p=\sqrt{n-1}\) one has
\[
 v/m=1/p+O(\sqrt B),\qquad
 \|A_*-(s/p)P\|_2+\|\theta-s/p\|_2=O(\sqrt B).
\]
In particular \(\operatorname{tr}WZ=E|WA|^2\le E|WA_*|^2=O(B)\). By the S2/ordinary regression and R27 as in S98zb §1,
\[
 Z\succeq N-bNT^{-1}N\succeq (Q/3)N,\qquad
 b\|T^{-1}\|_{\rm op}\le3 .
\]
Hence \(\operatorname{tr} WN=O(B)\). Also \(A_*^2=A^2+\theta^2\nu\nu^\top\), so
\[
 (1+1/p^2) Z=(Q/p^2)P+O(\sqrt B),
 \qquad Z=(Q/n)P+O(\sqrt B).                                   \tag{zc.3}
\]

The restriction \(D=PTP|_P\) has a positive lower bound. For any unit vector e in P, since \(T=C-E\theta\nu\nu^\top+bN\),
\[
  e^\top T e\ge v-(1/p)\sqrt{e^\top Z e}-O(\sqrt B)
   \ge v(1-\sqrt{1.5/n}-o(1)).
\]
The gap is strict even for \(n=2\). Also \(|WT|\le\|WA\|_2+b\|W\nu\|_2=O(\sqrt B)\).

## 2. Eliminating off-diagonal leakage

Always \(1-Q\le b\operatorname{tr}(NT^{-1}N)\) by S2. Put \(L=D^{-1}P N\), extended by zero in the W rows, and \(F=N-TL\). Then \(PF=0\) and \(|F|\le |W N|+|WT|\,|L|=O(\sqrt B)\). Exactly
\[
 b\operatorname{tr}(N T^{-1}N)=
 b\operatorname{tr}[(P N)^\top D^{-1}(P N)]
       + b\operatorname{tr}(F^\top T^{-1}F).
                                                               \tag{zc.4}
\]
Thus \(1-Q=O(b+B)=O(b)\); \(m=1+O(b),\ \operatorname{sd}s=O(\sqrt b)\) by (zc.1). In particular \(A_*=(1/p)P+o_{L^2}(1)\), and \(A=A_*\Pi\) exactly.

We claim
\[
                  |PNW|+|PTW|=o(\sqrt B).                         \tag{zc.5}
\]
First
\[
 |P(N-Z)W|
 \le \|1-s\|_2\,(\|W\nu\|_2+\|sW\nu\|_2)=o(\sqrt B).
\]
Next using \(\|A W\|_2=O(\sqrt B)\) and \(\Pi A=A\),
\[
 PZW=E[PA\,A W]=(1/p)P(EA)W+o(\sqrt B).
\]
But \(PCW=0\) and \(\|\theta-1/p\|_2=o(1)\), so
\(P(EA)W=-E\theta P\nu\nu^\top W=-(1/p)PNW+o(\sqrt B)\).
Combining gives \((1+p^{-2})PNW=o(\sqrt B)\), and \(T=EA+bN\) gives (zc.5). This sign avoids paying the full inverse cost on a weak direction.

Now \(W N W\succeq0\) has trace \(O(B)\); hence \(|WN|=o(\sqrt B)\) and (zc.5) gives \(|F|=o(\sqrt B)\). With
\[
 e_0=b+\sqrt{\Lambda}+\sqrt B,
\]
(zc.1–3) and \(\|N-Z\|\le E|1-q|\) give
\[
 N=P/n+O(e_0),\qquad T=(p/n)P+O(e_0)
\]
by \(T=C-E\theta\nu\nu^\top+bN\). Thus (zc.4) gives
\[
                    1-Q\le b/p+O(b e_0)+o(B).                     \tag{zc.6}
\]

The following relative scale matters when \(bd\to0\):
\[
 1-Q\le b/p+o(b),\qquad \Lambda+\Delta=O(b^2d).
                                                               \tag{zc.7}
\]
Indeed the first inequality follows at once. For the second note
\[
 |U-p|\le O(e_0)+O(\sqrt{d B}),\quad
 |m^2-1|=O(b+\Lambda+\Delta),\quad
 |E\operatorname{tr}A^3-1/p|\le O(e_0).
\]
Use \(|WT|=O(\sqrt B)\) for the first, and for the last integrate \(q\theta\) by replacing \(\theta\) by \(s/p\) on \(s\le2\), then (zc.1) controls the omitted tail. By the definition of \(\Delta\) and (zc.6),
\[
 \Delta+\Lambda\le O(b)\,[e_0+\sqrt{d B}]+o(B).
\]
Since \(B\le\Delta+\Lambda\), absorption gives (zc.7).

## 3. Radial detection including arbitrarily small pressure

The R27 lower bound \(T\succeq b(I+2N)/(3-Q)\) implies
\[
 E\operatorname{tr}(WA)=\operatorname{tr}W(T-bN)\ge(1-o(1))bd/2,
\qquad \|\operatorname{tr}(WA)\|_2\le\sqrt{(d+1)\operatorname{tr}WZ}=O(bd)
\]
by (zc.7). As \(U\ge \operatorname{tr}PT=p+o(1)\), \(U=O(1)\), and \(q\to1,\ H-U\to0\) in probability, take sets of probability tending to one where both limits hold uniformly. On these sets, as in S98zb §4,
\[
 H\operatorname{tr} A^3-q^2\ge(q^2/H)\operatorname{tr}(WA)-2q\operatorname{tr}(W A^2).
\]
Off these sets the left side is nonnegative, and the lost weak trace has expectation \(o(bd)\) by its relative \(L^2\) bound. Further \(\operatorname{tr}W Z=O(b^2 d)=o(bd)\). Thus (zb.7) gives
\[
 \operatorname{Cov}(q,t)\ge(1-o(1)) bd/U .                         \tag{zc.8}
\]
For the sought sharp comparison with \(1-Q\) when \(U>p\), we improve it to \(bd/p\). Indeed on the same sets \(H\operatorname{tr}A^3-q^2=H^{-1}\operatorname{tr}[A(HA-qI)^2]\). The omitted strong projection now contributes: by \(\|A_*-(1/p)P\|_2=o(1)\), \(\|W\nu\|_2\to0\) and \(A=A_*\Pi\), one has
\[
 \operatorname{tr}[P A(HA-qI)^2]
          =p (U/p-1)^2+o(1)
\]
in probability, since the nearly tangential P block has \(n-1=p^2\) eigenvalues at \(1/p+o(1)\). Equivalently if \(bd\) has a positive subsequential limit, apply the same convergence directly to the full \(H\operatorname{tr}A^3-q^2\), which is nonnegative and equals \(U/p-1+o(1)\) in probability. Since \(U=\operatorname{tr}PT+\operatorname{tr} WT\ge p+bd/2+o(1)\), (zb.7) then gives
\(\operatorname{Cov}(q,t)\ge (1-o(1))bd/p\).
If \(bd\to0\), \(U\to p\) by (zc.7) and the preceding trace estimates; (zc.8) already gives the same conclusion.

Write \(t_W=|Wx|^2\). We have
\[
                 \operatorname{Cov}(q,t_W)\ge(1-o(1))bd/p .          \tag{zc.9}
\]
In fact the strong subspace has fixed rank, so all fixed moments of \(t_P=|Px|^2\) are bounded by the directional drift. The linear part of \(q=m^2+2m(s-m)+(s-m)^2\) costs \(O(\sqrt{\Lambda+\Delta})=O(b\sqrt d)=o(bd)\) against \(t_P-Et_P\). The quadratic part on \(t_P\le\sqrt d\) costs \(O(\sqrt d\,b^2d)=o(bd)\). On the complement use Cauchy with \(\|s-m\|_2=O(b\sqrt d)\) and \(s\le\sqrt t,\ E t^2=O(d^2)\), so
\[
 E[(s-m)^2(1+t_P)^2;t_P>\sqrt d]\lesssim
 d \sqrt{E[(1+t_P)^4;t_P>\sqrt d]}=O(1)
\]
by the bounded eighth moment. This proves (zc.9) even if b is smaller than every fixed power of \(1/d\).

Finally apply the projected tensor test (zb.9) with W as the weak projection. In detail put \(S_W=W S W,\ F_0=Wx(Wx)^\top-S_W,\ u_W=Wx\cdot\nu\).
Here \(E t_W\sim d,\ E t_W^2\sim d^2,\ E|F_0|^2\sim d^2\) by Poincaré and bounded \(\|S\|_{\rm op}\). As there the directional drift gives \(Eu_W^2=O(d\operatorname{tr}W(N+Z))=O(b^2d^2)\). The terms beyond \(E[(q-1)|F_0|^2]\) in (zb.9) are \(o(bd^2)\): the mixed term costs \(O(b^2d^2)\), the N term \(O(B)\), and the last term \(O(b)\) since U is bounded. But
\[
 \begin{split}
 E[(q-1)|F_0|^2]
 & =-(1-Q)E|F_0|^2+2(Et_W)\operatorname{Cov}(q,t_W)\\
 &\quad +\operatorname{Cov}(q,(t_W-Et_W)^2)-2\operatorname{Cov}(q,x^\top S_W x)\\
 &\ge (1-o(1))bd^2/p .
 \end{split}
\]
Indeed (zc.7) and (zc.9) give the leading terms. For the third term the linear lower bound for \(q-Q\) as in S98zb costs \(O(b d^{3/2}+b^2d^2)\) by \(\|t_W-Et_W\|_4=O(\sqrt d)\). In the last term the linear part costs \(O(bd)\) by Poincaré; the quadratic part costs \(O(d(\Lambda+\Delta))+o(b\sqrt d)=o(bd^2)\) by the same radial tail estimate as S98zb §4. This violates ordinary stability and proves the theorem.
