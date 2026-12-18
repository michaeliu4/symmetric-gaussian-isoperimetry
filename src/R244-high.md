# R244-high. The uncancelled inverse column on the upper positive strip

Optional completion of R241–243 at the positive T133 strict contacts \(k=11,12,\ k\le d\le k+2\), with the T236 and V245 hypotheses. Use exactly the field and centering of R243-low. The local witnesses here are just the three rows below: in particular none of the support comparisons differentiate these multipliers. The key is **not** to cancel the inverse normal column identically. Its optimal translation should no longer grow cubically at large support. The spare normal penalty in V246a absorbs the remaining error.

## 1. Two pressure chords and three inverse translations

Use the notation of V246 and V251:
\[
 \begin{gathered}
 \alpha=.85,\quad\beta=.16,\quad\sigma=.90,\quad R=.17,\quad
 c_0=.018,\quad\lambda=0,\quad \eta=(8/27)L^4,\\
 i=2.34,\quad m=1.044,\quad r=1+BL/4,\quad
 I=(B/.30731)^2,\quad \tau=.40270I+B/p .
 \end{gathered}
\]
Here \(1/\epsilon\ge I\), used in the combined comparison with the \(1.690\) post-position bound. The coefficients on \(1/\epsilon\) are nonnegative; on \(L=1.5\) take the adverse left derivative. Put
\[
 \Delta=.195+\min(3.5(B-1.054),-1.8(B-1.054)),\qquad
 0\le D\le D_+=1+\Delta+L-p^2.
\]
Indeed V245 §2 bounds \(D_*\) on the lower arm by the maximum of two functions below .187 at 1.054 with derivatives \(>5\) up to that point. On the upper arm the convex bound \((13+B)(.30731/B)^2-1\) is below the affine arm at both ends. As in V246a substitute \(D_*=D-1-L+p^2\) even at zero.

Use \(s_1=t=c=0\) throughout V246a. Write \(d'\) for the auxiliary weight d of that note, not the rank.
\[
\begin{array}{cc|ccc}
 L&p&r_1&d'&f\\ \hline
[.45,1.5]&[.90,1.15]&.45Bp^3+.25(r-p)&.20p^2&4.5(r-p)^2\\
[.25,.80]&\ge1.15&.85-.25L&.42&0\\
[.80,1.5]&\ge1.15&1.30-.70L&.37&.08+1.60(L-.80)
\end{array}
\]
These cover precisely what is still required by the join in R243-low §4. No hypothesis of a positive drift or support cutoff was inserted.

## 2. Normal remainder

At either endpoint put
\[
 \begin{gathered}
 y=1-p^3/r^3,\quad g=B/(2p^2),\quad w=(.90-r^{-2})p^2,\quad H=R+f,\\
 \omega=r_1-.45Bp^3,\quad
 a=p^2(\tau d'-r_1^2),\qquad J_j=j a-Dd'B^2/4\quad (j=R,H).
 \end{gathered}
\]
This \(a\) is local notation only. At \(D_+\) the condition \(J_R>0\) suffices for both column matrices to be positive definite throughout the physical chord, since \(d'>0,\ H\ge R,\ D_+\ge0\). With E as in V246 §2 put
\[
 E_b=E+.85g^2y^2D-fm^2,\quad
 A_0=1.32-i^2d'/4,\quad
 C_0=(1+R)B/p^2+.30gy+.64p^3(L-\eta)-2r_1,
 \quad E_t=E_b+Dg^2(R+2y-.85y^2).
\]
For the tangent vectors W and X, \(|X|^2=D\), set
\[
 q_t=(-By+ir_1)W/2-Byg X/2,\quad
 n=(w-R)W-(R+y)gX,\qquad b_t=(y-1)(W+gX).
\]
A lower bound for the graph comparison is the form
\[
 A'|W|^2+C'W\cdot X+E'
 = A_0|W|^2+C_0 W\cdot X+E_t
 -{Rp^2d'\over J_R}|q_t|^2+\frac{\mathcal N}{J_H},
\]
\[
\begin{aligned}
 \mathcal N={}&-a|n|^2+\tfrac14 Dd'B^2(2n\cdot b_t-H|b_t|^2)
   +Br_1\omega (H b_t-n)\cdot X-\omega^2(H\tau-DB^2/(4p^2)).
\end{aligned}
\]

Indeed, in the V246a two-by-two inverses first eliminate the coordinate of Z. Its tangent half-coefficient is \(-id'W/2\), and the normal one is \(\omega/p\), as is immediate from V248 §2 with \(s_1=t=0\). This leaves tangent half-coefficient \(q_t\). The normal terms including the prior \(H\)-completion become
\[
 -\frac{|n|^2}{H}-\frac{\omega^2}{p^2d'}
 -\frac{Hp^2d'}{J_H}
 \left[\frac{B}{2p}(b_t-n/H)\cdot X-\frac{r_1\omega}{p d'}\right]^2 .
\]
Use \(((b_t-n/H)\cdot X)^2\le D|b_t-n/H|^2\) **only in the pure square of this product**, retaining the signed cross with \(\omega\). Expansion gives exactly the displayed normal fraction. In particular no cancellation of the residual \(\omega\) is assumed.

By V246a's scaled endpoint principle, use \(A'>0\) and \(4A'E'-D C'^2>0\) at \(D_+\) with this lower bound. At zero the scaled tangent variables vanish and it suffices to check
\[
 E_b(0)a-\omega^2\tau>0,
\]
since the only remaining normal linear coefficient is \(\omega/p\) on Z. This suffices also at a true \(D=0\), where \(W=0\). The witnesses used at the two endpoints are identical.

## 3. Four polynomial signs on eight charts

Write \(q=p^2r^3\). In order the signs in R244-high.py are
\[
 J_R,\qquad \frac{q^2}{pr^2}(E_b(0)a-\omega^2\tau),\qquad
 q^2J_RJ_H A',\qquad q^4J_RJ_H(4A'E'-D C'^2)
\]
at the stated endpoints. In the code qw,qx and nw,nx and bw,bx are the two coefficients of \(q q_t,q n,q b_t\), respectively. N0,N1,N2 encode \(q^2\mathcal N\) as a form in \(|W|^2,W\cdot X,1\). The division by \(J_H\) in G2 is checked exactly; the other pole cancels in the determinant because its numerator is a single square. 

Use the two B intervals \([1.018,1.054]\), \([1.054,1.160]\). On each, split the first row of §1 only at \(L=.80\). For the other two rows substitute
\[
 p=1.15+u\left(\frac{v^2+1+\Delta+L}{2v}-1.15\right),\qquad
 0\le u\le1,\qquad v=1.30,\ 1.50
\]
respectively. These include every feasible point by the tangent inequality for \(\sqrt{1+\Delta+L}\). Extra points with reverse interval or \(D_+<0\) merely receive polynomial tests with no geometric interpretation.

Use Python with SymPy and assertions on, no arguments. The normalized Bernstein test is R243-low's; the four columns in R244-high.out give \(10^8\) times the least coefficient, rounded down. The complete output is positive. This is a fixed rational polynomial certificate, **not** an argument without computer assistance. Together with R241-analytic-tail, R242-central and R243-low it replaces the local S99v/V245 checks only. The assumptions T236 and the centering argument V245 §1 remain in force.