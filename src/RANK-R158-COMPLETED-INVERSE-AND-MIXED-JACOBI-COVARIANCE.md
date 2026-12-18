# R158. The completed inverse and the Jacobi covariance

**Scope.** At a positive maximizing T133 contact with pressure \(b\ge.10\), the actual essential rank is at most **259**. This is a necessary bound, not an exclusion. The proof uses R155–157's scalar method, V117–119, and two matrix ideas. Test the curvature residual against the **inverse of the completed mean**, subtracting the radial direction. Pay its remaining covariance jointly with the Jacobi mixed term instead of bounding the two errors separately.

## 1. Basic aperture

Use exactly R157's setup. Suppose \(n=d+1\ge260\) and put \(N=n b^2\). R27 first gives \(b<.15\), then R155 gives
\[
 2.60\le N<3.70,\qquad .10\le b<.12,\qquad b\le \sqrt{N/260}.
\]
Write \(U=Eu,\ a=1/U,\ y=a/b,\ p=au,\ Q=E q,\ q=s^2=|A|^2,\ m=Es\);
\(K\) is the **knot rank**, while \(k,T,L,h\) are the V117 dimensionless quantities from R155–157. Thus \(k=E(|\nabla A|^2-|\nabla s|^2)/b^2,\ T=E\operatorname{tr} A(A-a\Pi)^2/b,\ L=(1-Q-ab)/b^2,\ h=E(s-1)^2(1+s)/b^2\). By V119 and (117.4),
\[
 k\le T<.413,\quad h<.60,\quad L\le1.072T,\quad m>.978,\quad
 E\theta^2\le1.89 b^2,\quad \zeta=E q\theta<1.167b,\qquad
 \chi=\operatorname{tr}(A/s)^3,\quad\theta=s\chi .
\]
Use \(Z\prec.55M,\ M=EA,\ Z=EA^2\), here and below. By R155's S80 trace,
\[
 \tfrac12\le y\le\frac{2+.451 b^2}N<.772,\quad a<.078,\quad Q>.982.
\]
The bound on a uses \(a\le(2+.451b^2)/(260b)\). Thus \(1-m\le b^2(y+L+h)/2\) and, writing \(r=\sqrt{1-k/T}\) for \(T>0\) (zero otherwise), V119 §1 gives
\[
 h\le(1.072+1.048r)T+.011.                                          \tag{158.1}
\]
Let \(\mu=Eq\chi/Q,\ N_\chi=Eq(\chi-\mu)^2/b^2\). By V119 and R156,
\[
 N_\chi\le(1.12k+.15h)/1.8125,\qquad
 m^3 y\le\mu/b\le(1.167+.12\sqrt{.60\cdot1.89/2})/.982<1.29 .
\]

## 2. A reverse exterior requirement

We claim
\[
                        T>\tfrac12(1-y)>.114 .                      \tag{158.2}
\]
Use R156's \(G,F,D\), writing \(f_1=F(1)\). The proof of R156 §§1–2 still works here: at \(s\ge3\),
\[
 G(s,s)\le\frac{2+b/s}{s(1+b/s)^2}\le 2/s-b/s^2,\qquad
 G(0,s)\ge1.188/s-b/s^2 .
\]
The first follows by retaining \(e^{-bt}\) and dropping \(e^{-t^2/2}\) in the exact single-curvature integral. The tangent loss plus the difference is bounded by
\(.812/s+.078\cdot2/(3s^2)<.018(1+s)(s-1)^2\).
Thus with x the T133 reference inverse radius,
\[
 \frac{D(x)-D(a)}b\le f_1 T+b[.222 L+.35 h+ N_0/8],\qquad
 N_0=Eq(\chi-a)^2/b^2.
\]
Here \(N_0\le N_\chi+(T+.12\sqrt{1.89 h/2})^2/.982\) for an upper bound when \(\mu\ge a\), by R156. For \(\mu<a\) the second summand can instead be replaced by \([3y(1-m)]^2<.001\).

On the other side, \(K\ge70\) by S98s, so \(x/b>.987\) by R155 §2. With \(\delta=x/b-y\), \( .9429(1-y)<\delta\le.5\). The lower comparison of R157 §2 gives
\[
 f_1>.132,\qquad
 \frac{D(x)-D(a)}b\ge\delta[(1-b^2)f_1+b(.170-.126\delta)].
\]
Indeed Jensen as there gives
\[
 \frac{\exp[-1.33b+3.323a/(3(1+.75a\cdot6/3.323))]}{6(1+.75a\cdot1.33)^2}
 >.132,\quad
 \frac{15\sqrt\pi}{144}\frac{e^{-1.806b}}{(1+.75\cdot1.806b)^4}>.081,
 \quad
 \frac{\sqrt\pi}8\frac{e^{-2b/\sqrt\pi}}{1+2b/\sqrt\pi}>.170.
\]
Consequently \(G_{\kappa\kappa}(z,1)\ge .081-3\sqrt\pi/16>-.252\) for \(a\le z\le x\). All exponential lower bounds follow already using the degree-five Taylor polynomial.

Suppose \(T\le t=(1-y)/2\in(.114,.25]\). Then \(h/t\le1.17+1.048r\le2.23\), and
\[
 N_0/t\le .618(1-r^2)+.083\cdot 2.23+
       (.5+.12\sqrt{1.89\cdot2.23/2})^2/.982
 \le .618(1-r^2)+.649.
\]
Thus the upper comparison divided by \(1-y\) is at most
\[
 \tfrac12[f_1+.12(.222\cdot1.072+.35\cdot2.23+.649/8)].
\]
The sum involving r is largest at 1 before rounding the h term. But the lower comparison is at least
\(.9429[.985 f_1+.10(.170-.126/2)]\).
At \(f_1=.132\) the upper is below .1321, the lower above .1326, and the difference improves as \(f_1\) increases. This proves (158.2).

## 3. Completed mean and rank separation

Write
\[
 B=A+\theta\nu\nu^\top,\quad C=EB,\quad
 P=b\operatorname{tr}C,\quad q_*=E|B|^2,\quad
 W=E|B-s C/m|^2,\quad \Gamma=B^2-\theta B=A^2-\theta A .
\]
Use Frobenius norms for matrices. Then
\[
 C\succeq gbI,\quad g=.495,\qquad
 q_*<1.021,\qquad 1/y-.0076<P<1/y+.0055,\qquad
 W\le2.30 b^2 T .                                                     \tag{158.3}
\]
For the floor use R157 §3, \(M\succeq b I/(2+(1-Q)/(1-.55b))\).
Also \(q_*=Q+E\theta^2,\ P=1/y-b^2+bE\theta,\ a m^2\le E\theta\le\sqrt{1.89}b\). The W bound uses V118's full tensor:
\[
 W/b^2\le (3.574k+.4665h)/1.8125 .
\]
Use \(h/T\le1.17+1.048r,\ k/T=1-r^2\) from (158.1–2), and maximize the quadratic.

In V117 let \(J(f,g)=\mathcal Q(f-p Ef,g-p Eg)+2E[(f-p Ef)(g-p Eg)]\), \(j=J(\theta,\theta)/b^2\). Then \(J(1,1)=b^2 L\), and
\[
 j\le1.08k+bh+1.25 b[b(1.29)^3+(1+2b\cdot1.29)N_\chi]\le1.78 T.    \tag{158.4}
\]
This is (117.2) with R156's expansion at \(\mu\); the first bound is at most \(1.202 k+.137h+.039\), then use the same quadratic as for W.

By (117.3) **before** replacing the trace defect by \(2y-1\), we have
\[
 (1-b\sqrt{1.072\cdot1.78}-.772\cdot1.072b^2)T
 \le\sqrt{.62 k\,[Ny^2-1+b^2y(1-y)-b^2L]} .
\]
Indeed the bracket is exactly \(E|A-a\Pi|^2\). Put \(z=N-2.60\in[0,1.10]\). Since \(k\le T\),
\[
 Ny^2\ \ge\ .996+(1.17-.09z)T .                                     \tag{158.5}
\]
The coefficient before rounding is the square of the factor on the left divided by .62; at \(b=\sqrt{N/260}\) it exceeds 1.175 at \(z=0\) and its derivative exceeds −.09 by direct differentiation.

## 4. Inverse test and radial subtraction

Let
\[
 D=bC^{-1},\quad I_j=b^2\operatorname{tr}D^j,\quad
 \tau=N/P,\qquad D_0=D-\tau I .
\]
Note \(D_0:C=0\) and \(\Gamma:B=0\) **pointwise**. Put
\[
 H_1=b^2|D_0|^2,\qquad H_2=I_2-N^2/q_* .
\]
Both are nonnegative, and
\[
 H_1<1.94,\qquad
 H_2\le7.496 N-8.004 P+2.235\cdot1.021-N^2/1.021.                    \tag{158.6}
\]
Indeed \(I_1\ge N^2/P\). For any \(w>0\), the tangent at w to \((r+g)/r^2\) bounds it below on \(r>0\). Apply this to
\(g^{-2}-r^{-2}=(r-g)(r+g)/(g^2 r^2)\) for the eigenvalues \(r\ge g\) of \(C/b\), and sum:
\[
 I_2\le N/g^2-
 \frac{(2w+3g)(P-gN)-(1+2g/w)(q_*-gP)}{(wg)^2}.
\]
At \(w=1.7\) this gives the bound for \(H_2\); at 1.5,
\(H_1\le I_2-N^3/P^2\le8.109N-9.625P+3.012q_*-N^3/P^2<1.94\),
using \(9.625P+N^3/P^2\ge3(9.625/2)^{2/3}N\).

Put \(V_D=E\operatorname{tr} D(B-C)^2\). Subtracting the radial component in the D metric gives
\[
 V_D\le W/g+2b\,\operatorname{Cov}(s,\operatorname{tr}B)/m
                   -P\operatorname{Var}(s)/m^2
       \le W/g+b^2\operatorname{Var}(\operatorname{tr}B)/P
       \le 6.5 b^2 T.                                                 \tag{158.7}
\]
The expansion is exact before replacing \(D\preceq I/g\) in the first term: \(DC=bI\). For the last bound, \(\operatorname{tr}B=u-b+\theta\). From the two J bounds,
\[
 \operatorname{sd}u\le\sqrt{L/2}/y,\qquad
 \operatorname{sd}\theta\le b(\sqrt j+.17\sqrt L)/\sqrt2
\]
since \(E\theta<.17\). Hence
\(\operatorname{Var}(\operatorname{tr}B)/(PT)\le(.733/y+.129)^2/(1/y-.0076)<1.30\) by \(1/2\le y\le.772\).

The exact inverse relation is
\[
        (N/b)E\theta-P= -E\Gamma:D+V_D-\operatorname{Cov}(\theta,D:B).
\]
Since \(\Gamma:B=0\), the first term is bounded above by
\[
       \sqrt{.62 k H_2}\le 1.723T+.09 H_2                           \tag{158.8}
\]
using \(E|\Gamma|^2\le .62b^2 k\) and replacing D in the pairing by \(D-NB/(bq_*)\).

## 5. A mixed covariance

Let \(c=N/(1-ab)\), \(Z=\theta-p E\theta\). By V117,
\(J(\theta,1)=(1-ab)E\theta-\zeta\). Thus the remaining cost on replacing \((N/b)E\theta\) by \(c\zeta/b\) in the last inverse relation is
\[
 \begin{split}
 \mathcal E&=-\operatorname{Cov}(\theta,D:B)-(c/b)J(\theta,1)\\
 &\le-\operatorname{Cov}(\theta,D_0:B)
       -(c/b)\mathcal Q(Z,1-p)+(2c-\tau/y)E Z(p-1)/b .
 \end{split}
\]
The terms discarded are \(-\tau\operatorname{Var}\theta\) and
\(-\tau E\theta\,\operatorname{Var}(p)/a\), both nonpositive. The important point is that \(D_0:C=0\), so \(D_0:B=D_0:(B-sC/m)\). Write
\[
 \|Z\|_2=b\sqrt{j/2}\,R,\quad \|1-p\|_2=b\sqrt{L/2}\,U_0,\quad
 R,U_0\in[0,1].
\]
Use zero for a vanishing denominator. Since \(|1-\tau/(2cy)|\le.52\) by (158.3), Cauchy for the positive centered form and the ordinary norm gives
\[
 \begin{split}
 \mathcal E\le{}&
 c b\sqrt{Lj}
 [\sqrt{1-R^2}\sqrt{1-U_0^2}+.52 R U_0]\\
 &+\sqrt{W H_1/2}\,[\sqrt j R+.17\sqrt L]\\
 \le{}&
 \sqrt{j[c^2 b^2 L+W H_1/(2(1-.52^2))]}+.17\sqrt{W H_1 L/2}.
 \end{split}
\]
Here take Cauchy first in \((\sqrt{1-U_0^2},U_0)\), then in
\((\sqrt{1-(1-.52^2)R^2},\sqrt{1-.52^2}R)\).
As \(c\le1.012N\), the last bound is at most \(bT\,\Phi(N)\), where
\[
 \Phi(N)=
 \sqrt{1.78[(1.012N)^2\cdot1.072+ 2.30\cdot1.94/(2(1-.52^2))]}
  +.17\sqrt{2.30\cdot1.94\cdot1.072/2}.
\]

## 6. Closing

Recall \(c\zeta/b=N[y+(T-2b^2 y L)/(1-ab)]\ge N(y+.975T)\). Collecting (158.6–8) and the mixed estimate proves
\[
 0\ge Ny-.28/y-.675 N-.208+.088 N^2+(.28+.65z)T .                  \tag{158.9}
\]
Here the coefficient of P before replacing it by \(1/y+.0055\) is \(-1+.09\cdot8.004\). For the T coefficient use
\[
 .975N-1.723-6.5 b^2-b\Phi(N)
 \ge .95N-1.723-\sqrt{N/260}\,\Phi(N)\ge .28+.65z .
\]
The middle expression exceeds .288 at 2.60, and its derivative exceeds .65 using \(\Phi(3.7)<6,\ \Phi'<1.40\).

Finally (158.2) and (158.5) imply
\(y>y_0=.674-.120z\): at \(y_0\) the right side of (158.5) after substituting \((1-y_0)/2\), minus \(Ny_0^2\), is
\[
 .0055924+.02183z+.11892z^2-.0144z^3>0.
\]
But the right side of (158.9) after the same substitution \(T=(1-y)/2\) increases in y, and at \(y_0\) its product with \(y_0\) is
\[
 .00976608+.1286035z-.027364z^2-.00084z^3>0 .
\]
This contradiction proves the assertion. No individual rank checks are needed.
