# S98zzb. Shifted tangent compression reduces the upper witness rank to 74 above pressure .20

**Scope.** At a T133 hypothetical positive maximizing paired-hazard contact with \(b\ge.20\), the essential rank obeys
\[
                               \boxed{n\le74}.
\]
This is a necessary bound for compact convex dimension-free winning cores, using ordinary and free-line stability. It is neither a pressure exclusion nor an unconditional rank restriction at lower pressures. We use S98zza's change of radius and signed estimates but not its conclusion.

## 1. Retaining the dilation price in both estimates

Suppose \(n=d+1\ge75\). R27 gives \(b\le 2/\sqrt{76}<.23\). Use S98zza's notation and the three ranges \([b_0,p_0]\):
\[
\begin{array}{cc|rrrr|rrr}
 b_0&p_0&l&\lambda&\mu_+&B_+&C_0&C_1&f\\ \hline
 .20&.205 &1.233&1.14&.35&.0267&1.076&-.350&1.05\\
 .205&.22 &1.233&1.14&.35&.0267&1.036&-.376&1.007\\
 .22&.23 &1.385&1.21&.406&.0269&.961&-.458&.917
\end{array}
\]
The first two rows use R165, so \(T<.451,\ L\le lT<.557,\ Q>.934,\ m>.951,\ E\theta^2<2.32 b^2\). The third uses R166 giving respectively \(.534,.74,.911,.923,2.823\) in place of these numbers. The S80 trace \((n+1)B\le2+b^2 L\) gives \(B<B_+,\ a\le(2/b+bL)/76<.134,\ 1/2\le y=a/b<.668\).

Use the notation
\[
 D_*=V_A+\Lambda=da^2-1+B,\quad r=\sqrt{R/T},\quad l'=L/T,\quad
 H(r)=l+\lambda r,\quad Z(r)=2.198(1-r^2)+p_0 H(r),
\]
setting both quotients zero if \(T=0\). In (A.2) retain \(l'\) in place of \(l\) throughout (including H,Z); this follows by exactly the same two squares because \(\lambda\ge \sqrt{l/(1-p_0^2)}\), \(\mu_+\ge\sqrt{E\theta^2/Q}\). In particular with \(\eta=1,\tau=.418\), adding \(\Lambda\) to \(V_A\) before bounding the remaining \(l'\) coefficient by its value at \(l\) gives
\[
 D_*\ \ge C(r)T,\qquad C(r)=C_0+C_1r+1.228r^2>f.
\]
Indeed the lower coefficient before rounding is
\[
 6.4\tau\left[1-B_+l-\frac{\tau Z}2
 -\frac{p_0^2 l}{\tau(2-1.25p_0)}-p_0\mu_+\lambda r\right]+ b_0^2 l .
\]
The combined l coefficient is negative; the constant terms exceed respectively \(1.076004,1.036930,.961706\), and the last inequality \(C>f\) follows by completing the square.

## 2. Centered angular variation in the first two rows

Set
\(\mathcal B=A+\theta\nu\nu^\top,\ C_A=E\mathcal B,\ V=E|\mathcal B-C_A|^2/b^2,\ j_B=J(\mathcal B,\mathcal B)/b^2\)
as in R161. We claim in the first two rows
\[
                                   V\le4.10T.
\]
The R162 §1 derivative bound, with \(D=.62\kappa-z,\ z=EG/b^2\), yields
\[
 \sqrt j\le \sqrt{\tfrac{2}{1.725}
  [.371(1-r^2)T+2D+.22H(r)T]}+.359r\sqrt T.
\]
Substitute in (161.2), \(j_B=2(.62\kappa-D)+j+T+B(V-L-v_\theta)\). The derivative in D of the squared upper bound on j exceeds 2. Thus in bounding both \(j\) and \(j_B\) use \(D=.62\kappa\). Completing the square gives
\[
 (1.565-.359r)^2-\tfrac{2}{1.725}[1.611(1-r^2)+.22H(r)]>.016.
\]
Hence \(j\le2.45T,\ j_B\le3.45T+.0267V\).

By S98zz §2, R163 and \(H_{\rm mean}\theta\ge q\) pointwise (here \(H_{\rm mean}=u-b\)),
\[
 |C_A|^2\le1+(2.32-.5).22^2<1.089,\quad
 \operatorname{tr}(C_A)/n<.121,\quad
 a\operatorname{tr}(C_A)\ge1-.22^2/(4\cdot.951^2)>.986,
\quad
 |C_A^\circ|^2<1.089-.986^2/(1.394+.134^2)<.634^2 .
\]
Consequently (161.2) gives
\[
 2V\le j_B+1.089lT+1.268\sqrt{lT j_B}+.242(.22l+\sqrt{2.45l})T.
\]
After inserting the bound for \(j_B\), the right side at \(V=4.10T\) is below \(8.05T\) and has slope below .04 thereafter if \(T>0\). If \(T=0\) the result is immediate.

## 3. The shifted cubic

The key for these two rows is to shift the S98zz cubic higher before pairing. Use the tangent law of \(Y=A/b\) in each deterministic eigenaxis of \(C_A\), omitting the normal slot. As in S98zz §1, S80 gives
\[
 M=EA\succeq g b (I-E\nu\nu^\top),\qquad
 g=.4869<1/(2+.0267+.22^2\cdot.557).
\]
Consequently each within-axis mean \(m_Y\) is at least g. With the bracket denoting summation of the unnormalized laws multiplied by \(b^2\), S98zz §3 gives
\[
 \langle(Y-m_Y)^2\rangle\le4.10b^2T,\quad
 \langle(Y-y)^2\rangle=V_A,\quad
 \langle Y(Y-y)\rangle=-\Lambda,\quad
 \langle Y-y\rangle=-D_*/y .
\]
Use \(\Phi(Y)=(Y-g)(Y-cy)^2,\ c=2.9\). Its remainder after the constant and linear terms at \(m_Y\) is at least \(-(2cy-g)(Y-m_Y)^2\). The constants are nonnegative and the linear terms integrate to zero, hence
\[
 -(2cy-g)4.10b^2T
 \le\langle\Phi(Y)\rangle
 =T-c^2gD_*+(c-1)^2(1-B)(y-g)+[(2c-2)y+g]\Lambda .
\]
Since \(1+.0267[(2c-2)l+2c\cdot4.10]-.20^2g(4.10-l)<1.705\),
\[
 (c^2g-1.705/f)D_*\le(c-1)^2\cdot.98(y-g).
\]
In the two rows respectively this yields
\[
 74b_0^2 y^2-1+b_0^2/2\le D_*\le c_0(y-g),
 \qquad c_0=1.432,\ 1.474 .
\]
At \(y=.635,.612\) respectively the left side exceeds the right side, with greater derivative thereafter. Thus \(y<.635,.612\) and \(D_*<.213,.185\).

In the last row the S80 trace alone gives \(y\le(2/.22^2+.74)/76<.554\), hence \(D_*\le(2y-1)(1-B)+B L<.129\).

Collect the bounds in the table, where \(\delta=x/b-y\) and x is T133's reference inverse radius:
\[
\begin{array}{cc|cc|cc}
 b_0&p_0 & \bar D & \delta_0& f_*&\beta\\ \hline
 .20&.205 &.213&.326&.111&.152\\
 .205&.22 &.185&.343&.109&.148\\
 .22&.23 &.129&.397&.108&.145
\end{array}
\qquad
 D_*<\bar D,\quad \delta_0<\delta<.5 .
\]
Here use \(x/b\ge1-.913 p_0^2\) as in S98zza §1. Thus \(T\le\bar D/C(r)\) is \(<.206\) throughout. Moreover
\[
 h=H_*+y[1-m+\Lambda/(1+t)]\le H(r)T+.029.
\]
To see the last constant, R162 §1 gives \(v\le(\sqrt l+1/\sqrt{1-p_0^2})^2T/2\), at most \(2.281T\) for the first two rows and \(2.45T\) for the third. Use \(1-m=(B+b^2(L+v))/(1+m)\) and \(t>.98\), with the row bounds on \(y,T,m\).

## 4. The slope transfer with larger remainders

Use the S98zza radius substitution (A.3), unchanged since \(b\ge.20\). With the notation of that note, we have
\[
 \begin{split}
 f_1&\ge f_* ,\qquad 0\le\nu\le.23,\\
 \delta[(1-b^2)f_1+b(\beta-.101\delta)]
 &\le[D(x)-D(a)]/b\\
 &\le f_1\left[\nu T+\frac{1-\nu}{1-B}
 \left(\sqrt{V_A z}+\tfrac b2\sqrt{Lj}\right)\right]+b(.183L+.172h). 
 \end{split}                                                       \tag{B.1}
\]
For clarity the changes to (A.4–6) are as follows.

* At \(a=.134,b=.23\) the S98zy gamma bounds on \(E_1\gamma\) are \(<.453,.292\) for \(q=1,q\ge2\), so the tangent and slope estimates hold with the new upper slope. The two tangent remainder constants from (A.3) remain \(.138,.252\); \(.138+.134\cdot.252<.172\), and the tail uses \(.812/3+.134\cdot2/27<.288\).
* In S98zza §3's lower estimates use a=.134 for the \(f_1\) estimate (monotone by differentiation), and each \(p_0\) in place of .22. The \(f_1\) lower bounds exceed \(.11195,.10973,.10828\) respectively, and the negative q derivative lower bounds exceed \(.15231,.14830,.14570\), hence the stated \(f_*,\beta\). The half second derivative in c exceeds \(-.101\) by using \(p_0=.23\). These inequalities also follow using \(3.14159265<\pi<3.14159266\) and the degree-seven lower Taylor bound on \(e^{-v}\) through \(v=.42\).

## 5. Coupling the two bounds

In (A.2) take \(\eta=.5,\tau=.37\), again retaining \(l'\) until substituting \(V_A=D_*-b^2 l'T\). This gives
\[
 \sqrt{V_A z}+\tfrac b2\sqrt{Lj}\le \bar D/(6.4\tau)+\widehat P(r)T,\quad
 \widehat P(r)=\frac{\tau Z(r)}2
 +\frac{p_0^2 l}{4\tau(2-1.25p_0)}
 +\frac{p_0\mu_+\lambda r}2-\frac{b_0^2 l}{6.4\tau}.
\]
Indeed the combined l coefficient here is positive. We have \(\widehat P<.55,\ C>.917\). Thus the coefficient of \(f_1\) on the upper side in (B.1) is below .26, while that on the lower side exceeds .30. Substitute \(f_*\) and then \(\delta_0\) by monotonicity. After multiplying the difference by \(C(r)\), the following quadratic must be nonpositive:
\[
 \begin{aligned}
 &\left[\delta_0((1-p_0^2)f_*+b_0(\beta-.101\delta_0))
       -\frac{f_*(1-\nu)\bar D}{(1-.0269)6.4\tau}
       -p_0\cdot.172\cdot.029\right]C(r)\\
 &\qquad-\bar D\left[
 f_*\left\{\nu+\frac{1-\nu}{1-.0269}\widehat P(r)\right\}
 +p_0(.183l+.172H(r))\right].
 \end{aligned}
\]
The coefficients in increasing powers of r exceed
\[
\begin{array}{cc|rrr}
 b_0&\nu&1&r&r^2\\ \hline
 .20&0&.00340&-.02151&.04812\\
 .20&.23&.00303&-.02187&.04875\\
 .205&0&.00760&-.02253&.04980\\
 .205&.23&.00723&-.02285&.05034\\
 .22&0&.01965&-.02723&.05810\\
 .22&.23&.01932&-.02751&.05847
\end{array}
\]
by direct substitution. Each lower quadratic is strictly positive by its negative discriminant. Affinity in \(\nu\) yields the contradiction, proving the claimed bound.
