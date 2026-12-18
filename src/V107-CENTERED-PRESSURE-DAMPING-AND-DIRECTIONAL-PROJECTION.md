# V107. Centered pressure damping and a directional variance projection

In the setting of V96 (a hypothetical positive T133 maximizer with \(0<b\le .10\)), the following strengthened bounds hold. They are integrated, not pointwise:
\[
\begin{gathered}
 E\operatorname{tr}A^3<1.20b,\quad EK<.600 b^2,\quad H_0=E(s-1)^2(s+1)<1.175b^2,\quad
 Eqx^2<2.19 b^2,\\
 \Lambda<.620 b^2,\quad X<1.23 b^2,\quad Z\prec .111 I,\quad Z\prec .45 M,\quad
 M\succ .495 b I,\quad M-bZ\succ .472 b I .                           \tag{107.1}
\end{gathered}
\]
Use V95–96 notation \(a=1/U,\ x=\operatorname{tr}(A/s)^3,\ M=EA,\ Z=EA^2,\ m=Es,\ Q=Es^2=1-X,\ \Lambda=X-ba\). The three main savings come from centering a *second-order* damping remainder at the mean angular variable, testing the pressure residual against the available number of curvature directions, and keeping the covariance of s and \(Ae\) about their means in the final operator estimate.

## 1. Angular preconditioning and recentering

Write
\[
 A_0=a/b\in[.5,1],\quad L=\Lambda/b^2,\quad
 k=EK/b^2,\quad h=H_0/b^2,\quad
 T=E\sum_i\kappa_i(\kappa_i-a)^2/b,\quad
 R=E\sum_i\frac{\kappa_i^2(\kappa_i-a)^2}{b^2(1+\kappa_i)}.
\]
All sums are over the d tangent curvatures. By V96, \(T<.95,\ h<2.23,\ L<.922,\ X/b^2<1.422,\ m>.981,\ Q>.985\). By (134.2), when \(Z\preceq c M\) one has
\[
 L\le\frac{T}{(1-b^4)(1-bc)}                                        \tag{107.2}
\]
by Schur with \(A^{1/2}\) and \(A^{1/2}(A-aI)\), or by taking \(t=0\) there. In particular \(L\le1.084T\).

Put \(\mu=Eqx/Q\). We improve (95.1) for the q-weighted variance:
\[
                  E q(x-\mu)^2/b^2\le (1.09k+.10h)/1.875 .         \tag{107.3}
\]
Indeed choose \(\beta\) so that \(Y=(x-\beta)g(x)\) satisfies \(EsY=0\), where \(g(x)=1+.91(.64-x)_+^2\). Since g is decreasing,
\(0\le\beta\le Esx/m\le .19/.981<.20\) by V96. Then \(|Y|\le1\): below .64 use \(.64g(0)<1\); beyond, g is 1. The normalized angular derivative \(q|\nabla x|^2\le9(x^{4/3}-x^2)K\) and the **negative** \(-KY^2\) in V95's ground test give (107.3), since
\[
 9(x^{4/3}-x^2)[g+(x-\beta)g']^2-(x-\beta)^2g^2\le1.09.
\]
Beyond .64 the left side decreases. Below .64 put \(x=y^3\); the polynomial difference in \((y,\beta)\), of bidegree at most \((18,2)\), has Bernstein coefficients \(>.00349\) over \(0\le\beta\le .2\), cutting y at \(0,.5,.7,.8,.862\). Use the actual collected degree or elevate to \((18,2)\).

Let \(g_a(u)=(u-a)^2/(1+u)\). For arbitrary \(y,t\ge0\),
\[
 g_a(t)-g_a(y)-g_a'(y)(t-y)
       =\left(\frac{1+a}{1+y}\right)^2\frac{(t-y)^2}{1+t}.
\]
At \(y=sx\), apply this to each \(t=\kappa_i\) with weights \((\kappa_i/s)^2\). The nonlinear part of \(b^2R\) costs at most \((1+a)^2 E G\) as in V96. For the remaining \(E q g_a(sx)\), use the tangent at \(y=\mu\). Its *averaged affine part* is at most \(Q g_a(E q sx/Q)\) by convexity, not an uncentered square. For the remainder use
\((sx-\mu)^2/(1+sx)\le(x-\mu)^2+x(s-1)^2/s\).
As \(E q(sx-a)=b(T-A_0\Lambda)\), this gives
\[
 R\le .62(1+a)^2 k+
 \left(\frac{1+a}{1+\mu}\right)^2\left[\frac{1.09k+.10h}{1.875}+h\right]
 +\frac{(T-A_0\Lambda)^2}{Q(1+a)+b(T-A_0\Lambda)} .              \tag{107.4}
\]
Here \(0\le T-A_0\Lambda\le T\) by (107.2), \(Q(1+a)>1\) since \(Q\ge1-1.422 b^2,\ a\ge b/2\), and \(\mu\ge m^3a/Q\ge.944a\) by V96. In particular
\[
                       R\le 1.34 k+1.08h+T^2.                       \tag{107.5}
\]

## 2. Rank slack on the same defect

By V106 and the identities \(W(1)=b(T-bR),\ X=b^2(A_0+L)\) we have
\[
        T<(1+b/\omega)(1-A_0)-b L/\omega+b R,\quad .702<\omega<.76. \tag{107.6}
\]
A lower bound for \(A_0\) that uses exactly the same T and R follows from available tangent dimension. S80 gives \((d+3)b\le(2+X)U\), so
\[
 V_A=E\sum_i(\kappa_i-a)^2=d a^2-1+ba-\Lambda
   \le 2A_0-1-b^2[A_0(2A_0-1)+(1-A_0)L]\le 2A_0-1.
\]
For \(b<\lambda<1\) expand the following square and use its projection on \(\kappa_i\) in the same weighted measure:
\[
 V_A-(2\lambda-b)T+\lambda^2R
 = E\sum_i\frac{(\kappa_i-a)^2}{1+\kappa_i}
           \left(1-\frac{\lambda-b}{b}\kappa_i\right)^2
 \ge \left(\frac{\lambda(T-bR)}{1+a}\right)^2.
\]
Indeed \(E\sum\kappa_i^2/(1+\kappa_i)\le1\) and the signed inner product is
\(-[\lambda(T-bR)+(1-(\lambda-b)A_0)\Lambda]/(1+a)\).
Thus for \(b\le B\) we may substitute
\[
 1-A_0\le \tfrac12-(\lambda-B/2)T+\tfrac12\lambda^2 R-D,\qquad
 0\le D\le\tfrac12[\lambda(T-bR)/(1+a)]^2 .                        \tag{107.7}
\]

Here and below use \(k\le T+p,\ h\le L+p+\sqrt{L(T+p-k)}\) from V96, where p is an upper bound for \(\max\{H_0,(X+H_0)/2\}\). For \(R\le c k+f h+gT^2\), completing the square in \(\sqrt{T+p-k}\) gives
\[
 R\le \mathcal R=c(T+p)+fp+gT^2+(f+f^2/(4c))L.                    \tag{107.8}
\]
For reproducibility, each T upper test below substitutes (107.7) and \(R\le\mathcal R\) into (107.6), then subtracts T. Check that the resulting right side is negative at the endpoints in \(b\in[0,B]\), \(1/\omega\in[1/.76,1/.702]\), \(L/T\in[0,l]\), and T in the proposed excluded interval. This suffices by separate affinity in the first three variables and convexity in T.

First take \(B=.10,\lambda=.28,D=0,\ p=.0224,\ l=1.084,\ (c,f,g)=(1.34,1.08,1)\). The test on \([.627,.95]\) gives maximum \(<-.00064\), so
\[
 T<.627,\quad k<.650,\quad L<.680,\quad h<1.368,\quad T+A_0<1.20.
\]
For the last bound use (107.6) and (107.8) with \(f+f^2/(4c)<1/.76\) to obtain \(1+.1[c(.627+p)+fp+.627^2+.5/.702]<1.19998\). In particular \(\zeta/b=E\operatorname{tr}A^3/b\le T+A_0\). We may now take \(p=.014\).

## 3. Directional projection

We give two uses of the same operator bound. The first use follows from §2; the second will be used after §4. Upper bounds in each column are as follows, with \(Q_-\) a lower bound:
\[
\begin{array}{c|rr|rrrrrr}
 &k&h&Q_-& Eqx^2/b^2& z=\|Z\|_{\rm op}&N/b^2&\epsilon& C\\\hline
 1&.650&1.368&.985&2.25&.115&1.47&.105&.47\\
 2&.600&1.175&.9875&2.19&.111&1.34&.090&.45
\end{array}
\]
The x and z columns follow as in V96 §3, with (107.3) replacing \(N_x\) there: at the proposed x bounds the right sides are \(<2.231,2.159\); at the z bounds \(<.11436,.11030\). For \(N=E q|W_0-C_0|^2,\ W_0=A/s+x\nu\nu^\top,\ C_0=EsW_0/m\), (95.1) now gives \(N/b^2\le(3.574k+.306h)/1.875\) since \(|W_0-C_0|^2\le3.06\). Indeed
\(\|C_0\|_F^2\le1+Esx^2/m\le1+.15(.15+\sqrt{.01368})/.981<1.06\).
Also \(M\succ .495 b I\) by S80's \((2+X)M\succeq b(I-XE\nu\nu^\top)\), with \(E\nu\nu^\top\preceq Z/(1-.759b)\) by T125 and V96.

We claim \(Z\prec C M\) with C in the table. Suppose \(Z e=c_*M e\) with \(c_*\ge C\) and \(|e|=1\), and put \(v=e^\top Ze,\ r=|Me|^2/v\). Write \(z_+\) for the tabulated z upper bound. Then \(r\le z_+/C^2\) from \(Z^2\preceq z_+ Z\), and the spectral secant on \([.495 b,\sqrt{z_+}]\) for \(M^2\preceq Z\) gives
\[
 .495 b\sqrt{z_+}/v\le (\sqrt{z_+}+.495 b)/C-r .
\]
In (95.3) retain the **centered** covariance:
\(|E s Ae|\le m|Me|+\sqrt{(Q-m^2)(v-|Me|^2)}\).
For \(n_+\) the bound on \(N/b^2\), this implies
\[
 1\le
 \frac{.1 n_+}{.495\sqrt{z_+}}\left[\frac{\sqrt{z_+}+.0495}{C}-r\right]+
 \frac{(Q_--.01h_+) r/(1-\epsilon)+.01h_+(1-r)/\epsilon}{Q_- -z_+}.
\]
Indeed apply weighted Cauchy with the displayed \(\epsilon\). The expression is increasing in \(Q-m^2\le H_0\le.01h_+\) since \(r<1-\epsilon\), and the ratio decreases in Q. But this is affine in r, with endpoint values at \(0,z_+/C^2\) respectively below \((.874,.990)\) on the first row and \((.840,.984)\) on the second. This proves the claim; use the first row now, allowing \(L\le1.05T\) by (107.2).

## 4. Last simultaneous pass

On \(T\ge.555,\ b>.086\) the bound (107.4) improves to
\[
                     R\le1.265 k+1.02 h+.932 T^2 .                  \tag{107.9}
\]
In fact \(A_0<1.20-.555=.645\), and
\[
 Q(\mu-a)=b(T-A_0\Lambda)-Eqx(s-1)\ge b(T-.268).
\]
Here \(Eqx(s-1)\le \sqrt{Eqx^2 H_0/2}+H_0\) by retaining only \(s\ge1\), splitting \(s^2=s+s(s-1)\); \(.0068+.1[\sqrt{2.25\cdot1.368/2}+1.368]<.268\). Thus \((1+a)^2/(1+\mu)^2\le(1.065/(1.065+.086\cdot.287))^2<.956\). Also \(Q(1+a)+b(T-A_0\Lambda)>.985(1+.043)+.086(.555-.0068)>1/.932\), proving (107.9).

With \(p=.014,\ l=1.05\) use the endpoint test of §2:
\[
\begin{array}{c|ccc|ccc|c|r}
 B&c&f&g&\lambda&D&\text{lower }b&T\text{ excluded}&\text{maximum below}\\\hline
 .086&1.34&1.08&1&.30&0&0&[.588,.627]&-.00157\\
 .10&1.265&1.02&.932&.34&.00816&.086&[.590,.627]&-.00057
\end{array}
\]
For the second row check \(T-bR\ge T-.1\mathcal R>.401\) by concavity at the two T endpoints with \(L=1.05T\), so \(D=.00816\) is allowed. The endpoint test still uses the full interval \([0,B]\) after making these substitutions. Thus \(T<.590,\ L<.620,\ X/b^2=A_0+L<1.23,\ Q>.9875\).

Finally if \(h\ge1.175\), the arithmetic-geometric mean estimate for the square root in §2 gives \(k\le T+3L+.042-2h\). Hence \(T>.555\). In place of (107.8) use
\[
 R\le c(T+3L+.042-2\cdot1.175)+f\cdot1.175+g T^2.
\]
Take the same two rows and pressure regimes but \(\lambda=.32,\ D=0\) on both. The two endpoint tests on \([.555,.590]\) now give maxima below \(-.0109,-.00177\) respectively. Thus \(h<1.175\). The more precise (124.2) estimate \(k\le T+A_0(\operatorname{Var}s-\Lambda)\) yields
\(k\le T+.01(.014+\sqrt{.620\cdot.604})<.600\).
Apply the second row of §3, which also gives \(M-bZ\succ .495(1-.045)bI\succ.472 bI\). This proves (107.1).