# R157. Direct small-pressure rigidity by clipping and a one-dimensional comparison

This is an alternative to Rank R125 and Stability S98l, with a substantially larger (though still very small) explicit threshold. It uses the R156 relative inverse regression, T124–125 and central angular Jensen as in Rank R136. The zero-pressure scalar estimate here uses a second-order ODE instead of incomplete-gamma estimates. No logarithmic entropy bound or spherical classification is required in this part.

**Statement.** Let \(c=\pi^{-1/2}\), \(0<b\le10^{-400}\). On a smooth compact convex centrally symmetric hypersurface of rank \(d+1\ge2\), assume ordinary even volume stability, \(H=u-b,\ m\ge1/2,\ \mathcal P\ge c-b/2\). Let
\[
 C=\mathcal P+b(m-1/2),\qquad
 C_j=\max_{r>0}\{\rho_{j+1}(r)+b(F_{j+1}(r)-1/2)\},
\]
where \(F_k,\rho_k\) are the chi distribution and density. Assume \(C\le C_j\) for every integer \(1\le j\le d\). Then the hypersurface is a sphere and \(C=C_d=\min_{j\le d}C_j\).

In particular these hypotheses hold for a genuine larger-side minimizer with this type of essential core and pressure in the indicated window: the half-value lower bound B053 and the supergradient \(-b\) supply the perimeter hypothesis, and comparison with each same-mass ball cylinder gives \(C\le C_j\) by maximizing in its radius. We do not claim all prescribed-dimensional minimizers have such cores. Nor is minimizing in pressure space in general a substitute for the mass comparison.

## 1. Budgets and signed tubes

Use all R156 notation, including \(s,\chi,V,\delta,\gamma,\mathbf1_c,\mathcal E\), and write \(\sigma(a)=r_b(a),\ y=E\chi,\ s_0=\sigma(y)\). Thus
\[
 D=(1+s)(s-\sigma(\chi))^2+V+\chi^2\mathbf1_{\chi>\delta},\qquad
 \mathcal E=E[D+K/s].
\]
No smallness of \(\mathcal E\) is presumed. The R156 §1 exterior inequality has left side at most \(9b\) by our mass and perimeter assumptions. Thus \(X\le7b,\ E\sum_i\kappa_i^3/(1+\kappa_i)\le9b\). By T124.2–3,
\[
 E(1+s)(s-1)^2\le11b,\quad E\operatorname{tr}A^3\le 71b,\quad y\le620b.
\]
Indeed the second bound costs \(27b\) on \(s\le2\) and \(4\cdot11b\) on its complement; use \(8E\operatorname{tr}A^3+\Pr(s<1/2)\) for the third. In particular \(d^{-1/2}\le y\) by the norm inequality on the nonnegative \(\alpha_i\).

Let \(v_j=j^{-1/2}\), \(p_j=\rho_{j+1}(\sqrt j)\). The elementary modal estimates
\(c+v_j^2/48\le p_j\le c+v_j^2\)
follow from one-sided Stirling as in S98l §1: the log ratio to c is \(1/2-(j/2)\log(1+1/j)\) minus a number in \([0,1/(6(j+1))]\), hence lies in \([1/(12(j+1)),1/(4j)]\). The density is at most the mode, so \(p_j-b/2\le C_j\le p_j+b/2\). In particular \(|C-c|\le b\) using \(j=d\). The maximizer \(R_j-j/R_j=b\) is unique and \(R_j=1/(v_j\sigma(v_j))\).

Put \(\psi(z)=(1+z)_+e^{-z}\) and define
\[
 Y_*=\int_{\mathbb R}(C+\tfrac b2\operatorname{sgn}t)e^{-t^2/2-bt}
         \prod_i\psi(st\alpha_i)\,dt,\qquad
 Y(a,s)=\int_{\mathbb R}(C+\tfrac b2\operatorname{sgn}t)e^{-t^2/2-bt}
         \psi(ast)^{1/a^2}\,dt .
\]
At \(a=0\) use the factor \(e^{-s^2t^2/2}\). Both integrals are at most 2, and
\[
 E Y_*\ge\frac{C-b(m-1/2)}{\mathcal P}=1,\qquad
 1-Y(v_j,\sigma(v_j))=\frac{C_j-C}{\rho_{j+1}(R_j)}\ge0.             \tag{157.1}
\]
The first uses the exact exterior normal tube and the interior nearest-boundary upper bound before focal cutoff, with both weights positive. For the second translate the chi density by \(R_j\). The rightmost quantity is at least \(.01 v_j^2\) when \(v_j\ge\delta/2\), by the modal bounds.

Averaging over the weights \(\alpha_i^2\), one has \(Y_*\le Y(\chi,s)\). Indeed
\[
 \frac{\log\psi(\tau a)}{a^2}=-\tau^2\int_0^1\frac{r\,dr}{1+\tau r a}
\]
on the positive domain, concave in a; a cutoff factor makes the product zero. A useful uniform supplement is
\[
 Y_*\le Y(\chi,s)-10^{-6} V,\qquad 1/2\le s\le 3/2 .
                                                                    \tag{157.2}
\]
To see this, restrict \(t\in[1,1.2]\). For \(\tau=st\) the tangent gap averaged over \(a=\alpha_i\) is at least \(\tau^4 V/[4(1+\tau)^3]\), by the reciprocal remainder under the integral. This coefficient exceeds .004 (monotonicity in \(\tau>0\)). The comparison integrand at \(\chi\) is at least \(.55e^{-.73-1.62}>.04\), and \(1-e^{-.004V}\ge.003V\) since \(V\le1\).

## 2. A quantitative version of R156

Use the functions
\[
\begin{array}{ll}
0\le s\le1: & h=1.083+.515(1-s)-.225(1-s)^2,\quad f=.54-.11(1-s),\\
s\ge1: & h=1.083/\sqrt s,\quad f=.54s .
\end{array}
\]
In the R156 notation we will use
\[
 b J_h-\frac bU(Ef)^2
 \le b E\left[\mathbf1_{s\le2}\,(h^2-f^2)\frac{s^3\chi}{1-bs\chi}\right]
       +.60 E[\mathbf1_c V]+10^{-12}\mathcal E.                        \tag{157.3}
\]
For reproducibility we give the constants through R156's argument, without treating any unspecified asymptotic as effective.

* In R156.3, \(\|Z\|_{\rm op}\le(71b)^{2/3}\), and \(\|S-Z\|_{\rm op}\le E|1-q|\le\sqrt{22b}\); thus \(bB^{-1}\preceq2.0001 I,\ B^{-1}\preceq1.001M^{-1}\) by \(B=T-b(S+Z)\) and T124's trace test. The T125 block inversion only needs \(B\succ0\) and \(M\succ0\).
* Write \(L=E(1+s)(s-s_0)^2,\ W=E|\nabla s|^2/(1+s)^2\). Splitting at 2 gives \(L\le4\mathcal E+2b^2\operatorname{Var}\chi\). Integration against \((s-s_0)/(1+s)\) as in R156 gives \(W\le 10 L+4 b^2\operatorname{Var}\chi+\mathcal E\), using \(s+s_0+b\chi\le2(1+s)\) and Young. The clipped variance bound there gives \(\operatorname{Var}\chi\le 10\mathcal E+200\delta^2(\mathcal E+W)\): use three times the sum of the mean squares of \(\chi-\chi_\delta,\ \chi_\delta-\min(2s,1)\chi_\delta\) and the variance of the clipped product. For the last, ordinary even stability gives at most \(18\delta^2 W+36\delta^2 E(K/s)\). Here \(\delta=b^{1/4},\ \gamma=b^{1/8}\), so
\[
 L\le5\mathcal E,\qquad W\le60\mathcal E,\qquad
 \operatorname{Var}\chi\le11\mathcal E .
\]
* In R156 §3 choose \(g=\min(s,2)h(\min(s,2))\chi_\delta/(1-b\min(s,2)\chi_\delta)\). Then \(|g|\le4\delta,\ \operatorname{Var}g\le10^5\delta^2\mathcal E\). Indeed use \(|\nabla g|\le5\delta\mathbf1_{s\le2}|\nabla s|+6\delta\min(s,2)\sqrt K/s\) and even stability. In the b-norm the sum of all terms of \(Z_h-(Eg)B\) other than the clipped variance bracket on \(\mathbf1_c\) has norm at most
\[
 10^5(\sqrt b+\delta+\sqrt{b/\delta}+\delta/\gamma)\sqrt{\mathcal E}.
\]
For detail: the gradient squared cost is at most \(10 b W\) since \(s(1+s)^2 h'^2\le 3\). On \(s>2\) the \(A^2\) term costs at most \(20 b\mathcal E\), the A term \(200\delta^2\mathcal E\), via \(E[s^3;s>2]\le4\mathcal E\). Replacing \(Eg\) by g on \(s\le2\) costs at most \(20\operatorname{Var}g\). For \((\alpha_i-\delta)_+\) use division by \(\kappa_i\) as in R156, costing at most \(50(b/\delta)\mathcal E\), since \(E\sum_i\alpha_i^2(\alpha_i-\delta)_+^2\le 2\mathcal E\). Off \(\mathbf1_c\) but \(s\le2\) the bracket costs at most \(400(\delta/\gamma)^2\mathcal E\), since the probability there is at most \(4\mathcal E/\gamma^2\). On \(\mathbf1_c\) its squared norm is at most \(2.0001\cdot 1.084^2 E[\mathbf1_c V]\). Hence (156.5) holds with \(2.36 E[\mathbf1_c V]+10^{-20}\mathcal E\) on the right.
* In R156 §4, \(\|Z_h\|_F^2\le4\|Z\|_{\rm op}\) and \(b\|B^{-1}\|_{\rm op}\le2.0001\); the completion cutoff error therefore costs at most \(100(71b)^{2/3}\mathcal E\), and the gradient and high-s terms at most \(1000 b\mathcal E\). For \(\eta=Q Ef/E(hq)\), we have \(|\eta|\le.5\), since both functions are 1-Lipschitz, \(E|s-1|\le\sqrt{11b}\) and \(E|q-1|\le\sqrt{22b}\). The scalar projection costs at most \(2.36\cdot.25=.59\) times \(E[\mathbf1_c V]\) plus the stated error.
* For the replacement \(d_1=f-\eta h\), \(|E d_1|\le100\mathcal E\) by covariance as in R156 (subtract h and q at \(s_0\) in their covariance). Also \(E d_1^2\le 10^3\mathcal E\), since \(|E d_1|\le2\) and \(\operatorname{Var}d_1\le4L\). The multiplier in R156 §4 has mean at most 40 in absolute value and variance at most \(10^6\mathcal E\): compare to its value at \((s_0,y)\) using \(s\le2\), \(\alpha/(1-bs\alpha)\) 2-Lipschitz, and \(E[s^3;s>2]\le4\mathcal E\). The cost is thus below \(10^5 b\mathcal E\). Finally \(\alpha/(1-bs\alpha)\) has second derivative at most \(5b\) on \(s\le2\), so the replacement of its weighted mean by the value at \(\chi\) costs at most \(100 b^2 E V\) after multiplying by the remaining factors. All these errors fit in (157.3).

## 3. A signed radial calibration

Use a scalar \(p(s)\) (not the modal density), defined by
\[
 p'=h'^2+f'^2,\qquad p(1)=1+f(1)^2-h(1)^2+\zeta,\qquad H_0=h^2-f^2+sp.
\]
We will take \(|\zeta|\le10^{-300}\). In particular \(p\ge.005\) everywhere: on \(0\le s\le1\),
\(p-\zeta=.005636+.016325s+.02925s^2+.0675s^3\);
on \(s\ge1\), \(H_0=A_0/s+(1-A_0+\zeta)s\) with \(A_0=7(1.083)^2/8=1.026277875\). Define
\[
 \Xi=(1-s^2)H_0-b\chi s^2
   \left[p+\mathbf1_{s\le2}\frac{s(h^2-f^2)}{1-bs\chi}\right]+4(1-Y_*).
\]
Then
\[
 E[\Xi+p K/s]\le .60 E[\mathbf1_c V]+10^{-12}\mathcal E.              \tag{157.4}
\]
Indeed T125's inverse projection gives
\(E(1-q)h^2\le E|\nabla h|^2+bJ_h\);
ordinary stability on \(f-(Ef)u/U\) gives
\(E(1-q)f^2\ge b(Ef)^2/U-E|\nabla f|^2\)
by retaining the nonnegative square \(2E(f-(Ef)u/U)^2\) or simply discarding it. Integrate the drift of s against p. Its gradient term is precisely \(-E(|\nabla h|^2+|\nabla f|^2)\). Now use (157.1) and (157.3).

Here is the zero-pressure scalar estimate, with a bar denoting \(b=0,\ C=c,\ \zeta=0\) in the defining expressions:
\[
 (1-s^2)\overline H_0+4(1-\overline Y(a,s))
 \ge 10^{-4}\left[(1+s)(s-1)^2+a^2\mathbf1_{s\ge1/2}\right],
       \quad 0\le a\le1,\quad s\ge0.                                  \tag{157.5}
\]

**One-dimensional comparison.** Write \(p_0=1+s^2,\ t=s^2/p_0,\ W_0=\sqrt{2/p_0}\). Then
\[
 \overline Y(a,s)\le W_0(1+a^2 g(t)),\qquad
 g(t)=t^2(-.748+.833t+1.839t^2-3.797t^3+2.042t^4).                      \tag{157.6}
\]
For \(a=0\) this is exact. For \(a>0\) write \(Y=\overline Y(a,s)\), and let \(M,N,H_3\) be its unnormalized first three moments in the integration variable z. Rescaling the variable by s gives
\(N=sY'+Y,\ H_3=sM'+2M\).
Integrate the derivatives of \((1+asz)\) and \(z(1+asz)\) times the full density, obtaining
\(p_0 M=as(Y-N),\ p_0 N+as H_3=Y+2asM\).
The cutoff contribution vanishes; rescaling over a fixed half-line gives smoothness for every \(s>0\). Consequently
\[
 L_a Y:=-a^2(tY')'+p_0Y'/s+Y=0 .
\]
Applied to the right side in (157.6), then divided by \(a^2\sqrt2(1-t)^{3/2}t\), \(L_a\) gives \((1-a^2)L_0^*+a^2 L_1^*\), where
\[
\begin{aligned}
 500 L_0^*&=4-t+7356t^2-18985t^3+12252t^4,\\
 1000L_1^*&=8+14958t-67398t^2-39257t^3+721926t^4
                  -1570296t^5+1392255t^6-451282t^7 .
\end{aligned}
\]
Both are positive on \([0,1]\) by the coefficients below. The compared functions agree at 0 and tend to zero at infinity by dominated convergence. A negative interior minimum of the difference contradicts the displayed differential inequality.

**Polynomial details of (157.5).** All decimals in the scalar test are rationals. For a polynomial \(F\) of degree n on \([l,r]\), use the coefficients of
\((1+w)^n F((l+rw)/(1+w))\), that is the sums of \(F_k\binom{k}{i}\binom{n-k}{j-i} l^{k-i}r^i\) over \(0\le i\le k\le n\) for coefficient j. On \([l,\infty)\) take those of \(F(l+w)\). The following lower bounds are simple binomial expansions, listed to make the signs reproducible.

For \(0\le s\le1\) put \(z=10^{-4}\) and \(D_L=4+(1-s^2)\overline H_0-z(1+s)(s-1)^2\). On this interval \(g(t)\le-.1t^2\), so it is enough to show \(D_L\ge4W_0\); for \(s\ge.5\) the angular improvement is at least \(.4 W_0 t^2 a^2\ge.016a^2\). On \(s\ge1\) put
\[
 D_R=s[4+(1-s^2)\overline H_0-z(1+s)(s-1)^2],\quad
 D_*=D_R-sz,\qquad H_*=p_0^6(1+g(s^2/p_0)).
\]
It suffices to have \(D_R\ge4sW_0\) and \(D_*\ge4sW_0(1+g(t))\), since we can take their convex combination with weights \(1-a^2,a^2\). Squaring with positive left sides gives the tests below.

| polynomial | intervals in order | coefficient lower bounds |
|---|---|---|
| \(L_0^*\) | \([0,.75],[.75,.8],[.8,1]\) | \(.008,.016,.018\) |
| \(L_1^*\) | \([0,.5],[.5,.75],[.75,1]\) | \(.007,.007,.089\) |
| \(-g(t)/t^2-.1\) | \([0,.5]\) | \(.118\) |
| \(D_L,\ (p_0D_L^2-32)/(s-1)^2\) | both \([0,1]\) | \(4,.49\) respectively |
| \(D_*\) | \([1,3],[3,\infty)\) | \(3.99,.026\) |
| \((p_0D_R^2-32s^2)/(s-1)^2\) | same | \(8.57,.00068\) |
| \(p_0^{13}D_*^2-32s^2H_*^2\) | same | \(13937,.00068\) |

This proves (157.5).

## 4. Relative central calibration

Use \(\epsilon=10^{-43}\) and the neighborhood \(\mathcal N=\{|s-1|\le\epsilon,\ \chi\le\epsilon\}\), containing the whole set indicated by \(\mathbf1_c\). For \(s\le2\) the part of \(\Xi\) other than \(4(1-Y_*)\) factors at \(a=\chi\) as
\[
 (1-s^2-bas)W(s,a),\qquad W(s,a)=\frac{h^2-f^2}{1-bas}+sp(s).
\]
Choose \(\zeta\) by
\[
 W(s_0,y)=\frac{-4Y_s(y,s_0)}{2s_0+by}.                              \tag{157.7}
\]
The coefficient of \(\zeta\) is \(s_0\), and \(|\zeta|\le10^{-300}\). To verify this and the next small derivative estimates explicitly, on \(0\le a\le.01,\ |s-1|,|C-c|,|b|\le.01\) one can use the common upper bound \(10^{25}\) for all derivatives of Y up to order 3 in \(a,s,C,b\). Here are details. On \(1+ast>0\) put \(w=\min(1,1+ast)\) and write
\[
 L=\log\psi(ast)/a^2=-s^2t^2\int_0^1r/(1+astr)\,dr .
\]
Every derivative of L of order \(j=1,2,3\) in \(a,s\) is bounded by \(10^3(1+|t|)^{j+2}w^{-j-1}\) by differentiating this reciprocal. Also \(w^{-6}e^L\le2\): for \(1+ast<1\) maximize at \(1-6a^2\), with the other side immediate. Derivatives through order three extend across the moving cutoff by zero for these small a. Thus derivatives of the entire integrand are bounded by \(10^{12}(1+|t|)^9 e^{-t^2/4}\), integrable with integral below \(10^{25}\) by Gaussian moments. At \((a,s,b,C)=(0,1,0,c)\) the values of \(Y_s,Y_{ss},Y_{sa}\) are \(-1/2,1/4,0\), respectively, by \(W_0\) and oddness of the first a derivative. Now (157.7) differs from its unit limit at \(\zeta=0\) by less than \(10^{31}b\), using \(y\le620b\).

Write \(\operatorname{lin}_\chi\) for interpolation at \(\chi\) from the adjacent nodes \(a=v_j,v_{j+1}\) of (157.1), or just evaluation at an exact node. Then \(a\in[\chi/\sqrt2,\sqrt2\chi]\). We use the two estimates
\[
 \operatorname{lin}_\chi(a-\chi)^2\le 4\chi^2V,\qquad
 Y_*\le \operatorname{lin}_\chi Y(a,s)-.16 V \quad\text{on }\mathcal N .
                                                                    \tag{157.8}
\]
These follow from Rank R136; for a direct verification here the first also follows from Reflections R155 since j is large. For the second, use the exact reciprocal remainder above (157.2) on \(|t|\le3\). Since \(\max\alpha_i\le\chi^{1/3}\), the gain over the product under the integral is at least the integrand at \(\chi\) times \(.249 t^4 V\) (all \(|st\alpha_i|<10^{-12}\) and \(V\le\chi\)). That integrand is at least \(.999e^{-t^2}/\sqrt\pi\). The normalized fourth moment of \(e^{-t^2}\) on this interval exceeds .746 by integrating the tail twice by parts and using \(\int_3^\infty e^{-t^2}\,dt\le e^{-9}/6\). The interpolation loss is at most \(2\cdot10^{25}\epsilon^2 V\).

Set \(F_a(s)=(1-s^2-bas)W(s,a)+4(1-Y(a,s))\). For incident a on \(\mathcal N\), writing \(\sigma=\sigma(a)\), we have
\[
 F_a(s)\ge4(1-Y(a,\sigma))+.1(s-\sigma)^2
                         -10^{-16}|a-y|\,|s-\sigma|.                  \tag{157.9}
\]
Indeed, on \(|s-1|\le2\epsilon,\ 0\le a\le2\epsilon\), each one-sided \(W_s\le-.82\): the two limiting slopes of \(\overline H_0\) are \(-.838254\) and \(-1.05255575\). Also \(W\le1.001,\ |W_s|\le2,\ |W_a|\le10b,\ Y_{ss}\le.251\) and \(|Y_{sa}|\le 5\cdot 10^{25}\epsilon\). At the node, the coefficient \(-(2\sigma+ba)W(\sigma,a)-4Y_s(a,\sigma)\) vanishes at \(a=y\), hence has magnitude at most \(10^{-16}|a-y|\), by \(|\sigma'|\le b/2\) and the stated bounds. Use \(1-s^2-bas=-(2\sigma+ba)(s-\sigma)-(s-\sigma)^2\). The quadratic coefficient after comparison is at least \(1.999\cdot.82-1.001-2\cdot.251>.1\); this argument needs no derivative across the kink at 1.

Combining, on \(\mathcal N\),
\[
 \Xi\ge .64 V-10^3 b^2 V+\operatorname{lin}_\chi F_a(s).
\]
Here the radial interpolation error uses the second a derivative bounded by \(100 b^2\) and (157.8). If \(\chi>\delta\), both incident node gaps in (157.9) are at least \(.01a^2\) before the factor 4. Also
\[
 \operatorname{lin}_\chi(s-\sigma(a))^2
 \ge \tfrac12(s-\sigma(\chi))^2-b^2 V.
\]
For the linear error in (157.9), the expectations over \(\mathcal N\) of \(\operatorname{lin}_\chi(a-y)^2\) and \(\operatorname{lin}_\chi(s-\sigma(a))^2\) are bounded respectively by \(15\mathcal E\) and \(4\mathcal E\) by (157.8), \(L\) and \(\operatorname{Var}\chi\). Thus
\[
 E[\Xi;\mathcal N]\ge .61 E[\mathbf1_c V]+.01 E[D;\mathcal N]
                                  -10^{-14}\mathcal E.                 \tag{157.10}
\]

## 5. Complement and conclusion

Away from \(\mathcal N\), use (157.5) with \(a=\chi\) and (157.2). Changing the signed coefficients and exponential tilt from \((0,c)\) to \((b,C)\) costs at most \(100b\) in the integral by \(\psi\le1\) and a Gaussian first moment. Changing the remaining terms costs at most \(100(b+|\zeta|)(1+s)^3\). Hence
\[
 \Xi\ge 10^{-4}\big[(1+s)(s-1)^2+\chi^2\mathbf1_{s\ge1/2}\big]
       +4\cdot10^{-6}V\mathbf1_{1/2\le s\le3/2}
       -10^{-290}(1+s)^3
 \ \ge\ 10^{-8}D .
\]
For the last step the sum of the bracket and the indicated V term without their coefficients is at least \(\epsilon^2\) for \(s\le2\) on this complement, and at least \((1+s)^3/9\) for \(s>2\). It dominates D up to a factor 20 by \(V,\chi^2\le1,\ |1-\sigma|\le b\) and \(|1-s|\ge.5\) when an angular term is omitted. Combining with (157.4), (157.10) and \(p\ge.005\) forces \(\mathcal E=0\).

Finally \(K=0\) means \(\nabla(A/s)=0\) intrinsically. Hence \(\chi\) is constant, so \(s=\sigma(\chi)\) is constant. At a point of maximum radius all curvatures are positive by the tangent enclosing sphere. Since \(V=0\), all positive curvatures coincide; parallel transport then gives a fixed positive umbilic curvature everywhere. The compact connected boundary is a sphere, centered by symmetry. Its radius is \(R_d\) by stationarity, proving the assertion.

**Conditional profile application.** Using B053 and the independent pressure bound \(3x\le b<34000x\) for \(0<x=m-1/2\le10^{-5}\) from S98m §§1–2, the argument of S98m §3 now applies with \(x_*=10^{-405}\): dimension-free exact round values and round equality cases for \(0<x\le x_*\), and exact prescribed-dimensional values for \(0\le x\le x_*\) when \(N>1+4/(9x_*^2)\) via R6/B038. Complementation gives the corresponding other-side values. This does not give a broad central solution at intermediate N or arbitrary positive pressure.
