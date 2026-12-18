# R168. The high-angular pressure reserve survives all radial norms

This is a scalar result, not an integrated exclusion. Take a T133 knot with the T131 secant weights satisfying
\(0<b\le .065,\ |\gamma/b-1|\le .004\)
and with the two equality nodes at most .066 as in T139. In the notation of R159–161, write
\[
 Y_a(s)=\int_{\mathbb R}(C+\gamma\operatorname{sgn}(z)/2)
 e^{-bz-z^2/2}\psi(asz)^{1/a^2}\,dz,\quad
 \sigma_a^2+ba\sigma_a=1,\quad
 Z_a=Y_a(\sigma_a),\quad d_a=-4Y'_a(\sigma_a)/(2\sigma_a+ba).
\]
The positive root is used, \(\psi(y)=(1+y)_+e^{-y}\), and \(s>0\). Put
\[
 L=8/23,\quad r=7/8,\quad
 M_*=\sigma_{.1}^{\,r}(d_{.1}/Z_{.1}-L\sigma_{.1}^2),
 \quad P=s^{-1-r}M_*+Ls,\quad \delta_a=s^2+bas-1 .
\]
Thus M is **held constant** at the G136 endpoint for all larger angles.

For every node \(a=1/\sqrt j\in[.1,1]\), and also for every real \(a\in[.1,.316]\), writing \(t=s/\sigma_a\), one has
\[
 4(1-Y_a(s))-\delta_a sP+(.98+s^2)(s-\sigma_a)^2
 \ \ge\ .11(a-.066)^2+.015(1+t)(t-1)^2.                         \tag{168.1}
\]
Consequently for an arbitrary nonnegative normalized spectrum
\(\sum\alpha_i^2=1,\ x=\sum\alpha_i^3\ge .10\),
\[
 \boxed{4(1-Y_\alpha(s))-\delta_x sP+(.98+s^2)(s-\sigma_x)^2
 \ \ge\ .11(x-.066)^2+.010(1+s)(s-\sigma_x)^2 .}                 \tag{168.2}
\]
Here \(Y_\alpha\) replaces the power of \(\psi\) by \(\prod_i\psi(\alpha_i s z)\). At \(x\in[.10,.316]\) one can instead retain (168.1) at the actual x plus any proved lower bound on \(4(Y_x-Y_\alpha)\). No angular gradient estimate for the integrated identity when x exceeds .10 is asserted.

## 1. Uniform pressure-node bounds

Set \(q=a^2,\ u=1/\sigma,\ \sigma=\sigma_a,\ Z=Z_a,\ d=d_a\). For both real and integer nodes as stated, T139 gives
\[
 1-a^2/12\le Z\le1-(a-.066)^2/16.
\]
Indeed its upper bound holds on the entire real segment \(a\le.316\), by the \(j\ge8\) part of that proof. For the lower, relative to either equality node the T131 exterior term D increases, and the total Y ratio is at least \(\exp(-a^2/12)\) by the lower bound on J and increasing L in T131 §C. Both coefficients are positive.

The four rows below are the only radial families needed. The columns are an enclosing interval for a; an upper bound Q on q; an upper coefficient H; the two parameters m,n of the rational denominator used below; and the two shifts for the last scalar sign.
\[
\begin{array}{c|rrrrrr}
 [a_0,a_1]&Q&H&m&n&h_-&h_+\\\hline
 [.100,.317]&.10&.28&.790&.320&.17&.10\\
 [.316,.500]&.25&.20&.840&.330&.50&.50\\
 [.577,.708]&.50&.09&.940&.385&.55&.55\\
 [1,1]&1&0&1.065&.420&.55&.55
\end{array}                                                       \tag{168.3}
\]
Use the first row for \(q\le1/10\), the second for integer \(4\le j<10\), the third for \(j=2,3\), and the last for \(j=1\). We claim
\[
 1-.11q\le d\le1+Hq,\qquad
 -.5\le e:=4(bZ-\gamma)/(bd)\le.2,\qquad
 1-.005a\le d_0:=M_*\sigma^{-r}+L\sigma^2\le1.0025 .                \tag{168.4}
\]

Here are the details. Write \(\mu_j=E[\chi_{j+1}]/\sqrt j\). One has
\(1+q/4\le\mu_j\le1+q/4+q^2/32\). Indeed \(\mu_{j+2}/\mu_j=\sqrt{1+2q}/(1+q)\); for the two test polynomials \(P(q)\) the signs of \((1+q)^2P(q/(1+2q))^2-(1+2q)P(q)^2\) are positive and negative respectively. The first has numerator \(q^3(4+5q-8q^2)\) over \(16(1+2q)^2\); the second has numerator \(-q^4(480+3128q+6919q^2+5456q^3+592q^4+32q^5)\) over \(1024(1+2q)^4\). Iterate and use \(\mu_j\to1\).

Use R161 with \(1\le u\le1+.0331a,\ 0<\tau\le T_0\le.51\), and
\[
 -.025 q^2\tau\le\tau-T_0-qT_1\le4q^2\tau .
\]
This follows from the two-copy covariance remainder there, because \(T_1''=(8-5v-v^2)/(2(1+v)^5)\) is between \(-.025\) and 4 (for the lower bound expand about \(v=1\) on \(v\ge1\)). Equation (161.1) reads
\[
 d=Z\left[\frac{4u}{(1+u)^2}+4u\left(\frac{\mu_j-1}q-\frac14\right)\right]
 +(bZ-\gamma)D_1+
 \frac{4u\gamma}a(\tau-T_0-qT_1),\quad
 D_1=4u\left[\frac{bu^2}{(u+1)^2(1+u^2)}-aT_1\right].
\]
Here \(0\le D_1\le .54(a+b)\). The first bracket is in \([1-.0003q,1+.12925q]\). For the lower bound the last two losses are at most \(.065(q/12+.004)\cdot.54(a+.065)+.00345a^3<.009q\). This proves the lower d and hence the e bound. Above, the formula gives \(d\le1+.132q+.552a^3\); the original (161.1) with \(\tau\le T_0\) also gives
\[
 d\le (1+.0331a)(1-(a-.066)^2/16)\,4(\mu_j-1)/q+.00001.
\]
Thus \((d-1)/q\le .132+\min(.552a,.0331/a)<.28\) in the first row. In the second the bound is at most \(.12925+.0331/.316+.00001/.316^2-(1-.066/.316)^2/16<.20\). In the last two rows use the second formula directly with \(\mu_1=\sqrt{\pi/2},\ \mu_2=2/\sqrt\pi,\ \mu_3=3\sqrt\pi/(2\sqrt6)\); it gives \(d<.990,1.025,1.028\), respectively.

At .10, R161's sharper bound with \(\gamma/Z_{.1}<.070\) gives \(1.00118\le d_{.1}/Z_{.1}\le1.00131\), since \(|b-\gamma/Z_{.1}|\le.065(.004+.01/12)/(1-.01/12)\). With \(.9935\le\sigma_{.1}^2\le1\) this yields \(.6533\le M_*\le.654\) by monotonicity in \(\sigma_{.1}^2\). The derivative of \(M_*v^{-7/16}+Lv\) lies between 0 and .065 for \(1-.065a\le v\le1\), giving the last bound in (168.4).

## 2. Rational double contact, uniformly through the outermost rank

Set \(v=\sigma^2,\ u_0=1-v\in[0,.065a_1],\ p=1+vt^2,\ w=(t-1)(1+vt)=\delta_a,\ g=1+m(t-1)+n(t-1)^2>0\) with (168.3). Then
\[
                     4(Z-Y_a(s))\ge d\, w/g .                       \tag{168.5}
\]
Use the R159 double-contact criterion on the function \(f=w/g\). The value and derivative at \(\sigma\) agree; \(f\) and \(\mathcal L f\) tend to \(v/n\) at infinity. In t coordinates the exact operator applied to f after the tilt correction is
\[
 \mathcal L f-e b R
 =-q\partial_t(t^2 f'/p)+[p/(vt)+u_0(vt^2-1)/(vp)]f'
    + f+[B/p+2u_0 t/p^2](f-e),\qquad B=b^2 .
\]
We need only that this expression strictly decreases. Put
\[
 G=w'g-wg',\quad
 N=-qvt[2tGg+t^2p(G'g-2Gg')]
 +(p^2+u_0t(vt^2-1))pgG+vtp^2g^2w+vt(Bp+2u_0t)(w-eg)g^2 .
\]
The expression is \(N/(vtp^2g^3)\), so it suffices that
\[
 \mathcal H=N[(p+4vt^2)g+3tpg']-N'tpg>0.
\]
Here is a binomial sign check. Expand \(\mathcal H\) in Bernstein degree 5 on \(u_0\in[0,.065a_1]\) and either in Bernstein degree 16 on \(0\le t\le1\), or in powers of \(t-1\) on \(t\ge1\). For each coefficient take the lower endpoint contributions separately from \(q,B,e,Be\), using \(0\le q\le Q\) (q=1 in row four), \(0\le B\le .065^2,\ -.5\le e\le.2\). The respective lower bounds in the four rows of (168.3) are
\[
 \begin{array}{c|rr}
 &t\le1&t\ge1\\\hline
 1&.042&.146\\
 2&.043&.137\\
 3&.033&.184\\
 4&.028&.179
 \end{array}
\]
For this and the last sign below the contribution of a monomial \(z^i\) at index h in degree D on \([l,r_0]\) is
\(\sum_{k\le\min(i,h)}\binom ik l^{i-k}(r_0-l)^k\binom hk/\binom Dk\);
for ordinary powers of \(z-z_0\) it is \(\binom ih z_0^{i-h}\). These finite identities verify strict decrease, and R159 proves (168.5).

## 3. Transfer to a single frozen multiplier

By (168.5), T139 and (168.4) it suffices to check
\[
 .14(a-.066)^2+w[d/g-(d_0-Lv)t^{-r}-Lvt^2]
   +[.98v+v^2t^2-.015(1+t)](t-1)^2\ge0.                            \tag{168.6}
\]
For \(t\le1\) put \((d,d_0,N,D)=(1+H a^2,1-.005a,8,1+7t)\); for \(t\ge1\) use \((1-.11a^2,1.0025,7+t,8t)\). These substitutions and replacing \(t^{-r}\) by \(N/D\) decrease the left side, by (168.4) and the weighted harmonic and arithmetic means. Multiply by \(gD\) to get a polynomial F of degrees at most \(7,2,2\) in \(t,a,u_0\). For \(t\le1\) take \(J(y)=(1+y)^7 F(1/(1+y))\); for \(t\ge1\) take \(J(y)=F(1+y)\). Expand in Bernstein degree two in each of \(a\in[a_0,a_1]\), \(u_0\in[0,.065a_1]\). In the last row set a=1. For each remaining coefficient polynomial in y, take the ordinary coefficients in z of
\[
 (1+z)^7 J(hz/(1+z)),\qquad J(h+z)
\]
with \(h=h_-\) or \(h_+\) respectively. Lower bounds, again using the binomial rule above and multiplication, are
\[
 \begin{array}{c|rr|rr}
    &\multicolumn{2}{c|}{t\le1}&\multicolumn{2}{c}{t\ge1}\\
 1&.00126&.026&.00129&.0058\\
 2&.069&.46&.069&1.14\\
 3&.209&.209&.292&1.13\\
 4&.977&1.22&.880&.880
 \end{array}
\]
Both halves of the positive y-axis are therefore covered. This proves (168.6) and (168.1). The two tables are low-degree polynomial identities; an optional exact-rational replay is supplied separately. They involve no enumeration of ambient dimensions or curvature spectra.

## 4. Passage to arbitrary x

Use T137/R116 for the primal chord \(Y_\alpha\le\operatorname{lin}_xY_a\) in the local neighboring integer nodes, or equality of the right-hand interpolant with the single-node value at a node. Write \(\theta=(a_+-x)(x-a_-)\) for these endpoints, so \(0\le\theta\le(1-1/\sqrt2)^2/4<.022\). Because M is frozen, interpolation of \(sP\delta\) has no cost. The angular reserve interpolates to \(.11[(x-.066)^2+\theta]\). Also \((1+t)(t-1)^2\ge (1+s)(s-\sigma_a)^2\). By the usual second-derivative interpolation remainder,
\[
 |\operatorname{lin}_x(s-\sigma_a)^2-(s-\sigma_x)^2|\le .00106(2+s)\theta
\]
since \(|\sigma'_a|\le b/2,\ |\sigma''_a|\le b^2/4\). The cost \((.98+s^2).00106(2+s)\theta\) is below \(.11\theta\) up to \(s=3\), and for \(s\ge3\) it is below \(.005(1+s)(s-1)^2\) by \(\theta\le.022\). This proves (168.2), as claimed.

## R169. A more flexible central aperture for the Schur correction

Under R168's hypotheses, for **every real** \(a\in[.10,.20]\), write \(q=a^2\). We have
\[
 \begin{gathered}
 1+.017q\le d_a\le1+.28q,\qquad
 g(t)=1+.770(t-1)+.340(t-1)^2,\\
 \boxed{4(1-Y_a(s))\ge4(1-Z_a)+d_a\,\delta_a/g(t)},\qquad t=s/\sigma_a .
 \end{gathered}                                                     \tag{169.1}
\]
The rational comparison alone (without this d bound) also holds at integer nodes below .10 by R165 with the actual tilt \(|\gamma/b-1|\le.004\): at those nodes R165 gives \(.99\le Z_a\le1\), and the stronger \(Z_a\ge.996\) follows below.

For \(a\in[.10,.20]\), change L in R168 to **.365** and define \(M_*,P\) by exactly the same formulas with the changed L. Then
\[
 \boxed{4(1-Y_a(s))-\delta_a sP+(.98+s^2)(s-\sigma_a)^2
 \ \ge\ .05(a-.066)^2+.014(1+t)(t-1)^2+.40(t-1)^4.}                \tag{169.2}
\]
In particular on this interval one may retain the full real-angle rebate of T140 in addition to (169.2).

Indeed R161's \(T_3\) mean estimate gives
\[
 \mu_j\ge1+q/4+(1/32-5q/128-1.25q^2)q^2\ge1+q/4+.02768q^2 .
\]
The lower d calculation in R168 now gives \(1+(.11072\cdot.99666-.0003-1/12-.009)q>1+.017q\). For .10 through .20 this places e between \(-.031\) and .017 by \(Z_a\in[1-q/12,1]\). At integer angles below .10 choose an equality node \(a_*\) in T139. With the T131 functions there,
\[
 Z_a=(C-\gamma/2)Y(\xi_a)+\gamma D(\xi_a),\qquad
 \xi_a=a\sigma_a.
\]
One has \(Y(\xi_a)/Y(\xi_{a_*})\ge e^{-.01/12-.000003}\) by the J and L estimates in T131 §C. The derivative \(0<D_\xi\le .71\) from R165 gives \(Z_a\ge e^{-.01/12-.000003}-\gamma\cdot .71\cdot.066>.996\). With \(-.033\le e\le.017\) the ODE test below has the same positive signs.

Here are the short algebraic checks. For (169.1) repeat \(\mathcal H\) from R168 with \(q\in[0,.04],\ u_0\in[0,.013]\), splitting the degree-16 expansion into \([0,.5],[.5,1]\), and using ordinary powers at 1 above. The coefficient lower bounds are \(.029,.011,.193\), respectively. For (169.2) one has \(.6361\le M_*\le.637\) and \(1-.006a\le d_0\le1.0025\) by the same endpoint check as R168. In (168.6) replace .14 by .20, .015 by .014, subtract \(.40(t-1)^4\), and use \(d=1+.017a^2\) on the upper side and \(d=1+.28a^2\) below, with the updated \(d_0\) intervals. Take both shifts equal to .12. The coefficient lower bounds are \((.0018,.0078)\) on the left and \((.0018,.0030)\) on the right. This proves the claim.

For later use the upper slope in (169.1) can be improved to \(d_a\le1+.15q\) on \([.10,.20]\). Indeed in (161.2) we have \(1\le u\le1.0066\), \(0<T_2\le.016\) by its formula, and \(0<D_1\le.54(a+b)\). Thus \(D_0\le1+.126q+.0043a^3\), \((bZ-\gamma)D_1\le.004\cdot.065\cdot.54(a+b)\le.0024q\), and the remainder is at most \(5.04a^6+1.09a^5\le.0169q\).
