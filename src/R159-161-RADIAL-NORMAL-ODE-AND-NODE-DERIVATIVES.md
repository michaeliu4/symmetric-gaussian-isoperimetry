# R159–161. Radial normal comparison and exact node derivative

These are scoped comparison tools. The coordinator checked the R159 signed ODE and double-contact maximum-principle argument; its attached author replay preserves the directed polynomial signs. The subsequent radial/Stein estimates are preserved with their stated hypotheses; no all-pressure integrated knot sign is claimed.

## R159. A rational double-contact radial comparison at every pressure node

Use the T131/R157 kernel
\[
 Y(s)=\int_\mathbb R (C+\tfrac{\gamma}2\operatorname{sgn}z)
          e^{-z^2/2-bz}\psi(asz)^{1/a^2}\,dz,\qquad
 \psi(y)=(1+y)_+e^{-y}.
\]
Let \(0\le b\le.38,\ 0\le a\le1,\ C\ge\gamma/2\ge0,\ C>0\), with the continuous interpretation at zero a. Put
\[
 \sigma^2+ba\sigma=1,\quad \sigma>0,\qquad
 d=\frac{-4Y'(\sigma)}{2\sigma+ba}>0,\qquad
 \lambda=\frac{4(bY(\sigma)-\gamma)}d .
\]
If \(-20\le\lambda\le.75\), then at every \(s\ge0\)
\[
 \boxed{\quad 4(1-Y(s))\ \ge\
 4(1-Y(\sigma))+d\,\frac{s^2+bas-1}{(1+2(s-\sigma)/3)^2} .\quad}         \tag{159.1}
\]
Equality at \(\sigma\) and first derivative there are exact; the inequality is strict at all other positive s.

For **integer nodes** \(a=1/\sqrt j\), take \(\gamma=b,\ C\ge.50,\ C\le C_j\). The extra condition on \(\lambda\) then holds automatically. Indeed \(Y(\sigma)\le1\) by (157.1) and, uniformly in a,
\[
 -Y'(\sigma)\ge .82 C\int_0^\infty\frac{z^2 e^{-z^2-.38z}}{1+z}\,dz
 \ge .82 C\frac{\sqrt\pi}{4}\,\frac{e^{-.38(2/\sqrt\pi)}}{1+2/\sqrt\pi}.
\]
Differentiate the product factor on the positive half, discard the other nonnegative contribution, use \(\log(1+t)\ge t-t^2/2\), and apply Jensen under normalized \(z^2e^{-z^2}\). In particular \(d>.10\) since \(2\sigma+ba=\sqrt{4+b^2a^2}<2.04\). This yields \(-15.2\le\lambda\le0\). For a T131 secant with \(\gamma\ne b\) the stated condition must be checked separately.

### The signed differential comparison

Write \(p=1+s^2,\ t=s^2/p,\ R=b/p+2as/p^2\),
\[
 L y=-a^2(t y')'+[p/s+ab(s^2-1)/p]y'+(1+bR)y.
\]
Then \(L Y=\gamma R\) for \(s>0\). In fact let \(M,N,H_3\) be the unnormalized first three moments of the kernel in z. Scaling gives
\(N+bM=sY'+Y,\ H_3+bN=sM'+2M\). Integrate the z derivatives of \((1+asz)\) and \(z(1+asz)\) times the full kernel as in R157, this time including the weight jump \(\gamma\) at zero in the first integral. The resulting identities are
\[
 M=(\gamma-bY-as^2Y')/p,\qquad Y+(p/s)Y'+aM'-bM=0,
\]
giving the claimed ODE. Smoothness for \(s>0\) follows by rescaling to a fixed half-line at the cutoff, even at \(a=1\).

Set \(g=1+2(s-\sigma)/3,\ f=(s^2+bas-1)/g^2\). The elementary sign verified below is
\[
                   (L f-\lambda R)'<0,\qquad s>0.                    \tag{159.2}
\]
Now \(D=4(Y(\sigma)-Y(s))-df\) has a double zero at \(\sigma\), and
\(LD=4Y(\sigma)-d(Lf-\lambda R)\) is strictly increasing. Also
\[
                  \lim_{s\to\infty}D=\lim_{s\to\infty}LD
                      =4Y(\sigma)-9d/4
\]
by dominated convergence and the elementary rational limits. If \(a>0,\ LD(\sigma)\ge0\), then \(LD>0\) to the right and the limiting D is positive. Yet the double zero forces D to become strictly negative and decreasing to the right by solving for \(D''\) (if \(LD(\sigma)=0\) then \(D'''(\sigma)<0\)); no negative minimum is possible where \(LD>0\). Thus \(LD(\sigma)<0\), and \(D''(\sigma)>0\). Leftwards D stays positive and increases going left, since a positive interior maximum cannot occur where \(LD<0\). Rightwards D starts positive and increasing; \(LD\) must eventually become positive since otherwise D stays increasing with a nonpositive limit. Beyond that change of sign the limit is positive and no nonpositive interior minimum is possible. This proves (159.1); for \(a=0\) the equation is first order with \(LD(\sigma)=0\), so integrating the positive integrating factor in each direction is enough. At zero s use continuity.

### Elementary sign (159.2)

Here is one binomial expansion proof of the rational sign; it uses no estimates of Y and no partition of ranks. Set \(v=1-\sigma\in[0,.18]\), \(x=ab=1/\sigma-\sigma\), and treat \(A=a^2,\ B=b^2,\ K=\lambda a,\ J=\lambda b\) independently in their containing intervals
\([0,1],[0,.1444],[-20,.75],[-7.6,.285]\).
With \(w=s^2+xs-1,\ c_1=2/3,\ T=(2s+x)g-2c_1w\), define
\[
 N=-As[2sTg+s^2p(T'g-3c_1T)]
 +(p^2+sx(s^2-1))p g T+sp^2g^2 w
 +s[(Bp+2xs)wg^2-(Jp+2Ks)g^4].
\]
Then \(Lf-\lambda R=N/(s p^2 g^4)\). The positive factors in clearing the derivative sign leave
\[
 \sigma^2\{N[(p+4s^2)g+4c_1sp]-N'spg\}.
\]
This is polynomial of bidegree at most \((10,7)\) in \(s,v\), affine in the other four parameters together. Expand in the degree-7 Bernstein basis on \(0\le v\le.18\), and in the degree-10 Bernstein basis on \(0\le s\le1\) or the ordinary powers of \(s-1\) on \(s\ge1\). For each increasing s index the following lower bounds hold for all its v coefficients after taking the lower endpoint contribution from each of the four affine terms:
\[
\begin{array}{c|rrrrrrrrrrr}
 s\le1&.14&.29&.50&.77&.98&1.02&.75&.54&3.38&4.31&9.17\\
 s\ge1&9.17&48&115&171&190&108&29&4.79&.81&.32&.073
\end{array}
\]
For exact replication, replace \(s^i v^j\) in entry \((k,l)\) by
\[
 \frac{\binom{k}{i}}{\binom{10}{i}}
 \frac{\binom{l}{j}}{\binom{7}{j}}(.18)^j
\]
in the first row, and replace the first ratio by \(\binom{i}{k}\) in the second. All coefficients being positive proves (159.2).

Combining (159.1) at neighboring integer nodes with Rank R116 gives an entirely algebraic radial price depending on the two nodal values and their first derivatives, where that interpolation applies. The resulting radial price has **not** been integrated at general b; the rational lower barrier, in particular its slope at the node, may be too costly for some gradient tests. This is not an arc or knot exclusion.

## R160. Near-sharp radial comparison using the Gaussian coordinate

This sharpens R159 near the diffuse end. Use its notation and assumptions, but require
\(0\le a\le.1,\ 0\le b\le.065,\ |\lambda|\le b/4\).
Set
\[
 B=\sqrt{1+\sigma^2},\quad C_0=(1+\sigma^2)(1+1/\sigma^2),\quad
 k=3.15a^2+2.6ab+2.55b^2,\quad
 h=\sqrt{1+s^2},\quad w=1-B/h .
\]
Then
\[
 4(1-Y(s))\ge 4(1-Y(\sigma))+d w(C_0-k w).                            \tag{160.1}
\]
Equivalently the final term is \(d(s^2+bas-1)/g(s)\), where
\[
 g(s)=\left(1+\frac{ab}{s+\sigma}\right)\frac{h(h+B)}{C_0-kw}.
\]
At \(a=b=0\) this is exact for every s. At all parameters the node value and derivative are exact.

In particular the assumption on \(\lambda\) holds at \(\gamma=b,\ c=\pi^{-1/2}\le C\le C_j,\ a=1/\sqrt j\). Indeed (157.1) implies \(Y(\sigma)\le1\). By R157's modal estimate \(p_j\le c e^{a^2/4}\le c+.143a^2<.57\). The mass at the mode is at most half: pair points equidistant on either side and use \(\log[(1+t)/(1-t)]\ge2t\) for \(0\le t<1\). Since \(R_j-\sqrt j=bR_j/(R_j+\sqrt j)\le .51b\), this gives \(C_j\le p_j+.3 b^2\). Moreover \(\rho_{j+1}(R_j)\ge p_j e^{-b^2}>.55\) by the density log derivative. Hence \(1-Y(\sigma)\le(.143a^2+.3 b^2)/.55<.005\), and \(d>.10\) from R159 gives the assumption.

### Proof of the sign

Use the R159 ODE criterion on \(f=w(C_0-k w)\). It has \(f(\sigma)=0,\ f'(\sigma)=2\sigma+ba\); \(\lim Lf=\lim f\). The useful identity is that \(p\partial_s/s+1\) acts as \(\partial_h(h\,\cdot)\). Thus the piece at \(a=b=0\) applied to f is \(C_0-k+k B^2/p\). Put \(v=1/h,\ e=\lambda/b\) (take e zero if \(b=0\)), \(T=C_0-k-e,\ U=B(C_0-2k),\ Z=kB^2\). Direct differentiation gives
\[
\begin{split}
 \frac{p^2}{s}(L f-\lambda R)'={}&-2kB^2+a^2 A+b^2 D+ab\,N/\sqrt{1-v^2},\\
 A={}&-Uv(6-35v^2+35v^4)-12Zv^2(2-9v^2+8v^4),\\
 D={}&-2T+3Uv+4Zv^2,\\
 N={}&v[2(4v^2-3)T-Uv(2-19v^2+20v^4)-2Z(3-19v^2+18v^4)] .
\end{split}
\]
Here \(B^2\ge1.9935,\ C_0=4+a^2b^2,\ 0\le k\le.06\), whence
\(3.69\le T\le4.251,\ 5.47\le U\le5.663,\ 0\le Z\le.12\).
In particular \(D\le10.089\). The other two elementary bounds are
\[
               A<12.5,\qquad N<10.3\sqrt{1-v^2}.
\]
For a direct coefficient check, the least lower bounds of the degree-six Bernstein coefficients of \(12.5-A\), rounded down, on the successive intervals with endpoints \(0,.5,.75,1\) are \(10.90,.47,.97\). For the second use the lower polygonal line L through
\[
 (0,1),\quad (.75,.6614),\quad (.85,.52678),\quad (.94,.3411),\quad (1,0)
\]
by concavity of the semicircle. The degree-six Bernstein coefficients of \(10.3 L-N\) on the four intervals are at least \(3.08,.52,.50,3.23\), respectively. To reproduce either table, replace \(v^j\) in index i on \([l,r]\) by
\(\sum_m\binom jm l^{j-m}r^m\binom{6-j}{i-m}/\binom6i\), then take the lower contribution from each affine T,U,Z term. Since \(2B^2(3.15,2.55,2.6)>(12.5,10.089,10.3)\) componentwise, the derivative is strictly negative unless \(a=b=0\). This proves (160.1) by the double-zero argument in R159. The exception follows from the direct Gaussian formula.

This comparison does not pay the gradient or spatial angular terms. It is intended to match the small-a radial test more closely than (159.1), and does not on its own enlarge the R157 pressure threshold.

## R161. A Stein recurrence giving the pressure-node derivative

Use R159, now with \(b\ge0,\ 0<a\le1\), \(Z=Y(\sigma)\), \(\epsilon=a^2,\ u=1/\sigma,\ u-1/u=ab\). Here u is the normalized radius, not a support function. Put \(R=u/a,\ j=a^{-2}\), and let X have \(\chi_{j+1}\) density \(\rho\) and distribution function F (real j allowed). Set \(W=aX,\ m=EW\) and write \(\rho_W\) for its density. Then
\[
 Z=\frac{C-\gamma(F(R)-1/2)}{\rho(R)},\qquad
 \tau(u)=\frac{E[(X-EX)\mathbf1_{X>R}]}{\rho(R)}
        =\frac{E[(W-m)\mathbf1_{W>u}]}{\epsilon\rho_W(u)} .
\]
In fact the weighted integrand at \(\sigma\) is just the two constants times \(\rho(R+z)/\rho(R)\). Thus the first moment M at the node is \(Z(EX-R)+\gamma\tau(u)\). By R159, \(d=4R[M+(bZ-\gamma)/(1+\sigma^2)]\). Substitution gives the exact formula
\[
 d=4u\left[
 Z\frac{m-1}\epsilon+
 b(bZ-\gamma)\frac{u^2}{(1+u)^2(1+u^2)}
 +\frac\gamma a\left(\tau(u)-\frac u{u+1}\right)
 \right].                                                          \tag{161.1}
\]
Indeed \(m-u+(u-1/u)u^2/(1+u^2)=m-1+(u-1)^2/(1+u^2)\).

There is a short uniform recurrence, without gamma approximations. Set
\[
 T_0(v)=\frac v{1+v},\qquad
 T_{i+1}(v)=v\frac{T_i'(v)-T_i'(1)}{v^2-1},\qquad
 P_k=\sum_{i=0}^k\epsilon^i T_i.
\]
All terms are smooth bounded rational functions on \([0,\infty)\), by cancellation at 1. Then
\[
 m=1+\sum_{i=0}^{k-1}\epsilon^{i+1}T_i'(1)+\epsilon^{k+1}E T_k'(W),\qquad
 |\tau(u)-P_k(u)|\le\epsilon^{k+1}\|T_k''\|_\infty\tau(u).
\]
For \(\mathcal D f=\epsilon f'-(v-1/v)f\), we have
\(\mathcal D\tau=-v+m\), and the telescoping formula
\[
 \mathcal D P_k=-v+1+\sum_{i=0}^{k-1}\epsilon^{i+1}T_i'(1)
                                     +\epsilon^{k+1}T_k'(v).
\]
Integrate against \(\rho_W\) on the full half-line, then subtract the identities and integrate above u; boundary terms vanish at both ends. This gives the m formula and
\[
 \tau(u)-P_k(u)=\epsilon^k
     \operatorname{Cov}(T_k'(W),\mathbf1_{W>u})/\rho_W(u).
\]
The two-copy formula for the covariance gives the stated bound, and \(T_0'\) decreasing gives \(0<\tau\le T_0\).

In particular
\[
 T_1=-\frac{v(v+3)}{4(1+v)^3},\quad
 T_2=-\frac{v(v^3+5v^2+3v-25)}{32(1+v)^5},\quad
 T_3=\frac{v(5v^5+35v^4+114v^3+238v^2+289v-105)}{128(1+v)^7}.
\]
The successive derivatives at 1 starting from \(T_0\) are \(1/4,1/32,-5/128\) up to \(T_2\); \(\|T_3'\|_\infty\le5/4,\ \|T_2''\|_\infty\le8\) by bounding numerator coefficients by the corresponding multiples of the binomial denominator coefficients. Since \(u+4u(ab)T_1(u)=4u/(u+1)^2\), (161.1) gives
\[
 \begin{split}
 D_0&=\frac{4u}{(1+u)^2}+\frac{u\epsilon}8-\frac{5u\epsilon^2}{32}
                                          +4u(ab)\epsilon T_2(u),\\
 D_1&=4u\left[\frac{bu^2}{(u+1)^2(1+u^2)}-a T_1(u)-a^3T_2(u)\right],\\
 |d-ZD_0-(bZ-\gamma)D_1|
    &\le4u[(5/4)Z\epsilon^3+8\gamma a^5\tau(u)].
 \end{split}                                                        \tag{161.2}
\]
These estimates include \(a=0\) by passage to the limit, where \(d=Z+b(bZ-\gamma)/2\).

For example if \(a\le.1,\ b\le.065,\ 0\le\gamma/Z\le.070\), one has
\[
 .49(a+b)\le D_1\le.51(a+b),\quad
 1+.121a^2 \le \frac{d-(bZ-\gamma)D_1}Z\le 1+.128a^2 .
\]
Indeed \(1\le u\le1.0033,\ \tau\le.501,\ 0<T_2(u)\le.016\); direct endpoints give the first inequality. In the second, the error in (161.2) divided by Z is below \(.00164a^2\) for positive a; the first term of \(D_0\) is \(1-[(u-1)/(u+1)]^2\ge1-.064a^2b^2\), and the remaining negative and last positive terms have sizes at most \(.00157a^2,\ .00042a^2\), respectively. This derivative estimate accommodates distinct tilts \(\gamma\) and b; it does not assert the knot secant automatically satisfies the numerical hypotheses.
