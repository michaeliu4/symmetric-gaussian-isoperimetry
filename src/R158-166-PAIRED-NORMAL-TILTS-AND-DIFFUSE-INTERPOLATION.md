# Reflections R158. Paired normal tubes have a concave corrected width

This is a one-dimensional variational theorem and its tangent inequality, **not** the missing integrated sign at a rank knot. No differentiability in a chamber parameter, pressure envelope, or choice of focal multiplicity is needed for the concavity.

## 1. Geometric width formula

Let \(b>0\), \(C\ge\gamma/2\ge0\),
\(w_\pm=C\pm\gamma/2,\ W(t)=w_-+\gamma\mathbf1_{t>0}\). Let L be a finite strictly convex \(C^1\) function on \(\mathbb R\), \(L(0)=L'(0)=0\), with \(\lim_{s\to-\infty}L'(s)<0<\lim_{s\to\infty}L'(s)\) (infinite limits allowed). Write \(V=L^*\) for the convex conjugate, \(m=L(-b)>0\), and \(G=V+bt+m\). Thus \(\min G=0,\ G(0)=m,\ G'(0)=b\); the minimum occurs at \(L'(-b)<0\). Set
\[
 Y(L)=\int_\mathbb R W(t)e^{-V(t)-bt}\,dt,\qquad
 \mathcal F(L)=e^{-m}\left(Y(L)-\gamma/b\right).
\]
Then \(\mathcal F\) is **concave in L**, with fixed b and weights. In particular one can interpolate conjugate potentials from two different curvature spectra even if their cutoff endpoints differ. The sign condition is on the two weights themselves, not only on their difference; exchanging the half-axes without also reversing b need not preserve the conclusion if \(w_+<w_-\).

To prove it, for \(z>0\) write \([\ell_z,r_z]=\{G\le z\}\). These are nonempty compact intervals by the dual inequalities at two fixed slopes of opposite sign. Their lengths grow at most linearly in z, so all layer integrals converge. Directly by conjugacy,
\[
 \begin{split}
 R_z:=r_z &=\inf_{\rho>0}\frac{z+L(\rho-b)-m}{\rho},\\
 B_z:=-\ell_z&=\inf_{\rho<0}\frac{z+L(\rho-b)-m}{-\rho},\\
 P_z&=\inf_{\rho\ge b}\frac{z+L(\rho-b)-m}{\rho}.
 \end{split}
\]
These three quantities are concave in L, as infima of affine functions. The positive half-width is
\[
 \big|\{G\le z\}\cap(0,\infty)\big|=(r_z)_+
        =P_z+(m-z)_+/b .
\]
Indeed, when \(z<m\), the constrained infimum is exactly \((z-m)/b\) by \(L\ge0\) and evaluation at b. When \(z\ge m\) slopes in \((0,b)\) cannot improve the value at b. The negative half-width is \(R_z+B_z-P_z-(m-z)_+/b\). Hence layer-cake and \(\int_0^\infty e^{-z}(m-z)_+\,dz=m-1+e^{-m}\) give exactly
\[
 \boxed{\quad \mathcal F(L)=
 w_-\int_0^\infty e^{-z}(R_z+B_z)\,dz+
 \gamma\int_0^\infty e^{-z} P_z\,dz+\gamma(m-1)/b .\quad}           \tag{158.1}
\]
All three terms are concave or affine. This proof works directly with the two half-widths; subtracting only a linear term from the *unnormalized* tube integral would not give this formula.

## 2. Normal application and exact tangent

For any finite nonnegative spectrum \(\kappa\) put
\[
 V_A(t)=t^2/2+\sum_i[t\kappa_i-\log(1+t\kappa_i)],\qquad L_A=V_A^* ,
\]
taking value \(+\infty\) if some \(1+t\kappa_i\le0\). The same convention permits positive real multiplicities on distinct curvatures. These are the normal potentials, since \(e^{-V_A}=e^{-t^2/2}\prod_i\psi(t\kappa_i)\) with \(\psi(y)=(1+y)_+e^{-y}\). In particular \(V_A''\ge1\), \(V_A'\) increases from \(-\infty\) to \(+\infty\) on the positive-density domain, and \(L_A\) satisfies §1, with
\[
 0\le L_A(s)\le s^2/2,\qquad
 m_A\in(0,b^2/2],\qquad
 L_A'(s)=t,\qquad s=t\left(1+\sum_i\frac{\kappa_i^2}{1+t\kappa_i}\right).
\]
There is no need to integrate an ODE to compute the scalar conjugate: at that unique t,
\[
 L_A(s)=t^2/2+\sum_i\{\log(1+t\kappa_i)-t\kappa_i/(1+t\kappa_i)\}.
\]

For a reference spectrum 0 (the subscript labels a reference, not necessarily zero curvature) assume \(\int_{\mathbb R}(1+|V_0'|^2)e^{-V_0-bt}dt<\infty\), integrating only on its positive-density domain. This holds, in particular, for a round node with multiplicity \(j>1\) at its single positive curvature; its left-end density vanishes to order j. Put \(D=L_A-L_0,\ d_*=D(-b)=m_A-m_0\). Then
\[
 \boxed{\quad
 Y_A-\gamma/b\ \le\
 e^{d_*}\left[
       (1-d_*)(Y_0-\gamma/b)
       +\int W(t)e^{-V_0(t)-bt}D(V_0'(t))\,dt
        \right].\quad}                                                \tag{158.2}
\]
There is no multiplicity requirement on A itself. For \(w_->0\), equality requires \(L_A=L_0\).

Indeed test each dual infimum in (158.1) at its optimizing slope for the reference. For the right and left endpoints these are \(\rho=G_0'(t)=V_0'(t)+b\) with \(G_0(t)=z\) on the two sides of its minimum. The respective affine increments are \((D(\rho-b)-d_*)/|\rho|\). Integrating both, \(dz=|\rho|\,|dt|\) cancels the denominator exactly. For \(P_z\), use the right slope when \(z>m_0\) (the part \(t>0\)), and \(\rho=b\) for \(z<m_0\). The latter contributes \(-d_*(1-e^{-m_0})/b\), offset by the affine \(d_*/b\) term in (158.1), both with weight \(\gamma\). Multiplication by \(e^{m_A}\) gives (158.2). Thus no integration by parts through a simple cutoff is implicit.

For strictness, equality when \(w_->0\) requires both unrestricted reference slopes to minimize for A at almost every level. Differentiating the slope quotient there gives
\[
               (s+b)D'(s)=D(s)-D(-b)
\]
throughout each side of \(-b\), by continuity and the change of variables. Therefore D is affine on each side, hence affine everywhere by \(C^1\). Its value and derivative at 0 vanish. For finite spectra this enforces identical positive eigenvalues with multiplicities by differentiating \(V_A=V_0\) and comparing the poles of the rational functions.

## 3. Pressure node consequences and exact remaining sign

In the Gaussian notation \(H=u-b\), let \(m_{\rm vol}\) and \(\mathcal P\) be the actual mass and perimeter (not the conjugate-value m above). Then \(E Y_A\ge[C-\gamma(m_{\rm vol}-1/2)]/\mathcal P\) by the exterior tube and inward nearest-foot inequality. At the pressure node \(x=1/R,\ q_0=1-bx,\ j=q_0/x^2\), take \(V_0=t^2/2+j[xt-\log(1+xt)]\) on \(t>-1/x\). For a discrete minimum of the prices \(C_j\) of R157 use \(\gamma=b\) and \(C=C_j\), so \(Y_0=\gamma/b=1\). If \(j>1\), (158.2) reduces to
\[
 Y_A-1\le e^{m_A-m_0}\int W(t)e^{-V_0(t)-bt}
      [L_A(V_0'(t))-L_0(V_0'(t))]\,dt .                               \tag{158.3}
\]
A nonpositive expectation of the right hand side suffices for roundness at an actual minimizer satisfying \(\mathcal P+b(m_{\rm vol}-1/2)\le C\), by (158.2) strictness and compact convexity. At the T131/T133 two-node secant one instead has \(Y_0=1\) with a potentially different \(\gamma\) and may test either node in (158.2). The sign of this expectation at a general chamber remains unproved. Neither replacing \(e^{m_A-m_0}\) by 1 nor assuming \(Y_0=\gamma/b\) for arbitrary secants is justified.

An exact further reduction is available for upper bounding the varying conjugate in the tangent. Put \(q=\sum\kappa_i^2>0,\ z=\sum\kappa_i^3/q\) and let \(V_{q,z}\) have curvature z with multiplicity \(q/z^2\). Then \(V_A\ge V_{q,z}\), hence \(L_A\le L_{q,z}\), by applying Jensen to \(\log\psi(t\kappa)/\kappa^2\) under weights \(\kappa_i^2/q\) on the common positive domain (the left domain for A extends no farther than that for z). Its optimizer in s is the root with \(1+zt>0\) of \(zt^2+(1+q-sz)t-s=0\). More sharply at \(t_A=L_A'(s)\),
\[
 L_{q,z}(s)-L_A(s)\ \ge\
 \sum_i\kappa_i^2(\kappa_i-z)^2\,t_A^4
  \int_0^1\frac{r^3\,dr}{(1+t_A rz)^2(1+t_A r\kappa_i)} .
\]
This follows by testing \(L_{q,z}\) at \(t_A\) and using the exact reciprocal tangent remainder as in (157.2). It is nonnegative on both sides, with no mismatched-support convention needed.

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

## R162. A diffuse angular rebate of .716 (real-rank comparison)

For a finite nonnegative list \(\alpha_i\) with \(\sum_i\alpha_i^2=1\), put
\[
 x=\sum_i\alpha_i^3,\quad V=\sum_i\alpha_i^4-x^2,\quad
 Y_\alpha=\int(C+\tfrac\gamma2\operatorname{sgn}t)e^{-bt-t^2/2}
                            \prod_i\psi(s\alpha_it)\,dt.
\]
Use R159's equal spectrum kernel \(Y_x=Y(s)\) at \(a=x\) (usually noninteger inverse square); its node is \(S>0,\ S^2+bxS=1\). Then
\[
 \boxed{\quad 4(Y_x-Y_\alpha)\ \ge\ .716 V,\quad
 x\le.1,\ S-.02\le s\le1.02,\ 0\le b\le.065,\ 0\le\gamma\le1.06 b,\ C\ge.56.\quad}     \tag{162.1}
\]
This is a local angular gain, not an integrated isoperimetric result. Passing to a discrete linear chord must still pay its interpolation error.

### 1. Pairing the two half-lines

Assume \(V>0\), the other case being equality. Under weights \(\alpha_i^2\), the mean of \(\alpha_i\) is x. Write r for its mean under the new weights \(\alpha_i^2(\alpha_i-x)^2/V\). Thus
\[
 0<r\le x^{1/3}<.465,\qquad V\le xr
\]
by Cauchy applied to \(V=\sum\alpha_i^2\alpha_i(\alpha_i-x)\).
Use \(z=s|t|\) and compare the two integrands only for \(0<z\le3.6\); elsewhere the gain has the right sign by log-Jensen. Indeed the equal kernel exceeds the product because
\(\log\psi(\pm z a)/a^2=-z^2\int_0^1 v(1\pm zav)^{-1}dv\)
on the positive domain. When the product is positive the exact difference of those logarithms is
\[
 V z^4\int_0^1\frac{v^3}{(1\pm zxv)^2}
              E_{\rm new}\frac1{1\pm z\alpha_i v}\,dv.
\]
Applying Jensen first in the new weights and then under \(4v^3dv\) (the reciprocal product is log-convex) bounds this below by \(\ell/B_\pm\), with
\[
 p=.8xz,\quad y=.8rz,\quad
 B_\pm=(1\pm p)^2(1\pm y)_+,\qquad \ell=Vz^4/4 .
\]
Use the value \(+\infty\) for \(\ell/0\). These lower estimates remain valid with infinite left side when some actual factor vanishes. Consequently the gain divided by the equal integrand is at least
\[
 \frac{\ell}{B_\pm+\omega\ell},\qquad \omega=1-.4\mathbf1_{z\le2}.
\]
For \(\omega=1\) use \(e^u\ge1+u\). Below 2, \(\ell/B_\pm\le .186/[(.84)^2(1-.8\cdot .465\cdot2)]<1.04\); use \(u/(1-e^{-u})\le1+u/2+u^2/12\), immediate from the hyperbolic series.

Set
\[
 h=\frac\gamma{2C},\quad \xi=-\tfrac12\log(1-h^2),\quad
 \eta=\operatorname{arctanh}(h)/b,\quad
 D=\frac{-\log(1-x^2z^2)-x^2z^2}{2x^2},\quad
 T=\frac{\operatorname{arctanh}(xz)-xz}{x^2}+b(\eta-z/s).
\]
Take \(\eta=0\) when \(b=0\). The two equal integrands are \(C e^{-z^2/\tau}e^{-D-\xi\pm T}\), with \(\tau=2/(1+s^{-2})\). For expectation under the probability density proportional to \(z^4 e^{-z^2/\tau}\) on the positive half-line, the result so far yields
\[
 \frac{4(Y_x-Y_\alpha)}V\ \ge\
 \frac{C\Gamma(5/2)\tau^{5/2}}s\,E[\mathbf1_{z\le3.6}\mathcal H],\qquad
 \mathcal H=\frac12\sum_\pm\frac{e^{-D-\xi\pm T}}{B_\pm+\omega\ell}.     \tag{162.2}
\]

### 2. The entropy dual

Let \(k=1.37,\ l=kxz,\ A=xz^3/6,\ v=(D+\xi)/2\). Thus \(l<1,\ 0\le A<.78\). First take the elementary square lower test
\[
 \mathcal H\ \ge\ \sum_\pm (1\mp l)e^{-v\pm T/2}
               -\tfrac12\sum_\pm(1\mp l)^2(B_\pm+\omega\ell).
\]
For the exponentials test respectively the slopes \(1\pm A\): \(e^q\ge1+(1+a)q-\phi(a)\), where \(\phi(a)=(1+a)\log(1+a)-a\). Thus their weighted sum is at least
\[
 2-2v+(A-l)T+2lAv-A^2-\tfrac14 A^4-\tfrac12 l A^3.
\]
Indeed \(\phi(A)+\phi(-A)\le A^2+A^4/4\) and \(\phi(-A)-\phi(A)\le A^3/2\); use the first two terms past the leading quadratic for the even series or the first two terms for the odd series and bound the remaining tail geometrically at .78.

We have \(\xi\le.46b^2,\ 0\le\eta\le.95\), and by series
\[
 x^2z^4/4\le D\le x^2z^4/4+.20 x^4z^6,\qquad
 .2x^3z^5\le T-2A-b(\eta-z/s)\le.23 x^3z^5.
\]
Here \(1/[6(1-.36^2)]<.20,\ 1/[5(1-.36^2)]<.23\).
To replace \((1-y)_+\) by \(1-y\) in the square cost subtract at most \(5xr(z-2.68)_+\). To see it, \((y-1)_+/(xr)\le .8(z-2.68)_+/.46^3\): for \(r\ge.46\) use \(x\ge r^3\) and \(1/(.8r)>2.68\); for \(r<.46\) use that \((.8rz-1)_+/r^4\) is increasing there. Also \((1+l)^2(1-p)^2\le1.17\) by the quadratic maximum.

Expanding the square cost and using \(\ell\le xrz^4/4\) now gives
\[
 \mathcal H\ge1-.46 b^2+xb L_1+x^2 L_2+x^4 L_4+xr Q,
\]
where
\[
\begin{split}
 L_1={}&(z^3/6-kz)(\eta-z/s),\\
 L_2={}&(3.2k-.64-k^2)z^2-(.25+k/3)z^4+z^6/36,\\
 L_4={}&-.64 k^2z^4-(.20+.23k)z^6+
 (1/30+k/24)z^8-k z^{10}/432-z^{12}/5184,\\
 Q={}&(1.6k-1.28)z^2+[(1.024 k-1.28 k^2)/100-.25]z^4
           -k^2 z^6/400+.1z^4\mathbf1_{z\le2}-5(z-2.68)_+ .
\end{split}
\]
In Q the two negative coefficients involving \(x^2\) were evaluated at \(x^2=.01\); the additional positive \(z^6\mathbf1_{z\le2}\) term was discarded.

### 3. Gaussian moments

Write \([P]=E[P\mathbf1_{z\le3.6}]\). For \(.97675\le s\le1.02,\ .976\le\tau\le1.02\), the following elementary lower bounds suffice:
\[
\begin{array}{c|rrrrr}
 & [1]&[L_1]&[L_2]&[L_4]&[Q]\\
 s\le .982&.99988&.70&-.36&-17.55&0\\
 s\ge .982&.99988&0&-.53&-19&0 .
\end{array}
\]
Here are details to reproduce the arithmetic. Full moments \(M_i=\tau^{i/2}\Gamma((5+i)/2)/\Gamma(5/2)\) suffice, subtracting tails only on positive terms. Upper tail moments at 3.6 for indices \(0,1,2,3,6,8\) are bounded by
\(.00012,.00044,.00165,.0062,.333,4.8\).
Use \(\tau=1.02\) and \(I_m(y)=\int_y^\infty w^m e^{-w^2}dw\) at \(y=3.6/\sqrt\tau\), with \(I_0\le e^{-y^2}/(2y)\), \(2I_1=e^{-y^2}\), \(2I_m=y^{m-1}e^{-y^2}+(m-1)I_{m-2}\). For L1 the averaged coefficient of \(\eta\) is negative, and that of \(1/s\) positive. Use \(\eta=.95\) and \(1/s\ge1\) or .98 respectively. The resulting full-moment bound is increasing on the indicated \(\tau\) range; the full-moment expressions for L2 and L4 are decreasing (differentiate the polynomials in \(\sqrt\tau\) or \(\tau\)). Use \(\tau\le.982\) for the first row. In Q the first three terms have full average at least \(-.238\) by the same monotone evaluation. The fourth truncated moment below 2 is \(>3.74\) by \(.976^2[8.75-2I_8(2/\sqrt{1.02})/\Gamma(5/2)]\). Finally \(E(z-2.68)_+<.0041\): the tail probability there is \(<.0152\) by the same recurrence and the log density has derivative at most \(-2\cdot 2.68/1.02+4/2.68\) thereafter. These estimates imply the table. All exponential roundings can for instance use the first 61 Taylor terms for \(e^{-r}\) for \(0\le r\le13\), with the next term as error.

The prefactor in (162.2) increases with s in this interval; take \(C=.56\). For \(s\ge.982\) it is \(>.7241\), giving \(>.717\) after the table. Otherwise \(xb\ge2(.98-s)\) since \(S\ge1-bx/2\). Thus the first-row lower multiplier is
\(.99988-.46(.065)^2-.36(.1)^2-17.55(.1)^4+1.4(.98-s)\).
Its product with the prefactor is increasing on \([.97675,.982]\) by differentiation (the logarithmic derivative of the prefactor is \((4-s^2)/(s(1+s^2))\)). At .97675 the prefactor exceeds .71812; the product exceeds .716, proving (162.1).

## R163. The discrete junction preserves .710V

In R162 assume in addition \(C\le.57\). Write \(\operatorname{lin}_x\) for interpolation in a at \(x\) between \(a=j^{-1/2},(j+1)^{-1/2}\), \(j=\lfloor x^{-2}\rfloor\) (only the one node if equal). Then
\[
 \boxed{\quad 4\left(\operatorname{lin}_x Y_a(s)-Y_\alpha\right)
                       \ge .710 V .\quad}                            \tag{163.1}
\]
In particular the noninteger isolation of R162 does not sacrifice the geometric angular rebate needed at neighboring integer knots. Neither (163.1) nor R162 bounds the separate spatial-gradient costs.

### 1. Uniform second derivative

We prove \(\partial_a^2 Y_a(s)\ge-.27\) for \(0<a\le.1\) and the parameters here. Put \(z=s|t|,\ y=ast=\pm az\). In the positive domain \(y>-1\) write
\[
 J_m(y)=\int_0^1 (v/(1+yv))^m\,dv,\qquad
 F=\log\psi(y)/a^2 .
\]
The second derivative of the product kernel \(e^F\) is
\(e^F z^4(z^2J_2^2-2J_3)\). Differentiation under the integral is legitimate locally in positive a, since cutoffs vanish to order at least 100, smooth factors have Gaussian decay, and the formula for the first two derivatives has at worst the displayed rational powers at the moving cutoff (one may enlarge the a interval slightly). For \(z\ge3\) this second derivative is nonnegative. Indeed substitute \(w=v(1+y)/(1+yv)\) to get
\[
 J_m=(1+y)^{1-m}\int_0^1\frac{w^m\,dw}{[1+y(1-w)]^2}.
\]
If \(y<0\), the bracket is between w and 1, so \(2J_3/J_2^2\le9\). If \(y\ge0\), then \(J_3\le 1/[4(1+y)^2]\) and \(J_2\ge 1/[3(1+y)^2]\) by its original definition. Hence \(2J_3/J_2^2\le4.5(1+.1z)^2\le z^2\).

For \(z\le3,\ |y|\le.3\), let \(K=1-.4y+y^2/3\). The same substitution gives
\[
 4J_3\le K/(1+y)^2,\qquad J_2\ge1/[3(1+.75y)^2].
\]
In the first bound expand \((1+u)^{-2}\le1-2u+5u^2\) for \(|u|\le.3\) and average with \(4w^3dw\); in the second apply Jensen under \(3v^2dv\). Since
\((1+y)^2/[9K(1+.75y)^4]\) is decreasing on \([-.3,.3]\) (differentiate its logarithm), its value is at least .11 on the negative half and .09 on the positive half. Therefore
\[
 [2J_3-z^2J_2^2]_+\le\frac K{(1+y)^2}(.5-c_\pm z^2)_+,\qquad
 c_+=.09,\quad c_-=.11 .
\]
The reciprocal integral for F implies \(F\le-z^2/2+yz^2/3\) by its tangent in y. On the indicated positive part for \(y\ge0\), \(e^{yz^2/3-bt}K/(1+y)^2\le1\), since its log is at most \(y(z^2/3-.3-2+y)\). For \(y<0\), \(z\le\sqrt{.5/.11}<2.14\). The log is at most
\[
 .067z+(-y)(2.4-z^2/3)+1.65y^2
 \ \le\ .307z+.0165z^2-z^3/30<.418 .
\]
Here \(-2\log(1+y)\le -2y+y^2/(1+y)\); the last cubic is maximized between 1.92 and 1.93. Thus this second multiplier is at most 1.52.

Combining with the original Gaussian weight, the negative contribution to the derivative is bounded by \(1.52 D(.11)+1.062D(.09)<.27\), where
\[
 D(c)=\frac{.57}{.976}\int_0^{\sqrt{.5/c}}
 z^4 e^{-z^2/1.02}(.5-c z^2)\,dz .
\]
Indeed \(D(.11)<.0963,\ D(.09)<.1129\) by the degree-24 upper Taylor sum for \(e^{-r}\) (term k integrates to \((-.5/(1.02c))^k(.5/c)^{5/2}/[k!(5+2k)(7+2k)]\) before the prefactor).

### 2. Chord

Rank R136 gives
\[
 (v_j-x)(x-v_{j+1})\le1.04 x^2 V,\qquad v_j=j^{-1/2}.
\]
Only \(j\ge100\) is used. For clarity, the proof there minimizes \(\sum_i\alpha_i^4\) at fixed x on its positive face. For non-nodal x the constraints are regular, so positive values solve a quadratic by multipliers. The smaller root is simple in the list by a negative tangent second variation splitting two occurrences; the list is proportional to \(1,\ldots,1,t\) with \(0<t<1\), and monotonicity of x in t gives exactly j ones. At this minimum \(V=jt^2(1-t)^2/(j+t^2)^3\). Rationalizing the two factors on the left as in Rank R136 gives a ratio to \(x^2V\) of at most
\[
 \frac{((2t+1)j+t^4+2t^3)((3-2t)j^2+3jt^2+(1-j)t^4)}
      {4j(j+t^3)^2}
 \le (2+3/j)^2/4<1.04
\]
by the arithmetic-geometric mean inequality.

By §1 the chord of \(Y_a\) at x is at least \(Y_x-.135(v_j-x)(x-v_{j+1})\). By R162 the final gain coefficient in (163.1) is at least \(.716-.54\cdot1.04\cdot.01>.710\), as asserted.

## R164. An equal-height diffuse junction with the exact first radial contact

Use the R163 hypotheses, require \(.94b\le\gamma\le1.06b\), and suppose **both** adjacent nodes have height \(Z_i=Y_i(\sigma_i)=1\) in R161. Only assume this where it has actually been shown. Write \(a=j^{-1/2},\ \ell=(j+1)^{-1/2}\), \(\delta_z=s^2+bsz-1\), \(H_z=d_z/g_z(s)\) with R160's g at z, and \(\overline H=\operatorname{lin}_x H_z\). Then
\[
 \boxed{\quad 4(1-Y_\alpha)\ \ge\ \delta_x\overline H+.710 V .\quad}      \tag{164.1}
\]
In particular this keeps both the discrete values of the sharp first derivative and a nonvanishing variance price. It does not pay the spatial terms involving derivatives of the calibration itself.

Here are details for the divided difference. For \(0\le z\le a\) let u, \(D_0,D_1\) denote the R161 functions at z, and put
\[
 D_*(z)=D_0(z)+(b-\gamma)D_1(z)+
        4u[-(21/2048)z^6+\gamma z^5 T_3(u)] .
\]
The recurrence at \(k=4\) for the mean and \(k=3\) for the Stein kernel gives, **at the two nodes only**,
\[
 |d_z-D_*(z)|\le4u[(5/2)z^8+16\gamma z^7\tau(u)].
\]
Indeed \(T_3'(1)=-21/2048,\ \|T_3''\|_\infty\le16,\ \|T_4'\|_\infty\le5/2\) by binomial comparison; in increasing powers the numerator coefficients of \(T_4'\) with denominator \(2048(1+u)^{10}\) are
\(1659,-48946,104672,40498,6010,-750,-768,-210,-21\).
Since \(a-\ell\ge .495a^3\), the sum of these two errors divided by the spacing is bounded by
\(41a^5+131\gamma a^4\le .0041a+.014b\).
For \(0\le z\le a\),
\[
 |D_0'(z)-z/4|\le .014z,\qquad |D_1'(z)|\le .53,\qquad
 |(D_*-D_0-(b-\gamma)D_1)'(z)|\le .002 z .
\]
To check these, use \(1\le u\le1.0033,\ 0\le u'\le .502b,\ u-1\le .502bz\), and on this interval \(|T_1|\le .125,\ |T_1'|\le.033,\ |T_2|\le.016,\ |T_2'|\le .05,\ |T_3|\le .05,\ |T_3'|\le1.25\). For example the successive contributions to the first error divided by z are at most \(.00054,.00125,.0063,.0013\); in the last error the \(z^6\) term contributes at most \(.000026 z\). Consequently
\[
 .22a-.05b\ \le\ (d_a-d_\ell)/(a-\ell)\ \le\ .28a+.05b.             \tag{164.2}
\]
Also \(.999<d_i<1.002\) by R161, so \(|4(b-\gamma)/d_i|\le b/4\) and R160 applies at both nodes. No values of the pressure-node heights at intermediate z were needed.

For \(G_z=1/g_z(s)\), write
\[
 \partial_z\log G_z=
 \frac{2zb^2-k'w-kw'}{4+z^2b^2-kw}-\frac{B'}{h+B}
          -\frac{b(s+\sigma-z\sigma')}{(s+\sigma)(s+\sigma+zb)} .
\]
On the stated central interval, \(h\in[1.397,1.429],\
 B\in[1.411,1.415],\ |w|\le.013,\ 0\le w'\le.254 b,\
 .351b\le -B'\le .354b\). These give
\[
 .97\le G_z\le1.03,\qquad
 -.022z-.41b\le\partial_z\log G_z\le .024z+.13b .
\]
Thus (164.2) gives
\[
 \frac{H_a-H_\ell}{a-\ell}\ge .18a-.49b .
\]
Finally the interpolation identity is
\[
 \operatorname{lin}_x(\delta_z H_z)
   =\delta_x\overline H+bs(a-x)(x-\ell)\frac{H_a-H_\ell}{a-\ell}.
\]
The negative cost is at most \(.49b^2s\cdot1.04x^2 V<.000023V\) by R136, absorbed by R163's unrounded gain \(.716-.54\cdot1.04\cdot.01\). This proves (164.1), with no sign assumption on \(s-S\).

## R165. The tilt and height gates are automatic at diffuse knots, for every local diffuse bin

At a T131/T133 knot of ranks k and \(k+1\), let
\(a_*=1/\sqrt{k-1}\le.10,\ 0<b\le.065\).
The T131 bracketing \(m_-\le w\le m_+\), \(w\ge1/2\), is assumed, where \(m_-,m_+\) are the two masses at common pressure b. Then
\[
 .97b\le\gamma\le1.03b,\qquad .5618\le C\le.567,\qquad
 .99\le Z_i\le1,\quad .985\le d_i\le1.003,\quad
 |4(bZ_i-\gamma)/d_i|\le b/4                                          \tag{165.1}
\]
at **every** integer local node of angle \(a_i\le.1\), not necessarily one of the two fixed by the secant. In particular R160 applies to all these nodes.

To prove this, the secant tilt \(\gamma=(P_--P_+)/(m_+-m_-)\) is the average of the positive pressures on the two arcs over \([m_-,w]\) and \([w,m_+]\), respectively, since the arcs meet at w. Every pressure between the endpoints of these two subarcs differs from b by at most \(2(m_+-m_-)/.55\). Here are the estimates justifying this bound and its relative size.

Write \(\zeta=1/R\) for the T131 pressure curvature at real angle a, with \(\zeta=a/(1/\sigma)\); \(0<\partial_a\zeta\le1\). In the T131 notation write \(Y^{\rm tot}=1/P,\ D=(1-m)/P\). By its §§B–C, throughout \(0<a\le.1\),
\[
 1.77<Y^{\rm tot}<1.78,\quad
 |\partial_\zeta Y^{\rm tot}|<.032,\quad D<1.254,\quad
 0<D_\zeta\le\int_0^\infty e^{-t^2/2}(bt^2/2+t^3/3)dt<.71.
\]
Indeed \(Y^{\rm tot}/\sqrt\pi=e^{J+L}\), \(-.01/12\le J\le0,\ 0\le L\le b^2/(4(1-b\zeta))\), and
\(|J'+L'|\le\zeta(2-b\zeta)/(12(1-b\zeta)^2)+b^3/[12(1-b\zeta)]\)
in the curvature variable. Hence \(|\partial_a m|<.42\), and \(m_+-m_-\le.21 a_*^3\). Starting from either pressure radius R the density is \(>1/1.78\), with log derivative \(-b\) and second log derivative of magnitude \(<2.1\) on the interval of radius .001 about R, by \(R\ge10\). Thus the desired masses are within that interval with density \(>.55\), and indeed the second log derivative has magnitude at most 2 when the radius is at least the mode: the larger mass endpoint lies above the median, and the smaller has radius above its own mode. In detail the first arc increases its radius from the pressure radius, and the second decreases only to a mass at least \(1/2\), which lies above the mode by the pairing below. The pressure derivative in mass has magnitude at most \(2/.55\), as claimed.

At angle \(a'=1/\sqrt k\), the mode \(r=1/a'\) of that second density has height p. Pair points equally spaced to either side up to distance 2. The log ratio divided by 2 is at least \(a't^3/3\), and the geometric mean is at least \(p e^{-t^2-1/24}\), by \(\log(1-z)\ge-z-z^2/[2(1-z)]\). At all greater distances the right density is no smaller. Thus
\[
 \tfrac12-F(r)\ge p a'e^{-1/24}(1-5e^{-4})/6>.145p a'.
\]
The median exceeds \(r+.145a'\), so the second pressure radius also exceeds this. Evaluating pressure \(R-r^2/R\) at that lower radius gives \(b>.28a_*\). Thus the relative width bound is \(.42a_*^3/(.55b)<.028\), proving the tilt estimate without any asymptotic rank theorem.

At every diffuse node p lies in \([\pi^{-1/2},\pi^{-1/2}e^{.01/12}]\) by T131 at b zero. Its pressure radius differs from the mode by at most \(.51b\), so \(m_i-.5\le .565\cdot.51b,\ \rho_i(R_i)\ge p_i e^{-b^2}>.5618\). Use \(C=P_++\gamma(m_+-.5)\) and \(m_+\ge.5\) to get the displayed bounds for C. Then \(Z_i=(C-\gamma(m_i-.5))/P_i\ge.99\), and \(Z_i\le1\) by T131's discrete secant theorem. Finally R161 with \(\gamma/Z_i\le.070\) proves the bounds on \(d_i\) and the last inequality. This also covers all common-tilt \(C,\gamma\) satisfying the first two estimates with \(Z_i\le1\), without using the secant construction again.

## R166. A global radial junction at arbitrary diffuse angles

In R165 let x be **any** local angle in \((0,.10]\), with spectrum as in R162. With \(\overline{\,\cdot\,}=\operatorname{lin}_x\) at x's own two nodes (not necessarily the secant nodes), define
\[
 H_i=d_i/g_i(s),\quad \widetilde H=\overline H+.001 b^2 s\,\theta(s),
 \qquad \delta_x=s^2+bsx-1 ,
\]
where \(\theta=1\) on \([0,.4]\), \(0\) on \([.6,\infty)\), affine in between. Use the scaling of Variations V97:
\[
 B_*(s)=
 \begin{cases}
 [2/(1+s^2)]^{5/2},& s\le1,\\
 s^{-5}\exp[1.14(1-s^{-2})],&1<s\le2,\\
 0,&s>2.
 \end{cases}
\]
Then for all \(s>0\)
\[
 \boxed{\quad
 4(1-Y_\alpha)\ \ge\
 4\overline{(1-Z)}+\delta_x \widetilde H+
 \begin{cases}.720 B_*(s)s^4 V,&s\le2,\\ .65 V/s,&s>2.\end{cases}
 \quad}                                                               \tag{166.1}
\]
Thus the pressure-node residual is still retained, and the angular coefficient is independent of the radial distortion. This reduction still needs a compatible spatial comparison.

**Divided differences without equal heights.** For intermediate angle z between the two nodes \(\ell,a\) write \(Z(z)=(C-\gamma/2)Y^{\rm tot}+\gamma D\). In R165's notation, \(.99\le Z(z)\le1.02\) by the mode bound and by \(Y^{\rm tot}\le1.78,\ D\le1.254\) (in the upper bound use \(Y^{\rm tot}\ge1.77\) in the negative term). More precisely, the crude upper bound from these last two constants is \(<1.035\); to see \(1.02\) use \(|Z'|\le .172z+.734b\) below, the nodal upper bound 1, and \(a-\ell\le.0005\). The bounds
\[
 -.172z\le Z'(z)\le .172 z+.734b
\]
follow from \(-.301z\le\partial_\zeta Y^{\rm tot}\le .00064b\), \(0\le D_\zeta\le.71\), \(0\le\zeta'\le1\) as in R165. In (164.2)'s argument use instead
\[
 D_*(z)=Z(z)\left[D_0+bD_1-4u(21/2048)z^6\right]
              -\gamma[D_1-4uz^5T_3(u)].
\]
The bracket multiplying \(Z(z)\) is positive and at most 1.009. Its term on differentiating \(Z(z)\) is therefore bounded below by \(-.174z\); the remaining terms in \(D_*'\) give at least
\(.99\cdot.236z-.04b\cdot.53-.003 z\) by R164. The errors **at the two integer nodes** are no larger than before since \(Z_i\le1\). Hence
\[
              \frac{d_a-d_\ell}{a-\ell}\ge .04a-.04b .               \tag{166.2}
\]
Again the intermediate \(Z(z)\) themselves need not be \(\le1\).

Let \(G_z=1/g_z(s)\) as in R164. For all s the formula there gives
\[
 (1+s^2)G_z\le4.061,\qquad
 \partial_z\log G_z\ge-1.61a-1.71 b .
\]
Indeed \(|w|\le1,\ 0\le w'\le.354b,\ k\le.06,\ s+\sigma\ge.9967\); discard the favorable \(-B'/(h+B)\). For \(s\le.4\), use \(w<0,\ G_z\le1.69\) to get simply \(\partial_z\log G_z\ge-1.02 b\). Thus
\[
 \frac{H_a-H_\ell}{a-\ell}\ge
 \begin{cases}
 -1.85 b,&s\le.4,\\
 -7.5(a+b)/(1+s^2),&s\ge.4 .
 \end{cases}
\]
Use R164's interpolation identity and R136. In the first range, the debit is at most \(1.85 b^2s\cdot1.04x^2V<.00071 b^2s\) by \(V\le x^{4/3}-x^2\le.0365\). Since \(\delta_x\le-.837\), the displayed adjustment of H covers this, and for \(s\in[.4,.6]\) that adjustment is still favorable. In the second range the debit is at most \(.00084sV/(1+s^2)\).

**Scaling the angular surplus.** Use V97 §§1,3. For \(s\le2\), the lower bound of (97.1) actually gives \(.7369 B_*(s)s^4V\) since \(.56\Gamma(5/2)\cdot .990>.7369\). The chord price in the same units is at most \(.011336\) for \(s\le1\), and at most \(.011336\cdot 1.38\) for \(1\le s\le2\). For \(.4\le s\le1\) the other debit divided by \(B_*(s)s^4 V\) is at most
\(.00084(1+s^2)^{3/2}/(2^{5/2}s^3)<.003\), maximized at .4. Above 1 it is at most .00084 up to s equal to 2. This leaves .720 as asserted.

For \(s>2\), freeze V97's brackets at \(\tau=1\), hence retaining at least their full lower integrand by the larger Gaussian variance. In the frozen first moment estimate \([P_+]_1\), replace \([L_1]_1\ge-.27\) by \([L_1]_1\ge-1.96\), valid down to \(u=1/s=0\). Thus \([P_+]_1\ge.978\), and the gain is at least \(.56\Gamma(5/2)\cdot.978\,V/s\). By V97 §3 the chord loses at most \(.011336\cdot2^{5/2}V/s\), and the other debit is \(<.00084V/s\). This gives the last assertion.
