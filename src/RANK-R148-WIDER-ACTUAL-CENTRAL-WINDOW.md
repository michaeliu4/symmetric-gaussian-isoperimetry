# R148. An actual central window via the favorable signed tilt

This combines different halves of R146 and R147. The use of B058 maximizing knots is removed. Let \(\delta_0=10^{-19},\ N_0=10^{38}\). Subject to the G133 attainment, ordering, width and pressure inputs, G133's three conclusions hold with these replacements. More explicitly, using larger masses and taking complements for smaller ones:

1. For \(0<\delta\le\delta_0\), \(I_\infty(1/2+\delta)=\min_{n\ge1}j_n(1/2+\delta)\), and every finite-dimensional attainer is a winning round cylinder, up to rotations and null sets. At half use B053's value \(1/\sqrt\pi\) and finite nonattainment.
2. For \(N\ge N_0,\ 0\le\delta\le\delta_0\), the prescribed value equals \(\min_{1\le n\le N}j_n(1/2+\delta)\).
3. For \(N\ge N_0,\ \delta_0\le\delta<1/2\), the prescribed value equals the dimension-free value. This last assertion does **not** determine the latter on all intermediate masses.

## 1. Pressure normalization without a knot

Use G029 and G128 exactly as at the start of G133. At mass \(1/2+\delta\) with \(0<\delta\le\delta_0\), work on any smooth compact convex essential factor of a dimension-free minimizer. Write \(P\) for its perimeter, \(d+1\) for its effective rank, \(H=u-b,\ 3\delta\le b\le820\delta\le10^{-16}\), and put \(\lambda=3\sqrt\pi\delta\le\sqrt\pi b\). The pressure bounds also hold at nondifferentiability points, by monotonicity and the a.e. bounds on an open neighborhood. We have \(b\sqrt d\le2\) by R27. No lower bound close to one on \(b\sqrt d\) is assumed.

There is a simple integer competitor at \(k=\lceil\lambda^{-2}\rceil\):
\[
 \sqrt\pi P\le1-\lambda^2/6+10^{-7}b^2 .                             \tag{148.1}
\]
Indeed in R139/S98s §1 notation let \(w=1/\sqrt k\in[\lambda-\lambda^3/2,\lambda]\). The baseline estimates there give \(|B(w)-w/3|\le.1w^3\) and
\(A(w)\le e^{-w^2/6+w^6/45}\). The actual mass coordinate \(\sqrt\pi\delta=\lambda/3\) lies within \(\lambda^3\) of \(B(w)\). Throughout that short interval \(|D_t|\le2\lambda\) since \(D\ge.9,\ |Z|\le2\lambda^3\) by continuation from \(Z=0,\ D=A(w)\), using \(Z_t=1/D,\ D_t=-2Z+w(Z^2-1)/(1+wZ)\). These estimates imply (148.1).

## 2. The favorable version of the smooth Ky Fan test

Through this section, use **R146 notation**, in particular \(m=Es,\ X=1-Eq,\ V=\operatorname{Var}s,\ G=E(s-1)^2(s+1),\ Z=Eq\sum_i\alpha_i^4\), but enlarge \(B\) to \(X+V+Z+b^2+\lambda^2\). The drift and normal kernels now have **pressure \(-b\)** in R146's conventions. We do not invoke the signed warm start, the comparable-rank assumption, any singular exhaustion, or the adverse conclusion of R146.

T129 §4 gives \(X\le10b^2,\ G\le18b^2,\ \zeta=E\operatorname{tr}A^3\le8b\). Also \(X\ge b/U\) by centered stability with \(U=Eu\). Define
\(\Delta=b(\zeta-m^2/U)\le8b^2,\ \theta=\operatorname{tr}A^3/q\).
As at the start of S98x §1 and in R147 §2,
\[
 E|A^2-\theta A|^2\le EK\le\Delta,\quad
 E\theta\le33b,\quad\operatorname{Var}\theta\le8b^2 .
\]
The scalar test in R147 §2 needs no lower bound on \(b\sqrt d\): in that calculation \(E[s^3;s>2]\le 4G\le72 b^2\) can be used in place of \(600\Delta\), giving \(E q|\theta/s-E\theta/m|^2\le .67\Delta+200 b^3\) and **\(\operatorname{Var}\theta\le8 b^2\)**, which suffices in this paragraph.  On \(s\ge .5\), \(q\sum\alpha_i^4\le\theta^2+4|A^2-\theta A|^2\); on the rest \(q\le(s-1)^2(s+1)\). Thus
\[
                   Z\le1150 b^2,\qquad B\le1200 b^2.                \tag{148.2}
\]

Use the same weighted Ky Fan \(M\), complementary N, and nonnegative defect \(\mathcal E\) as R146 §2, with \(c_0=EM,\ \omega=\operatorname{Var}M\). As \(\sum w_i^2\le41\),
\[
 c_0\le(41 Z)^{1/4}<2\cdot10^{-7},\qquad
 EM^3\le(41\cdot1.21 Z)^{3/4}+121G\le19 B^{3/4}.
\]
For the latter split at \(s=1.1\). The positive form of R144 on M gives, by the same norm drift as in R146 with pressure reversed,
\[
 2E(M-c_0 u/U)^2+\int\mathcal E\le bEM^3-bc_0^2/U
                                      \le1.9\cdot10^{-7}B .
\]
This is the ordinary centered stability form on \(M-c_0 u/U\), plus twice its squared norm. Since \(2\operatorname{Var}(u/U)\le X-b/U\), it follows that
\[
              \omega\le1.1\cdot10^{-7}B,\qquad
              \int\mathcal E\le2\cdot10^{-7}B.                        \tag{148.3}
\]

We spell out the tightened constants in R146 §§3–4 to avoid an implicit change of scale. The logarithm test (146.4) has error \(<2\cdot10^{-6}B\), from \(2\int\mathcal E+b(4EM^3+E(s-1)^2)\). For (146.6), each of the two weighted errors thereafter is bounded by
\(24\omega+54c_0\sqrt{\omega B}+225c_0^2B<2.7\cdot10^{-6}B\); the centering cost remains \(<10^{-8}B\). Thus with \(A_0=Eqa,\ L(s)=\sqrt{2/(1+s^2)}\), the same drift with reversed sign gives
\[
         4E[L(s)-1]+.10 V-b A_0\le .000012 B.                         \tag{148.4}
\]
In (146.8) the integrated untilted fourth-order error is \(\le720c_0^2 Z+80\omega\); replacing \(A(s)\) by its upper estimate at 1 costs at most \(.35(2.01 c_0\sqrt{ZB}+4\omega)\). Hence
\[
 EY\le E L(s)-Z/12-b A_0/12-b^2/4+.000011 B .                          \tag{148.5}
\]
The formula for Y here uses \(e^{-bt}\) and weights \(\pi^{-1/2}+b\,\operatorname{sgn}(t)/2\). The normal upper sweep on the outside and inside gives by (148.1)
\[
 EY\ge(\pi^{-1/2}-b\delta)/P
 \ge1+\lambda^2/6-b\lambda/3-10^{-6}b^2 .
\]
Together these yield
\[
 \mathscr H=.10 V+\tfrac23(\lambda-b)^2+
       \tfrac13 D_*\le .00007 B,\qquad
 D_*=Eq\sum_i\alpha_i^2(\alpha_i-b)^2 .
\]
In completing the square the correction \(b^2 X/3\) is negligible (also favorable). Since \(Z\le 2D_*+2b^2\), (148.2) sharpens to \(B\le(13+\pi)b^2+16\mathscr H\le17b^2\). But now
\(D_*\ge(m-b(U-b))^2/d\), so \(b\sqrt d\le2\) gives
\[
                         .87\le\beta:=bU\le1.13 .                     \tag{148.6}
\]
This is the needed normalization even if the winning rank was never specified.

## 3. The averaged square with this pressure aperture

Return to **R147 notation**. We verify precisely how (148.6) substitutes for the knot estimates. Since \(U\ge bd/(3-Q)\) by R27, we have \(U/\sqrt d\ge\sqrt{\beta/(3-Q)}>.65\), and \(U\le R\) gives \(b\sqrt d>.86\). Hence (x.3) in S98x §1 holds unchanged: it used \(U>.49\sqrt d\) and \(1/\sqrt d\) small, now known. In particular the **relative** estimates of R147 §§2–3 apply through (147.5) without (147.1). Here \(H_C>.64\sqrt d\) gives \(D_C\le3 b\ell\). The first two bounds of (147.6) follow in the same way. Replace its last bounds by
\[
       .86<b\sqrt d<1.14,\qquad .88<\mu/b,\theta_C/b<1.16,
\]
using (148.6), \(|\mu U-1|\le3000 b^2\) and \(\ell\le40000 b\). The high-mode bound following (147.6) stays unchanged. In the low band each summand is now at most
\(.55(1.16-.499)^2 b^3<.241 b^3\). Thus (147.7) holds with \(3\Delta/b^4\) in place of \(6\Delta/b^4\).

Here are sufficient modified constants in R147 §§4–5:
\[
 \|h\|_2\le1.2\cdot10^{-5},\quad \|X\|_4\le10^{-5}/b,\qquad
 \text{all four errors of (147.9)}\le150b^2 .
\]
Indeed \(b\sqrt d<1.14\) in (147.8)'s estimates suffices, the others are unchanged and \(150^2>(81+529+75+60000)/3\). Use \(180b,.0022 b\) as the two bounds of (147.10), from \(U\le1.13/b\) and \(150 b^2\|X\|_4\|z\|_4\le.0021b\). For the Hermite calculation use \(E z^4 y^2\le600b^2,\ \|z^2\xi\|_2\le28b,\ \|L_4\|_2\le400b,\ |EX_i\mathsf H_3|\le.00005\). Consequently
\[
    |Eh\mathsf H_4|\le.025 b,\qquad
    |Eh f^2-4c(1-Uc)|\le.04b .
\]
In the last two inequalities of R147 §5, use \(r=c/b\) and
\[
 \begin{split}
 E[(q-1)f^2]&\ge[(8r-2)/\beta-8r^2-.12]b^2,\\
 2E[f(bz\xi-\xi^2)]&\ge[4r(1-r)-.01]b^2.
 \end{split}
\]
For the first, \(1-Q=b^2/\beta+\Lambda,\ \mu/b=(1+O_*)/\beta\) with \(|O_*|\le3000 b^2\); the updated Hermite error contributes \(\le .08(1.16)b^2\) and \(2(Ew)150 b^2<.002 b^2\). The total is strictly positive, since the lower polynomial is concave in r and minimized at \(\beta=1.13\), with positive values at \(r=.499,.55\). This contradicts ordinary stability unless \(\Delta=0\), which gives a round essential factor by R147.

## 4. Values and transfer

Every dimension-free winner at the indicated punctured masses is therefore a round cylinder. The minimum over integer ranks is exact. At \(\delta_0\), every winning rank is \(\le4/(9\delta_0^2)<N_0\) by \(b\ge3\delta_0\) and R27; this cap persists at larger masses by monotonicity of the pressure, with the strip trivial. Apply the last two paragraphs of G133 verbatim with these replacements: padding gives part 3, and at \(\tau_{N,N+1}<1/2+\delta_0\) a rank N ball attains the dimension-free value, so B038 propagates the restricted ball value down to half, giving part 2. Neither the adverse signed exclusion nor S98q's preliminary warm start was used in this value transfer.
