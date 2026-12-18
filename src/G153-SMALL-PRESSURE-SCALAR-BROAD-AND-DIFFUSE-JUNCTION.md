# G153. Absolute pressure through .00270: radial and angular junction with a ramp

Take G148's notation with arbitrary \(0<b\le b_0=.00270,\ \gamma=b,\ c\le C\le c+.3b^2\) and the same G149 nodal condition. Assume \(0<B\le3.04b^2,\ d_4(t)=1-b\min(4,t)\). Define
\[
 x_0=.030,\qquad W=.72{\cal B}(s)\mathbf1_{x\le.1}
\]
with \({\cal B}\) as in V97 (including exponential through 2, zero beyond). Then the following choice of G147-type functions satisfies
\[
 4(1-Y)-\delta[h^2/d_4(sx)+sP]+F_B\ \ge WG+.00088\,{\cal D},          \tag{153.1}
\]
where \(\delta=s^2+bsx-1,\ {\cal D}=(1+s)(s-S(x))^2,\ S^2+bxS=1\) and \(F_B\) uses \(f_*=f(\sqrt{1-B})\) as in G147. This is a scalar result. The accompanying geometric budget must use the matching \(W\) and the same angular cutoff.

## 1. Definition of the primitive

Use G147's \(h,f\) at and below 1, so \(h(1)=.93,\ f(1)=e=.607\). On the right delay for \(\lambda=.002\): \(f'=.215\) to \(1+\lambda\), .607 beyond; the negative slopes \(-h'\) are tabulated below. Define Q (a scalar primitive, not the global mean of q) by
\[
 Q(1)=.1351,\quad Q'=(1+.00273s)h'^2+f'^2,\qquad
 P=Q-.0004+(\pi(x)+.0004)\xi(s)
\]
where \(\xi=0\) through .28, \(\xi=1\) from .53, linear in between. The angular shift will be continuous with \(|\pi|\le.0004,\ |\pi'|\le.013\), frozen beyond \(x_0\). Consequently \(P_s\ge Q'\ge h'^2/d_4(s)+f'^2\), and \(h'=0\) by 4, before any derivative clip loss.

## 2. Broad comparison and reference secants

Use
\[
 A=\frac4{\sqrt{1+s^2}(\sqrt{1+s^2}+\sqrt2)},\quad
 T=A+f^2-e^2-h^2-sQ,\quad F=\sqrt{2/(1+s^2)},\quad q=s^2.
\]
As in G148, for \(x\ge x_0\) use \(Y^*\) with V97 including the exponential, and the V91 angular bound on \(4(1-Y_0^*)\) using the table's a, \(\eta=0\) through 2.29, \(\eta=.00285\) thereafter. The odd perturbation in (148.1) becomes \(6b_0^2+.046 b_0 x s^3\): use \(b_0|t|\le b_0(1+t^2)/2\), giving
\(4 e^{b_0/2}\sqrt{2\pi/(1-b_0)}[.3+.283/(1-b_0)]<6\).
The table gives \(T/(s-1)\ge m\) by checking \(U=(1-q)(h^2-f^2+e^2+sQ)+4-m(1+s)(s-1)^2\ge4F\). The left-hand margin over (153.1) is at least \(N-Jx+a x^2\), where
\[
 \begin{split}
 N&=(m-\eta-.00088)(1+s)(s-1)^2-6b_0^2
  -.00088(1+s)[b_0^2/4+b_0(s-1)_+]-|q-1|(.0004s+.000014),\\
 J&=.046 b_0s^3+.00273|q-1|s h^2+b_0s[1.011 h^2+s(Q+.0004)] .
 \end{split}
\]
Indeed \(|P-Q|\le.0004\); \(|e^2-f_*^2|\le.000003,\ 2B f_*(f-f_*)\ge-.000006|q-1|\) from the left slope at most .215. Apply \(1/d_4(sx)\le1+.00273sx,\ 1/d_4(sx)<1.011\) to the two respective pressure terms as in G148.

|s|−h′|m|a|
|---|---:|---:|---:|
|0–.375|G147|.008|0|
|.375–.5|G147|.008|.028|
|.5–.8|G147|.008|.060|
|.8–.9|G147|.008|.155|
|.9–1|G147|.008|.174|
|1–1.002|.61|.080|.178|
|1.002–1.11|.3473|.010|.173|
|1.11–1.16|.3473|.008|.170|
|1.16–1.4|.3288|.006|.127|
|1.4–1.7|.2927|.005|.078|
|1.7–1.95|.2445|.005|.040|
|1.95–2.2|.2445|.005|.0095|
|2.2–2.29|.2445|.00675|0|
|2.29–2.35|.2445|.009|0|
|2.35–2.8|.18|.0085|0|
|2.8–3.35|.15|.008|0|
|3.35–4|.10|.0078|0|
|4–infinity|0|.007|0|

As in G148 use collected-degree Bernstein coefficients on each row and shifted powers at 4 on the last one. For \((1+q)U^2-32\) divide exactly by \((s-1)^2\) only when 1 is an endpoint. All coefficients are \(>.00001028\); \(U>0\) follows by continuity. Check \(N-J\) when \(a=0\), both \(N-Jx_0+a x_0^2,\ 2a x_0-J\) on the four rows from .8 to 1.11, and \(4Na-J^2\) otherwise. All these coefficients exceed .00000109; in particular the quadratic sign is positive throughout. The table inputs, primitive integrals and these binomial identities are replayed in **geometry-G153-replay**; rounded minima are in **geometry-G153-output**.

## 3. Diffuse angular input

Write \(\widetilde H=\overline{d_zG_z}+.001 b^2 s\theta(s)\) as in R182/R166. For \(x\le x_0\) we have
\[
 \begin{gathered}
 4(1-Y)\ge\delta\widetilde H+W G,\qquad
 |\partial_s(\widetilde H-A)|<.0022,\quad
 |\widetilde H(S,x)-A(S)|<.000170,\quad
 |\partial_x\widetilde H(S,x)|<.00541 .
 \end{gathered}                                                        \tag{153.2}
\]
Here the x derivative holds s fixed. To check the pressure constants in the same manner as R182, the adjacent angles \(z\le.0301\). Integrate (180.3) from zero retaining the quadratic coefficient and use \(Z_0\in1+[-.251,.784]b^2\). This gives
\(.999920<Z_z<1.000007\), hence R182's expansion
\(d_z=Z_z(1+[.120,.130]z^2)\pm.000080 b\cdot.52(z+b)\)
gives \(.999997<d_z<1.000125\) (retain the positive .120 quadratic against −.086). The same R180 endpoint/divided-difference and double-contact estimates apply; the real-angle derivative inputs require no equality pair. In the interpolation price use R166/V97 §3 and the nodal inequalities. This gives the first bound of (153.2), and (180.5) gives the last via \(.15(.0301)+.33b\).

In R182's formula for \(G_z/A\), \(k_z\le.003084,\ \sqrt2-\sqrt{1+S(z)^2}\le.000029,\ |\partial_s w|\le.545\). Thus the ratio differs from 1 by at most .00089, and its derivative is bounded by .00052 (product contributions at most .000421,.000007,.000082, respectively). At \(s=S(x)\), \(|w|<.000021\), and the opposite signs of the second and third factors relative to 1 give a ratio error below .000041. Now use \(A\le1.658,\ |A'|\le1.244\) globally, \(A(S)<1.000032\). For the derivative the total bound is at most \(1.244\cdot.00104+1.658\cdot.000521+.00000003<.0022\), including the R166 adjustment.

## 4. Matching at S and the delay

Use exactly \(f_c,L_c,\epsilon_F\) of G149 with this longer delay. Set
\[
             J_0=\widetilde H-h^2/d_4(sx)-sQ+f^2-e^2+\epsilon_F,\qquad
             \pi(x)=J_0(S,x)/S\quad (x\le .030),
\]
freezing thereafter. The G149 identity replaces the final three terms at S by \(F'_B(S)/(2S+bx)\). Now \(S\ge.9999595,\ |S'|\le.00135\). The bounds on \(|A(S)-1|, |h^2/d_4(Sx)-.93^2|, |SQ-.1351|, |F'_B(S)|\) are respectively
\(.000031,.000109,.000019,.000049\), using \(|S-\sqrt{1-B}|\le.0000405\) in the last. Therefore \(|\pi|\le.0004\). Total x derivatives of the resulting four summands at S have bounds \(.00541+.00102,.0037,.00060,.00073\), respectively, by the same formulas as G149. This gives \(|\pi'|\le.013\), including one-sided derivatives.

Moreover
\[
                 |\partial_s(J_0-T-s\pi)|\le.0031.
\]
The four contributions are .0022 from (153.2), .00026 from \(h^2(1/d_4(sx)-1)\) using \(s|h'|<.612\), .0004 from \(\pi\), and .00014 from \(\epsilon_F\) by G149's bound with \(bx\le.000081,\ 2B\le.00004433\).

At the left endpoint of the derivative switch \(T'(1^-)=.0090025\) and \(|T''|<10\) on \([.9998,1]\) by differentiation. Hence \((T(s)-T(S))/(s-S)\ge.007\) on that interval. For \(s\le .9998\) use \(T(s)\le-.008(1-s)\), and \(|T(S)|\le.0111(1-S)\); this still gives .007 since \(.001(.0002)>.0041(.0000405)\). On \(s\ge1\) combine with §2, giving .007 through 1.16 and .005 thereafter as lower secant bounds. Replacing \(\pi\) by the actual ramp costs at most \(.0008 s/(S-s)<.00091\) on \(s\le.53\), and costs nothing elsewhere. By G149 the remaining debit divided by \({\cal D}\) occurs only at \(y=s-1>\lambda\), where it is at most
\[
 .476\cdot .000081(\tfrac12+y)(y-\lambda)/y^2<.00246
\]
and below .00017 for \(y>.16\). Thus the remaining secant gain exceeds .00088 everywhere, with the comparison at S by continuity. This proves (153.1).