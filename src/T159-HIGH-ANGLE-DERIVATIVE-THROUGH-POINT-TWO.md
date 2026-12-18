# T159. High-angle support derivative through pressure .20

**Scope.** In T158, under the same V130/V133/T157b hypotheses and only on \(x\ge.38\), the derivative sign holds. This is not a complete comparison at any new pressure. We use precisely the T158 fields with \(L_{\rm clip}=2.1,\ z_0=.96,\ k_0=.035,\ k_1=0,\ \nu=\min(s,.95)\). Thus \(D\) is constant on this bin, \(-.056\le D\le-.03198\), and both derivative jumps of \(f_L\) are at 1.015 and 1.18. The proof here includes this one **amendment** to T158:
\[
 P_L \ \longmapsto\ P_L+.00185[s-22.5(s-.70)_+^2]_+ .                 \tag{159.1}
\]
This term vanishes for \(s\ge .90\), in particular at the two active radii. It adds a nonnegative amount in the scalar comparisons R212/R214: it enters there multiplied by \(rs(1-s^2-bs x)\ge0\) on its support, since \(.90^2+.2\cdot.90<1\). No mean, clipping, height or hinge terms change. This avoids a piecewise-in-x amendment in treating lower angles. The scalar comparisons are **not** hypotheses of this derivative proof.

Specifically the derivative tested is the V94 pointwise Young upper cost
\[
 |\nabla f|^2+\sum_i\left(1+\frac{bs\alpha_i}{1-b\min(2.1,s\alpha_i)}\right)(\partial_i h)^2 .
\]
It is bounded by the sum of the T151 hinge with T158's \(g\), the term \((P/s-zF-.035)K\), and \(\nabla P\cdot\nabla s+2.4{\bf1}_{z<.96}s^2|\nabla z|^2\), using \(F=-2.4(.96-z)_+\). This is a pointwise assertion a.e. on that bin, not an integration by parts with an indicator. The chain rules at thresholds are those of T144. We give the geometric proof and a companion exact scalar-sign check.

## 1. Support and the small blend

First \(z<.95\) here. For \(m=\lambda^2\ge z^2\), the R200 cubic moment comparison yields the bound
\[
 x\le\frac{az(3m-2z^2)+(m-2a^2)(m-z^2)^{3/2}/\sqrt{m-a^2}}{m^2}.
\]
Equivalently, center the unit vector of principal ratios on the diagonal axis. Its transverse third moment is at most \((d-2)/\sqrt{d(d-1)}\) times the cube of the transverse norm, by the two-value Lagrange multiplier argument (the larger value has multiplicity one at a maximum). This bound increases with m at fixed \(a,z\): the maximizing two-value list, one large p and \(d-1\) small \(y\), has \(\partial_d (p^3+(d-1)y^3)=y^2(3p-y)/2\) at fixed sum and norm. It increases with a at fixed m,z since its numerator has derivative at least \(z(3m-2z^2)-4a(m-z^2)^{3/2}/\sqrt{m-a^2}>0\) for \(z\ge.95,\,a\le.2,\,m\le1.323\). It decreases in z there by direct differentiation. At \(z=.95\) check the three upper-corner pairs \((a,m)=(.17,1.323),(.18,1.282),(.2,1.213)\) from T157b by squaring. Thus \(\beta<.987\).

In each Codazzi singleton block take \(d_0=1+.2st/(1-.2sm_0)\) for \(s\le2.1\), where \(m_0\) bounds p, and \(d_0=1+10st/29\) thereafter. We discard the nonnegative H-profile reserve
\[
 (1-r)(P_H'-f_H'^2-d_0 h_H'^2).
\]
Indeed \(1-.2s\) is the factor in \(h_H'\) until 2.5, so the assertion is immediate even after 2.1. Write A for the resulting \(A_0\) of T158. Below \(z=.20\), the H-profile alone suffices since \(P_H/s\ge.735^2\), \(Q_g\le.36\), and the hinge is at least \(-\nu Q_g K\) as in T151 §2.

For \(0<\beta\le.50\) we can safely use \(t=m_0=1\) in the derivative cost first, then discard the H-profile reserve. In the geometric Kato inequality itself \(t\le T_0=1-.225\beta^2\), by
\[
 (z-.2T_0)^2-1.283(1-T_0^2)\ge .00025\beta^2,\qquad zT_0\ge.2
\]
as in T151 §4. In the normalization of T158 \(K_i\ge.68\beta^2+.96\beta l\): project the two linear forms \(\alpha,a{\bf1}\) in the inverse Codazzi metric, whose Gram entries are \((1+2t^2,z+2at,m+2a^2)/3\). The sufficient condition
\[
 3[1-.48\beta(z+.40T_0)/3]^2+
 (1+2T_0^2)[.96\beta z-1-.48^2\beta^2(1.403)/3-.68\beta^2]\ge0
\]
holds by a degree-eight Bernstein check after dividing by \(\beta^2\). Use \(Q_g=0,.36\) and test
\[
 H,C>0,\quad A/\beta^2+.68H-(L/\beta+.96H)^2/(4C)>0.
\]

## 2. One-direction test for larger blends

Here \(z_0'=E=R=D_x=0,\ F_z=2.4\). In T158 §4 take \(G_0=0,\ \gamma=1+t/m_p\), with \(m_p\) a common ratio cap. It suffices to use
\[
 \mathcal A\ge
 \frac{(\mathcal B+2c(a-zt))^2}{4\mathcal D}+
 \frac{(2c+L)^2}{4C}+\frac{c^2 |T|^2}{\mathcal F}.                 \tag{159.2}
\]
The lower bound on the full form is affine before minimizing; the set of coefficients passing this test is convex, by the square perspective and projection in c. In particular it suffices to test lifted Bernstein control vectors. Coefficientwise enlarge \(a-zt\) to an interval and \(|T|^2\) to an upper bound; one c per control vector handles both endpoints.

The companion takes \(m_p\) by a rational guard at each left endpoint \(\beta_0\). Write \(z_- =.20+.76\beta_0\). With \(a_+=.2\) if \(m_p>.88\), otherwise .161, use \(c_0=(z_- -a_+m_p)/(1.323-a_+^2)\) in
\[
 1-2c_0 z_-+1.323c_0^2\le(m_p-c_0a_+)^2,\qquad 0<c_0\le.70.
\]
If \(a_+=.161\), for \(a\ge.161\) the guard with \(a\) and \(2.0292-4.4a\) instead of \(a_+,1.323\) follows by \((4.4+2a_+)c_0>2m_p\) and T157b. It follows that \(Q_g\le m_p g(m_p)\) as in T158 §2. Here the larger shift \(c_0a\le.14\) works because \(1+yg'/g\ge1+3(.73)/.49>2(.24)/(.24-.14)\) between .24 and .73 and \(1+yg'/g\ge3>2(.73)/(.73-.14)\) above .73. Test the two extremes \(Q_o=0,m_pg(m_p)-tg(t)\). Put \(m_0=1,.86,.73\), the smallest cap covering \(m_p\).

For J of T158 §2 use its secant in t (a lower bound by concavity), with \(k=2\) unless \(m_p\le.73\) or \(t\ge.70\); in the latter case every other ratio is below .72. On intervals below .73 one may lower \(g(t)/t\) by using the midpoint tangent to \(1/t\); this is valid before completing squares since it multiplies only nonnegative squares.

In (159.2) take each consecutive a interval with endpoints \(.075,.162,.168,.174,.18,.20\), using \(m\le1.323,1.317,1.291,1.265,1.213\) respectively. On a box \(t_-\le t\le t_+\) use
\[
 a_- - z_+t_+\le a-zt\le a_+-z_- t_- ,\qquad
 |T|^2\le m-z_-^2-\frac{(z_-t_- -a_+)_+^2}{1-t_-^2}.
\]
A negative upper bound means that part is empty. All distinct-index triples require just \(H\ge0\).

## 3. Reproducible exact signs

Run the companion T159.py with Python, NumPy and SymPy and no assertion suppression. All polynomial data are rational. The scalar lifts have three independent coordinates:
* radial s up to 1, then \(w=s^{-1/10}\); split as in the script at .7, .9, .95, 1, 1.015, 1.18, 1.7, 2.1, 2.5 and 5. On the right
\[
 P_0/s=\frac{f_L'^2+.0065}{1.82}+
 \left[.2079+\frac{1.06(.70\cdot.89)^2}{1.58}
 -\frac{f_L'^2+.0065}{1.82}
 -\sum_{\tau<s}\frac{\Delta(f_L'^2)_\tau(\tau^{1.82}-1)}{1.82}\right]w^{18.2}
 -\frac{1.06(.70\cdot.89)^2}{1.58}w^{34}.
\]
Bracket \(\tau^{1.82}\) by 50th powers and \(w^{.2}\) between \(w(1.8-.8w)\) and \(1-.2(1-w)\) by the tangents to \(w^{-.8}\) and \(w^{.2}\). Use both endpoints for this affine variable. Clear a common positive denominator and divide its Bernstein controls back out. The radial lifts have degrees 8, 80 or 40.
* the blend \(\beta\) of degree 50, including \(\eta\) and its derivative. In the small-blend case divide the A terms by \(\beta^2\) and the L terms by \(\beta\) first.
* t, degree 10, using the hinge and J secant. Products in each coordinate are expanded before taking controls. The script also tests both endpoints for D.

Thus all assembled entries are multiaffine in separate lifted vectors. For clarity, the following explains the integer certificate. One unit is \(10^{-8}\). The script rounds inputs downward and uses integer fixed-point products. One product has at most one new unit of error besides its propagated errors. The radial and t inputs have magnitude at most 1, the blend inputs at most 7. In the radial lift let \(v=\min(1,s^{-2})\); the 16 entries are
\[
 \min(1,1/s),\ Y=P_0/s,\ Y_H,\ \nu,\ v,v^2,\ 
 P_0'-f_L'^2-h_L'^2,\ (f_L'-f_H')^2+(h_L'-h_H')^2,\ 
 Y-Y_H-2(f_H'f_\Delta+h_H'h_\Delta),
\]
\[
 -2[(f_L'-f_H')f_\Delta+(h_L'-h_H')h_\Delta],
 \ f_\Delta^2+h_\Delta^2,
\]
followed by the h contributions alone in the last five entries, multiplied by \(s/(1-.2sm_0)\) before the 2.1 cutoff or s after. This convention includes (159.1) in \(P_0\). In the script the residual factor .2 or \(10/29\) and the own-index t are applied separately.

Propagating input errors by \(|u|e_v+|v|e_u+e_ue_v/N+1,\ N=10^8\), gives less than 100 units per A,H,L,C (H before subtracting \(\nu Q_g\)) and less than 1500 per final assembled coefficient in (159.2). For example the multiplier on the five h-only entries costs at most 3 units, each radial-blend product costs at most 10, the H error is under 35, and the later factors of H on \(\mathcal A,\mathcal B,\mathcal D,\mathcal F\) are bounded respectively by 2,4,3,3. To accelerate replay the blend controls may be replaced by chords through a subset of their indices. Their componentwise interpolation errors are bounded exactly in beta_lift by integer subtraction. For error vector \((r,\omega,r_1,r_2,r_3,d,d_2,d_3,\eta,\eta_d,\eta_a)\) there, the four corresponding extra errors are bounded by
\[
 d_H=2.06r+\omega+\eta,\quad d_A=1.41r_1+1.35r_2+\eta_a,\quad
 d_L=1.41d+1.35d_2+\eta_d,\quad d_C=1.35d_3.
\]
Consequently the extra debit is the maximum of \(d_A+2d_H,d_L+d_H,d_C,4d_H\). This interpolation is used on the lifted vector **before** the convex test.

Only proposing c uses floating arithmetic beyond choosing rational subdivisions; its actual integer value in units is checked by (159.2) regardless of its method of selection. The endpoint square numerators are rounded up, the positive coefficients down. In \(c^2 |T|^2/\mathcal F\) the lost floor unit in \(c^2\) costs \(<1.323/.005<265\) units, covered by 300. The array products use signed int64 with each input bounded by \(20N\); each product is below \(4.1\cdot10^{18}\), and additions of scaled entries are far smaller. The printed minimum over all final checks is .00225903. This proves the high-angle sign, not the moving-support derivative for \(x<.38\).