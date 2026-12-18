# G215. A uniform mixed-support sign without subdividing the shoulder

**Statement.** On the k16 T133 tie assume G213–214, R184/R184a and the additional mean bound \(m=Ef\le.515\). Then the proposed k16 **pointwise** scalar test holds on
\[
       .30\le x\le .38,\qquad .94\le s\le1,\qquad z\ge .90.
\]
Use \(a=by,\ B=ab,\ .5\le y\le .98614\). No further y-b coupling or restriction on the spectrum occurs, and no dilation allowance is spent. The derivative estimates and the existence of a selector with the required price are separate. In particular, **the T169.1 alternative is conditional**, not a proved high-ratio selector. R193's native G196a option at \(\ell\le.390\) is covered where its hypotheses apply.

Use the literal T189 shift of T175 on this interval. With \(u=1/\sqrt{15},\ u_0=.25820\), set
\[
 X=(x-u_0)/(.38-u_0),\quad\tau=X(1.35-.35X),\quad z_0=.93+.03\tau,\quad
 \Delta=(z_0-z)_+,\quad j=\Delta/(z_0-.25),
\]
\[
 r=(1-j)^2[1+(.18+.40(1-j)+.30(1-j)^4)j],\quad \eta=1-r,\quad
 F=-\Delta[2.4-(1-\tau)(.65-3\Delta)] .
\]
Here η denotes the **unblended fraction**, not the loss function of T175. With \(E_H=s-.125s^2\),
\[
 f_H=.390+.67s,\quad h_H=1.28-.35E_H,\quad P_H=.67^2s+.35^2E_H .
\]
Use G214 for the low arms, including the constant \(D_f\), and take
\[
 (f,h)=r(f_L,h_L)+\eta(f_H,h_H),\qquad
 P=rP_L+\eta P_H-.20s\,r\eta(1-.4r^5).
\]
There is no active lift, shape change, radial shift U or T181b decrement on this open interval for the proposed right-side wedge starting at 1. T176 is scalar-neutral. The result persists for a height decrement preserving the aggregate \(h^2/(1-bs x)+sP\) with nonnegative height.

Write \(\mathscr B\) for **either** the G196a integrand (denominator \(2q+7H+31.46G/(\mathcal M-z^2)\)) or the second alternative of G213 (T169.1, including its longitudinal piece). With \(q=s^2,\ G=s^4V,\ p_s=sz+B,\ \delta=q-1+bsx\), the result is
\[
 \begin{split}
 &4(1-Y_\alpha)-\delta[h^2/(1-bs x)+sP]
 -h^2q\left[\sum t_i^2/(1-bs t_i)-1/(1-bs x)\right]
 +(q-1)(f^2-f_*^2)+2Bf_*(f-f_*)\\
 &\quad+2(f-mp_s)^2+B(m-f_*)^2+bs^3F(xz-a)-bs^3\nu J
 -.003\mathcal D+.04675G-\mathscr B>0 .                         \tag{215.1}
 \end{split}
\]
This notation includes \(+.012G\) inside \(+.04675G\), **not** a further rebate.

## 1. The support price by a tangent

G213 leaves \(.137 q V-.0625 q(x-u)^2\) here: in its accounting use the native 2 instead of 1.8 and note \(w/q\ge1.538\), by the positive derivative of \(w/q\) over this interval and its value at .94. Then \(1/1.538-.16675(.94)^2<.503\). The y tiers of R184 (as corrected by R184a) give \(da^2\le2.84-1.8y\), by checking the two endpoints of each affine piece. The exact support inner product
\[
 (t_i(t_i-x))_i\cdot(z t_i-a)_i=xz-a,\qquad
 \sum_i(z t_i-a)^2=da^2-z^2
\]
therefore yields, by subtracting a square,
\[
 V\ge V_c=2h_c(xz-.25342y)-h_c^2(2.84-1.8y-z^2),
 \quad h_c=.145+1.55(x-.30).
\]
Unlike a reciprocal estimate this stays polynomial at a round support. For \(z\ge z_0\) one can decrease z to \(z_0\) in \(V_c\); all blend changes vanish, and the mean squares are dropped. Thus a lower bound there is \(R+q[.137V_c-.0625(x-.258198)^2]\) at \(z=z_0\). Here and below R is (214.1).

## 2. Two independent affine tests below the seam

Take \(z=z_0-j(z_0-.25)\), \(0\le j\le.09\); this includes the full stated region below \(z_0\). We have \(\eta\le.13,\ .12\le\psi=.20r(1-.4r^5)\le.141\). Put \(d_h=h_H-h_L=.27875s^2-.195s,\ d_f=f_H-f_L=.12+.45s\). The excess aggregate divided by \(\eta\) is
\[
 A=d_h(2h_L+\eta d_h)/(1-bs x)
  +q[.67^2+.35^2(1-.125s)-.128+.024s-.1039 q-D_f-\psi].
\]
Directly,
\[
 A_-:=.377+.8(s-.94)\le A\le A_+:=.469+.05(x-.30)-.90(1-s).
\]
To check, take the corresponding b endpoints and the endpoints of \(0\le\eta\le.13,\ -.07777\le D_f\le-.0705,\ .12\le\psi\le.141\). After clearing \(1-bs x\) the lower and upper differences have Bernstein minima above .00394 and .00066. Thus the blend change in the aggregate and the elementary f terms in (214.1) is at least
\[
 M=\eta\{(1-q)A_--.25342xs A_+
  +d_f[(q-1)(2f_L+\eta d_f)+2(.25083)^2 y(.4827)]\},
\]
using \(f_*\ge.4827\). Also \(b(xz-by)\le .252xz-.252^2y+.00041\) by the elementary tangent at .252 and \(|(b-.252)(xz-.504y)|<.00041\). Since F is nonpositive, we may use this upper estimate in its product.

For the mean squares take the distinct scalar tangent
\[
 w_c=.0052+.17(x-.30)+.03(.986-y)+.06(1-s) .
\]
Use \(2(f-mp_s)^2\ge4w_c(f-mp_s)-2w_c^2\), retaining \(B(m-f_*)^2\). The combined lower bound decreases up to \(m=.515\) since \(2w_c p_s>B(.515-f_*)\). Thus it is at least
\[
 4w_c[f-.515(sz+.06423 y)]-2w_c^2
   +(.25083)^2 y[.025+.11(.25083)^2 y]^2.
\]
This uses \(B\le .06423y,\ f_*\le .49-.11B\), and requires the mean bound only, not a favorable local sign of \(f-mp_s\).

## 3. Readback

Add R, M, the lower bound on the F product, the last displayed mean estimate and \(q[.137V_c-.0625(x-.258198)^2]\). The one polynomial in \(x,s,y,j\) has degrees \(9,4,3,14\); on the whole rectangular ranges in §§1–2 it has degree-matched Bernstein coefficients above .00004692. The separate polynomial above the seam in §1 has degrees \(6,2,1\) and coefficients above .0007246. See G215-replay and G215-output, using the transform in G214. In particular this is a uniform sign on the strip, not a set of sampled or optimized jets. These minima are for the lower polynomials, not claimed minima of the physical score.