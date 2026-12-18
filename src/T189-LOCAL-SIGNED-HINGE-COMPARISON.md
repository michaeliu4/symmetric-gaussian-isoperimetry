# T189. Collapsing the hinge loss to a single scalar probe

This is a refinement of T188, followed by a **local demonstration**, not an exclusion. It covers every spectrum on the specified moment section, including the many-slot spectra with unequal low curvatures. On that section the signed coupled argument succeeds where even a .0307K debit can fail. It does not license any change to the quarter-pressure proof.

## 1. A fitted-matrix-free rule

Use T188 §2 with \(0<h_0<r_0<R\) where \(r_0=.18\) is the hinge onset, \(g(y)=G(y-r_0)_+^3\) and \(R\le.73\). Write
\[
 W(y)=g(y)/(y-h_0)^2,\quad W(h_0)=0,\qquad B_0(y)=(R-y)(y-h_0)^2 .
\]
As \(W\) is convex increasing, the discrepancy
\[
 \Omega(y)=\frac{{\cal I}F(y)-F(y)}{B_0(y)}
          =y\frac{W(R)-W(y)}{R-y}
\]
lies in \([0,R W'(R)]\). Here \(F=yg(y)\) as in T188, with continuous removable values understood. The identity uses \({\cal I}F=y(y-h_0)^2 W(R)\). Hence
\[
 \eta_0=0,\quad \eta_1=\min(Q_*,NR W'(R)),\qquad N=n_0Rh_0^2
\]
enclose the physical hinge gap \(\eta=Q_*-Q\).

For either endpoint choose a linear dual map in T188 and let \(M_i\) be its virtual objective matrix, i.e. the matrix on the left of (188.4) minus \(\Phi_i(*)+\Sigma_*\Phi_i\). One can round the map and evaluate the objective at the rounded map. For \(\eta_1>0\) set
\[
 \Theta=(M_1-M_0)/\eta_1.
\]
It is enough, at each endpoint i, to show the two-by-two sign
\[
 \boxed{\quad B_0(y)M_0+N\left[{\cal I}\Phi_i(y)-\Phi_i(y)
                     +({\cal I}F(y)-F(y))\Theta\right]\succeq0
       \quad(0\le y\le R).\quad}                                  \tag{189.1}
\]
Indeed summing (189.1) over actual slots, \(\sum B_0=N\) and \(\sum{\cal I}\Phi_i=\Sigma_*\Phi_i\); this gives endpoint physical objective at least \(M_i-M_0-\eta\Theta\). Interpolate the two maps at the physical \(\eta\) before optimizing, exactly as in T188. The chord of the lower bounds vanishes identically. The case \(N=0\) just uses the virtual sign. An equivalent interpretation is to sample **one** defect variable with counting-law weights \(B_0(y)/N\); its moment \(E\Omega=\eta/N\) both controls the hinge and eliminates the unknown interpolation price. No common worst spectrum is postulated.

For \(r_0<t<.73\), multiply (189.1) by the positive polynomial \(D_y(t-y)\) on \([0,r_0]\), and by \(D_y\) on \([r_0,R]\). Remove the known square \((y-h_0)^2\) on the lower interval and the linear factor \(R-y\) on the upper one. The respective degrees are at most **3 and 5**: below onset \(g=g'=0,\ D_y\) is affine plus a reciprocal; above it is quadratic, \(B_y\) cubic and \(C_y\) quartic (take \(j_0=0\) for these degree counts). This leaves only a scalar variable regardless of rank.

## 2. A noncollapsed k16 section

For this demonstration use T175's local arm formulas on \(.94\le s\le1\), with derivatives from that interval. The moving transition now starts at .25820 (just above \(u=1/\sqrt{15}\)) and ends at .38, with the same normalized quadratic \(\tau\). At \(x>.30\) use \(D_f=D_u-.035(.30-u)\) with \(D_u\) from V174. The T176 skew remains \([C-(.30+.20s^8)(z_0-z)]_+\) on the mixed side. Use **no T181b height decrement on this left interval**; one could start such a decrement on the other side of 1. There is no V176 lift, support shift U or short-radius bump in this sector. No global k16 field has been verified.

Specify the tangent dimension, tested slot, and virtual nodes
\[
 d_{\rm dim}=44,\quad t=.218,\qquad R=.645,\quad h_0=.114 .
\]
Write \(n_h=(1-t^2-R^2)/h_0^2,\ n_0=42-n_h,\ x=t^3+R^3+n_hh_0^3=.339851771,\)
\(z=z_0-10^{-6}\), \(a=z/(t+R+n_hh_0)\).
Thus \(a=.17103249955\ldots,\ d_{\rm dim}a^2=1.2870931\ldots,\ N=.006050745,\ \eta_1<.003950\).
Here \(n_0=.7218\ldots>0\); the virtual law is not the actual counting law.

**Result.** For every spectrum with these moments and every \(b\) on the V174 pressure interval, the tested singleton passes (188.1) on the whole displayed s interval with \(\sigma=.006,\ \mu=.04675,\ j_0=0\), and so does the separately charged all-distinct condition. No other singleton is asserted. This is the pointwise post-Gauss test, not an integration on the section.

Here are details of a short exact check. Use \(b\in[.25083,.25342]\) and \(D_f\in[-.0756,-.0705]\). To justify the latter, the upper bound follows from \(-.048384-.045u-.0105\) by V174. For the lower one start from \(-.055641-.045u-.0105\) at the same b and \(a=b/2\); V174's \(\partial_B D_u>.21\) on the interval (substitute \(S\in[.967,.969],\,B\in[.031,.065]\)) gives at least \(.21(.25083)(.171-.25342/2)>.00233\) extra. At fixed s the base singleton is affine in the offset, and affine in b except for the negative square-over-affine Young cost. It suffices to use the four corners independently. The exact coefficients are T183 §1 with the above changes to the moving threshold and offset, adding T176 but not T181b and using only the \(.006K\) bare debit, not .035. In particular use \(\tau'=(1.35-.70\xi)/(.38-.25820)\) where \(\xi=(x-.25820)/(.38-.25820)\).

At each corner multiply all nine coefficients \(A,H_0-\sigma,L,C,E,R_0,D_x,\nu,\dot\nu\) by \(s^2(1-bst)>0\). The products are polynomials through degree 13, since \(s\nu'\) is affine, \(c_s\) involves \(s^7\), the largest polynomial terms are \(s^{10}\) before clearing, and the only denominators were \(s,s^2,1-bst\). Divide their common degree-13 Bernstein controls by the corresponding positive controls of the multiplier. It suffices to check these normalized controls: (188.1) for a fixed actual spectrum and jet is affine in them. The Gauss coefficient \(\mu\) stays constant. The code reconstructs the polynomials by exact rational interpolation at 14 points and checks a further value.

For arithmetic efficiency, truncate each normalized control toward zero at \(10^{-9}\), then subtract \(10^{-8}\) in both A and H. This **lowers** the original quadratic: \(l^2\le1.33K_i,\ d^2\le K_i\) by Cauchy against \(v-\alpha w\) and the definition of \(K_i\). Also \(\max g',\max[g]\le1\) on this slot interval, \(\sum r g(r)\le1,\ \sum g(r)^2\le1\), with the tested slot included. Thus the unit-\(\nu\) derivative contribution has absolute value at most \(2K_i\), and the unit-\(\dot\nu\) contribution at most \(|w|\sqrt{K_i}\); the remaining products use \(2|uv|\le u^2+v^2\). The total absolute rounding error is below \(10^{-8}(w^2+K_i)\).

The companion uses \(C>0,\ \chi=R_0/(2C),\ \omega=C\chi^2-D_x>0\): for rational arithmetic factor \(C(l+\chi d)^2-\omega d^2\) with dual terms \(2p(l+\chi d)-p^2/C\) and \(h^2/\omega-2hd\). This is exactly the scaling of T188. Every D is positive since the check enforces \(H>\mu/3\). Compute the virtual dual maps by the displayed two-by-two solve, round at \(10^{-6}\), and evaluate at those actual rounded maps. For each of the two remaining polynomial matrices, the Bernstein coefficient matrices at their own degrees have
\[
    a_{11}>.0000038,\qquad a_{22}>.002,\qquad
    a_{11}a_{22}-a_{12}^2>4.6\cdot10^{-9}.
\]
These are rational sign checks; decimal summaries in the output do not enter the decision. This proves the claimed local section.

## 3. Why the coupling matters

The section admits genuine positive spectra. Beside t choose one slot \(v\), 41 equal slots \(q_1\) and a last slot \(q_0\). Let \(S=R+n_hh_0,\ p=1-t^2,\ m=(S-v)/42,\ V=(p-v^2)/42-m^2,\ q_1=m+\sqrt{V/41},\ q_0=m-\sqrt{41V}\). The third moment equation
\[
 v^3+42m^3+126mV-42(40)V\sqrt{V/41}=x-t^3
\]
has a solution in \((.64483839,.64483840)\) by opposite endpoint signs; \(q_1\in(.11437997,.11438000),\ q_0\in(.0162928,.0162930)\). All claims here use just positive-radical comparisons by squaring.

As a diagnostic of the older *sufficient condition*, take \(b=.2534,\ s=.941\) and \(D_f\in[-.07525,-.07520]\); the interval is consistent with V174's endpoint formula (at this b, run V174's Taylor enclosure with \(y\in[.17103249,.17103251]/b\)). Give these slots velocities \(.94,.36,.12,-.12\) respectively, with the 41-slot entry repeated, completing by symmetry in the singleton. Then
\(w\in(.99785,.99787),\ l\in(.09290,.09292),\ d\in(-.08043,-.08041),\ K_i\in(2.0910,2.0912)\).
The ordinary derivative before any K reserve is increasing in \(D_f\) on this jet by the positive factor \(r_{\rm blend}(w^2+K_i)+(r_{\rm blend})_z w(l-Xd)\), \(X=.09\beta\tau'\). At the upper endpoint, its seven pre-hinge coefficients in T187 notation are, within \(2\cdot10^{-6}\),
\[
 (-.1337640,\ .1258462,\ -.1170538,\ 1.3617521,\ -.1771041,\ -.2884992,\ -.3642776).
\]
The hinge contributes between \(-.0568\) and \(-.0567\) by (187.1). Hence the derivative less \(.0307K_i\) is below \(-.004\). The signed Gauss comparison nonetheless passes by §2. This is a local jet distinction only: neither these moments nor this jet are asserted to occur at any optimizing contact.