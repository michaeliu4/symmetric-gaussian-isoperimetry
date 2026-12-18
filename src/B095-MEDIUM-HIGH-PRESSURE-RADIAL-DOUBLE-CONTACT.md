# B095. Double-contact radial kernel through pressure .15

> **Correction (V150, 2026-12-14).** The radial R160 mixed derivative used below has an extraneous factor (v^2) on the (U) term of (N). Use the corrected identity and the exact degree-seven copositive sign proof in [V150](V150-CORRECTED-RADIAL-DERIVATIVE.md), rather than the earlier derivative and sign replay. The comparison and its original hypotheses are unchanged.

**Scope.** Work at a genuine positive T133 maximizing pair in the new pressure band \(.10<b\le.15\), with R179's tilt \(C,\gamma\). This extends the R160/R180 *radial* estimates, not the curvature interpolation or the full \(b\le.15\) comparison. Use the symbol \(a\) for the real kernel angle (not inverse mean support). Put \(\sigma^2+ba\sigma=1,\ u=1/\sigma,\ \xi=a\sigma,\ Z_a=Y_a(\sigma),\ d_a=-4Y'_a(\sigma)/(2\sigma+ba)\), where the prime on \(Y_a\) is radial. Then for every \(0\le a\le .20,\ s\ge0\),
\[
 4(1-Y_a(s))\ \ge\ 4(1-Z_a)+d_a(s^2+bas-1)G_a(s),
 \qquad
 G_a=\frac{C_0-k w}{R(R+B)(1+ba/(s+\sigma))},
\]
where \(R=\sqrt{1+s^2},\,B=\sqrt{1+\sigma^2},\,w=1-B/R,\,
C_0=4+a^2 b^2,\ k=3.15a^2+2.6ab+2.55b^2\). This is the unchanged R160 contact function. With \(I_*=[1/\sqrt k,1/\sqrt{k-1}]\) where here \(k\) denotes the **active integer lower rank**, the real height satisfies
\[
 4(1-Z_a)\ge .272\,\mathrm{dist}(a,I_*)^2\quad(a\le .20),\qquad
 4(1-Z_a)\ge .280\,\mathrm{dist}(a,I_*)^2\quad(a\le .153).
\]
Inside \(I_*\) the displayed inequality is intended only at the nodal endpoints; the interior real height can be negative. At the neighboring integer nodes used to interpolate through \(x=.152\), both bounds apply as appropriate. The largest angle needed is \(1/\sqrt{43}<.153\). The active \(k\ge45\) since \(b>1/\sqrt k\).

## 1. Tilt, height and node slope

R179 gives \(|\gamma/b-1|\le .001917,\ C\le .5664,\ C-\gamma/2>.489\) using \(u_*=1/\sqrt k<b\le .15\) in its scalar tilt formulas (here \(u_*\) is not the upper endpoint of \(I_*\)). At \(a=0\),
\[
 Z_0=e^{b^2/4}\big[C\sqrt\pi-\gamma\sqrt\pi(\Phi(b/\sqrt2)-1/2)\big],
 \qquad 1-.0867b^2\le Z_0\le1 .
\]
For these bounds use \(b/2-b^3/24\le\sqrt\pi(\Phi(b/\sqrt2)-1/2)\le b/2\) and \(1+b^2/4\le e^{b^2/4}\le1+.251b^2\). For \(a\le.20\), T131 gives \(d=(1-b\xi)/\xi^2\ge24.25,\ 0\le L(\xi)-L(0)\le .000058\), \(-\xi^2/[12(1-b\xi)]\le J(d)\le0\), and \(0<D'(\xi)\le1/6\). The latter upper bound uses the concavity and the decreasing \(D'(0)\) in b as in R180. Since \(C\sqrt\pi e^{b^2/4}\le1.0095\), it follows that
\[
 .9945 < Z_a<1.0051,\qquad |bZ_a-\gamma|\le .15\cdot .007417 .
\]

The lower curvature for the total integral of T131 is obtained from
\[
 -Y_{\rm tot}''/\sqrt{\pi}\ \ge\
 e^{-1/(12d_{\min})}\left[\frac{1-5.6/d_{\min}^2}{6}
                 -\frac{b_{\max}^4}{2(1-b_{\max}a_{\max})}
                 -\left(\frac{a_{\max}}{6(1-b_{\max}a_{\max})^2}\right)^2\right].
\]
It is \(>.1630\) at \(a_{\max}=.20\) and \(>.16482\) at \(a_{\max}=.153\). In the exterior term use \(-D''\ge .249(3\sqrt\pi/16)e^{-.15(1.505)}/(1+.8 a_{\max}(1.505))^3\) by the same Jensen argument as R181. These bounds are respectively \(>.03455\) and \(>.03975\). The \(2(1-.15a_{\max})^2\) times their combined weighted curvature gives the two displayed heights by subtracting the exact secant at the two active nodes, using \(\xi'\ge1-ba\). Strictly beyond either node both terms can be used; the integer nodal signs elsewhere are inherited from T131.

R161's slope estimate gives \(d_a>.99\) and \(|4(bZ_a-\gamma)/(bd_a)|<.04\). To check, \(1\le u\le1.016\), \(\tau\le.504\), \(D_0\ge.99993+.11875a^2\), \(0\le D_1\le.53(a+b)\). The error in (161.2) is \(<.00112\) uniformly through \(a=.20\). The rational \(T_i\) bounds, including those used below, have the exact companion replay (derive \(T_i=N_i/(1+u)^{2i+1}\) by polynomial division at one).

## 2. The correlated R160 derivative sign

In R160's ODE identity, keep the common parameter \(k\) in \(T=C_0-k-e,\ U=B(C_0-2k),\ Z=kB^2\) rather than making these three quantities independent over the whole larger aperture. (Here \(Z\) is the algebraic coefficient, not the nodal value \(Z_a\).) The two polynomial terms \(A,N\) are affine in \(k\) at fixed \(B,C_0,e\). It therefore suffices to test \(k=0,.261375\), with
\[
 T\in[4-k-.04,\,4.0009-k+.04],\quad
 U\in[1.403(4-2k),\,1.415(4.0009-2k)],\quad
 Z\in[1.97 k,\,2k].
\]
At those endpoints one may take the box vertices. For A the exact degree-six coefficients in the five intervals cut by \(0,.50,.65,.75,.85,1\) give \(12.4-A>0\) with minimum \(>.77328\). For N use the same inscribed polygon of \(\sqrt{1-v^2}\) as R160; \(10.23\) times that polygon minus N has minimum \(>.24808\). Both reproductions are in the companion exact script. For D it is advantageous to use its increasing v behavior and compute directly at \(v=1\):
\[
 D\le (3B-2)C_0+(2-6B+4B^2)k+2e<9.46 .
\]
The inequalities \(2 B^2(3.15,2.55,2.6)>(12.4,9.46,10.23)\) follow already from \(B^2\ge1.97\). The strict R160 derivative sign and R159 double-zero criterion now apply. The main saving is using the same k simultaneously in the response coefficients, not a new polynomial fitted to radial samples.

## 3. Interpolation-ready angular derivative lower bounds

For \(a\le.153\), \(d_a\le1.009\) directly from (161.2), \(D_0\le1.0031,\ |bZ_a-\gamma|D_1<.000176\) and the \(<.00029\) Stein error. In fact \(d_a'>0\), with a direct G157-style derivation:
* \(-.179a+.088b\le Z_a'\), \(|Z_a'|<.053\); use the bounds in §1, the log derivative in T131 with \(b\xi\le.02295\), and \(D'\ge e^{-(b+2\xi)3\sqrt\pi/4}/6\). This last bound follows from \(g\ge t^3/[3(1+\xi t)^2]\) and Jensen under \(t^3e^{-t^2}\).
* Use the order-five G157 identity \(d=Z_a A+(bZ_a-\gamma)D+4u\gamma(a^5T_3+a^7T_4)+4u(Z_a a^{10}M+\gamma a^9 Q)\). At \(u\le1.012,\ u'\le .076\), the exact rational bounds of the companion script and the same score argument yield \(|M|\le5,\ |M'|\le12.25/a,\ |Q|\le5a,\ |Q'|\le60,\ .9998\le A+bD\le1.028,\ |D'|\le.54\). In the moving-cutoff derivative, \(2.012/a\) bounds \(|(\log\rho_W(u))'|\), and \(20\sqrt6+.76+5\cdot2.012<60\).
* For \(A'\), the term \(4u/(1+u)^2\) costs at most \(.002885a\); the terms \(ua^2/8-5ua^4/32\) give at least \(.25a-.6325a^3-.011875a^4\); \(4uba^3T_2\) has positive derivative; the negative \(a^6\) term costs at most \(.2491a^5+.00312a^6\). Thus \(A'\ge .232a\). The two explicit Stein remainder derivatives together have magnitude \(<.000120\); with \(|(bZ_a-\gamma)D'|\le.000601\) the total error is \(<.00073\). Hence \(d_a'\ge .045a+.080b\) because \(b\ge.10\).

For \(s\le.75\), \(w<0\); the favorable terms from \(k_a w\) and \(B_a\) in the log derivative can be dropped. With \(|B_a|\le.354b,\ |\sigma_a|\le b/2\), the remaining loss gives \((\log G_a)'\ge-1.043b\) and \(G_a<1.697\). On \(s\ge.75\), \((1+s^2)G_a<4.081,\ (\log G_a)'>-.446\), since \(k_a\le1.3539\), \(k\le.192\) and \(1+ba/(s+\sigma)\) contributes a log derivative of magnitude at most .087. With \(d_a'>0,\ d_a\le1.009\), the lower bounds
\[
 \partial_a(d_a G_a)\ge -1.80 b\quad(s\le.75),\qquad
 \partial_a(d_a G_a)\ge -1.85/(1+s^2)\quad(s\ge.75)
\]
are valid holding s fixed. These transfer to the divided difference between adjacent integer nodes in this range. They do not claim that the angular chord or any spatial derivative/pressure budget has been paid.
