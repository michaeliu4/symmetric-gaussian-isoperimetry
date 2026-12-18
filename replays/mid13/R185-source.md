# R185. Reference-weighted logarithmic comparison and a sharper weak-axis tilt

**Scope.** Positive T133 maximizing contact. Case I means \(.22\le b\le.25\), with the B152 tie data (thus k=17–21 and \(b<.246\)); Case II is the 16/17 tie with the corrected S98zzo–t, R184a and R265. Use \(a=1/Eu=by,\ d=n-1,\ B=ab,\ \Lambda=b^2L,\ X=1-Q=B+\Lambda,\ T=E{\rm tr}\,A(A-a\Pi)^2/b\). Then
\[
\begin{array}{c|rr|rr}
 & da^2 &T & da^2\ (y\ge.785)&da^2\ (y\ge.805)\\\hline
 {\rm I}&<1.314&<.340&<1.310&<1.302\\
 {\rm II}&<1.318&<.353&<1.314&<1.304
\end{array}
\]
Only necessary conditions; no pressure or dimensional exclusion here.

## 1. Take the logarithm against the reference, not the mean sphere

Keep the exterior notation of T134, writing \(x=x_{\rm ref},\ a<x\le b,\)
\[
 K_c(z)=\exp[-z^2/2-bz-(1-bc)\int_0^z r/(1+cr)\,dr],\qquad
 W(t)=E{\rm tr}\frac{A(A-aI)^2}{1+tA}.
\]
Define \(\mu\) proportional to \(t(1+at)^{-2}\int_t^\infty K_x(z)\,dz\,dt\), with mean \(\omega\). Unlike T134, this keeps the actual reference \(x\) in the Gaussian factor. In the exterior tube identity divide the actual integrand by \(K_x\) and take expectation against surface law times normalized \(K_x\,dz\). The expectation is one by the hazard match, so the mean logarithm is nonpositive. The derivative in z of the surface mean logarithm, by the exact algebra of T134 §1, is
\[
 \frac{z}{(1+az)^2}\left[\Lambda+z W(z)
 -(x-a)(b+z)\frac{1+az}{1+xz}\right].
\]
All integrals converge absolutely by compactness and Gaussian decay. The logarithm starts at zero. Thus, setting \(d\mu_1=t\,d\mu/\omega\),
\[
 \Lambda+\omega E_{\mu_1}W(t)
 \le (b+\omega)(x-a)-\omega(x-a)^2 E_{\mu_1}\frac{b+t}{1+xt}.
\]
By §2, when \(.655\le y\le.84\), \(E_{\mu_1}t<1,\ .680<\omega<.735,\ E_{\mu_1}[(b+t)/(1+xt)]>.90\). Since W is convex decreasing,
\[
 W(1)/b\le(1+b/\omega)E_0-(b/\omega)L-.90 b E_0^2,
 \qquad E_0=\begin{cases}
 1-y-.217b^2&{\rm I},\\
 .98614-y&{\rm II}.
 \end{cases} \tag{185.1}
\]
Indeed \(0<(x-a)/b<E_0<.35\) by R180 or R184 and the displayed quadratic increases on that range.

## 2. Four elementary radial comparisons

In both cases \(.143\le a\le.229,\ .143\le x\le.254,\ .22\le b\le.254\) on this y range. For both probability measures, increasing \(a,b\) or decreasing \(x\) shifts t stochastically down: the density ratio decreases, because
\(-(\log K_x)'=z+(z+b)/(1+xz)\)
increases for the specified changes, and the monotone ratio is preserved by tail integration. Lower-bound \((b+t)/(1+xt)\) by \((.22+t)/(1+.254t)\). Thus it suffices to prove
\(\int K_x(z)\int_0^z g(t)\,dt\,dz>0\)
for four choices, indexed 0 to 3:
\[
 g(t)=\frac{t}{(1+at)^2}
 \begin{cases}
 t-.680&0\\
 .735-t&1\\
 t(1-t)&2\\
 t[(.22+t)/(1+.254t)-.90]&3.
 \end{cases}
\]
For 0,3 set \((a,x,b)=(.229,.143,.254)\); for 1,2 use \((.143,.254,.22)\).

Here is a rational integration-by-parts certificate. Put \(u=z/(4+z),\ R=1-u,\ h_c=R+4cu,\ J=(1+xz)p(u)\). Define
\[
 H=(4u h_x+(4u+bR)R-xR^2)p-R^3 h_x p'/4.
\]
Then \(- (K_x J)'/K_x=H/R^2\), where the left derivative is in z and the polynomial primes are in u. Use p with coefficients in increasing order, divided by \(10^8\):

```

[27565,16239,458233,726388511,-841751488,852066956,-548169001,-189037074]
[83054,-7295,1327775,-781466208,861242229,-1201205790,1200874740,-541195728]
[11174,2480,181834,319817,-2063377320,-863028248,800276570,-7500793530]
[39724,21637,657830,1498328,1468222410,-1238472030,1470606950,-1702575110]
```

For every row \(p(0)>0,\ H(0)<0\), and
\[
 [4R g(z)-R H'(u)-2H(u)] h_a^2\,h_{.254}^{{\bf1}_{j=3}}
\]
is a polynomial with all degree-32 Bernstein coefficients above .0000022 on [0,1]. Hence \((H/R^2)'_z\le g(z)\), which upon integrating twice gives the desired integral at least \(J(0)>0\). These are fixed univariate polynomials, with no approximation of the exponential.

## 3. Jacobi tilt with updated costs

Use the proof of R180 §§2–4 in Case I and R184 §§2–3 in Case II. We specify all changed costs. From S98zzl for I, and S98zzt then R265 and R184 for II,
\[
\begin{array}{c|rrrrrr}
 & b_- &p_0\ (\text{upper }b)& X<&\|Z\|<&\|S\|<&\mathcal Y<\\\hline
 {\rm I}&.22&.246&.074&.300&.368&2.40\\
 {\rm II}&.25&.254&.078&.283&.356&1.98
\end{array}
\]
Here \(S\preceq Z/(1-.744p_0)\) in I. Both cases have \(L<.342,\ da^2<1.33\) (II: \(.9222\cdot.3702<.342\)). In the R164 step take \(g=.489,.4887\) respectively up through \(y=.805\), then \(.4886,.488\) on the last row. Indeed \((1-X)/(2+X)^2>.213,\ (1+.213 b^2)/(2+(y+.342)b^2)>g\). The preliminary monotonicity in R179 holds for both with 4.53 replacing 4.52, since \((2.078)^2+.254^2(2.078)<4.53\).

Retain \(d_J=1.91375,1.9112\) respectively and each case's own \(P_L\) formula unchanged. For the H square \(d_J P\succeq c_H I\) use \(c_H=1.207,1.230\), where \(P=I-S\). For the low t block take \(t_0\le.878\), so the R180 square coefficient on \(0\le u_{ij}\le.513\) is below .83, absorbed by the \(-.44 S_{ii}\) term. For the cross block \(t_i\le\sqrt{\|Z\|/(1-\|S\|)}/b_-\le3.132,2.652\) respectively, so \(u_{ij}\ge -1.009,-.770\), and \(\sum_{\rm low,high}S_{ij}^2\le.092,.089\). Hence
\[
 P_K=Nr_0+\sigma p_0^2\kappa^2,\quad N=1.33/y_-^2+p_0^2,\quad
 \sigma=1.09,.75,
\]
since at the lower u endpoint multiply \( (2+X)u^2-2u+(1-2u)^2/c_H\) by the indicated cross bound. In the Cauchy bounds for \(C_2,C_o,C_t\) use
\[
 E_2=1+p_0^2(\mathcal Y_{\max}-y_-),\quad .981\le a{\rm tr}C\le1.037,\quad A_0=g\kappa.
\]
The trace bounds follow as in R184 (\(p_0^2\mathcal Y_{\max}/4<.037\)). Replace the previous extra-square constants .80 or .68 by \(\sigma_2=.695,.66\); these bound \(.5+\|S\|(.513)^2+(\|S\|/4)\max_{\rm cross} u_{ij}^2\). To remove ambiguity, with \(d_0\) the *constant* cap on the row, use
\[
 \begin{aligned}
 C_2&=E_2+2\sqrt{E_2(NA_0^2+\sigma_2 p_0^2\kappa^2)},\\
 C_o&=(\sqrt{E_2-.981^2/(1.33+p_0^2 y_+^2)}
           +\sqrt{NA_0^2/4+\sigma_2 p_0^2\kappa^2})^2,\\
 C_t&=1.037p_0 y_+/(d_0+(b_-y_-)^2)+p_0(A_0+.513\kappa/17).
 \end{aligned}
\]
In bounding \(C_t\) assume \(da^2\ge d_0\) for contradiction.

## 4. Exact transfer

As in R180 §4 take affine \(w,G_0\) by value and slope from the left endpoint. Here is the table in order \(y_-,y_+,w,w',G_0,G_0',t_0,d_0,d'_0,\kappa,r_0\) in Case I.

```
[0.655,0.71,0.745,-2.77,0.4157,5.4,0.87,1.31,0,0.154,0.00239]
[0.71,0.73,0.606,-2.67,0.6688,4.4,0.878,1.312,0,0.197,0.00402]
[0.73,0.75,0.55,-2.55,0.7613,4.1,0.873,1.314,0,0.22,0.00492]
[0.75,0.77,0.506,-1.55,0.8357,3.89,0.874,1.314,0,0.217,0.00482]
[0.77,0.785,0.482,-1,0.9314,3.18,0.872,1.313,0,0.195,0.00385]
[0.785,0.805,0.466,-1.3,0.9971,3.87,0.868,1.31,0,0.184,0.00338]
[0.805,0.84,0.44,-1.8,1.0988,5.07,0.835,1.302,0,0.17,0.00253]
```

For II add .006 to each initial \(G_0\), change none of the slopes, take \(d_0=1.310,1.316,1.318,1.318,1.318,1.314,1.304\) and \(r_0=.00249,.00412,.00502,.00490,.00395,.00348,.00263\).

Both convex-chord tests of R180 hold, as does the \(r_0\) test with \(c_H\) above and \(2+X\) rounded to \(2.074,2.078\) respectively. Thus the hypothetical violation of \(da^2<d_0\) requires
\[
 d_0\le(1+\epsilon)(1-B)+D b^2 L+e[(1+b/\omega)E_0-bL/\omega-.90 b E_0^2]
    +G_0\{ b^2[\alpha(d_0-1+B-b^2 L)+P_L L]+P_K/d_J\},
\]
with \(\alpha=1.235,1.243\) respectively, using (185.1). This fails strictly. R185.py checks the same degree-(8,8) tensor signs as R180 on each row, independently at \(\omega=.680,.735,\ L=0,.342\) by affinity in the two endpoint coordinates \(1/\omega,L\). Use degree 16 on eight equal pieces for the quartic \(r_0\) test. The minimum margins in the two convex-chord tests, quartic and final contradiction respectively exceed .00156, .00104, .00000111, .000538 in Case I and .0141, .0240, .000100, .000899 in II.

Below .655 use only the corrected S80 \(da^2\le2y-B(2y-L)\le2y\); above .84 take R180/R179 or R184 respectively. Finally
\[
 T\le \frac{.40(d_0-1+p_0^2 y)}{1-2.198/5.12-\ell_0 J_+(y)}
\]
by S98zzk and R247a (\(\ell_0=.9241,\ J_+=.13021+.03512y\)) or S98zzr and R265 (\(\ell_0=.9222,\ J_+=.136+.0368 y\)). The piecewise constant rank caps stated at the outset suffice through .84, with the row-specific .313 excess on [.77,.785] in Case I (use this row to obtain .339380 rather than .340321); beyond .84 use \(d_0=1.291\) through .87 and 1.256 thereafter. The positive-denominator fractions increase on constant pieces, proving the stated T bounds at the right endpoints by the table.
