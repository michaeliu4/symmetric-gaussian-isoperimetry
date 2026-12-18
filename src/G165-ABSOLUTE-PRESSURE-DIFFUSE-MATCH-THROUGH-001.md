# G165. Exact angular alignment and ordinary-pressure rigidity through .010

Use G163–164 and the conventions of G149, with \(0<b\le.010,\ c\le C\le c+.10b^2,\ \gamma=b\). The tighter upper bound on C is automatic from G164 §2. We supply the angular shift and (164.1) on \(0<x\le.040\) without an optimizing-knot hypothesis. This finishes the pressure comparison.

### 1. Real interpolation

Put \(v=bx,\ S=S(x)\), so \(v\le.0004,\ S\in[.9998,1]\). With R180's \(G_z=1/g_z,\ \widetilde H=\overline{d_z G_z}+.001 b^2s\theta(s)\), the bar denoting interpolation at x's two integer nodes, we have
\[
\begin{split}
 4(1-Y)&\ge \delta\widetilde H+W G,\qquad
 -.000026+.033x^2+.109 v\le \widetilde H(S,x)-1\le .000211,\\
 -.0053&\le\partial_x\widetilde H(S,x)\le .00931,\\
 \left|\frac{(\widetilde H-A_0)(s,x)-(\widetilde H-A_0)(S,x)}{s-S}\right|&<.0026 .
\end{split}                                                     \tag{165.1}
\]
Partial derivatives in x hold s fixed, possibly one-sided. Here \(W=.745\mathcal B_{1.14}\) through 2, zero above, as in G163.

For details use R182's rescaling of R180 at \(z\le.040\) (or .0401 to allow the upper neighboring node). From (180.3) the derivative is between \(-.172z+.109 b\) and \(-.147z+.17 b\), using only the pressure interval in this proof. Starting with \(Z_0\in1+[-.251,.784]b^2\) therefore gives \(|Z_z-1|<.000165\), and
\[
 d_z=Z_z(1+[.120,.130]z^2)\ \pm\ .000165 b\cdot.52(z+b).
\]
This gives the lower estimate \(1-.0000252+.033z^2+.109bz\), retaining the positive curvature term against \(-.086z^2\); at nodes the upper estimate is \(1+.130z^2+.00000005\) by \(Z_z\le1\). The error on multiplying by \(G_z(S)\) is \(<.0000004\) since \(G_z(S(z))=1,\ |z-x|\le.000033,\ |S(z)-S|\le.000000165,\ |\partial_s G_z|\le2\). As in R182, (180.4–5) require only these Z bounds, not equality at any node. For the lower angular derivative use \(d_a\ge d_\ell\) by (180.4) and \(\partial_z G_z(S)\ge-.0052\) from the formula below: \(|w_z|<.000001,\ |\partial_z w_z|\le.354b,\ k_z<.00637,\ |\partial_z k_z|<.28\); the derivative of \(1/(h_0+B_z)\) has favorable sign and the logarithmic derivative of the last factor is at least \(-.00501\). The upper angular derivative follows from \(.15a+.33b\) with upper node \(a\le.040\) since \(.040=1/\sqrt{625}\).

Explicitly, with \(h_0=\sqrt{1+s^2}, B_z=\sqrt{1+S(z)^2}, w_z=1-B_z/h_0,\ k_z=3.15z^2+2.6zb+2.55b^2\),
\[
 G_z/A_0=(1+[(zb)^2-k_z w_z]/4)\frac{h_0+\sqrt2}{h_0+B_z}
                        (1+bz/(s+S(z)))^{-1}.
\]
Use \(|\partial_s w_z|\le.545,\ \sqrt2-B_z<.000143\). The three radial derivative terms are bounded in absolute value by \(.000870,.000025,.000402\), respectively (use \(|h_0'|\le1\)); the ratio is within .0022 of 1. Thus \(|\partial_s G_z|<2\). For \(D=\overline{d_zG_z}/A_0\), \(|D'|<.00130\), and \(|D(S)-1|\le.000212\) from the height bounds and \(1\le A_0(S)\le1.000151\). The secant of \(A_0(D-1)\) costs at most \(1.658\cdot.00130+1.244\cdot.000212\); the slope of the adjustment contributes at most \(4\cdot10^{-7}\).

To see the first inequality of (165.1), R160/R180's double-contact argument applies at these d,Z values (\(|4(bZ_z-\gamma)/(b d_z)|<.00067\)). For the R166 interpolation keep the actual parameters: on \(s\ge.4\) the divided-difference price is bounded by
\(7.5b(a+b)\cdot1.04x^2s V/(1+s^2)\le.0000063 sV/(1+s^2)\).
The range below .4 is already paid by \(\theta\). In V97 §1 the frozen brackets are now \(>.9989\) and \(>2.42\), by the same rows with x=.040, b=.010 (for the second retain \(r\le.465\)). The first bound applies also to the scaled bracket below one. Hence the real-angle coefficient is at least \(.75\cdot.9989\); V97 §3's chord loss is at most \(2\cdot.545\cdot1.04\cdot.040^2\cdot1.38<.00251\). The above divided-difference price is \(<.000025\) in the same units on \([.4,2]\), using R166. This proves the required .745 rate. Above 2 use R166's final argument, needing no positive W. No height beyond the nodal condition was discarded with adverse sign.

### 2. Shift at S

Extend f from \(s\le1.0055\) to \(f_c\) with constant continuation slope .25, and put
\[
 L_c=(f_c(s)-f(S))/(s-S),\quad g_c=f_c^2,
\qquad
 \epsilon_F=e^2-f_*^2+
 \frac{-v[g_c(s)-f_*^2+S(f_c(s)+f(S))L_c]+2B f_* L_c}{s+1/S}.
\]
Thus \(F_{B,c}=F_B(S)+\delta[g_c-e^2+\epsilon_F]\) as in G149. We have \(F_B(S)\ge0\) by V94 since \(B\le.000307,\ \inf f>.48,\ \operatorname{Lip}(f)=.628\). Define
\[
 J_0=\widetilde H-h^2/d_4(sx)-sQ+f^2-e^2+\epsilon_F,\qquad
 \pi(x)=J_0(S,x)/S
\]
and freeze \(\pi\) above .040. At S the last three terms of \(J_0\) sum to \(F'_B(S)/(2S+v)\). We record direct bounds:
\[
\begin{array}{rcl}
 .864v-.005v&\le h(S)^2/(1-vS)-h(1)^2\le1.301v,\\
 -.216v&\le SQ(S)-Q(1)\le-.213v,\\
 -.315v&\le F'_B(S)/(2S+v)\le .315 B .
\end{array}
\]
Indeed \(1-S=v S/(1+S)\), \(h'=-.474,\ f'=.25,\ Q'=1.01042\cdot.474^2+.25^2\) at 1 from the left and differs by less than .000001 on \([S,1]\). Use \(F'_B=2S(f^2-f_*^2)+2f'[(S^2-1)f+Bf_*]\) there. Therefore
\[
 -.000026+.033x^2-1.294 bx\le S\pi\le .000211+.315B,
\]
and \(|\pi|\le.0005\).

For derivatives use
\(J_0=T+(\widetilde H-A_0)-h^2(1/d_4(sx)-1)+\epsilon_F\).
We have \(|T'(S)|<.014\) as detailed below, \(|S'|\le.005\). For the denominator correction the total derivative at S is in \([0,.0087]\). For \(\epsilon_F(S,x)\) substitute \(L_c=.25\); differentiating in v with \(|\partial_v S|\le.5\) gives magnitude \(<.16\) (the bracket multiplying v is \(<.315\) in absolute value and its derivative \(<.54\)). Thus the total angular derivative costs at most .0016. Using (165.1) in this decomposition gives \(|\pi'|\le.018\). The shift is continuous at each knot by interpolation and uniformly Lipschitz, including the limit at zero.

### 3. Secants and conclusion

In G164's T one has \(T'(1^-)=.01316831608\); on \([.999,1]\) we have \(-.6<T''<0\) by \(.49<A_0''<.51\) and the constant slopes there. Thus \(|T'(S)|<.014\), and for \(s\le.999\)
\[
 \frac{T(S)-T(s)}{S-s}\ge
 \frac{.013(1-s)-.014(1-S)}{S-s}\ge.01275 .
\]
This secant lower bound holds also for the intervening interval, and beyond 1 by gluing with the other G164 secants.

The secant of \(J_0-s\pi-T\) is at least
\[
 -.0026-.00067-.00087-.00050=-.00464.
\]
For the second term use monotonicity of h and \(v h^2/.96^2<.00067\) before clipping. For the third, \(L_c\) is .25 on \(s\ge.9\); on each earlier interval \(0\le\partial_s L_c\le(.25-f_c')/(S-s)\le.265\) by the tabulated slopes. Using \(|f_c|\le e(1+s)\) as in G149 gives the bound
\[
 .0004[2e\cdot.25+.25^2+2e\cdot.265+2e^2+.25e]
       +.000614 e(.265+.25)<.00087 .
\]

Since \(J_0(S)=S\pi\), this proves the required secant gain up to the ramp and delay on disjoint intervals. For \(s\le.73\) the ramp replacement costs at most \(.001s/(S-s)<.00271\). For \(s>1.0055,\ y=s-1,\ \lambda=.0055\) the only adverse term in passing from \(F_{B,c}\) back to \(F_B\) is \(v s(f^2-g_c)\), at most \(.475v s^2(y-\lambda)\). Dividing by \(\mathcal D\) gives at most \(.475\cdot.0004(1+1/(8\lambda))<.00451\). The lower margin is therefore at least
\(.01275-.00464-.00451>.0021\), as required. At the node use continuity. This proves (164.1) at every remaining angle.

Combining with G163–164 and G147, \(4(1-EY)\ge0\) strictly unless \(G=K=\mathcal D=0\) almost everywhere, hence a round core. Applying G150 at the infimum of the integer intercepts, this is the absolute, non-knot pressure theorem through **.010**. Any use to identify a larger actual profile interval requires a separate mass-to-pressure bound on that interval.