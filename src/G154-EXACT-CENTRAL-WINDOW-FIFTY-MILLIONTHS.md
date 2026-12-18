# G154. Integration of G153 and effective central half-window

Use the hypotheses of G145 and B088 on an actual ordinarily stable smooth compact convex essential core at \(0<b\le.00270\). In probability normalization put \(c=1/\sqrt\pi,\ m=1/2+\Delta\), and use G150's
\(C=\inf_{j\ge1}\max_r[\rho_{j+1}(r)+b(F_{j+1}(r)-1/2)]\). The perimeter satisfies
\[
                          P_{\rm Gauss}+b\Delta\ge C ,
\]
strictly unless the core is round. Consequently:

1. For \(0<\Delta\le.00005\), the dimension-free profile equals the minimum chi profile, and every finite attainer is a centered ball in a winning rank times free axes. At \(\Delta=0\) the value and nonattainment are B053.
2. For every prescribed integer \(N\ge177777778\) the exact value is \(\min_{1\le n\le N}j_n(m)\) throughout \(0\le\Delta\le.00005\). For these N the equality \(I_N(m)=I_\infty(m)\) also holds at larger masses \(m<1\), without identifying the dimension-free profile inside any remaining gap. Use complements for masses below half.

## Check of the modified interface

Read B088 with \(P_1\) replaced by **Q** of G153 and the same ramp. To the left of 1,
\(Q-\bar P=-.00273\int_s^1t g(t)^2 dt\ge-.000216\) by direct polynomial integration, so the left Kato certificate is unchanged. To the right \(P(1)\ge.1347\) and \(Q'\ge.607^2\) beyond \(1+\lambda\) with \(\lambda=.002\). The angular price is unchanged since \((x_0,|\pi'|)\le(.030,.013)\) componentwise. The clipping bound remains valid: \(s>4\) now has \(h=.3197596\), so
\[
 b h^2/.9892+.032 b<.00037<.00078 .
\]
Although \(h'\) persists up to 4 instead of 3.4, \(Q'=(1+.00273s)h'^2+f'^2\) pays \(h'^2/d_4(s)+f'^2\) up to 4 and \(h'\) vanishes thereafter, exactly as V105 requires. Thus the geometry still gives the B088 gain \(E[(w+.00002)G+.008K]\) and \(D_L\le.00002G+.00078{\cal D}\) in V94 notation; here B088's \(w=.006+.066\min(q,1)\), W is G153's full-through-two exponential weight.

G150's argument supplies \(c\le C\le c+.3b^2\) and every nodal height condition. Use G153's pointwise inequality with B088 (88.1), retaining the ordinary centered stability and regression identity of G147 §3. Since \(f_*^2\le.607^2\), we obtain
\[
 4(1-EY)\ \ge\ .003\,E[(w+W)G+.008K+.0001{\cal D}].
\]
Hence \(EY\le1\), with equality requiring roundness by the parallel-shape argument of G147. The normal area inequality and positivity of \(C\pm b/2\) give the pressure conclusion just as in G150 §1.

## Application

Do not presume that a prescribed competitor can always attain \(P_{\rm Gauss}+b\Delta\le C\). As in G150, this is applied directly only to the **dimension-free** attainers. G152 ensures every supporting pressure there satisfies \(b\le53\Delta\le.00265<.00270\) on the claimed interval, including its endpoint. Now G150 §2, with \(\Delta_0=.00005\) and \(4/(9\Delta_0^2)=177777777.77\ldots\), yields both assertions, using the ordinary fixed-dimension B038 propagation for the central part of assertion 2. This is not a proof for all dimensions or all masses.