# G087. Exclude rank sixteen and both outer pressure ranges of rank fifteen on the prospective rank-four arc

Geometry's G83, using [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md), [G085](G085-CHI4-CONTACT-EXCLUSION-RANKS-17-22.md), [R093](R093-CHI4-AXIAL-CURVATURE-SUPPORTS-RANKS-5-22.md), and the improved short-support [R094](R094-CHI4-ADVERSE-NORMAL-CURVATURE-AND-SHORT-SUPPORT.md). The coordinator verified all thirteen R71 covariance quartics and mean-support/diameter brackets, the signed mixed transfer and pressure chord, and independently reran the exact [Python/NumPy integer replay](G087-rational-sign-replay.py), reproducing all [bounds](G087-rational-sign-replay.out). The tight normalized quartic margin exceeds 1.0096e-5 and at most eight bisections are needed. Rank fifteen remains open in the stated intermediate pressure window; rank sixteen is fully excluded.

In rank fifteen the middle pressure window can occur only for larger mass `m < .612584`: `A₁₅(.470) < 1.371874837 < H₄(.612584)` by the same independently checked chi recurrence as G084. This narrower aperture is separate from the higher- or lower-rank conclusions.

## G83. Rank 16 and the two end ranges of rank 15

Under the G81 pressure and mass aperture (81.1), with the separate analogous aperture when classifying lower-knot winners, **rank 16 is impossible and rank 15 requires \(.455<b<.470\)**. No assertion about that open interval in rank 15 is made here. This is the combination of the G82 angular comparison with the signed quadratic support correction from G76. An ordinary compact even-stable winner suffices; no additional free direction is used.

Here \(b_*=b_0\), and G82's input rows are replaced by the following.
 
| n | \(b_0\) | \(b_1\) | h | R | \(y_*\) | \(U_*\) |
|---:|---:|---:|---:|---:|---:|---:|
|16|.4288|.437|2.50|20.4|.04089|3.444|
|16|.437|.448|2.40|19.7|.04407|3.558|
|16|.448|.455|2.35|18.8|.04854|3.709|
|16|.455|.46|2.30|18.2|.05142|3.800|
|16|.46|.465|2.27|17.9|.05345|3.863|
|16|.465|.47|2.24|17.6|.05543|3.922|
|16|.47|.48|2.14|17.3|.05733|3.978|
|16|.48|.4851|2.06|16.8|.06086|4.078|
|15|.43185|.437|2.50|20.1|.03965|3.211|
|15|.437|.448|2.40|19.7|.04153|3.277|
|15|.448|.455|2.35|18.7|.04584|3.420|
|15|.47|.48|2.16|17.1|.05515|3.699|
|15|.48|.50|1.96|16.5|.05931|3.812|

The lower supports use R93, supplemented by R94–95 at .455,.460,.465,.470,.480 (the last only needed for n=15). Here \( .845<P/m<.895753\) by G81 and \(P/m\) decreasing. Note R95 uses its own R94 preliminary radius bound; a larger radius listed in our table is only for weakening the scalar test, not for proving R95. The G82 R71 quartic after \(y=y_*-z\) has ascending coefficients simultaneously greater than \((.00004,17,440,1400,56000)\) on the displayed rows; as before \(R^2y_*\ge n+1\), \(2U_*\le(n+2)b_0[1-d a(y_*)-a(1-dy_*)]\).

### Extra flux and scalar margins

Keep every term and convention of G82, adding to \(C_K\) the polynomial in u
\[
 (r-u)^2\mathcal M(\zeta)+2(r-u)G(KH-1/r)\zeta .
\]
This is simply the additional negative Gaussian surface divergence of \((r-u)^2\zeta X/L\) multiplied by L, since \(\nabla(r-u)=X/r-AX\). The result remains affine in K on the same two segments; both \(\zeta,\eta\) are signed. The pressure quadratic coefficient is unchanged. The ROWS vector scaled by \(10^{-14}\) in G087-rational-sign-replay.py gives \(Y_0,\eta,v,\zeta\) of degrees \(12,12,5,10\) in s, followed by \(k,w,z,\delta\). The G82 Taylor error, normalized radial degree-64 coefficient test, \(J=(r+4)^{14}\), \(r^3J\) denominator clearing, and pressure-endpoint subtraction apply literally. In particular the new term contains neither L nor T and all listed coefficient moduli are below 2.

The only change in the scalar sign calculation is that one now has a quartic in u. For the degree-64 coefficients on each radial half-cell put
\[
 b_j=\binom4j^{-1}\frac{B_i\!\left(r^3J[\xi^j]\,(1+\xi)^4 C_K^*\left(r,\frac{h+r\xi}{1+\xi}\right)\right)}
 {B_i(r^3J)},\qquad 0\le j\le4 .
\]
The \(b_j\) are the degree-four Bernstein coefficients in the angular parameter \(\xi/(1+\xi)\). Whenever the minimum is not already greater than \(10^{-5}\), bisect this angular interval by successive adjacent arithmetic means (de Casteljau). At most eight such levels suffice in every half-cell, pressure endpoint, K and i to have all retained coefficients \(>10^{-5}\); \(B_i(Jv)>.000015\,B_i(J)\) independently. See G087-rational-sign-replay.out, whose third entry in brackets is the angular lower bound and the next integer is maximum depth. The first entry in brackets is the diagnostic for \(\eta\), not required to be positive. To check with only integers, floor the five homogeneous coefficients after multiplication by \(10^{24}\), multiply by \(12/\binom4j\) and round adjacent averages downward as well. This only weakens the lower bound. Thus \(C_K>0\) as in G82, giving the contradiction. These explicit scalar inequalities are still substantial arithmetic; the geometric argument is a comparison, not a proof for arbitrary ranks.
