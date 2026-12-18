# Ordinary pressure cutoff and rank thirteen

The scalar induction has passed independent internal review under [the ordinary orientation cutoff](R053-054-QUARTER-MASS-STRIP-RANGE.md), [the compact rank-three cost bound](R055-056-RANK-THREE-PRESSURE-AND-STRIP-RANGE.md), [R43](RANK-R043-PRESSURE-INDUCTION-THROUGH-TEN.md) and [R44a gluing](RANK-R044-RANK-ELEVEN-PRESSURE.md). The bound is not the exact rank-thirteen profile.

## R48. Conditional scalar induction through rank thirteen

**Hypotheses.** Use R44a and its inputs, replacing the projection and rank-three high-pressure estimates by the following two statements:
* ordinary minimizers cannot have indefinite \(T\), \(V>0\) and \(\mu>.955\) in dimensions up to 13 (Reflections R53);
* smooth compact convex three-dimensional exteriors as in R45 satisfy \(P-\mu(m-.5)>B_2(\mu)\) for \(.955<\mu\le1\) (Reflections R55).

The scalar argument does not itself prove either statement. Under these inputs, the supremum \(a_*\) in R44a is at most .955, by exactly the same orientation and essential-rank split as in R46. The use of \(W_n^*\) and the two pressure obstacles of R44a is unchanged. The following argument omits the signed-test step of Reflections R48.

For \(3\le n\le13\) take
\[
 (p_3,\ldots,p_{13})=(2.30,\,2.60,\,2.84,\,3.03,\,3.20,\,3.34,\,3.47,\,3.58,\,3.68,\,3.78,\,3.86).
\]
In (43.3) and R43 §5 set \(b_3=.955\), retaining \(b_n=2/\sqrt{n+1}\) for \(n>3\), and use
\[
 H(s)=\rho_{13}(R_{13}(-\min(s,.955))),\qquad
 Z(s)=F_{13}(R_{13}(-\min(s,.955))).
\]
The common tail exponent is \(h_{13}\) until .955 and zero thereafter. The original comparison and overlap arguments apply: \(a_3<.807<b_4\), \(a_{n-1}<b_n<\sigma_n<b_{n-1}\) for \(4\le n\le13\), and \(G_3\) is constant between .955 and \(\sigma_3\). Corresponding \(L_n\) are convex, now affine on \([.955,\sigma_3]\).

**Disk comparison by a tangent.** On \([0,.955]\), the ratio \(G_3/\rho_2(R_2)\) increases since \(p_3>2\) and then \(\alpha_3=\alpha^{\rm rad}_{p_3}(a_3)<\alpha^{\rm rad}_2(a_3)\). At .955 we have \(G_3<.44069\) and \(\rho_2(R_2)>.45105\), so it suffices by R43 §3 to compare the actual obstacles from .955 on. On \([.955,\sigma_3]\), \(L_3(\mu)=G_3(.955)+\mu(1/2-T_3)\). Using the tangent of \(B_2\) at .99 gives
\[
 B_2(\mu)-L_3(\mu)\ge\rho_2(R_2(.99))-G_3(.955)+\mu[T_3-m_2(.99)]>.0019,
\]
by \(\rho_2(R_2(.99))>.44015,\ m_2(.99)<.27327,\ T_3>.27587\). On \([\sigma_3,\infty)\), \(L_3=B_1\le B_2\) by the single crossing of sphere pressure arcs (Rank R35) and \(B_2(1)-B_1(1)>.00028\). Alternatively on this last interval through 1.1 the same inequality follows since \(B_2'-B_1'=m_1-m_2>0\) there (use \(m_1(1.1)>.271,\ m_2(1.089)<.247\)); for larger arguments use R43 §3.

**Enclosures.** The following entries have the same definitions and error radii as R43 §5. For the CDF evaluations with \(z\le7\), take the series through term 48 with the tail bounded by the last term times \((7/49)/(1-7/49)\). All \(J_n<.992\) and \(M_n<.598\); accumulated join error is below \(22\cdot10^{-7}\).

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.0896319|−39.2|56.8|.2758753|−.0002101|
|4|.9157651|−8.5|10.7|.2917568|−.0001922|
|5|.8289540|−10.0|4.4|.3133268|−.0001363|
|6|.7653856|−3.8|7.7|.3300873|−.0001602|
|7|.7150769|−2.4|7.1|.3435738|−.0001155|
|8|.6740875|−2.5|5.6|.3547024|−.0001338|
|9|.6394484|−3.4|3.7|.3640878|−.0001045|
|10|.6098241|−1.6|4.6|.3721335|−.0001183|
|11|.5839561|−2.5|3.0|.3791303|−.0001240|
|12|.5611104|−3.7|1.4|.3852879|−.0000748|
|13|.5408451|−2.8|1.8|.3907571|−.0000975|

The final enclosures of radius .000005 have centers
\[
 m_{0,13}(0)=.5473878,\qquad m_{0,13}(.1634)=.4999617,\qquad G_{13}(.1634)=.5642142 .
\]
All \(D_n<0\). The same minimum-ratio argument as R43–44a therefore gives conditionally
\[
                         I_{13}(.5)>.564209>1/\sqrt\pi.
\]
This excludes dimension-free half attainment in ranks at most thirteen, not all finite ranks. It gives neither the sharp value of \(I_{13}(.5)\) nor the full prescribed-rank conjecture.