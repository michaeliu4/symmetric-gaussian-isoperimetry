# Rank R57. Conditional sixteenth-rank joins

This is a scalar implication only. Take all geometric and width inputs of R52, but require instead the following caps for ordinary realizations of the indicated essential ranks:
* compact convex rank three: \(\mu\le.897\);
* compact convex rank four: \(\mu\le.884\), by Rank R53 and Reflections R39.

In particular the first input is stronger than R52 and is **not** proved by Rank R54–55. Those give the two-pole estimates through pressure .896, while the corrected cost comparison in this range remains a separate step.

Let \(b_3=.897,\ b_4=.884,\ b_n=2/\sqrt{n+1}\) for \(5\le n\le16\). Repeat R52 replacing rank 15 by 16 everywhere in the common tail \(H,Z\). The gluing condition \(a_*\le\max(b_n,.86)\) and the strict lower-test argument are unchanged, including rank four: it is now the gluing pressure, not Reflections R39 alone, which drops its exponent to zero immediately above \(b_4\). Put
\[
 (p_3,\ldots,p_{16})=(2.5891,\,2.9555,\,3.2343,\,3.4647,\,3.6617,\,3.8335,\,3.9858,\,
 4.1222,\,4.2456,\,4.3582,\,4.4614,\,4.5567,\,4.6451,\,4.7273).
\]
Now \(a_{n-1}<b_n<\sigma_n<b_{n-1}\) for \(5\le n\le16\). For \(n=4\) the modified overlap is
\[
 a_4<b_4<a_3<.892<\sigma_4<b_3 .
\]
This still gives \(\sigma_4\) on the middle arc of \(G_3\), so the same recurrence applies. In comparing \(G_4/G_3\), the exponent of \(G_4\) between \(b_4\) and \(a_3\) is now zero, strictly smaller than the radial exponent of \(G_3\), so monotone order also persists.

The disk comparison uses \(G_3(.897)<.45850<.46859<\rho_2(R_2(.897))\). On \([.897,\sigma_3]\) the tangent of \(B_2\) at .933 yields
\[
 B_2-L_3>.45779-.45850+.897(.29250-.29160)>.00009 .
\]
Before .897 use backward propagation, and beyond \(\sigma_3>1\) use \(B_1\le B_2\), exactly as in R52.

The enclosures use R43 §5's conventions; use R48's CDF series through term 48 with \(z\le8\) and geometric tail ratio \(8/49\), and the same normalized coefficients and evaluation radii. Here \(J_n<.995,\ M_n<.600\) and the join rounding contribution is below \(28\cdot10^{-7}\).

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.0526307|−62.9|33.7|.2925103|−.0000197|
|4|.8953964|−31.9|22.9|.2930007|−.0000203|
|5|.8350838|−7.7|6.4|.3111473|−.0000197|
|6|.7691939|−3.2|8.0|.3276750|−.0000202|
|7|.7178627|−6.2|3.0|.3410126|−.0000198|
|8|.6760870|−4.7|3.2|.3520492|−.0000200|
|9|.6410757|−2.0|4.8|.3613687|−.0000198|
|10|.6111134|−2.2|3.8|.3693692|−.0000200|
|11|.5850550|−2.4|2.9|.3763323|−.0000202|
|12|.5621015|−1.8|3.0|.3824626|−.0000199|
|13|.5416720|−1.9|2.4|.3879127|−.0000201|
|14|.5233274|−2.8|1.2|.3927989|−.0000200|
|15|.5067328|−1.1|2.6|.3972118|−.0000198|
|16|.4916242|−.9|2.5|.4012227|−.0000201|

All \(D_n<0\), and the final centers of intervals of radius .000005 are
\[
 m_{0,16}(0)=.5423271,\quad m_{0,16}(.1468)=.4999721,\quad
                    G_{16}(.1468)=.5642041 .
\]
Thus under the stated hypotheses one obtains \(I_{16}(.5)>.564199>1/\sqrt\pi\). This remains conditional on the rank-three cap and on the earlier pressure inputs, and gives no sharp fixed-rank values.


Update after independent review: the needed ordinary rank-three cap is supplied by Reflections R61 (exclusion from .896 to .913), R60 and R55/R58. The rank-four .884 cap was already supplied by Rank R53. The fourteen joins and final enclosures were independently checked; the claim remains conditional on the earlier stated ordinary width framework. This does not give the exact rank-sixteen profile.
