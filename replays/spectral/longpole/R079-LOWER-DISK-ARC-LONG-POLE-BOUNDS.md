# R079. Additional long-pole bounds for the lower disk arc

Under exactly the hypotheses of [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md), for the listed ambient dimension n and pressure aperture, \(L<L_0\) holds. This is the same analytic R71 coordinate test with different rational parameters, not by itself an exclusion of any stationary competitors.

| row | \(n,\ [\mu_-,\mu_+],\ L_0\) | \(y_0,b_0\) | U bracket | \(c,v\) | \(\eta,\lambda\) | \(a_1,a_2,a_3\) | split x |
|---|---|---|---|---|---|---|---:|
|1|5, [.702,.73], 6.5|.101, 2.488|[1.975,2.399]|1.95,.32|.172,.109|.123,.116,.740|.39|
|2|5, [.75,.77], 5.4|.135, 2.403|[2.184,2.422]|2.05,.24|.215,.135|.136,.140,.497|.52|
|3|6, [.687,.707], 7|.111, 2.368|[2.32,2.618]|2.15,.34|.158,.092|.123,.119,.684|.41|
|4|6, [.73,.756], 5.6|.145, 2.30|[2.539,2.646]|2.35,.17|.205,.136|.130,.159,.406|.59|
|5|4, [.72,.759], 6.2|.093, 2.614|[1.652,2.153]|1.63,.28|.182,.126|.113,.098,.766|.34|
|6|4, [.78,.80], 5.2|.127, 2.531|[1.849,2.178]|1.73,.26|.226,.146|.133,.122,.621|.44|

Indeed the R077 test applies with the split .58 replaced by x (retaining 1.6 as the second split); \(\eta<1/(L_0-\mu_-)\). In each row except 5, \(2U(U-\mu_+)>d\) on the bracket. In row 5, completing the square shows that replacing the actual pressure by \(\mu_+\) can underestimate the variance numerator by at most \([d/2-U(U-\mu_+)]_+^2\le .024764^2<.00062\), less than its .0726 margin (correction from Transport). Here are strict lower bounds for the smallest coefficients of the quartic in z, the variance polynomial at \(\mu_+\) in U, and the four polar sign polynomials of R71 simultaneously at both pressure endpoints, in that order:

| row | quartic | variance | four signs |
|---|---:|---:|---|
|1|.0083|.0113|.0265,.071,.272,.391|
|2|.0062|.0195|.0133,.048,.109,.071|
|3|.00094|.0784|.0553,.067,.576,.282|
|4|.0067|.0673|.0194,.0046,.191,.0037|
|5|.024|.0726|.0888,.158,.721,.410|
|6|.0064|.2587|.0530,.066,.467,.163|

For \(n=7,\ .676\le\mu\le2/\sqrt8\), use \(y_0=.121\); the quartic at \(y=y_0-z\) has ascending coefficients above \((.0022,8.95,95.36,508,2880)\), so \(L^2<8/.121\), in particular \(L<8.14\).
Independent exact checks reproduced the quartic, variance, and four polar rows at every aperture endpoint, including the corrected row-5 variance slack; the final rank-seven trace cutoff was checked as well.

