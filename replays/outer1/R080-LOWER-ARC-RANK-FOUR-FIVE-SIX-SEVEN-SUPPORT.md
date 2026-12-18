# R080 (Rank R75). Lower support-test parameters for a possible .655 disk benchmark

Use the notation, hypotheses, proof, and ordered sign tests of [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md) and [R079](R079-LOWER-DISK-ARC-LONG-POLE-BOUNDS.md). The following rows give \(L<L_0,\ 3-Eq<b_0\) under the listed pressure apertures (no mass constraint).

| row | \(n,\ [\mu_-,\mu_+],\ L_0\) | \(y_0,b_0\) | U bracket | \(c,v\) | \(\eta,\lambda\) | \(a_1,a_2,a_3\) | split x |
|---|---|---|---|---|---|---|---:|
|1|4, [.692,.72], 7|.082, 2.646|[1.569,2.13]|1.6,.36|.158,.102|.100,.086,.692|.30|
|2|4, [.735,.75], 5.65|.101, 2.592|[1.701,2.148]|1.69,.26|.203,.137|.127,.112,.771|.38|
|3|4, [.759,.78], 5.2|.114, 2.56|[1.778,2.166]|1.72,.25|.225,.143|.136,.121,.652|.43|
|4|5, [.672,.702], 7|.085, 2.54|[1.851,2.382]|1.90,.36|.158,.097|.116,.104,.770|.34|
|5|6, [.657,.687], 7.5|.091, 2.431|[2.162,2.606]|2.10,.40|.146,.085|.116,.109,.733|.36|
|6|5, [.72,.73], 6.2|.112, 2.457|[2.051,2.399]|1.95,.30|.182,.113|.127,.119,.680|.41|

Here \(2U(U-\mu_+)>d=n-1\) on rows 2–6; in row 1 the error of using \(\mu_+\) in the eliminated variance numerator is at most \([d/2-U(U-\mu_+)]_+^2<.168^2<.029\) by completing the square, below the .816 margin. As before \(\eta<1/(L_0-\mu_-)\). All coefficient lower bounds are strict; the last four columns grouped below hold simultaneously at both endpoints. The Bernstein convention and directions of the powers are precisely those of R73 with first split x and second split 1.6.

| row | quartic | variance at \(\mu_+\) | four polar signs |
|---|---:|---:|---|
|1|.0078|.816|.101,.288,.793,.232|
|2|.0032|.075|.0288,.105,.278,.431|
|3|.0024|.0848|.0126,.080,.093,.199|
|4|.0186|.102|.0253,.075,.093,.437|
|5|.0105|.0379|.0344,.066,.202,.369|
|6|.0110|.0406|.0437,.047,.437,.267|

For \(n=7,\ .646\le\mu\le 2/\sqrt8\), use \(y_0=.099\); the quartic at \(y=y_0-z\) has ascending coefficients above \((.0078,12.97,158.35,894,3000)\), hence \(3-Eq<2.326,\ L^2<8/.099,\ L<9\).

**R75a.** Two more rows in rank four, with the identical notation and \(2U(U-\mu_+)>d\).

| row | \(n,\ [\mu_-,\mu_+],\ L_0\) | \(y_0,b_0\) | U bracket | \(c,v\) | \(\eta,\lambda\) | \(a_1,a_2,a_3\) | split x |
|---|---|---|---|---|---|---|---:|
|7|4, [.73,.735], 5.85|.098, 2.60|[1.684,2.139]|1.68,.26|.195,.13|.12,.11,.75|.36|
|8|4, [.745,.75], 5.50|.106, 2.58|[1.732,2.148]|1.70,.25|.21,.14|.13,.11,.70|.39|

The six coefficient minima as in R75 are respectively above \((.0153,.0568,.0537,.102,.455,.360)\) and \((.0060,.0310,.0449,.072,.297,.288)\).

Independent exact calculation reproduced all eight nonzero quartics, variance coefficients and both endpoint polar tests. The simple covariance cutoff quartic for rank seven was also checked. These are support and trace bounds, not an exclusion by themselves.
