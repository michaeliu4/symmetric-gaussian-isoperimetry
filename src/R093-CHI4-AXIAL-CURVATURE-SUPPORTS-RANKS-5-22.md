# R093. One-axis curvature and support bounds on the prospective rank-four arc

Rank R94 tests a single axial normal moment while retaining the actual mean-square curvature. It uses [G079](G079-LOEWNER-SHAPE-NORMAL-COVARIANCE-SANDWICH.md) and [R090](R090-COUPLED-LONG-POLE-CURVATURE-RANK-FIVE.md) as well as the pressure ranges in [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md). The coordinator independently verified the derivative monotonicity in the true (unknown) pressure, all eighteen exact interval polynomial signs with the square root rounded **up**, and the four coupled rank-five polar/AM–GM rows. These are support and moment restrictions only, not profile exclusions.

## R94 (Rank). A one-axis scalar obstruction and a coupled refinement

**Direct support bound.** In rank \(n=d+1\ge5\) take a smooth compact centrally symmetric convex stationary core, ordinarily even volume-stable, \(H=u-b,\ b\ge b_0>0\), in R71 notation. For an axis \(e\) along the longest pole \(L\), write \(m_e=E\nu_e^2,\ t_e=E x_e\nu_e,\ Q=E|A|^2\). If \(L\ge L_0>3\sqrt3\) with \((n+1)/L_0^2\le.08\), set \(z=L_0\sqrt{m_e}\). The following **necessary** scalar inequality saves the curvature dependence of the directional trace:
\[
 b_0\le z\le\sqrt{n+1},\quad y=z^2/L_0^2,\quad B=3-(z-b_0)^2/d,\quad I=1+2y,\quad
 b_0^2 I(I-By)-y(1-y)B^2\le0.                                   \tag{94.1}
\]
Indeed \(u\ge L_0|\nu_e|\) by the two poles, so \(z\le\|u\|_2\le\sqrt{d+bU}\le\sqrt{d+2}\) by R27 and dilation. The covariance upper and R91's directional lower are
\[
 t_e^2\le y(1-y+bt_e),\qquad t_e\ge b I/(3-Q).
\]
In particular \(t_e>b_0/3\), \(bt_e\le bU\le2\), so \(3y>b_0^2/9\) and \(z>b_0\). Now \(Q\ge E(u-b)^2/d\ge(z-b)_+^2/d\). For fixed \(z\), \(s/(3-(z-s)_+^2/d)\) increases for \(s\ge0\) since \(z^2\le d+2<3d\). To avoid **any** assumption on the unknown pressure in the covariance upper, put \(D_s=3-(z-s)_+^2/d\) and
\[
 F(s)=\frac{s^2 I(I-D_s y)}{D_s^2}.
\]
It is increasing on \(s\ge0\): the numerator of the derivative after removing \(sI/D_s^3\) is
\(2(I-D_sy)D_s-(2I-D_s y)s D'_s\).
For \(s<z,\ y\le(n+1)/L_0^2\le .08\) in the table below, \(D_s\ge3-(d+2)/d\ge1.5,\ sD'_s\le z^2/(2d)\le.75\); hence \(2(I-D_sy)/(2I-D_sy)\ge .85\) and the sign is positive. For \(s\ge z\) it is immediate. Since \(I/D_b\ge y\), we have \(F(b_0)\le F(b)\le t_e^2-bt_ey\le y(1-y)\), proving (94.1).

For the following pressure floors the respective **strict upper** radii follow. No mass or upper pressure bound besides R27 is used. In row order \(n=5,\ldots,22\), the pairs \((b_0,L_0)\) are

    5 0.5015 9.3
    6 0.487 10.5
    7 0.476 11.5
    8 0.467 12.5
    9 0.4595 13.4
    10 0.4533 14.3
    11 0.4478 15.1
    12 0.4431 15.9
    13 0.4389 16.7
    14 0.4352 17.5
    15 0.4318 18.2
    16 0.4288 18.9
    17 0.426 19.6
    18 0.4234 20.2
    19 0.4211 20.9
    20 0.4189 21.5
    21 0.4169 22.1
    22 0.415 22.7

For the check take the final polynomial in z of (94.1) on each quarter \([i/4,(i+1)/4]\) intersecting \([b_0,\sqrt{n+1}]\) in positive length. The least Bernstein coefficient of degree 12 is above .000026 simultaneously (smallest in rank 12). These are simply evaluations of the eight powers, using for \(z^j\) the coefficient \([X^j](1+iX/4)^{12-k}(1+(i+1)X/4)^k/\binom{12}j\) at index k.

**Coupled alternative for rank five.** For long-axis compensation in the χ₄ comparison, use rank five with b restricted to the indicated strip. If the circumradius exceeds or equals the corresponding threshold \(L_*\), then
\[
 E\left[\frac{\gamma}{\lambda}(q-.75)+v_*-(u-2)^2\right]<0.
\]
This is an averaged inequality, not an exclusion of the longer radii. Use R91 with \(B_0=2.25,\ c=2,\ x=.32\) and second split at 1.6, writing \(Q_{\rm aux}(s^2)=a_1+a_2/(1+g s^2)\). The columns are pressure strip, \(L_*,\gamma,\lambda,v_*, y,\eta,v,a_1,a_2,g\).

    [.5015,.515] 8.2 .1128 .1328 .128 .035 .129 .13 .0887 .0952 .8270
    [.515,.523]  7.9 .1162 .1353 .128 .038 .135 .13 .0939 .0985 .8572
    [.523,.540]  7.8 .1194 .1380 .147 .039 .137 .15 .0954 .0999 .8734
    [.540,.577]  7.6 .1265 .1425 .146 .043 .141 .15 .0987 .1027 .9011

The R71 quartic at the lower pressure endpoint gives \(m_e>y\); the respective constant terms in the displacement expansion exceed .0588, .0188, .0633, .0290, all other coefficients exceed 67. As \(m_e\le6/L_*^2\), the AM–GM loss is below .000243, .000229, .000315, .000531 respectively, each less than \(\lambda(v-v_*)\). We have \(\eta<1/(L_*-b_-)\) and the hinge ratio exceeds .23 in every row, sufficient for R91. The four R70 minimum coefficients simultaneously at the two pressure endpoints exceed

    .03736, .58283, .57229, 1.01408
    .04022, .42239, .53670, 1.17285
    .03738, .32092, .46826, 1.28243
    .04694, .10486, .67955, 1.48286.

Apply R91, retaining the ordinary square in place of its positive part.


Exact degree-twelve Bernstein minima (decimal displays):

```json
[[5,0.0007415482382885397],[6,0.0033840723945693435],[7,0.0012914852583303309],[8,0.0018037943942454723],[9,0.0007735971887992243],[10,0.0012963064540958517],[11,0.00019065586949894664],[12,0.00002627063807253706],[13,0.0005865135931225132],[14,0.0016450929051455639],[15,0.0010822249668539933],[16,0.0010526674480613376],[17,0.0013319653319876648],[18,0.0001783026302137005],[19,0.0011186864567023142],[20,0.0005802197460864048],[21,0.0003953030819237931],[22,0.00032083455959190134]]
```

Independent rank-five checks (endpoint minima, AM–GM loss and budget, quartic):

```json
[{"vv2":[[0.037364514450839076,0.6284230156311393,0.5722961305088483,1.0140857928575648],[0.06129273787173581,0.5828306832814348,0.9871495894991531,1.0149065851024939]],"loss":0.00024264318114009938,"lossbudget":0.0002656000000000002,"quart":[0.05883290376615914,88.1258681709448,642.3074698003695,1583.7524958921838,1353.883537821232]},{"vv2":[[0.04022227018980647,0.4494398326517256,0.5367082156082594,1.1728544717563725],[0.05480113601403134,0.4223930768585175,0.775132345269886,1.173445853308164]],"loss":0.0002285325681275597,"lossbudget":0.00027060000000000023,"quart":[0.018840279654337263,80.08566473593062,591.272190624564,1483.3467011028372,1301.2182109529645]},{"vv2":[[0.03738523991827599,0.37849596570487004,0.46826979513997297,1.2824351551984963],[0.0648288,0.32092741657130414,0.9503089370422991,1.2838074830167536]],"loss":0.00031470034640116736,"lossbudget":0.0004140000000000004,"quart":[0.06333136725653625,76.59544863641754,566.4644661580454,1431.4331275148156,1271.9153873995078]},{"vv2":[[0.04694846,0.2304518692569765,0.6795543632342864,1.4828607202079798],[0.09619884024691358,0.10486977883493082,1.5790985707477914,1.4863406552602036]],"loss":0.0005301271175565604,"lossbudget":0.0005700000000000004,"quart":[0.02900170679855144,67.87369674289162,510.20287618106994,1319.557794238683,1213.914951989026]}]
```
