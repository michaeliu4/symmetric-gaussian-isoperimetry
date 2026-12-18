# R103–104. Necessary circumradius and support bounds for rank-five contacts

These are scoped pressure and support bounds only. The coordinator independently reran 23 long-radius and 14 short-support rows. [Integral replay](R103-104-chi5-support-replay.js) · [Output](R103-104-chi5-support-replay.out).

## R103 (Rank). Direct χ₅ aperture, long side

Use R94's smooth compact centrally symmetric convex core, ordinarily even stable with \(H=u-b\). The following long-radius bounds are valid on the separate hypothesis \(b\ge b_0\) in each row; the reason for these particular floors is the χ₅/χ₆ crossing contact reduction (see G87, not assumed in the proof). Columns \(n,b_0,L_0\); conclusion \(L<L_0\).

    6 0.4492 11.3
    7 0.4382 12.5
    8 0.4293 13.6
    9 0.422 14.6
    10 0.4157 15.6
    11 0.4104 16.5
    12 0.4057 17.4
    13 0.4016 18.3
    14 0.3979 19.1
    15 0.3945 19.9
    16 0.3915 20.7
    17 0.3888 21.5
    18 0.3863 22.2
    19 0.384 22.9
    20 0.3818 23.7
    21 0.3798 24.3
    22 0.378 25
    23 0.3762 25.7
    24 0.3746 26.3
    25 0.3731 27
    26 0.3716 27.6
    27 0.3703 28.2
    28 0.369 28.8

Indeed all satisfy \(L_0>3\sqrt3,\ (n+1)/L_0^2<.08\), so the directional stability and covariance obstruction of (94.1) applies. As there, in the scalar variable \(z\in[b_0,\sqrt{n+1}]\) set \(y=z^2/L_0^2,\ B=3-(z-b_0)^2/(n-1),\ I=1+2y\). The degree-12 Bernstein coefficients of \(b_0^2 I(I-By)-y(1-y)B^2\) on every quarter \([i/4,(i+1)/4]\) meeting that interval in positive length exceed .000056, contradicting (94.1) if \(L\ge L_0\). Minimum about .00005656 in rank 19.

## R104 (Rank). χ₅ short support via signed normal

For \(L\le29,\ .369\le b\le b_+,\ .895\le p=P/m\le.92265\), a compact smooth centrally symmetric convex core stationary with \(H=u-b\) has every support radius strictly bigger than the tabulated \(R\). In particular R103 supplies the radius hypothesis on all its strips. No lower curvature estimate, stability or rank restriction in this lemma. Columns \(b_+,R,10^{10}(A_1,\ldots,A_{10},H_1,\ldots,H_5)\) as in R95.

    0.37 2.73 14283428453 22051991014 10144988346 36453735610 68808712083 -621440631094 1751640845825 -2500000000000 1809440361628 -531527157505 14570 688202587 -7054991283 20638986900 -10986732362
    0.38 2.66 13506554635 19183280007 12618835077 6034394511 150892796399 -762914754079 1867020351804 -2500000000000 1742715181136 -498130608994 5178 458060661 -5132093146 16419240851 -9109396187
    0.39 2.58 12582021698 17114371790 6138275561 13862470714 133948518663 -743968936671 1858698445918 -2500000000000 1734456453921 -490867642902 1421 435598743 -3742092730 7452745708 4852956731
    0.4 2.48 11458745160 13926328891 9742060027 -30339450638 279626469063 -1016361936206 2091360601633 -2500000000000 1603232275789 -429296001598 6076 303402908 -2465357545 3818299118 7321491935
    0.41 2.4 10625931830 11713728706 12533831574 -60230536426 356721699195 -1122235725902 2161091346433 -2500000000000 1573453397055 -416083403372 3704 103436561 -98417744 -5010335411 18326027152
    0.42 2.31 9711202103 9949682343 7958190834 -48935435546 355933172106 -1185943382291 2249168126859 -2500000000000 1507670266636 -382619161974 5316 343704898 -3121707956 7524598634 -890777961
    0.43 2.23 8951390028 8315408907 8923677644 -65245047291 411303420247 -1286881929814 2332308478567 -2500000000000 1464038409796 -362558654559 3738 310407556 -2835154271 6950077340 -1247960119
    0.44 2.15 8221420091 7120361381 6561122903 -65429066761 434557507753 -1356083930817 2401836283068 -2500000000000 1421203283195 -341861627266 3093 486953097 -4367364163 11549774639 -7425501923
    0.45 2.07 7523192563 5973919230 5898796295 -67233707013 437410734715 -1359024876707 2405828013253 -2500000000000 1415100728514 -338085224819 3303 370570249 -3243698688 8070595683 -3734057952
    0.46 1.99 6856200215 5077371951 2684986342 -51519940536 390057177071 -1261143184770 2246904511880 -2325317647581 1307277209612 -309528634002 4496 495002533 -4588152547 13077972251 -11114255258
    0.47 1.91 6220206404 3884645003 6841079777 -77566256447 460160661411 -1365879008216 2330191670347 -2342860231935 1287261725355 -298942577693 6741 360628299 -3260358333 8787027712 -6121591974
    0.48 1.85 5779441750 3049568227 10489213228 -101084661711 530227528253 -1497157724595 2500000000000 -2486914656392 1357144608331 -313609744208 2902 241098057 -2067489798 4864653539 -1399563421
    0.49 1.79 5349825112 3184679072 618474911 -52601712402 409492878121 -1301789749162 2253561198233 -2260669637726 1233381850312 -283334138922 323 606536947 -5427095266 15544384275 -15025666226
    0.502 1.706 4761684783 2319052603 4089243529 -71888650805 453541538108 -1347799648618 2259130126097 -2220676187596 1192727972555 -270502686122 3273 471878521 -4167283732 11627262025 -10506866355

Use the exact R95 signed adjoint identity on the putative short coordinate \(s=x\cdot e,\ z=\nu\cdot e,\ |s|\le R\). Thus \(t=s/R,\ x_0=t^2,\ a=s(1+\sum A_i x_0^i),\ h=\sum_{j=1}^5 H_j(t^{2j+1}-t^{13})\), and
\[
 E[1+sa-a'+a'z^2-(ba+psM(s))z+z\{h''(1-z^2)-h'(s-bz)+qh\}]=0.
\]
By symmetry take \(t\ge0\), where \(h\ge0\) by the check below. Write \(\epsilon=\operatorname{sgn}z\). For positive sign substitute \(q=0,\ p=.92265,\ M=\sum_{i=0}^9 s^{2i}/(2i+1)!!+1.6s^{20}/21!!\) for a lower bound (tail ratio \(\le2.73^2/23<3/8\)). For negative sign substitute \(q=841(1-z^2),\ p=.895\), same polynomial M with 1 instead of 1.6. This too is a lower bound since \(sz\le0\) implies \(q\le H^2\le L^2(1-z^2)\). Check both \(b=.369,b_+\) by affinity. On \(|z|=tv\) divide by \(t^2\) in variables \(x_0,v\); on \(t=|z|w\) divide by \(z^2\) in variables \(z^2,w\), replacing \(x_0^i v^j\) by \((z^2)^i w^{2i+2-j}\). The degrees \((14,9),(14,24)\) and the eight equal subdivisions in the first variable and knots \(0,.50,.78,.90,.96,1\) in the second give simultaneous strict lower Bernstein margins in row order:

    .01456 .00517 .00142 .00607 .00370 .00531 .00373
    .00309 .00330 .00449 .00674 .00290 .000323 .00327

The degree-14 coefficients of \(h/[t^3(1-x_0)]\) on those eight intervals exceed \(3\cdot10^{-8}\). This contradicts the zero expectation since the two-coordinate pair cannot vanish identically. All tests are rational binomial expansions only. Like R103 these are necessary contact bounds, not a profile comparison.
