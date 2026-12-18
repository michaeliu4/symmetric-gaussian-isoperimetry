# R190. A quadratic angle patch for the unblended low trial

Use V109–110 on the pressure range \(.065\le b\le.10\), writing \(B=ab\in[b^2/2,b^2],\ e=.49,\ f_*=e+.22(\sqrt{1-B}-1)\). This is a scalar input on
\[
                .165\le x\le .30,\qquad 0<s\le1.70.
\]
Use only V109's low functions \(h=h_L,f=f_L,P=P_L\), including the **.0065** term from V101 in \(sP_0\). With \(F_x=4(1-Y_x)\) (single real power), \(v=bx,\ S^2+vS=1,\ \delta=s^2+vs-1,\ {\cal D}=(s+1)(s-S)^2\), one has
\[
 F_x-\delta[h^2/(1-vs)+sP]+(s^2-1)(f^2-f_*^2)+2Bf_*(f-f_*)
 \ge .12(x-b)^2+.0065{\cal D}+.02(s-1)_+^4.                         \tag{190.1}
\]
In particular this reserves .02 above the .10 coefficient needed for N since \(u_*\ge b\). It leaves the full angular rebate untouched, but does not pay the blending/hinge costs on its own.

## 1. Keeping angle quadratic rather than freezing the radial operator

Put \(w=(x-.165)/.135,\ \beta=10b\). In each of the L,R blocks of the following table the three groups are ordinary Bernstein coefficients of **degree 2 in w**. In each group the rows multiply \(1,\beta,\beta^2\) respectively. Within each row the entries are Bernstein coefficients in \(z=s\) on the left (degree 12) and \(z=(s-1)/(s+1)\) on the right (degree 9). Divide the L block by \(10^8\), R by \(9\cdot10^8\). Call the resulting piecewise function Q.

```
L
-165686000 -165686000 -161400055 -152825714 -140388188 -124818497 -107358228 -88861738 -70028739 -51388398 -33250846 -15779240 902535
0 0 -1600 12768 102747 128969 372022 461906 510360 524933 569456 555742 532265
210000 210000 221763 247663 267903 338491 318000 331437 348287 369362 343982 336515 321757

-165686000 -165686000 -161402312 -152816981 -140435005 -124605945 -107307949 -88312277 -69550775 -50791596 -32567046 -15066194 1631062
0 0 4309 -17933 402992 -317740 1298642 99284 877401 805724 815873 817539 779705
210000 210000 218094 281323 57590 784126 -290256 738800 246314 350449 343198 324018 309871

-165686000 -165686000 -161400906 -152808463 -140466632 -124252716 -107022422 -87403335 -68572575 -49604092 -31288794 -13730986 2975198
0 0 646 -16800 518318 -473008 1696234 118881 1122124 1014278 1048450 1030225 979247
210000 210000 220363 278986 57954 809838 -290307 766545 250502 357822 338998 324235 308174

R
8122815 408485415 857403144 1328757742 1807481931 2235639290 2643896834 2994946728 3318354730 3599628646
4790385 4226937 1369708 6914613 -19023419 7358020 -17381542 1089144 -6824227 413
2895813 2541621 2530227 -3604052 9233190 -9060273 6846189 -3531507 1996217 -247

14679558 415413702 863110461 1333746316 1813107365 2199121664 2691534255 2951868411 3338291199 3595599298
7017345 6109329 2684032 1288388 -38192462 92022442 -141389910 104138567 -59451066 10228772
2788839 2449311 2224859 -727090 19964478 -61368794 80299749 -67232375 33625640 -6199261

26776782 427725198 872520241 1340186973 1792449249 2245331068 2629655765 2995031444 3317106228 3598018810
8813223 7589751 4322496 -4590089 6815170 -29398506 -1499102 -7327440 -10263320 4086900
2773566 2388102 1579650 2523244 -7558717 8657034 -2752296 -2538764 3733212 -2476901
```

Claim \(F_x\ge Q\) for all s. Indeed the value and derivative match at one, since on the integer rows \(R_0=9L_{12}, R_1-R_0=24(L_{12}-L_{11})\). The zero endpoint \(Q(0)=-1.65686+.210b^2\) is below \(F_x(0)\) by R183 and \(e^{b^2/2}\le1+.501253 b^2\) from the Taylor tail. Use R184's ODE lower-barrier sign \(4(1-.000852bR_*)-\mathcal L Q>0\) with its same positive clearing factors. The resulting polynomial has degrees \((4,4,16)\). In Bernstein degrees \((6,8,23)\) on the whole b interval, halves of the x interval and quarters in z, the respective L,R minima exceed .000264 and .00114. The R sign includes \(z=1\), where it ensures \(Q(\infty)<4\). This gives the claim by the maximum principle.

## 2. Low trial

For clarity, \(j=1.0015,\ f=e+.22(s-1)+.35(s-j^{10})_+\), \(sP=p_0+D(.10)\min(s^2,1)\). On the left \(h=1.28-.14s-.235s^2,\ p_0=s^2(.083+.043s+.054975s^2)\). On the right, \(y=s^{1/10},\ h=.905 s^{-3/4}\) and
\[
 p_0=(1-.905^2)y^2+\frac{1.06(.75\cdot.905)^2}{1.7}(y^2-y^{-15})
 +\frac{.3314}{1.8}(y^{20}-y^2)-\frac{.2765}{1.8}y^2(\min(y,j)^{18}-1).
\]
Use \(D_-=.0001-.140b+.210B,\ D_+=.00155-.128b+.220B\) as in V110. On right minus left of (190.1) with **sign reversed**, i.e. LHS minus RHS, use these lower estimates:

* Replace \(F_x\) by Q. Replace the two f terms by
\[
 (s^2-1)(f^2-e^2+\alpha B)+\lambda B(f-e)+.05375 b^2 B,
\quad
 (\alpha,\lambda)=(.1082,.98)\text{ left},\quad (.1076,.9777)\text{ right}.
\]
These follow from \(e-f_*\ge.11B,\ .9777\le2f_*\le.98,\ .1076B\le e^2-f_*^2\le.1082B,\ B\ge b^2/2\).
* Use the upper bound \(s^2[(s^2-1)D_-+vsD_+]\) for \(\delta D(.10)\min(s^2,1)\) on the left, \(\delta D_+\) on the right. Bound \((s-S)^2\) above by \((s-1)^2+v^2/4\) on the left and by \((s-1+v/2)^2\) on the right.

The result is affine in B. At \(B=b^2/2,b^2\), clear by \(1-vs\) on the left and \((1-vs)y^{15}(s+1)^9\) on the right. In Bernstein degrees \((6,5,20)\) in \((b,x,s)\) on the left, \((6,5,175)\) in \((b,x,y)\) on the right, whole b and x intervals, lower bounds in order of increasing radial variable are
\[
\begin{array}{c|c|l}
\text{radial cuts}&B/b^2&\text{minima exceed}\\\hline
0,.5,1&1/2&.0272,.000492\\
       &1&.0269,.000477\\
1,j,1.012,1.032,1.055&1/2&.182,.141,.100,.261\\
       &1&.173,.147,1.48,1.96
\end{array}
\]
Here \(1.055^{10}>1.70\). All signs follow by the ordinary binomial conversion of R176, with optional exact coefficient replay supplied.
