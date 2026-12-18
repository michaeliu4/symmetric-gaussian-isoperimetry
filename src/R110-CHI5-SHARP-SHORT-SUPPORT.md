# R110. Sharper short support for compact rank-six through rank-nine contacts


For G87's prospective χ₅ contacts, the support radius in ranks 6–9 improves over R104 when \(b\ge.47\). Use
\[
 p=P/m \le .92265-.69(b-.46361),\qquad b\ge.47.                 \tag{110.1}
\]
Indeed \(p'=-(p+b_5)/m,\ b_5'=(1+4/r_5^2)/P>3.26\) while \(|p'|<2.42\), so \(p+b_5\) increases. At \(a=\tau_{56}\) we have \(P(a)>1.32272848(1-.58908950)>.54352300\) by G87, so \(p(a)+b_5(a)>.54352300/.58908950+.46360776>1.3862\). The G87 chi recurrence at \(2.245193\) gives \(F_5>.58908985>a\), hence \(b_5(a)<2.245193-4/2.245193<.46361\). Then
\[
 -dp/db_5=p(p+b_5)/(1+4/r_5^2)>
 .89575\cdot1.3862/(1+4/2.24519^2)>.69 .
\]
Use \(b\le b_5\), \(b_5(\tau_{56})<.46361\) and the p upper endpoint of G87.

Rows a apply in rank 6; rows b in ranks 6–9. Columns are row type, \(b_-, b_+,p_+,R,10^{10}(A_1,\ldots,A_{10},H_1,\ldots,H_5)\). Each row gives \(u>R\) throughout, additionally assuming \(b_-\le b\le b_+\).

    a 0.47 0.48 0.91825 1.91 6205184450 3990806633 -824349464 6080300308 189495823121 -900462724959 1833566227163 -2038154099078 1201007471482 -293070386376 1271 272672905 -4602764499 24111297469 -29668354023
    a 0.48 0.49 0.91135 1.9 6092907107 3702957043 1858863892 -5586614090 218235599168 -953729367425 1903230453597 -2096627471684 1229871137629 -299318796874 4851 207364325 -3898062613 22792661049 -29270654444
    a 0.49 0.502 0.90445 1.89 5995490998 3776757585 -1741839467 22009433439 113190392276 -713170128197 1547193309126 -1769247833060 1062167382628 -262494114372 3298 224656790 -4233169068 24896723568 -32968938763
    b 0.47 0.48 0.91825 1.905 6173004782 4824361256 -12363144845 32820786683 217495932074 -1126131092738 2284889530741 -2500000000000 1447147505754 -346865890882 1254 964502759 -10652331665 37034554497 -40696458778
    b 0.48 0.49 0.91135 1.88 5934252342 4420547310 -11513668132 45746274618 112860354720 -808125620978 1756408962484 -1989152992191 1178265442913 -287179514152 10199 702758833 -8430615555 31687825926 -36252071217
    b 0.49 0.502 0.90445 1.87 5838458219 4344753128 -11777013073 45639039797 105896676473 -768802882028 1667826561559 -1884314747638 1114147290969 -271224665720 8674 712609357 -8320125992 30548920447 -34663618010

Proof. Use R104 identically, checking endpoints \(b_-,b_+\), substituting \(p_+\) for .92265 on the positive sector by (110.1). On this sector substitute \(q=.289\) in type a and \(q=.18\) in type b: by R104 \(u>1.706\) and \(q\ge H^2/d\). On the adverse sector use \(q=118(1-z^2)\) in type a and \(205(1-z^2)\) in type b by \(L\le11.3\) or \(14.6\) respectively and \(q\le(L-b)^2(1-z^2)\). The R104 Bernstein orders and intervals give \(h/[t^3(1-x_0)]>10^{-7}\) coefficientwise and lower margins across both triangles, both signs and both b endpoints in row order
     
    .00127 .00485 .00329 .00125 .01019 .00867 .



The [independent BigInt Bernstein replay](R110-chi5-short-support-replay.js) and [output](R110-chi5-short-support-replay.out) check all six sharper rows, both signs and both pressure endpoints. Uses the method and prior bounds from [R103–104](R103-104-CHI5-NECESSARY-APERTURE.md). The result concerns only the [rank-five aperture](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md).
