# R171–172. Sharper real-angle radial contact

Supplement to R168–169; normalizations and the ODE reduction are as there. The angle range is [.10,.30].

## R171. Exact nodal contact through .30

Assume R168. For every real \(a\in[.10,.30]\) we have
\[
 1+.010q\le d_a\le1+.132q,\qquad
 4(1-Y_a(s))\ge4(1-Z_a)
    +d_a\frac{\delta_a}{1+.785(t-1)+.330(t-1)^2},\quad q=a^2,\ t=s/\sigma_a .
\]
For the lower bound use the R168 recurrence on \(P=1+q/4+.026q^2\). The polynomial
\[
 \frac{(1+2q)^4}{q^3}[(1+q)^2P(q/(1+2q))^2-(1+2q)P(q)^2]
\]
has positive constant .042 and remaining coefficients negative; its value at .09 exceeds .004. Thus \(\mu_j\ge P\) and the lower d bound follows from
\(.104(1-.09/12)-1/12-.0003-.009>.010\).

For the upper bound, apply the two-copy covariance estimate to \(T_2\) of R161. We have
\[
 T_2''(v)=-\frac{v^4+7v^3-21v^2-259v+128}{16(1+v)^7}\le .20
\]
on the positive ray. Up to .5 use \(3.2(1+v)^7\ge3.2+22.4v\); above .5 the shifted polynomial after clearing denominators has constant \(3909/80\), linear term \(-19.1(v-.5)\), quadratic coefficient \(501.3\), and higher terms positive. Hence
\(\tau-T_0-qT_1\le q^2(T_2+.20q\tau)\), with \(T_2\le.016\) since \(1\le u\le1.010\). The upper estimate of R168 becomes
\[
 d\le1+1.010q/8+.0024q+
     4.04\cdot.06526(.016+.20\cdot.09\cdot.51)a^3<1+.132q.
\]
Finally \(-.06\le e\le.02\) by the height bounds; repeat the \(\mathcal H\) calculation of R168 with \(q\in[0,.09]\), \(u_0\in[0,.0195]\), and the indicated denominator. The degree-16 Bernstein and shifted ordinary lower bounds are .037 and .165 respectively. The R159 argument gives the displayed contact.

## R172. A one-sided sharpening of R171

Under the same hypotheses \(a\in[.10,.30]\), the contact inequality in R171 holds also with the denominator
\[
 g(t)=
 \begin{cases}
 1-.785(1-t)+.320(1-t)^2+.082(1-t)^3-.030(1-t)^4,&0\le t\le1,\\
 1+.785(t-1)+.330(t-1)^2,&t\ge1 .
 \end{cases}
\]
In particular \(g(0)=.587,\ g(.35)>.6421\). The lower polynomial decreases in \(1-t\) through this range: its derivative has maximum at one, equal to \(-.019\). At \(t=1\) values and first derivatives agree, hence \(w/g\) is twice continuously differentiable there since \(w(1)=0\). The R168 differential expression is therefore continuous across the join and the right-hand strict decrease follows from R171. On the left use the same binomial rule in R168, now with degrees \(22,5\) on quarters of \([0,1]\) and \(u_0\in[0,.0195]\); the polynomial \(\mathcal H\) has degrees \(21,5\). Minimizing separately in the coefficients of \(q,B,e,Be\) over \(0\le q\le.09,\ 0\le B\le.065^2,\ -.06\le e\le.02\) gives lower bounds on these four quarters
\[
               .0065,\qquad .0069,\qquad .0032,\qquad .00299.
\]
This proves strict decrease and hence the contact by R159. The optional exact-rational replay under suffix 172 records these binomial identities.
