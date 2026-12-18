# R199. Support separates the four-node chord at a large angle

Assume R198 and put \(M=1.38,\ a>0,\ a\le.15,\ da^2\le M,\ z=a\sum_i\alpha_i\), d slots. A bar interpolates the two integer angle neighbors at x. For \(Z\le z\le.851,\ .5\le x\le.50+1.261(.851-z)\), use any line below. The last two columns are constant lower bounds for \(4s(\overline Y-Y_\alpha)\) for \(s\ge1,1.25\), respectively. For \(1.4\le s\le2.1\) we have the stronger bound
\[
 \boxed{\quad4s(\overline Y-Y_\alpha)\ \ge\ A-D/s^2+.56(x-.5).\quad}              \tag{199.1}
\]
\[
\begin{array}{c|rr|rr}
 Z&A&D&1&1.25\\\hline
 .745&.128&.161&.045&.063\\
 .775&.163&.171&.057&.079\\
 .795&.186&.176&.066&.092\\
 .810&.204&.181&.075&.103\\
 .822&.219&.184&.082&.113\\
 .831&.231&.187&.088&.121\\
 .839&.244&.194&.094&.129\\
 .844&.252&.198&.098&.134
\end{array}
\]
These are lower bounds on the **same difference** as R196, not additional rebates. On the displayed radii up to 2.1, subtract .019 from each entry or right side to pay \(sW G\) of T150 since \(V\le4/27,\ s^5 W\le.1e^{.30(1-1/2.1^2)}\).

## 1. The two-atom support envelope

For \(t\) before the first zero write \(p(t)=\sum\alpha_i^2/(1+t\alpha_i)\); set \(D_0=M-z^2,\ k=zx-a,\ J=D_0+(Mx-az)t+ak t^2\). The sharpened R185 is
\[
 p(t)\ \ge\ p_2(t)=\frac1{1+xt}\left(1+\frac{k^2 t^2}{J}\right).
\]
Indeed, under weights \(\alpha_i^2\) project \(1/(1+t\alpha_i)\) onto the span of \(1,a/\alpha_i\), with inner product carrying the additional weight \(1+t\alpha_i\). The Gram matrix has rows \((1+tx,z+at),(z+at,M+azt)\), where increasing the last entry to include all zero slots and unused rank allowance only weakens the inequality. Pairings with the target are \((1,z)\). The determinant is \(J\). Equivalently this is two-node Gaussian quadrature for the first four unweighted moments \((M/a^2,z/a,1,x)\). The support roots \(P>Q>0\) obey
\[
 P+Q=(Mx-az)/D_0,\qquad PQ=ak/D_0,\qquad w=(x-Q)/(P-Q)\in(0,1).
\]
Then \(p_2=w/(1+tP)+(1-w)/(1+tQ)\). It is enough that \(k>0\), as here: the reciprocal polynomial at x has value \(-k^2/D_0\), so both weights are positive. The Gram matrix is positive before the first zero, so \(P\le\max\alpha_i\). Consequently the original product has the upper bound
\[
 P_2(x,z,a;t)=\psi(Pt)^{w/P^2}\psi(Qt)^{(1-w)/Q^2}
\]
by integrating \(-t p(t)\), and also after either first zero by the cutoff.

We can take \(a=.15,\ z=Z\) in this upper bound. Indeed,
\[
 J^2\partial_a p_2=-t^2 k(2D_0+zkt),\quad
 J^2\partial_z p_2=t^2 k(2Mx-2az+akt),\quad J^2\partial_x p_2=-tD_0^2.
\]
The parentheses are positive up to the first zero of the two-atom product, since \(D_0 P>zk,\ Mx-az=D_0(P+Q),\ ak=D_0PQ\). At a possible pole these signs by continuity of the roots and the positive pole residue show that increasing a or decreasing z cannot advance the pole. The same argument shows that on \(l\le x\le r\) the upper bound is largest at r outward, at l inward. The **integer chord** is nondecreasing in x outward and nonincreasing inward by monotonicity of a real equal node. Thus for \(y\ge0\) the two differences of products (chord minus actual) dominate
\[
 d_+(y)=\overline P(l,y)-P_2(r,Z,.15;y),\qquad
 d_-(y)=\overline P(r,-y)-P_2(l,Z,.15;-y).
\]
They also dominate zero by T137. No moment condition on any artificial endpoint spectrum is required.

## 2. Fixed exponential moments verifying the displayed constants

Here are reproducible details of the one-variable arithmetic; an optional directed-arithmetic script is supplied. Cut \([.50,.50+1.261(.851-Z)]\) at internal entries of
\[
 .506,.513,.521,.531,.542,.555,.570,.587,.605,.625.
\]
For each consecutive interval \([l,r]\) integrate \(4d_\pm\) against the following weights on \([0,3.70]\) outward and \([0,2]\) inward. Outside use nonnegativity. Write \(w_0=.61,\ v=s^{-2}\).
\[
 \begin{split}
 W_+&=.614 e^{-w_0^2y^2/2-.10w_0 y-.05(y/1.4-.78)_+}
 [1+(w_0^2-v)(y^2/2+.05y/w_0)],\\
 W_-&=.489 e^{-w_0^2y^2/2+.15(w_0-.016)y-.05(y/1.4-.95)_+}
 [1+(w_0^2-v)(y^2/2-.075y/w_0)].
 \end{split}
\]
Both are nonnegative. To verify them as lower bounds, first take the less favorable tilt in \(C\pm\gamma/2\); the resulting log weight is concave in b, so b can be taken at either endpoint. The endpoint prefactors after rounding are at least .614 and .639 outward, .514 and .489 inward. Thus the two positive parts suffice for the endpoint switch. Now use the upper tangent \(w_0+(v-w_0^2)/(2w_0)\) for \(\sqrt v\); it exceeds the truth by \((w_0-1/s)^2/(2w_0)<.016\). Take the linear lower tangent for the exponential. The desired lower bound (199.1) is affine in v, as is the integrated test. At the two endpoints \(s=1.4,2.1\) respectively the minimum surpluses, over all rows and intervals, exceed .00105 and .00085.

For the last two columns take \(w_0=1,.8\), respectively, and the simpler weights
\[
 .614 e^{-w_0^2y^2/2-.15w_0y},\qquad
 .489 e^{-w_0^2y^2/2+.10w_0y-.005}.
\]
For the latter minimize the exponent over \(0\le1/s\le w_0\) and use \(.10^2/2=.005\). The two column surpluses exceed .00025 and .00052.

For a precise elementary evaluation rule, split at any positive-part breakpoint and the first zero of each product. An integrand, up to a quadratic and constants, is
\((1+py)^N e^{C_1 y+C_2 y^2}(1+q y)^H\), where \(p=\pm P,\ q=\pm Q,\ N=w/P^2,\ H=(1-w)/Q^2,\ C_1\) includes \(-Np-Hq\). Use \(H=q=0\) at integer nodes. Expand the last exponential and final power jointly through degree 240. Starting with \(c_{-2}=c_{-1}=0,c_0=1\),
\[
 (n+1)c_{n+1}=(C_1+H q-n q)c_n+(2C_2+q C_1)c_{n-1}+2q C_2 c_{n-2}.
\]
On \(|y|=6\) the expanded function has modulus at most \(e^{78}\), since \(|q|\le.10,\ Hq^2\le1,\ |C_1+Hq|\le2.2,\ |C_2|\le.5\) and \(|\log(1+qy)-qy|\le|qy|^2/[2(1-|qy|)]\). Hence each remainder through \(3.70\) is at most \(e^{78}(3.70/6)^{241}/(1-3.70/6)<10^{-15}\), negligible even with the omitted factors. The remaining integrals \(I_n=\int y^n(1+py)^N\,dy\) use
\[
 p(n+N+1)I_n=[y^n(1+py)^{N+1}]-nI_{n-1}
\]
over the current interval. The figures are unchanged with directed 240-decimal evaluation; alternatively square roots, log and exponential endpoints use the ordinary binomial or range-reduced Taylor series. These checks concern only fixed elementary pressure moments; no spectra, dimensions or geometric configurations are enumerated.