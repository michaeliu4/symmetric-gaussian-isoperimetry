# G131. An effective diffuse pressure neighborhood, I: scalar comparison at integer nodes

This is the explicit counterpart of V92 §§3–4. It uses V91's previously checked zero-pressure scalar estimate and its splines, not a new table search. The deliberately tiny threshold avoids optimizing the constants.

Let \(0<b\le10^{-100}\), \(c=\pi^{-1/2}\), \(|C-c|\le b\). Define
\[
 \psi(z)=(1+z)_+e^{-z},\qquad d\mu=(C+\tfrac12 b\operatorname{sgn}t)e^{-t^2/2-bt}\,dt,\quad
 Z(s,v)=\int\psi(svt)^{1/v^2}\,d\mu,\quad S(v)^2+bv S(v)=1,\quad S(v)>0.
\]
At \(v=0\) take the continuous Gaussian limit. Assume **only at the integer nodes** \(v_j=1/\sqrt j,\ j=1,\dots,d\),
\[
                      Z(S(v_j),v_j)\le1.                             \tag{131.1}
\]
Let \(s>0,\ a_i\ge0,\ \sum_{i=1}^d a_i^2=1,\ x=\sum a_i^3,\ V=\sum a_i^4-x^2,\ G=s^4 V\) and put
\[
 Y=\int\prod_i\psi(sa_i t)\,d\mu,\quad
 \delta=s^2-1+bsx,\quad D=(1+s)(s-S(x))^2,\quad
 \ell=10^{-34},\quad W=x^2{\bf1}_{x>\ell},\quad
 \mathcal A=\{|s-1|\le10^{-6},\ x\le\ell\}.
\]
Use V91's \(h,f,P_0\) (so \(P_0(1)=.1351\), \(P_0'=h'^2+f'^2\)), \(g=f^2,\ d_b(t)=1-b\min(t,4)\). Define
\[
  P_1(s)=P_0(s)+\int_1^s(d_b(t)^{-1}-1) h'(t)^2\,dt,\qquad
  P(s,x)=P_1(s)+p(x),\qquad H(s,x)=h(s)^2/d_b(sx)+sP(s,x).
\]
Choose p on \([0,\ell]\) by
\[
              H(S(x),x)=\frac{-4 Z_s(S(x),x)}{2S(x)+bx}.              \tag{131.2}
\]
Extend the same prescription up to \(2\ell\), then on \([\ell,2\ell]\) multiply the prescribed offset p by \(2-x/\ell\); put \(p=0\) to the right. The estimates used below are
\[
 P>.0019,\qquad |p'|\le10^{-6},\qquad |p(x)|\le10^{24}(b+x^2),
 \qquad \sup|p|<10^{-43}.
\]
Then on the full cone,
\[
 \boxed{\quad
 \mathcal L:=-\delta H+(s^2-S(x)^2)(g(s)-g(S(x)))+4(1-Y)
 \ \ge\ .748\,G{\bf1}_{\mathcal A}+10^{-8}(D+W).
 \quad}                                                            \tag{131.3}
\]
In particular the estimate is exact enough at every discrete spherical contact, without assuming its rank from the outset.

## 1. Derivative estimates and choice of p

On \(.99\le s\le1.01,\ 0\le v\le10^{-18}\), every partial derivative of Z through total order three is at most \(10^{20}\) in absolute value. Replacing the measure by \(ce^{-t^2/2}\,dt\) changes each by at most \(10^{21}b\). Here are elementary bounds to verify this. On \(1+svt>0\), use
\[
 U(s,v,t)=-s^2t^2\int_0^1 z(1+svtz)^{-1}\,dz,\qquad e^U=\psi(svt)^{1/v^2}.
\]
For \(1\le k\le3\) each order k partial derivative of U has modulus at most
\(1000(1+|t|)^{k+2}\min(1,1+svt)^{-k-1}\)
by the product rule. The derivatives of its exponential therefore have modulus at most \(10^{12}(1+|t|)^9\): for \(1+svt<1\), absorb the at most six denominator powers by \(\psi(svt)^6\). Differentiation through the cutoff is valid as these derivatives extend by zero there; at \(v=0\) use dominated convergence. For the measure change use \(4b(1+|t|)e^{-t^2/4}\); for the basic bound use \(2e^{-t^2/4}\). For instance \(\int(1+|t|)^{10}e^{-t^2/4}dt<7\cdot10^7\) by \(2^9(1+|t|^{10})\) and integration by parts, and the ninth-power integral is below \(2\cdot10^7\).

In zero pressure, \(Z(s,0)=F(s)=\sqrt{2/(1+s^2)}\) and \(Z_v(s,0)=Z_{sv}(s,0)=0\) by parity. In particular
\[
 |Z_{sv}(s,v)|\le10^{20}v+10^{21}b,\quad
 |Z_s(s,v)-F'(s)|\le10^{20}v^2+10^{21}b,\quad
 |Z_{ss}(s,v)-F''(s)|\le10^{20}v+10^{21}b.
\]
Also \(|S-1|\le bv/2,\ |S'|\le b/2,\ |S''|\le b^2\) for this range. In (131.2) the two sides match at \(b=x=0,p=0\), because \(.93^2+.1351=1=-2F'(1)\). The left-hand spline formulas apply at \(S\le1\); on \([.99,1]\) the values, first derivatives and second derivatives of \(h,f,P_1\) have modulus below 10. Substitution and one differentiation therefore bound the uncut offset by \(10^{24}(b+x^2)\) and its derivative by \(10^{24}(b+x)\), since \(S\ge .99\). The cutoff adds at most \(10^{24}(b+4\ell^2)/\ell\) to the derivative. The stated bounds follow since \(P_0(0)>.001917\), \(P_0\) is nondecreasing, and \(|P_1-P_0|\le100 b\) by the support and size of \(h'\).

## 2. Inside the diffuse interval

The angular interpolation cost at \(S(x)\) is explicit:
\[
                    1-Z(S(x),x)\ge -10^{-44}V
                     \qquad(x\le\ell).                             \tag{131.4}
\]
Indeed \(x\ge1/\sqrt d\), and if \(x\in[v_{j+1},v_j]\) then
\((v_j-x)(x-v_{j+1})\le16x^2 V\) by V92 (92.4). To recall its proof, set \(t_i=a_i/x\), so \(\sum t_i^2=\sum t_i^3=x^{-2}\). Then \(|x^{-2}-\#\{t_i>1/2\}|\le8\sum t_i^2(t_i-1)^2=8V/x^4\), using \(|t^2-2t^2(t-1)-{\bf1}_{t>1/2}|\le8t^2(t-1)^2\) on each of the two ranges. On \([j,j+1]\) the derivative of \(w^{-1/2}\) has modulus at most \(\sqrt2 x^3\), which proves the chord bound. Since \(v_j\le\sqrt2 x\), the derivative estimates give \(|(Z(S(v),v))''|\le10^{21}\) between the two nodes. Linear interpolation of (131.1) incurs at most \(8\cdot10^{21}x^2V\). If x is a node use (131.1) directly.

As in V92, concavity of U in v and weights \(a_i^2\) give \(\prod_i\psi(sa_i t)\le e^{U(s,x,t)}\) up to the first cutoff, and thereafter trivially. For \(\mathcal A\) all \(a_i\le x^{1/3}<10^{-11}\). On \(|t|\le5\) the exact formula
\[
 U_{vv}=-2s^4t^4\int_0^1 z^3(1+svtz)^{-3}dz
\]
gives a log gap at least \(.99999 s^4t^4 V/4\) by Taylor averaging. As \(V\le x^{4/3}\), \(1-e^{-z}\ge.99999z\) at this chosen lower bound z. Also \(e^{U(s,x,t)}d\mu\ge.9999\,ce^{-t^2}dt\) there by the integral formula for U and \(|s-1|\le10^{-6}\). Therefore
\[
 4(Z(s,x)-Y)\ge .749\,G
\]
using \(c\int_{-5}^5 t^4e^{-t^2}dt>.74999\) by integration by parts.

It remains to price the radial part
\[
 -\delta H+(s^2-S^2)(g(s)-g(S))+4[Z(S,x)-Z(s,x)] ,
 \qquad S=S(x).
\]
By (131.2), its value and first s derivative vanish at S. After division by \((s-S)^2\) for \(s\ne S\) it equals
\[
 -H(s,x)-(2S+bx)\frac{H(s,x)-H(S,x)}{s-S}
 +(s+S)\frac{g(s)-g(S)}{s-S}
 -2 Z_{ss}(\xi,x)
\]
for some intermediate \(\xi\). On \(\mathcal A\) we have \(|H-1|<.0001,\ |Z_{ss}-.25|<.0001\), and each one-sided H and g derivative differs by less than .0002 from its zero-pressure same-side value at 1. For the derivative bounds use \(|h|,|f|,|h'|,|f'|\le1,\ |h''|,|f''|\le4,\ |P_0|<1\) on this small interval, \(P_0'=h'^2+f'^2\), and §1. Since the two secants use identical left/right proportions, the expression is within .003 of a convex combination of
\[
 -1.5-2[2h(1)h'_\pm+P_0(1)+(h'_\pm)^2+(f'_\pm)^2-2f(1)f'_\pm]
     = .01937,\ .046698 .
\]
It is thus greater than .01. This proves (131.3) on \(\mathcal A\), since \(W=0,\ D\le2.001(s-S)^2\) and (131.4) is absorbed by the angular margin.

## 3. Away from the diffuse interval

At zero pressure with p removed the expression is exactly V91 (91.1). The total absolute change is at most
\[
     10^5 b(1+s^3)+ |p(x)|\,s|\delta| .                              \tag{131.5}
\]
Indeed \(|S-1|\le b/2,\ |g(s)|\le 4(1+s^2),\ |g'|\le4\) on \([.99,1]\), \(|h|\le2,\ |P_0(s)|\le 3(1+s),\ |P_1-P_0|\le100b,\ |d_b^{-1}-1|\le5b\), and the measure difference is as in §1, with the product bounded by 1. In subtracting \(-\delta H\) use \(\delta-(s^2-1)=b s x\) before bounding: there is no change of the quartic coefficient at infinity.

If \(|s-1|\ge10^{-6}\) the terms in (131.5) together are bounded by \(10^{-40}(1+s^3)\) via the uniform bound on p. This is absorbed by \(.00001(s-1)^2(s+1)\). Also \(D\le1.01(s-1)^2(s+1)\), and \(10^{-8}W\) is paid by V91's \(.1x^2\) term if \(|s-1|\le.1\), or by \(.00001(s-1)^2(s+1)\) if \(|s-1|\ge.1\). For \(|s-1|<10^{-6},\ x>\ell\) the pure b term in (131.5) is below \(10^{-20}x^2\). The p term vanishes for \(x\ge2\ell\); otherwise \(|p|\le3\cdot10^{-10}x\) and \(s|\delta|\le3|s-1|+2b\), so it is below \(10^{-7}[x^2+(s-1)^2]\) by Young's inequality. Since \(D\le5[(s-1)^2+b^2]\), V91 proves (131.3) here too. This completes the scalar step.

**Internal check.** Rank and Variations independently cold-passed the signed norms, interpolation error, and corner coefficients. The coordinator rechecked the bounds and geometry interface.
