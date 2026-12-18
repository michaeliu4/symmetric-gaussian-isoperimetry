# V120. Spending the angular derivative only on the active knot

**Scope.** Use T133, \(.10<b\le.15\), V117–119 notation, B095, R179, R193. We pin the proposed low trial and prove its center bounds and an additional differential identity. The scalar comparison and remaining joint derivative sign are distinct tasks.

Let \(I=[l,u]=[1/\sqrt k,1/\sqrt{k-1}]\) be the interval of the active knot, \(k\ge45\), and use
\[
 .99b<l<b<u<1.012b,\quad u<.151,\quad u-l<.001685 .
\]
These follow from \(l<b\le l+.413l^3\) and \(u\ge l+l^3/2\). Write \(\chi=\operatorname{proj}_I(x)\). Set \(S(v)=\sqrt{1+v^2/4}-v/2,\ S=S(bx)\) unless the angle is specified separately; \(d_i\) denotes the B095 radial slope at **angle** i. Let \(\widetilde H\) be the R193 interpolation with B095 \(H_i=d_i G_i\) as input. At \((S,x)\) for \(x\in I\) simply interpolate \(H_l,H_u\), without the small-radius ramp. Put
\[
 f_c=.27+.22s,\quad e=.49,\quad f_* =.49+.22(\sqrt{1-B}-1),\quad B=ab,\ a=1/Eu
\]
where in \(Eu\) the letter u is the geometric support. Choose
\[
 \begin{aligned}
 f_L&=f_c+.35(s-1.025)_++ .05(1-s/.7)_+,\\
 h_L&=1.28-.155s-.235s^2\ (s\le1),\qquad h_L=.89s^{-3/4}\ (s\ge1),\\
 P_L&=p_0(s)/s+D(x)\min(s,1/s),\\
 p_0&=s^2(.128+.010s+.0699s^2)\quad (s\le1),\\
 p_0&=(1-.89^2)s^{1-n}+\frac{1.06(.75\cdot.89)^2}{2.5-n}(s^{1-n}-s^{-1.5})\\
 &\quad +\frac{.57^2+.0065}{1+n}(s^2-s^{1-n})
 -\frac{.57^2-.22^2}{1+n}s^{1-n}(\min(s,1.025)^{1+n}-1)
 \qquad(s\ge1),\quad n=.845.
 \end{aligned}
\]
Thus for \(s>1\), \(P_{0}' + nP_{0}/s=f_L'^2+1.06 h_L'^2+.0065\), with \(P_0=p_0/s\). The following bounds and compensation are independent of the right-hand exponent and delay, provided \(p_0(1)=1-.89^2\).

### 1. A short exact correction

Unlike V110 we use the exact correction **only on the active knot**. For \(x\in I,\ v=bx,\ S=S(v)\), define
\[
 \begin{split}
 S^2 D_*(x)&=\widetilde H(S,x)-1+\Delta(S)+\epsilon_F-v h_L(S)^2/S,\\
 \Delta(s)&=1+f_c(s)^2-e^2-h_L(s)^2-p_0(s),\\
 \epsilon_F&=e^2-f_*^2+
 \frac{.44 B f_* - v[.44 S f_c(S)+f_c(S)^2-f_*^2]}{\sqrt{4+v^2}} .
 \end{split}
\]
Thus the unblended, support-cost-free scalar on that bin has the required tangency after retaining the exact center square as in V110. Set
\[
 D(x)=D_*(\chi)-.080[\min(x,.24)-\chi].
\]
We have
\[
 \boxed{\quad -1.14 b^2\le D_*(\chi)\le-.90b^2,\qquad
   -.180\le D_*'(\chi)\le0 .\quad}                                     \tag{120.1}
\]
Consequently D lies in \([-.027,0]\) through \(x=.152\), in \([-.035,-.012]\) from .152 to .24, and
\[
           -.035\le D(.24)\le-.020-.100(b-.10) .
\]
For these consequences use the bounds on \(\chi/b\) and take the endpoints of b for the lower bounds. For the last upper bound use
\(.90 b^2+.080(.24-1.012b)-.020-.100(b-.10)>0\)
by completing the square.

Here are details of (120.1). On I,
\[
 .9885\le S\le1,\quad .497\le -S_v\le .5,\quad
 .762\le \Delta'(S)\le .774,\quad
 .7921\le h_L(S)^2/S\le .8143,\quad
 .7921\le\partial_v[vh_L(S)^2/S]\le .837 .
\]
The cubic for \(\Delta'\) is decreasing (differentiate or use its Bernstein coefficients). For the last estimate use \(v\le.02265,\ -h_L'\le.625\). Also
\[
 .214 B-.110v\le\epsilon_F\le.217 B-.104v,
 \qquad -.110\le\partial_v\epsilon_F<0:
\]
indeed \(f_*\ge.48751\), the bracket ranges in \([.2095,.2181]\) with derivative between −.265 and 0, and \(e^2-f_*^2=.22 B(e+f_*)/(1+\sqrt{1-B})\).

For the angular part we claim
\[
  .11 x^2\le\widetilde H(S,x)-1\le .14 x^2,\qquad
   .20 b\le \frac d{dx}\widetilde H(S,x)\le.34 b.                     \tag{120.2}
\]
Use B095 §3 with the artificial value \(Z_i=1\) **throughout I only in the Stein identity**, calling the resulting function \(d_i^*\). It agrees exactly at both endpoints since those are the two tied nodes. In its notation
\[
 d_i^*=A+(b-\gamma)D_1+4w\gamma(i^5 T_3+i^7T_4)
          +4w(i^{10}M+\gamma i^9 Q),\quad w=1/S(bi),
\]
\[
 A=\frac{4w}{(1+w)^2}+wi^2/8-5wi^4/32+4wbi^3T_2-21wi^6/512+399wi^8/2048 .
\]
Here \(D_1\) is that of (161.2), not the spatial correction. Then
\[
  .113 i^2\le d_i^*-1\le .135 i^2,\quad .22b\le(d_i^*)'\le.30b.
\]
For example \(1-4w/(1+w)^2\le.065 b^2 i^2,\ 0<T_2<.016,\ |T_3|,|T_4|<.04\) on \(1\le w\le1.012\). Use \(|D_1|\le.53(i+b),\ |b-\gamma|\le .001917b,\ |M|\le5,\ |Q|\le5i\). For the derivative, B095 gives \(A'\ge.232i\); the upper bound \(A'\le.27i\) follows by differentiating the display with \(w'\le.076,\ |T_2'|\le.05\) there. The remaining derivative terms total \(<.00073\) in absolute value, as in B095 without any score for Z. The short \(T_j\) bounds follow directly from R161 (with \(T_4\) by its recurrence).

For completeness, \(G_i(S(bi))=1\) and on the rectangle \(.9885\le s\le1,\ .099\le i\le.151\) the explicit B095 formula gives
\[
 |(G_i)_s|\le .85,\quad |(G_i)_{ss}|\le 3,\quad
 |\partial_i(G_i)_s|\le 2,\qquad .98<G_i<1.02 .
\]
One can check directly by differentiating the logarithm. In that formula \(k\le.192,\ |k_i'|\le1.35,\ |1-B_i/R|\le .006,\ B_i^2=1+S(bi)^2,\ R^2=1+s^2\); the log numerator and log denominator have first s derivatives bounded by .026 and .77, first angle derivatives bounded by .005 and .11, and mixed derivatives bounded by .19 and .06, respectively. Their second s derivatives are bounded by .10 and 1. The range also follows by integration from the diagonal. As \(|S(bx)-S(bi)|\le.000127\), the linear interpolation error for \(G_i\) along \(s=S(bx)\) is small: by the mean value theorem
\[
 \left|\frac d{dx}\overline{d_i^*G_i(S(bx))}
      -\frac{d_u^*-d_l^*}{u-l}\right|<.001 .
\]
Indeed the angle derivative of \(d_i^*(G_i-1)\) differs at \(s=S(bx)\) and \(s=S(bi)\) by at most \(.000127(.045\cdot.85+1.004\cdot2)\); at the latter point it is \(-d_i^*(G_i)_s S'(bi)b\). Its cancellation against the linear interpolation of the s derivatives costs at most \(.075[(.045\cdot.85+1.004\cdot2).001685+1.004\cdot3\cdot.000127]+.00001\). Integrating from an endpoint bounds elapsed error by .000001685, and \(\overline{i^2}=x^2+(u-x)(x-l)\). This proves (120.2).

Now the defining formula gives
\[
 .11 x^2+.214 B-1.312 v\le S^2 D_*(x)
 \le .14x^2+.217 B-1.274v.
\]
Use \(.977\le S^2\le1,\ b^2/2\le B\le b^2\) and \(.99b\le x\le1.012b\), giving the first assertion of (120.1). For the derivative, the lower bound is
\[
 D_*'\ge b(.20-.387-.110-.837-.026)/.977\ge-.180,
\]
and the upper bound is negative already from \(.34<.7921\). This proves the claim.

### 2. Normalized Simons buys the narrow derivative

In a blended trial with arbitrary weight \(0\le r\le1\) independent of x, \(P_x=r\min(s,1/s)D'(x)\). In the differentiated sign one can replace \(D'\) by \(-.080\) everywhere through \(x=.24\), at the additional price of **at most**
\[
  \boxed{\quad .006\,K{\bf1}_{x\le u}
    +.0025\,r^2\min(1,s^{-4})|\nabla s|^2{\bf1}_{x\in I} .\quad}
\]
This price is in addition to all ordinary gradient costs. It has no corresponding adverse scalar price.

Indeed use the additional angular primitive \(U'(x)=\chi-u\). As in V101 §1, normalized Simons gives after integration
\[
 E[\,q U''|\nabla x|^2+U'(6q\sum_j\operatorname{tr}(\alpha(\nabla_j\alpha)^2)-3xK)\,]
 =3 b E[s^3 U'(\operatorname{tr}\alpha^4-x^2)]\le0 .
\]
It is legitimate to add the left side to the gradient expressions to obtain a pointwise sufficient condition, since its integral is nonpositive. The second term is bounded below by \(-.006K{\bf1}_{x\le u}\), using \(|U'|\le.001685,\ \max\alpha_i\le x^{1/3}\le.533\) throughout that band and \(q|\nabla\alpha|^2=K\). On I, \(U''=1\) and \(|D_*'+.080|\le.100\) by (120.1); completing the square against the mixed term gives the displayed price. Off I there is no derivative error. The Lipschitz truncation is legitimate by the chain rule or smooth approximation; on the two level sets the derivative of x vanishes almost everywhere.