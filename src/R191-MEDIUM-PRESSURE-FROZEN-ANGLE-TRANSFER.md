# R191. A real mixed-derivative transfer through the freezing angle

Use R190's definitions and hypotheses, now \(s\le1.70,\ .10\le x\le.165\). Write \(u_*=1/\sqrt{k-1}\le.10\), \(v=bx,\ \delta=s^2+vs-1=(s-S)(s+1/S),\ S^2+vS=1\), and \(B=ab\). This proof uses Geometry G157's real derivative bound
\[
 .0154\le d_x'\le.042
\]
for the angular derivative of the nodal radial slope. For the **unblended low scalar** left side of (190.1) we prove the lower bound
\[
 .10(x-u_*)^2+\eta(x-.10)^2
   +.0065{\cal D}+.02(s-1)_+^4+.107(B-vS)^2,                        \tag{191.1}
\]
with \(\eta=.040,.022\) on \([.10,.12],[.12,.165]\), respectively. No support displacement, hinge or blend cost is included. The full real-angle angular rebate is untouched.

## 1. A sharper double contact

Let \(t=s/S,\ y=t-1,\ m=.760,.765\) on the respective intervals. Set
\[
 g(t)=1+my+\begin{cases}
 .300 y^2-.082 y^3-.030 y^4&y\le0,\\ .320 y^2&y\ge0.
 \end{cases}
\]
Then
\[
 F_x(s)\ge .295(x-u_*)^2+d_x\delta/g(t).                           \tag{191.2}
\]
For the height, R180 §1 at \(h=.165\) gives \(-Y''/\sqrt\pi>.1645\) in curvature for the total T131 integral, and R181 §1 gives
\(-D''\ge .291(1.329/4)e^{-.1505}/(1+.8\cdot .165\cdot1.505)^3>.048\)
for the exterior integral. As \(\xi'\ge1-.0165,\ \gamma\ge.0649\), subtracting the secant gives coefficient at least
\(2(.514\cdot1.772\cdot.1645+.0649\cdot.048)(1-.0165)^2>.295\).

Use R168 §2 on the two pieces. The denominator is increasing (on the left its derivative is at least \(m-.60-.246+.120>0\) since decreasing in \(1-t\)); hence positive. The quotient is twice differentiable at one, since its numerator vanishes there. In \(\mathcal H\) of R168 take \(q\in[.01,.0144]\) or \([.01,.027225]\) respectively, \(u_0\in[0,.0165]\), \(b^2\in[.004225,.0100]\), \(e_{\rm ODE}=4(bZ-\gamma)/(bd_x)\in[-.014,.005]\) by R179–181. For the three variables \(q,b^2,e_{\rm ODE}\) use their endpoints by separate affinity. In Bernstein degrees \((6,24)\) in \(u_0,t\), on t quarters through 1, the minimum coefficients exceed .0119; beyond 1, Bernstein degree 6 and ordinary powers of \(t-1\) through 13, the minimum exceeds .157. The R159 criterion proves (191.2).

## 2. Center mismatch is one-sided

Write \(c=.22,\ e=.49,\ f_c=.27+cs,\ D_0=D(.10)\) the actual low center, \(m_s=\min(s^2,1)\). Put
\[
 \epsilon(s)= e^2-f_*^2+
 \frac{2cB f_*-v[c s(f_c(s)+f_c(S))+f_c(S)^2-f_*^2]}{s+1/S},
\quad
 J(s)=d_x/g(t)+f(s)^2-e^2+\epsilon(s)-h(s)^2/(1-vs)-p_0(s).
\]
At the center let \(M(x)=J(S)-D_0 S^2\). Then
\[
 -(1.401 b-.0154)(x-.10)\le M(x)\le0.
\]
Indeed \(M(.10)=0\) since the angle .10 is the actual 100th tangent node and the R180 adjustment vanishes there. Differentiate V110's formula
\[
 M=d_x-1+\Delta(S)+\epsilon(S)-v h(S)^2/S-D_0 S^2,\quad
 \Delta=1+f_c^2-e^2-h^2-p_0.
\]
On \([.9917,1]\), \(0\le\Delta'\le.820,\ 0\le-S_v\le.5,\ -.110\le\partial_v\epsilon(S)\le0,\ .819\le\partial_v(vh^2/S)\le.865\). For the bounds use the V110 cubic derivative, the bracket \(2cSf_c(S)+f_c(S)^2-f_*^2\in[.210,.218]\) with v derivative in \([-.265,0]\), and \(h(S)\le.911,\ |h'|\le.61\). Also \(-.013\le D_0\le0\). Thus \(M'\ge.0154-b(.410+.110+.865+.013)\) and \(M'\le.042-.819b<0\).

Write \(w=s-S,\ H=(s^2-1)(f^2-f_*^2)+2B f_*(f-f_*)\). The exact V99 identity gives
\[
 H(S)\ge .107(B-vS)^2,\qquad
 H(s)-H(S)=\delta(f^2-e^2+\epsilon(s))
              -(vs(f^2-f_c^2)-2Bf_*(f-f_c)).
\]
For the first bound \(B-vS=(S-\sqrt{1-B})(S+\sqrt{1-B})\); the quotient is \(c[2f_* /(S+\sqrt{1-B})-c v S/(S+\sqrt{1-B})^2]\), which is at least .107.

## 3. Rational residual

Let \(C_0=1.401 b-.0154,\ \lambda=.195-\eta,\ r=B/b^2\). It suffices to prove
\[
 \delta[J(s)-J(S)-D_0(m_s-S^2)]-
 [v s(f^2-f_c^2)-2 B f_*(f-f_c)]-.0065(1+s)w^2-.02(s-1)_+^4
 \ge Q.
\]
For \(w\le0\) use \(Q=0\). For \(w\ge0\) it is sufficient to use either
\[
 Q=\delta^2 C_0^2/(4\lambda)
 \qquad\text{or}\qquad Q=\delta C_0 X,\quad
 X=.020,\ .065\ \text{respectively}.
\]
This follows by completing the square against \(\lambda(x-.10)^2\) or using the interval width.

Here are exact binomial details. On each b interval \([l,h_b]\) cut by \(.065,.085,.095,.10\), and each angular row \([x_0,x_1]\), take \(S\in[1-h_b x_1/2,1-.497 l x_0]\) and substitute \(v=(1-S^2)/S\). In \(\delta(d_x/g-d_x)\) use \(d_x=1.001901,1.003594\) respectively as upper bounds by R181 and monotonicity of g. Take \(D_0\le.00155-.128l+.220 r h_b^2,\ 2B f_*\ge.977 r l^2\), and in Q use \(b=h_b\) in \(C_0\). In the quadratic Q only, replace one factor \(1/S\) in \(\delta^2=w^2(1+sS)^2/S^2\) by 1.009. Finally use
\[
 \frac{\epsilon(s)-\epsilon(S)}{w}\ge
 \frac{-(1-S^2)c(.54+c(s+2S))(1+S^2)-.2156r h_b^2 S^2
          +.210(1-S^2)S}{(1+sS)(1+S^2)}
\]
by direct division. These choices lower the residual. Use \(r=1/2,1\) by affinity.

Clear the resulting difference by
\[
 S^3(1+S^2)\,[S-(1-S^2)s]\, [S^{\deg g}g(t)]\,Y,
\quad Y=1\ (s\le1),\quad Y=z^{15}\ (s=z^{10}\ge1).
\]
Through \(s=1\) divide out \(w^2\) exactly. Use Bernstein degree 20 in S, and 30 in s through one or 180 in z thereafter. The scalar checks are:
\[
\begin{array}{c|c|l|r}
\text{region}&Q&\text{cuts}&\text{minimum exceeds}\\\hline
 s\le S&0&s:0,.5,.91,1&.049\\
 S\le s\le1&\text{quadratic}&s:.99,1&.013\\
 1\le z\le1.0015&\text{quadratic}&z:1,1.0015&.00000035\\
 1.0015\le z\le1.019&\text{quadratic}&z:1.0015,1.010,1.019&.000046\\
 1.0185\le z\le1.055&\text{linear}&z:1.0185,1.035,1.055&.0063
\end{array}
\]
Here the formulas for \(s\le S\) and \(s\ge S\) are extended algebraically over their stated rectangular intervals. Only the actual sign domain is used. The R176 binomial convention and optional replay give these signs. This proves (191.1) conditional on G157 and the common pressure inputs.
