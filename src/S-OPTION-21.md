# S-OPTION-21. The sixth moment pays the unweighted weak-shell price

**Conditional left side only.** Use S-OPTION-18 and assume also
\[
                   y\ge \max(.80,.971-D).
\]
In T246 §2, G299 §2 and G303 §4 notation take \(j=.31,\ g=.495,\ R_0=D/b^2,\ x=t_i/b\), for the directions \(e_i=\Sigma^{-1/2}v_i\) in an orthonormal U eigenbasis \(v_i\), selecting only \(g\le x\le .65\). Let \(r=I((u-gb)(u-a)^2)/(bD)\), \(Z=1.31y-\lambda D\) and
\[
 e'_i=E(\phi_i r_i n_i)/b,\qquad F_i=Z V_i-2(W_i-N_i)/b^2-j e'_i .
\]
Then
\[
 \boxed{\ \frac1{R_0}\sum_i\frac{10 [F_i]_+^2}{A_i}
             >6.358-42.617r+3.54D.\ }                            \tag{1}
\]
Thus the right side should use the outside factor **\(32\cdot 10\)** (restricted Gram constant 1): retain each \(A_i\) when optimizing the nonnegative weights in G299, multiply by 10 at the end. No new shear cost or use of the stability slack is made here. We retain the normal-direction projection in the sixth moment as suggested by Geometry.

## 1. Pay in the denominator before pricing the numerator

Write \(K=1.098,\ e=.0324(.986)\) as in S-OPTION-19, \(J=(J_0)_{ii}/b^2,\ R=(W_i-N_i)/b^2,\ E_i=e'_i,\ \mu_m=E r_i^m\). The weak compression of \(\Sigma^{-1}=I-bU+U^2+J_0\) is at most the identity, since \(0\preceq J_0\preceq KcI,\ Kc/b^2\le K(.986)(.20)<.217<\min x(1-x)\). Hence \(\kappa_i\le1\) and the stated Gram constant holds. By T246
\[
 -J\le R\le R_*=(2+(1.058-3x)b^2)x^2,\qquad
 V_i=2+b^2(E_i-2x-3R),\qquad E_i^2\le V_i(R+J).
\]
Indeed \(3-Q=2+b^2(y+\lambda D)\) and \(N_i=b^2(x^2+J)\). By T247 §3,
\(\mu_4\le 3/(1-b^2/12)<3.009,\ \mu_6\le5\mu_4/(1-b^2/20)<15.07\). Hence \(|E_i|<1.47\) and \(\mu_4=1+V_i>2.8\). In particular \(A_i>0\) by Cauchy. The sharper upper bound
\[
                          E_i\le 2x+1.025J                          \tag{2}
\]
follows from \(E_i\le(x V_i+(R+J)/x)/2\). Move \(xb^2 E_i/2\) to the left and subtract \(2x(1-xb^2/2)\). The resulting right side
\((R-2x^2+J)/(2x)-3xb^2R/2\)
increases in R, so use \(0\le R_*\le2x^2\) there.

In the sixth-moment recurrence \(\mu_6=5\kappa_i\mu_4-5E(r_i^4n_i^2)+bE(r_i^5 n_i)\), subtract the projection of \(r_i^2 n_i\) and \(r_i^3\) onto \(r_i\). With \(z=E_i+x=E(r_i^3 n_i)/b\), completion in the residual gives
\[
 -5E(r_i^4 n_i^2)+bE(r_i^5 n_i)
 \le b^2[-5z^2+\mu_4 z+(\mu_6-\mu_4^2)/20]
 \le b^2(11.62-11.98z).
\]
Indeed use the tangent at \(z=1.5\) for \(z\ge0\), and the direct sign for \(z<0\). Thus, as \(\kappa_i=1-b^2(x(1-x)-J)\),
\[
 A_i=\mu_6-2\mu_4+1\le10+b^2 T,\quad
 T=11.62-8.98E_i-31.98x+14x^2-9R+14J.
\]

By convexity, \([F_i]_+\sqrt{10/A_i}\ge[F_i]_+(1-b^2T/20)\). The right side decreases in both \(E_i\) and R over the box
\(-1.47\le E_i\le1.53,\ -.217\le R\le R_*\). To verify, \(1-b^2T/20>.94,\ F_i<3.7\); the two slopes of F are \(\le-.26,-2\), respectively, while the other factor has slopes at most .015. Substitute (2) and \(R_*\) in both. Since \(R_*\ge1.97x^2\),
\[
 1-b^2T/20\ \ge\
 1+\frac{b^2}{20}(49.94x+3.73x^2-11.62-4.80J)
 \ge 1+.70b^2-.24b^2 J.
\]
The first factor is bounded below by the positive part of
\[
 2.62y-.58D-4x^2-.62x-
 b^2[(2.116+7.86y)x^2-6x^3]-.318J .
\]
Call the expression before \(-.318J\) here \(f_b\). The product \((1+.70b^2) f_b\) decreases with \(b^2\): the bracket is at least \(1.33\), while \(f_0\le1.34\). Consequently
\[
 [F_i]_+\sqrt{10/A_i}\ge [f-.338J]_+,\qquad
 f=(1+.70(.0324))f_{.18}.
\]
Indeed \(.318(1+.70(.0324))+.24(.0324)(1.34)<.338\).

## 2. Only a scalar ratio remains

Let \(q(D)=6.66-8D-27D^2\). We have
\[
           f_+^2\ge [q(D)-43(x-g)](y-x)^2,\qquad f\le1.31.
                                                                     \tag{3}
\]
The upper endpoint is immediate at \(D=0,y=1,x=g\). The ratio \(f/(y-x)\) increases with y: the derivative sign is that of
\(
 x[4x-2+.0324(2.116x+1.86x^2)]+.58D>0
\).
Use \(y=\max(.971-D,.80)\) for the lower bound. Here is a short polynomial verification controlling the entire range:

* For \(D\le.171\) substitute \(x=.495+.155X,\ D=.171T,\ y=.971-D\). In the ordinary tensor Bernstein basis of bidegree \((6,4)\), the coefficients of \(f^2-[q(D)-43(x-g)](y-x)^2\) in **each row** (fixed X index, all T indices) are greater than
\[
 (.00513,\ .05073,\ .03445,\ .01251,\ .000849,\ .01047,\ .04222).
\]
These seven estimates follow by expanding, replacing each \(X^i T^j\) at index \((m,n)\) by \(\binom m i\binom n j/[\binom6i\binom4j]\). No trade of a pointwise subdivision for an integral estimate is involved.
* At \(y=.80,\ D\ge.171\), the difference with the ordinary square is increasing in D. Indeed its derivative is \((8+54D)(.8-x)^2-1.16(1+.70(.0324)) f\). Use \(f<.682\) up to \(x=.58\) and \(f<.244\) thereafter.
* On the connected subgraph \(q(D)-43(x-g)\ge0\) the ordinary square comparison makes f nonzero, and f is positive at \(D=0,x=g\). This justifies the positive part; outside the subgraph (3) is automatic.

## 3. Return the strong spectral directions

Square after the correction, using \([f-.338J]_+^2\ge f_+^2-.676(1.31)J\). Its total debit after division by \(R_0\) is at most \(.676(1.31)K e\). Insert the weights \(\Sigma_{ii}/1.009\) on the nonnegative main term. The line in (3) is nonpositive past .65. On \(x\ge y\) one can add \(28(x-g)\) to this line and it remains nonpositive: \(q(D)\le15(y-g)\), since \(.48-7D+27D^2>0\).

Thus the left side of (1) is at least
\[
 \frac{q(D)(1-e)-43r+28r_+}{1.009}-.676(1.31)K e,\qquad
 r_+=I[(u-gb)(u-a)_+^2]/(bD).
\]
Indeed \(I((u-a)^2)=D-c\). From (302.1) and \(1-y>.575\gamma D,\ \gamma>.446\),
\[
 r_+\ge\frac{(g-e)^2D}{y-g(1+D)}
      \ge\frac{.42458D}{1-1.48D}.
\]
The constant above is \(>6.3586\) and \(43/1.009<42.617\). The coefficient of D is at least
\[
 [28(.42458)/(1-1.48D)-(8+27D)(1-e)]/1.009 >3.54
\]
by minimizing the reciprocal plus a linear function (or clearing the denominator and completing a square). This proves (1).

## 4. Closing the short pressure join to T260b

The premise \(y\ge\max(.80,.971-D)\) actually follows on the same core. S18 gives \(y>.80\), T260b covers \(D\le.167\), and \(D\ge.171\) is automatic. For the remaining short interval use the identical T260b comparison with S19:
\(m^2>.961,\ t\le.600,\ \lambda\le.29,\ \mathcal J(\theta)/\epsilon\le1.006,\ E(\theta-a)^2/\epsilon\le.725\).
Indeed \(h_{\rm rad}\le.29+\sqrt{.29(.60)/.967}<.756\) and \(.18\sqrt{.29(1.006)}+.0324(.29)<.114\), so the T260b bound on the last radial moment \( .575+.40(.62-t)\) still applies. In the notation of that note,
\[
 H/b\le .171[.173(.60)+.18\{.228(.29)+.330(.756+.31(.020))+.120(.725)\}]/.141
 <.21422.
\]
The mean slope is therefore at least \(L+b(.175-.18(.173)-.205(.21422))>L+.097 b\). Hence
\[
 H/(bD)\le t+.18\{.228(.29)+.330[.575+.40(.62-t)]+.120(.725)-.097t\}/.141
 <.967
\]
at the increasing endpoint \(t=.60\). This gives \(y>.971-D\) there too. Thus the left-side estimate does not depend on an additional pressure-to-rank assumption.