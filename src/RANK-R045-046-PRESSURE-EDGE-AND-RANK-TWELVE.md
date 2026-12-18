# Rank-three pressure edge and rank-twelve half lower bound

Internal independent reads of the moment, support, corrected radial remainder and tail-compensation arguments, and the revised induction. Uses [ordinary dual gluing](R048-050-SIGNED-FRONTS-AND-DUAL-GLUING.md), the [ordinary finite-dimensional pressure cutoff](R052-FINITE-AMBIENT-PRESSURE-BOUND.md) and the [prior scalar induction](RANK-R043-PRESSURE-INDUCTION-THROUGH-TEN.md), not a signed-width assertion at tangencies. This is not an exact rank-twelve profile or a power to extrapolate the joins to rank thirteen.

## R45. A stable rank-three exterior cannot win near its pressure edge

Use a smooth compact convex stationary factor in \(\mathbb R^3\), centered by symmetry, with ordinary even volume-preserving stability. Write \(H=u-\mu\), where \(u=x\cdot\nu\) on the convex boundary with outward normal \(\nu\), and assume
\[
                       .987\le\mu\le1 .
\]
Let \(P\) denote Gaussian perimeter, \(m\) the **exterior** Gaussian mass, and \(W=P-\mu(m-.5)\) its corrected cost (not assumed to equal any width). Then
\[
                       B_3(\mu)-W<.00322,\qquad
                       B_3(\mu)-B_2(\mu)>.0034.                      \tag{45.1}
\]
In particular this factor, even after taking a product, cannot realize the upper pressure bound from the disk. No signed AC test is used. The main device is a radial integration by parts removing exactly the first-order contribution of the radial angular graph; a second weighted moment controls the large-radius remainder.

### Boundary moments and support

Write \(E\) for the normalized Gaussian boundary average, \(r=|x|\), \(t=r^2\), \(G=t-u^2\), \(U=E u\), \(q=|A|^2\), \(b=3-Eq\). Let \(M=E\nu\otimes\nu,\ T=E x\otimes\nu\), and \(m_1\) be the smallest eigenvalue of \(M\). R49 applied with the opposite orientation (negative covariance) gives
\[
 T\succeq(\mu/b)(I+2M),\quad
 \frac2b\le g(m_1):=\frac{m_1+\sqrt{m_1^2+4m_1(1-m_1)/.987^2}}{1+2m_1},
 \quad b\le\frac2{1-2f(m_1)-f(1-2m_1)},\quad f(y)=\frac{y^2}{1+2y}.
\]
Indeed \(E x\otimes x=I-M+\mu T\), giving the middle bound by coordinate Cauchy. To start, \(U\ge5\mu/b\) and \(Eq\ge(U-\mu)^2/2\) imply
\[
 b\le3-(.987^2/2)(5/b-1)^2.
\]
Hence \(b<2.552\), since at \(2.552\) the right side is below \(2.5519\) with derivative below \(.72\) and decreasing for \(2.552\le b\le3\). The function \(g\) increases on \([0,1/3]\) (differentiation gives sign of \(\sqrt{y^2+4y(1-y)/.987^2}+y+(2-8y)/.987^2\), positive there). The last bound on \(b\) decreases with \(m_1\) by convexity of \(f\). Alternating those bounds gives, successively:

| starting upper \(b\) | lower \(m_1\) | next upper \(b\) |
|---:|---:|---:|
|2.552|.260|2.52048|
|2.52048|.280|2.51096|
|2.51096|.295|2.50573|
|2.50573|.302|2.50385|
|2.50385|.304|2.50350|

Each row is checked by squaring the inequality \(g(m_{\rm lower})<2/b_{\rm start}\) and inserting the lower endpoint into the rational bound. Thus \(m_1>.304,\ b<2.5035,\ U>1.9712\). Weighted divergence gives \(E t=2+\mu U\), hence \(U\le2\); since \(\mu\le bU/5\),
\[
 s:=E G+\operatorname{Var}u=2+\mu U-U^2
 \le 2-(1-2.5035/5)(1.9712)^2<.06.
\]
The dilation test centered by its mean (S19.1, or R39's orientation) gives
\[
 \operatorname{Var}u\le\tfrac12[(1-Eq)U^2-\mu U]\le .020 .
\]
Also \(P U\le\max_{r\ge0}r\rho_3(r)=3\sqrt{6/\pi}\,e^{-3/2}<.926\) by radial projection, so \(P<.47\). Since \(\operatorname{div}_{\Sigma,\gamma}x^\top=2-t+\mu u\), testing with \(t\) yields
\[
 \operatorname{Var}t=2 EG+\mu\operatorname{Cov}(t,u)
 \le2s-2\operatorname{Var}u+\sqrt{\operatorname{Var}t\,\operatorname{Var}u}
 \le 2s+\tfrac18\operatorname{Var}t .
                                                                    \tag{45.2}
\]

In fact \(1.48<r<3.63\) everywhere. If \(L e\) is a furthest point, then \(u\ge L|\nu\cdot e|\) by support and symmetry, so \(L^2\le E u^2/m_1\le4/.304\). For the other bound the inradius is at least \(\mu\) since \(u=H+\mu\ge\mu\). If it were at most \(a=1.48\), the whole body would lie in the centered slab of half-width \(a\) in some direction \(e\). With \(\theta\in S^2\) uniform, \(z=|\theta\cdot e|\) is uniform on \([0,1]\). At \(z>a/U\) the radial boundary has \(u\le r\le a/z\). Its Gaussian area density over normalized angles is \(\rho_3(r)r/u\), and \(\rho_3\ge.431\) on \([.987,2]\). Thus
\[
 \operatorname{Var}u\ge .91\int_{a/U}^1(U-a/z)^2 dz
 =.91[U^2-a^2+2aU\log(a/U)]>.0209,
\]
using \(U>1.9712\). This is impossible.

### Exact radial remainder

Set \(R=R_3(\mu)\), \(\rho=\rho_3\), \(F=F_3\), and
\[
 D=r^2-2-\mu r=(r-R)(r+2/R),\qquad
 J=\frac{\rho(R)-\rho(r)+\mu(F(R)-F(r))}{\rho(r)}.
\]
Here \(J\ge0\), with a double zero at \(R\). Radial projection then gives
\[
 \frac{B_3-W}{P}=E\left[(1+J)\frac ur-1\right].
\]
Apply the divergence identity of (45.2) with the smooth scalar \(f_0=J/D\), to get
\[
 E J=E G[f_0'(r)/r-\mu f_0/(r+u)].
\]
Since \(J'=D/r+(D/r+\mu)J\), this yields the **corrected** kernel
\[
 \frac{B_3-W}{P}=E G K,\qquad
 K=\frac{a u}{r+u}-b_1,\qquad
 a=\frac{1+(r^2-2)J/D}{r^2},\quad b_1=\frac{J(2r-\mu)}{rD^2}.        \tag{45.3}
\]
The term \(+\mu J\) in \(J'\) is essential. Denote
\[
 K_0=K(r,r)=\frac{1-J H_0/D^2}{2r^2},\quad
 H_0=2r(2r-\mu)-(r^2-2)D=-r^4+\mu r^3+8r^2-4\mu r-4 .
\]
We prove
\[
               G K\le .075\,G+.017\,(t-4)^2\,{\bf1}_{r\ge3}.         \tag{45.4}
\]

### Low and intermediate radii

We have \(1.99<R\le2\). For \(\delta=R-r\ge0\),
\[
 \frac{J}{\delta^2}=\int_0^1(1-z)\left(1+\frac2{R(r+z\delta)}\right)
                   \frac{\rho(r+z\delta)}{\rho(r)}\,dz .
\]
The density decreases on this interval, so \(J\le.85\delta^2\), implying \(a>0\) in (45.3) since \(r^2-2\le2,\ |D|\ge2.48\delta,\ \delta\le.52\). For \(r>R\), \(a>0\) directly. Hence \(K\le K_0\).

For the lower bound on \(J/\delta^2\), use
\[
 1+\frac{2}{R(r+z\delta)}\ge \frac32+\tfrac14\delta(1-z),\qquad
 \frac{\rho(r+z\delta)}{\rho(r)}
 \ge 1-z\delta+\tfrac32\delta^2(z-z^2/2).
\]
The second follows by integrating \((\log\rho)'(s)=2/s-s\ge-1+\tfrac32(R-s)\) and \(e^x\ge1+x\). Multiplication, dropping the positive cubic term and integrating gives \(J/\delta^2\ge3/4-\delta/6+25\delta^2/96>.70\). For \(R\le r\le2.6\), the same integral formula with \(\delta\le0\) has density ratio at least one, so \(J/\delta^2\ge(1+1/2.6)/2>.69\).

On \(1.48\le r\le R\), \(H_0\ge H_0(r,1)\ge.97(r+1.006)^2\). The second comparison follows by concavity of the difference on \([1.48,2]\) and both endpoint values (the second derivative is \(-12r^2+6r+16-1.94<0\)). Since \(2/R<1.006\), we obtain \(K_0\le(1-.70\cdot.97)/(2\cdot1.48^2)<.075\). On \([R,2.6]\), \(H_0>11\) by concavity in \(r\) on \([1.99,2.6]\) and checking \(\mu\in\{.987,1\}\) at both ends. Thus \(K_0\le(1-.69\cdot11/(2.6+1.006)^2)/(2\cdot1.99^2)<.075\). On \([2.6,3]\) the same concavity gives \(H_0>0\), so \(K_0\le1/(2\cdot2.6^2)<.075\).

### Upper tail

Take \(3\le r\le3.63\), write \(h=(-H_0)_+/D^2,\ w=(r^2-2)/D\). Then
\[
                  h\le.70,\qquad w>1.46,\qquad J\le.14(r^2-4)^2.
\]
Indeed \(.70(r^2-2-r)^2+H_0(r,.987)>0\) decreases to a positive value (its derivative is \(-1.2r^3-1.239r^2+11.8r-1.148\)). The lower bound on \(w\) follows at \(r=3.63,\mu=.987\). For \(J\), it decreases in \(\mu\) by the numerator derivative \(F(R)-F(r)\) and increases in \(r\); \(J(3.63,.987)<11.4\) by the R43 scalar estimates (here use \(z\le7\), summing through 48 terms with ratio bound \(7/49\)). Thus
\[
 (\log J)'\ge r-2/r+(r-2/r-\mu)/11.4 >4r/(r^2-4)
\]
by checking the endpoints of monotonicity at 3. The stated inequality follows at \(3.63\).

If \(L=K_0-.075>0\), then \(L\le Jh/(2r^2)\) and \(a\ge Jw/r^2\). Writing \(y=r-u\), complete the square:
\[
 G(K-.075)=y[2rL-(a/2+L)y]\le
 \frac{r^2L^2}{a/2+L}\le \frac{J h^2}{2(w+h)}
 <.017(r^2-4)^2.
\]
This uses the increasing dependence of the middle fraction on \(L\). Nonpositive \(L\) needs no estimate. This proves (45.4).

Finally \(Et\le4\), so \(E[(t-4)^2{\bf1}_{r\ge3}]\le\operatorname{Var}t\). Equations (45.2)–(45.4) give
\[
 B_3-W\le P(.075+.017\cdot16/7)s<.00322.
\]
On the same pressure interval \(B_3-B_2\) increases: its derivative \(m_2-m_3\) is positive since \(m_2(1)>.2700\) and \(m_3(.987)<.2653\). At \(.987\), \(B_3-B_2>.00342\), using the R43 gamma-series bounds. This proves (45.1).


## R46. Conditional extension through rank twelve

Assume Reflections R52 (or the stronger R53) excluding ordinary indefinite \(V>0,\mu\ge.987\) in dimensions through twelve, together with the inputs of R44a. In R44a the last ordinary nonstrip/nondisk pressure is now at most \(.987\). Indeed a convex factor of rank at least four has \(\mu\le2/\sqrt5\) by R39, while a rank-three exterior at \(\mu\in[.987,1]\) cannot attain its corrected width by R45 and the disk upper comparison of R38. All other orientation and gluing arguments, including the empty-set check, are identical to R44a.

Run R43 with the following data (formal ranks tuned by the parent lane):
\[
 (p_3,\ldots,p_{12})=(2.177,\ 2.4516,\ 2.6667,\ 2.8433,\ 2.9934,\ 3.123,\
 3.2371,\ 3.3382,\ 3.4293,\ 3.5119).
\]
Take \(b_3=.987\), retaining \(b_n=2/\sqrt{n+1}\) for \(n>3\), and take
\[
 H(s)=\rho_{12}(R_{12}(-\min(s,.987))),\qquad
 Z(s)=F_{12}(R_{12}(-\min(s,.987))).
\]
Thus the tail exponent is \(h_{12}\) until \(.987\) and zero thereafter. All joining rules and the ordering proof of R43 apply: \(a_3<.768<b_4\), \(b_n<\sigma_n<b_{n-1}\) for \(4\le n\le12\), and \(G_3\) is constant between \(.987\) and \(\sigma_3\).

The disk comparison is slightly changed. The ratio \(G_3/\rho_2(R_2)\) increases before \(a_3\) since \(p_3>2\) implies \(\alpha^{\mathrm{rad}}_{p_3}<\alpha^{\mathrm{rad}}_2\) at positive pressure, and keeps increasing thereafter up to 1 since the disk exponent at \(a_3\) is already larger than \(2/3\). The endpoint ratios are below one, using \(G_3(1)<.431\) and \(\rho_2(R_2(1))>.437\). On \([1,1.1]\) the positive difference \(G_3-\rho_2(R_2)\), if any, is below \(.431-.404=.027\), and the backward integration loss is at most \(.0027\), below \((B_2(1.1)-B_1(1.1))/1.1>.004/1.1\). Thus the disk comparison still holds.

Here are the R43 §5 enclosures in the same format with the same error radii, using \(z\le7\) in the gamma series as in R45. The total join rounding loss is below \(20\cdot10^{-7}\).

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.1099478|−38.2|57.5|.2670215|−.0004281|
|4|.9116654|−5.5|13.8|.2925776|−.0004308|
|5|.8266521|−7.1|7.5|.3143188|−.0004290|
|6|.7637406|−8.6|3.0|.3311863|−.0004308|
|7|.7140293|−2.9|6.8|.3447312|−.0004286|
|8|.6732207|−4.6|3.6|.3559029|−.0004291|
|9|.6388211|−3.7|3.5|.3653152|−.0004279|
|10|.6092713|−3.8|2.6|.3733821|−.0004298|
|11|.5834986|−2.4|3.3|.3803944|−.0004295|
|12|.5607542|−2.2|3.0|.3865620|−.0004287|

The endpoint centers \(m_{0,12}(0)=.5496749,\ m_{0,12}(.1707)=.4999760,\ G_{12}(.1707)=.5641983\), each within \(.000005\), suffice. The same pressure-dual reasoning now yields, under the indicated inputs,
\[
                       I_{12}(.5)>.564193>1/\sqrt\pi.
\]
This is a finite-rank **nonattainment** statement for the dimension-free half profile. It does not identify the sharp prescribed-rank answer at twelve or at any smaller rank.