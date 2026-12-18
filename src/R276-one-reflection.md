# R276. One reflected-gradient inequality on the whole .22–.25 aperture

**Optional replacement of R273/R275/R275a in the gradient chain.** Use the positive smooth ordinary contact with S30, R272 and T270's last conclusions, T268, V276, T272 and S32 row A. Thus
\[
 .22\le b\le B=.25,\quad D\le.24,\quad \gamma\le.61,\quad k=\kappa\le.46,\quad\lambda\le.31,
 \qquad\max(.78,.951-.827D)\le y=a/b\le1-.575\gamma D.
\]
Use G312/314 notation: \(g=.49,\ z=\sqrt D,\ U=\Sigma^{-1/2}F\Sigma^{-1/2}\succeq gbI,\ G=NF^{-1}-aI,\ V=\operatorname{Sym}G,\ f=\nu^\top V\nu\).
Write \(R=\gamma-g+1.51b^2 k\). Then
\[
 \boxed{\quad\lambda>.115,\qquad W=\|\nabla f\|_2/\sqrt D<.0756+.58R+.2185D.\quad}            \tag{276.1}
\]
In particular \(W<.080+.75R+.31D\) everywhere, and \(W<.072+.63R+.25D\) when \(D\ge.0676\) or \(R\ge.072\), because \(R+.63D\ge.072\) there by G312 §1. G314 needs no changed coefficients.

There are two ideas. The same loss \(\alpha=R-r\) pays every mixed strong moment, including the fourth, by pairing before taking the largest eigenvalue. Then a biased reflection of the fitted normal pays the scalar variance lost in the tangential fit. No division into large and small pressure or shape regimes is needed.

### 1. One angular tangent

Recall \(I(P)=\operatorname{tr}\Sigma P(U)\), \(r=I((x-gb)(x-a)^2)/(bD)\) and \(r_+\) its part over \(x>a\). By G312 §1, \(R\ge r\ge.41D/(1-1.45D)\), and \(R<.164,\ \gamma>.44658\).
The first line of (312.2) with S32 and T272 gives
\[
 .93625\gamma-.01501-.155R-.001k+.088\lambda-.018z-.0036D
 \le J\le\sqrt{2\lambda(1-\lambda/\gamma)}
 \le.22415+.97143\lambda+.17772\gamma .
\]
Here use \(w\le.51b^2(\gamma-\lambda),\ \mathcal N\le g^2b^2+.131375R+.0155b^2k\), increase the explicit \(b^2\) to \(1/16\) in the positive combined cost, and \(z<.49\). The upper is T223.2, followed by the tangent at \((.14,.496)\); the square-root function is concave by the perspective quadratic.

Decrease \(\gamma\) in the resulting comparison to \(g+R-.094375k\), then apply S32 row A. This yields
\[
 \lambda\ge.1161+.7629R-.0285z-.0076D>.115,\qquad
 k<.42,\qquad b^2(k+\gamma-\lambda)\le .765B^2.
\]
Indeed insert the first estimate back into S32; using \(R\ge.41D\), upper bounds for k and \(.905625 k+g+R-\lambda\) are respectively
\(.411865+.098592z-.3561D\) and \(.746895+.117787z-.21776D\), below .419 and .763. Finally \(b^2(k+g+R-\lambda-1.51b^2 k)\) is increasing in \(b^2\) at fixed \(k,R,\lambda\).

### 2. The mixed moments are not independent errors

Use \(S=\Sigma^{1/2},\ C=N-F\Sigma^{-1}F,\ c=\operatorname{tr}C=b^2Dk\le eD,\ e=.02625,\ J_0=S^{-1}CS^{-1},\ I_c(P)=\operatorname{tr}\Sigma J_0 P(U)\). This is a positive functional of mass c by V272 §2. Set
\[
 h=(\|U\|-a)_+,\ \rho=B+h,\ T=1.016,\ K=1.07,\ j=.1275,\ l=gB,\ L=F\Sigma^{-1}.
\]
R272 at its zero parameter gives \(h<.153,\ \|G\|\le.183,\ \|\Sigma\|\le T,\ \|\Sigma^{-1}\|\le K,\ b\|F^{-1}\|\le2.071\); hence \(\|N\|<.172\). Also \(\|U\|\le\rho-.063D,\ \operatorname{diam}U\le j+h-.063D\) by the y ceiling and \(y>.49\). The usual Sylvester bounds give
\[
 \|L-U\|\le.11c,\qquad |G-G^\top|\le(.48+2.071/b)c,\qquad
 \operatorname{osc} V\le j+h+.161D .
\]
Indeed \(L=SUS^{-1},\ G=L-aI+CF^{-1}\), the costs for the first two L estimates are \(TK\rho/4,\ T^2K^2\rho\) times c (R260 §1), and the skew difference and symmetric width of \(CF^{-1}\) cost at most \(c\|F^{-1}\|\), by summing rank-one terms. Here \(|\cdot|\) is Hilbert–Schmidt norm.

Retain the strong-side contribution before translating, as in G302 and R260. Translating by \(a\omega,\ \omega=.63h\), and retaining a top summand when \(h>0\), gives
\[
 r_+\ge 2(g-e)\omega+
 \left[\frac{(4h+y-g)(1-.63By)^2}{K}-(y-g)(.63)^2\right]h^2/D
 \ge .5843h+P h^2/D,\qquad P=.0934+2.876h.                        \tag{276.2}
\]
Indeed restricting to the strong side increases \(I((x-gb)(x-a))=(g/y-c/D)D\) and decreases \(I(x-gb)=[y-g(1+D)]/(b y^2)\). For the top atom use \(1/K\) for its weight and decrease \((h/b+y-g)(1-.63by)^2\) to the B endpoint. The bracket is concave in y, with endpoint lines above P through \(h=.153\).

The crucial price identity, from the expansion of \(\operatorname{tr}NF^{-1}N\), is
\[
 \alpha=R-r=2(1-y)c/D+2I_c(x-gb)/(bD)+\operatorname{tr}CF^{-1}C/(bD).
\]
Consequently if \(m=1,3\), then
\[
 2I_c(x^m(x-a))/D
 \le B\rho^m\alpha-2(gb)^m(a-gb)c/D ,
\]
by the pointwise bound \(x^m(x-a)\le \rho^m(x-gb)-(gb)^m(a-gb)\). The coefficient \(B\rho^m\) is already covered by the same divided-difference slope used on r.

Specifically put
\[
\begin{gathered}
 N_0=l^2+.0155e,\quad N_1=B(\rho+l),\quad
 X_0=l^4+[(\rho+.0008)^2(.183)^2-(.22)^4(g^4+.58g^3)]e,\\
 Y=N_1(\rho^2+l^2),\qquad Z=K^2T\rho^2(1+2(.153)\rho T)e^2 .
\end{gathered}
\]
Then
\[
 E|V\nu|^2/D\le N_*:=N_0+N_1R+.00228D,\qquad
 E|LG\nu|^2/D\le X_*:=X_0+YR+ZD .                                    \tag{276.3}
\]
For the first bound apply the \(m=1\) estimate in R260 §1's expansion. The pure term \(I(x^2(x-a)^2)\) is at most \((gb)^2(D-c)+N_1rD\); the remaining coefficient of \(c/D\) is bounded by
\(.183^2+Ke(.24)-(.22)^2(g^2+.58g)<.0155\). The skew change costs
\(.172(.48B+2.071)^2(.42 B)^2D/4<.00228D\), since GN is symmetric.

For the second bound, the expansion of R267 §2 is
\[
 E|LG\nu|^2=\operatorname{tr}\Sigma U[U(U-aI)+J_0]^2U+
                         \operatorname{tr}LGC G^\top L^\top .
\]
The pure term costs \((gb)^4(D-c)+YrD\), factoring \(x^4-(gb)^4\). The mixed terms give \(2I_c(x^3(x-a))\) up to commutator error \(2T^2\rho Kc\cdot\rho^2(.153)Kc\), by moving U past \(\Sigma\) and using \(|[U,\Sigma]|\le T^2\rho|J_0|\). The square on \(J_0\) costs \(T\rho^2 K^2 c^2\). Use the \(m=3\) estimate, \(Y\ge B\rho^3\) and \(\|L\|\le\rho+.0008\) to get (276.3). Thus
\[
 \|UV\nu\|_2/\sqrt D\le\sqrt{X_*}+ .000561D+.122\rho^2 z .
\]
Indeed the L change costs \(.11e\sqrt{N_*}D\) with \(\sqrt{N_*}<.194\), the half-skew costs
\((\rho+.0008)\rho\sqrt{T+.42(.24)}(.48B+2.071)(.42B)z/2\).

### 3. One reflection

Set \(\xi=\|f\|_2/\sqrt D,\ \Pi=I-\nu\nu^\top,\ A=d\nu\). The V272 §2 expansion gives \(E|A-U\Pi|^2\le b^2D(k+\gamma-\lambda)\), since the positive commutator cost is bounded by \((1+B\rho)(.162|C|)^2\), less than \(b\operatorname{tr}CF^{-1}C\) by \(b/\|F\|\ge .22/(T\rho)\). Here \(|[S,U]|\le T^{3/2}K(.2805)|C|/2\) by divided differences applied to \([S^{-2},U]=[J_0,U]\). Removing exactly the normal row yields
\[
 E|A-\Pi U\Pi|^2/D\le Q_0-.0614 r_++(\xi+.0334z)^2,
 \quad Q_0=B^2(.765-g^2(1-e))+.000001.
\]
In fact \(E|(U-aI)\nu|^2/D\ge (gb)^2(1-e)+.0614r_+-.000001\) by (272.3) of V272 using \(b(a+gb)\ge(.22)^2(1.27)\), with commutator cost at most \(.125(.306)(.162e)^2(.24)\). For the missing diagonal compare V with \(U-aI\):
\[
 \|\nu^\top(G-U+aI)\nu\|_2\le[.11\sqrt{.172}+\sqrt{K+2.071^2(.42)(.24)}]c<.0334D
\]
by the \(CF^{-1}\nu\) estimate in R270.

For the combined leading coefficient directly bound
\[
 t[k+g+R-\lambda-1.51t k-g^2(1-e)]
 \le t[.765-g^2(1-e)+1.51(B^2-t)k]\le B^2[.765-g^2(1-e)]
\]
for \(0\le t=b^2\le B^2\), since \(1.51B^2k<.04\).

Take \(q=1/4,\ M_\nu=(1+q)I-2\nu\nu^\top\). The exact compensation is
\[
 2\Pi=(1-q)I+M_\nu,\qquad E|M_\nu V\nu|^2/D\le(1+q)^2N_*-4q\xi^2 .
\]
Consequently the fitted part \(2\Pi U\Pi V\nu\) of \(\nabla f\), in normalized \(L^2\), costs at most
\[
 .75(\sqrt{X_*}+.122\rho^2z)+.0005D+
 1.25(\rho^2/4+N_*)-.0095D-.8\xi^2 ,
\]
by Young on the reflected part, retaining \(\|U\|\le\rho-.063D\). Center V at its spectral midpoint on the residual \(A-\Pi U\Pi\) alone. With \(H_0=(j+h)/.4\), this costs at most
\[
 .219(.161)D+(j+h)(.10+Q_0/.4)-.0614H_0 r_++H_0(\xi+.0334z)^2
\]
by the unprojected price for the \(.161D\) width and the tangent at .20 on the rest. The last square less \(.8\xi^2\) costs at most \(.8H_0(.0334)^2D/(.8-H_0)<.0065D\).

### 4. Scalar sign

Use \(H=.016+.205h\), \(2\sqrt{X_*}\le H+X_*/H\), and bound \(.75(.122)\rho^2z\) by \(.030D+.75^2(.122)^2\rho^4/.12\). The target minus the resulting upper, times H, is at least \(C_1+A_1 r_++P_1 D\), where
\[
\begin{aligned}
 C_1&=[.0756-(.10+Q_0/.4)(j+h)-.75^2(.122)^2\rho^4/.12-1.25(\rho^2/4+N_0)]H
             -.75(H^2+X_0)/2,\\
 A_1&=[.58-1.25 N_1+.0614 H_0]H-.75Y/2,\quad
 P_1=.1528H-.75 Z/2 .
\end{aligned}
\]
Indeed the coefficient of \(R-r_+\) to be dropped is positive since \(A_1-.0614H_0 H>0\), by concavity and endpoints. The D budget uses
\(.2185-.219(.161)-.0005-.03-1.25(.00228)-.0065+.0095>.1528\).
By expansion \(A_1,P_1\) are concave with minima above .00502,.00242. Insert (276.2) and use AM–GM: it suffices that \(J_1+2h\sqrt{A_1P_1P}>0\), \(J_1=C_1+.5843hA_1\). All nonconstant coefficients of \(J_1\) are negative and \(J_1(.004)>2.13\cdot10^{-6}\). The ascending coefficients of \(4h^2A_1P_1P-J_1^2\) in powers of \(h-.004\) have signs \(++++++-----\), and the value at .153 exceeds \(3.79\cdot10^{-7}\). Thus the last polynomial is positive from .004 through .153 by the one-sign rule. This proves (276.1).