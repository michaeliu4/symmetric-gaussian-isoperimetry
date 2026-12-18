# R275. The missing projection pays for a tilted reflection

Use R274a's hypotheses, \(D\le.12,\ .05\le R\le.11\) and R273's notation. Then
\[
 \boxed{\displaystyle W<.072+.63r_++ .31r_-+.25D.}
\]
This is conditional; it is not a terminal contradiction.

The key is to pay for the **normal row** removed from the affine residual. One cannot ordinarily lower-bound it by the spectral second moment, because of a scalar diagonal subtraction \(E f^2\). But a slightly biased reflection gives a rebate on that very scalar, with no angular or pressure estimate.

## 1. Inputs

Let \(B=.25,\ g=.49,\ l=gB,\ e=.01825,\ K=1.049,\ T=1.016,\ j=.1275,\ h=(\|U\|-a)_+,\ \rho=B+h\).
By R274a, \(h<.12,\ c\le eD,\ \lambda>.15,\ \kappa<.29125-.558(R-.05)\); the last follows by keeping R in its final affine comparison. Hence
\[
 \kappa+\gamma-\lambda\le.49+R-.15+.92692\kappa<.69,
 \quad b\sqrt{\kappa+\gamma-\lambda}<.208.
\]
The strong-side translation of (273.2) now gives
\[
           r_+\ge.424h+(.167+3h)h^2/D,                             \tag{275.1}
\]
using \(2(.49-e).45,\ .361(.8875)^2/K-.51(.45)^2,\ 4(.8875)^2/K\) for the three coefficients by \(y>.85176\).

As in R273, put \(B_0=SUS^{-1}\), \(V=\operatorname{Sym}G\). We have
\[
 \|B_0-U\|\le.10c<.00023,\quad |G-G^\top|\le(.43+2.071/b)c,
 \quad \|G\|\le j+.154D,\quad \operatorname{osc}V\le j+h+.156D .
\]
Use \(TK\rho/4,\ T^2K^2\rho,\ b\|F^{-1}\|\le2.071,\ \|N\|\le T\rho^2+c<.142\).
With \(\rho_+=\rho,\ \rho_-=B\), (273.3) gives \(E|V\nu|^2/D\le N_*,\ E|B_0G\nu|^2/D\le X_*\), where
\[
\begin{split}
 N_* &=N_0+N_+r_++N_-r_-+.0022D,\quad
 N_0=l^2+.000023+.009125h+.05475h^2,\quad N_\pm=B(\rho_\pm+l),\\
 X_* &=X_0+Y_+r_++Y_-r_-+ZD,\quad
 X_0=l^4+2h\rho^3e+(\rho+.00023)^2 e j^2,\quad Y_\pm=N_\pm(\rho_\pm^2+l^2),\\
 Z&=K^2T\rho^2(1+2j\rho T)e^2+(\rho+.00023)^2 e(.154)(2j+.154(.12)).
\end{split}
\]
Indeed \(.02 B^2e<.000023\), and the D coefficient in \(N_*\) is bounded by
\(e(.154)(2j+.154(.12))+Ke^2+.142(.43B+2.071)^2(.292 B)^2/4<.0022\).
Since \(\sqrt{N_*}<.176\), passing to \(UV\nu\) costs at most
\[
 \|UV\nu\|_2/\sqrt D\le\sqrt{X_*}+.0005D+.084\rho^2\sqrt D.
\]
Here the change \(U-B_0\) costs \(.10e(.176)D\); for the half-skew use
\((\rho+.00023)\rho\sqrt{T+.292(.12)}(.43B+2.071)(.292 B)\sqrt D/2\).

## 2. Compensated reflection

Put \(\xi=\|f\|_2/\sqrt D,\ f=\nu^\top V\nu,\ A=d\nu,\ \Pi=I-\nu\nu^\top\).
We first claim
\[
 \frac{E|A-\Pi U\Pi|^2}D\le
 Q_0-.0648r_+-.0474r_-+(\xi+.022\sqrt D)^2,\qquad
 Q_0=B^2(.69-g^2(1-e))+.000001.                                     \tag{275.2}
\]
Indeed V272 §2 gives \(E|A-U\Pi|^2\le b^2D(\kappa+\gamma-\lambda)\): the positive commutator costs at most
\((1+B\rho)(.14c)^2\), since \(|[S,U]|\le T^{3/2}K(.2475)c/2<.14c\), paid by \(b\operatorname{tr}CF^{-1}C\ge .22|C|^2/(T\rho)\) with \(C=N-F\Sigma^{-1}F\). For this last comparison use the **Hilbert–Schmidt** version \(|[S,U]|\le.14|C|\), directly by the same divided difference on \([S^{-2},U]=[S^{-1}CS^{-1},U]\).

Remove \(E|\Pi U\nu|^2\) exactly. The part \(E|(U-aI)\nu|^2/D\) is at least
\[
 (gb)^2(1-e)+.0648r_++ .0474r_- -.000001
\]
by V272 (272.3), using the slopes \(b(a+gb)\ge.22^2(.85+.49)\) and \(2gb^2\), with commutator loss at most
\(.125(.255)(.14e)^2(.12)\).
For the diagonal part use
\[
 \|\nu^\top(V-U+aI)\nu\|_2 \le [.10+\sqrt{K+2.071^2(.292)(.12)}]c
\]
by inserting G in place of V and applying the \(CF^{-1}\nu\) norm of R270. This is less than \(.022 D\). Thus (275.2) follows, increasing \(b^2\) in the positive combined coefficient.

With \(q=.23,\ M_\nu=(1+q)I-2\nu\nu^\top\) we have
\[
 2\Pi=(1-q)I+M_\nu,\qquad
 E|M_\nu V\nu|^2/D\le(1+q)^2 N_*-4q\xi^2.
\]
Using \(\nabla f=2AV\nu\), split off \(\Pi U\Pi\) and center V on the residual only. The fitted part is at most
\[
 (1-q)(\sqrt{X_*}+.084\rho^2\sqrt D)+.0005D
 +(1+q)(\rho^2/4+N_*)-\eta\xi^2,\qquad \eta=4q/(1+q)
\]
by Young on \(\rho\|M_\nu V\nu\|_2/\sqrt D\). Put \(F_0=(j+h)/.38\). The residual costs at most
\[
 .208(.156)D+(j+h)(.095+Q_0/.38)
   -F_0(.0648r_++ .0474r_-)+F_0(\xi+.022\sqrt D)^2
\]
by the unprojected price on the \(.156D\) width, and the tangent at .19 on (275.2). The last square less \(\eta\xi^2\) is at most
\(\eta F_0(.022)^2D/(\eta-F_0)<.0027D\), since \(F_0\le.2475/.38\).

## 3. One scalar sign

Use \(H=.016+.205h\), \(2\sqrt{X_*}\le H+X_*/H\), and pay the root-D term by \(.035D+(1-q)^2(.084)^2\rho^4/.14\). The target minus the bound, times H, is \(C_1+A_+r_++A_-r_-+P_1 D\), where
\[
\begin{split}
 C_1&=[.072-(.095+Q_0/.38)(j+h)-(1-q)^2(.084)^2\rho^4/.14
                -(1+q)(\rho^2/4+N_0)]H-(1-q)(H^2+X_0)/2,\\
 A_\pm&=[(.63,.31)_\pm-(1+q)N_\pm+(.0648,.0474)_\pm F_0]H-(1-q)Y_\pm/2,\\
 P_1&=[.25-.208(.156)-.0005-.035-(1+q)(.0022)-.0027]H-(1-q)Z/2 .
\end{split}
\]
Here \(A_+,P_1\) are concave with minima above .00581,.00279, and \(A_-\) has positive coefficients. Use (275.1) and AM–GM. For \(J=C_1+.424h A_+\), it remains to show \(J+2h\sqrt{A_+P_1(.167+3h)}>0\).
By expansion J has all nonconstant coefficients negative, \(J(.002)>1.67\cdot10^{-6}\), and \(4h^2A_+P_1(.167+3h)-J^2\) has ascending signs \(-+++++-----\), values above \(4.46\cdot10^{-11},8.43\cdot10^{-7}\) at .002,.12. The two-sign argument of R273 finishes.