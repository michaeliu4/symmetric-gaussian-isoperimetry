# R144. Effective uppermost-rank rigidity by the ambient curvature regression

**Statement.** Let a smooth compact centrally symmetric convex body in $\mathbb R^{d+1}$ be stationary with $H=u-b$ and ordinarily even volume stable for Gaussian perimeter. Write $u=x\cdot\nu$, $A=d\nu$, $H=\operatorname{tr} A$, $q=|A|^2$, $X=x-u\nu$, $\Pi=I-\nu\nu^\top$, extending A by zero on the normal. E is Gaussian perimeter probability. Set $R-d/R=b,\ a=1/R$. Assume
\[
  0<a\le10^{-4},\qquad |b/a-1|\le10a^2,\qquad W=E|x-R\nu|^2\le1.01.       \tag{144.0}
\]
Then the body is a centered ball. This is a local-in-mean rigidity theorem, not a general exclusion of higher-rank knots. It uses neither free coordinates nor any sign enumeration. The scale $10^{-4}$ is chosen for convenient conservative errors.

The idea is that the small **total** squared error W first forces an almost constant curvature matrix after the radial mode is filled. Stationarity acts on its eigenvalues by a cubic with roots at $0,b/2,a$; ordinary stability excludes the first two. For the last exclusion we adapt the individual centered squares of T44. Norms of vectors and matrices are Euclidean and Frobenius unless explicitly marked op. Random $L^p$ norms are written $\|\cdot\|_p$.

## 1. Shape error and inverse regression

Write $U=Eu$, $V=\operatorname{Var}u$, $p=u/U$,
\[
 T=E x\nu^\top,\quad N=E\nu\nu^\top,\quad M=EA,\quad Z=EA^2,\quad S=E xx^\top,
 \quad Q=Eq,\quad \Lambda=1-Q-b/U.
\]
We use the ordinary T125 inputs, recalled here. With Gaussian surface drift $\mathscr D$, 
\[
 \mathscr D x=-x+b\nu,\quad \mathscr D\nu=-q\nu,\quad \mathscr D u=H-qu,\quad
 \mathscr D A=(1-q)A-b A^2
\]
(the last for the intrinsic tensor). Hence $T=M+bN$, $S=I-N+bT$, $Z=E q\nu\nu^\top$, $E(1-q)x\nu^\top=b N$. Define the nonnegative form on even scalars
\[
 {\cal P}(f)=E[|\nabla f|^2+(1-q)f^2]-\tfrac bU(Ef)^2.
\]
Indeed it is the stability form $\mathcal Q(g)=E[|\nabla g|^2-(1+q)g^2]$ at $g=f-(Ef)p$, plus $2E g^2$, by the u drift. In particular $\mathcal P(1)=\Lambda\ge 2V/U^2$. Testing the components $\varphi\nu_i$ of an odd scalar times the normal sums to $E(|\nabla\varphi|^2-\varphi^2)$ under $\mathcal Q$. Using $\varphi-x^\top T^{-1}E(\varphi\nu)$ in place of $\varphi$ makes all components centered, whence
\[
 E\varphi^2\le E|\nabla\varphi|^2+b (E\varphi\nu)^\top T^{-1}E\varphi\nu .       \tag{144.1}
\]
All normals occur and $T\succ0$. Also $\mathcal Q$ on $x_i\nu_j-T_{ij}$ summed over j, in a T eigenbasis, gives $(3-Q)T_{ii}\ge b(1+2N_{ii})$ by the preceding drifts. These facts require no half-mass assumption.

Put
\[
 e=A-a\Pi,\quad D=E|e|^2=\epsilon^2,\quad \Delta=R-U .
\]
Exactly
\[
 W=(2R-b)\Delta,\qquad a^2W-D=\Lambda+b(1-aU)^2/U .
\]
Thus $0\le \Delta\le .506a$, $\epsilon\le1.005a$, $1-Q\le2.02a^2$. Also $\|Z\|_{\rm op}\le (a+\epsilon)^2$, $\|M\|_{\rm op}\le a+\epsilon$, $\|T\|_{\rm op}\le3.006a$, $\|S\|_{\rm op}\le1.0001$. Since $\nu=a(x-(x-R\nu))$, $\|N\|_{\rm op}\le4.05a^2$. It follows that $M-bZ\succeq.499a I$.

By (144.1) on $\varphi=\nu_i$ in arbitrary direction,
$Z\succeq N-bNT^{-1}N=(N^{-1}+bM^{-1})^{-1}$.
Invert, subtract $b M^{-1}$ and invert again using $M-bZ\succ0$, obtaining $N\preceq Z+bZ(M-bZ)^{-1}Z$. Trace and use $(1-ab)Z=(Z-aM)+a(M-bZ)$. Completing the square gives
\[
 a^2W-D\le b\operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)]
 \le 8.2 a^2D,                                                     \tag{144.2}
\]
since $|E A e|^2\le\|Z\|_{\rm op}D$ by Cauchy. In particular
\[
 \Lambda\le8.2a^2D,\quad V\le4.1D,\quad
 \Delta\le .501D/a,\quad \|u-R\|_2\le2.1\epsilon.
\]
Assume $D>0$; if zero, $A=a\Pi$ identically and the result follows.

## 2. Eigenvalue dispersion without any fourth curvature moment

Use the tangential trace-free tensor $B=A-(H/d)\Pi$, $w=|B|$, $m=Ew$, $s_1^2=\mathcal P(w)$, $v=\sqrt{\operatorname{Var}w}$. The trace-free Simons equation and the norm gradient inequality give
\[
 s_1^2\le b E\operatorname{tr}(A^2 B)-b m^2/U,\qquad v\le s_1/\sqrt2+2.1a D
\]
by $\mathcal P(w)\ge2E(w-mp)^2$. Lipschitz tests are allowed by approximation. We have $m\le\epsilon$ and
\[
 w^2=q-1+ba-2a(u-R)-(u-R)^2/d,\qquad
 \operatorname{tr}(A^2 B)\le2(H/d)w^2+w^3.
\]
Let $L=E[(q-1)w+ba w-2a(u-R)w]$. Polarizing $\mathcal P(1,w)$ gives
\[
 Ew^3\le L\le \sqrt\Lambda\, s_1+2a\Delta m+2a\sqrt V\,v
 \le 5.8a\epsilon s_1+1.01 aD .
\]
Here $ba-b/U\le0$. Since $H/d=a+(u-R)/d$ and $2(u-R)w^2-(u-R)^2w\le w^3$,
\[
 E\operatorname{tr}(A^2 B)\le 2aD+(1+1/d)L .
\]
Dropping $-b m^2/U$ first gives $s_1<1.75 a\epsilon$ by the positive quadratic root. Now $m^2=D-E(u-R)^2/d-v^2\ge .9999D$; retaining the subtracted term gives
\[
 s_1<1.43a\epsilon,\qquad v<1.02 a\epsilon,\qquad E\operatorname{tr}(A^2 B)<3.012aD.
\]

Clip **only the size** by setting $F=\min(w,m) B/w$, zero when $w=0$. As orthogonal projection onto a Euclidean ball this has $|\nabla F|^2\le\nabla B:\nabla F$ intrinsically. Integration by parts, using $\operatorname{tr}(A^2 B)\ge0$ by eigenvalue ordering, gives
\[
 \begin{split}
 E|\nabla F|^2
 &\le bE\operatorname{tr}(A^2B)+E[(q-1)w\min(w,m)]\\
 &\le bE\operatorname{tr}(A^2B)+m\sqrt\Lambda\,s_1-bm^2/U
             +m v \|(1-q)_+\|_2
 \le 2.02 a^2D .
 \end{split}
\]
Indeed $\|(1-q)_+\|_2\le ba+2a\|u-R\|_2\le5.3a^2$ by $q\ge H^2/d$. Extending F by zero on the normal adds to the gradient square exactly $2\operatorname{tr}(A^2 F^2)$, of mean at most $2m^2(\sqrt{Q/d}+\epsilon)^2<8.05 a^2D$ by $A=B+(H/d)\Pi$. Stability on its centered even components implies $\|F-EF\|_2\le3.18a\epsilon$. Also $\|B-F\|_2\le v$, $\|e-B\|_2\le 2.1\epsilon/\sqrt d$. We conclude
\[
 C_0=E e,\quad C=aI+C_0=M+aN,\qquad
 \|e-C_0\|_2\le6.4 a\epsilon,\qquad .499a I\preceq C\preceq 2.005 a I.
                                                                    \tag{144.3}
\]
This step avoids any bound on $E q^2$.

## 3. Odd regression and the support–quadratic covariance

Let $Y=\nu-Cx$. Because $(A-C)\Pi=(e-C_0)\Pi$, (144.1) and (144.3) imply
\[
 \|\nabla Y\|_2\le6.4a\epsilon,\qquad \|Y\|_2\le6.5a\epsilon .          \tag{144.4}
\]
Indeed $|E Y\nu^\top|^2\le\|N\|_{\rm op} E|Y|^2$ and $b\|T^{-1}\|_{\rm op}\le2.01$. Write $J=N-aT$. Then
\[
 J=C_0T+E Y\nu^\top,\quad T=C+(b-a)N,\quad S-RT=-C_0/a-(b/a)J .
\]
The last equality uses $S=I-N+bT$. In particular
\[
 |J-C_0 C|\le14a^2\epsilon,\qquad |J|\le2.01 a\epsilon,
 \qquad |S-UT+C_0/a|\le .52\epsilon,                               \tag{144.5}
\]
using $|T|\le\sqrt{\|S\|_{\rm op}}$ (Cauchy against $\nu$), and $\Delta\le.501 D/a$.

We record the elementary moment bounds used below. For $z=x\cdot v_0$ in any unit direction and $\xi=\nu\cdot v_0$ the drift of z gives
\[
 E z^{2j}=(2j-1)E[z^{2j-2}(1-\xi^2)]+b E[z^{2j-1}\xi].
\]
Hence $E z^{2j}\le1.01 (2j-1)!!$ through $j=12$: for example $\|z\|_{2j}\le\sqrt{2j-1}+b$ follows by Hölder and the quadratic, but for the factorial estimate use $bE|z|^{2j-1}\le b(E z^{2j}+E z^{2j-2})/2$ and iterate. Also
\[
 E(1+q)z^{24}\le 144 E z^{22}+2E z^{24}<8^{24}/4
\]
by $\mathcal P(z^{12})\ge0$. Each bound with even powers holds also for $|Lx|$ in place of z when $|L|=1$, by diagonalizing $L^\top L$ and Jensen. A further weighted bound is
\[
                   \|zY\|_2\le16a\epsilon,                        \tag{144.6}
\]
since integrating $-\mathscr D z=z-b\xi$ against $z|Y|^2$ gives $\|zY\|_2^2\le \|Y\|_2^2+(b\|Y\|_2+2\|\nabla Y\|_2)\|zY\|_2$. This extends to $|Lx|\,Y$ as well.

Put $h=u-U$ and
\[
 D_2=E h xx^\top,\quad D_1=E h x\nu^\top,\quad D_0=E h\nu\nu^\top .
\]
Then
\[
             |D_2+C_0 C/a|\le36a\epsilon,\qquad
             |D_1+C_0 C^2/a|\le110 a^2\epsilon.                     \tag{144.7}
\]
To prove it, first $|D_1|\le\sqrt{V\|S\|_{\rm op}}\le2.1\epsilon$ and $|D_0|\le\sqrt{V\|N\|_{\rm op}}\le4.1a\epsilon$. Applying $\mathscr D$ to $xx^\top$ and pairing with h gives, since $\nabla h=AX$,
\[
 D_2=\operatorname{sym} E x(AX)^\top+b\operatorname{sym} D_1-D_0,
\]
where sym denotes the average with the transpose. Replace $AX$ by $CX$. For a test matrix $|L|=1$ the error is at most
\[
 \|e-C_0\|_2 \;\|X\|_4\;\|Lx\|_4\le 21 a\epsilon.
\]
Indeed $\|X\|_4\le2.4$: the drift $\mathscr D t=2(d-t+bu)$ for $t=|x|^2$ yields $\operatorname{Var} t=2E|X|^2+b\operatorname{Cov}(t,u)$, so $\|t-R^2\|_2<1.43$ by Cauchy, $E t=R^2-b\Delta$, $E|X|^2\le W$. Now $|X|^2\le(t-R^2)_++2R(R-u)_+$, giving the estimate. With $E x X^\top=S-UT-D_1$, equations (144.5) prove the first part of (144.7). For the second,
\[
 |D_1-D_2 C|=|E h xY^\top|\le \sqrt V\,16a\epsilon\le33a^2\epsilon
\]
by (144.6).

## 4. Stationarity pins a low deterministic eigenvalue

Let $l^2=(w-m)^2+(u-R)^2/d$. Then
\[
 E l^2\le5.6a^2D,\quad l^2\le4(1+q),\quad
 q-Q=2ah+2m(w-m)+l^2-E l^2 .
\]
The first inequality is §2, and the second follows from $H^2/d\le q$, $(u-R)^2/d=(H-da)^2/d$ and nonnegativity. We claim
\[
 \left|E[(q-Q)x\nu^\top]-2aD_1\right|
       \le (16a+50a^{5/6})a^2\epsilon.                              \tag{144.8}
\]
For $|L|=1$, the standard deviation of $x^\top L\nu$ is at most $4.1a$: use (144.6) to replace $\nu$ by $Cx$ at cost $\le16a\epsilon$, then stability on the centered even quadratic $x^\top L Cx$ gives standard deviation $\le2\|C\|_{\rm op}\sqrt{\|S\|_{\rm op}}$. Thus the term from $2m(w-m)$ has norm at most $8.4a^2D$. Subtracting $(E l^2)T$ costs at most $5.7a^2D$. Finally Hölder and the weighted moment bound give
\[
 |E l^2 x\nu^\top|\le 8(5.6a^2D)^{23/24}
 \le 50 a^{5/6}\,a^2\epsilon.
\]
This proves the claim without estimating $E q^2$.

The exact drift pair gives $E[(q-Q)x\nu^\top]=(1-Q)T-bN=-bJ+(1-Q-ba)T$. By (144.2),
\[
 0\le1-Q-ba=\Lambda+b(1/U-a)\le 8.8a^2D.
\]
Consequently (144.5), (144.7), (144.8) imply
\[
 |C C_0(2C-bI)|\le(300 a+50 a^{5/6})a^2\epsilon
                        \le .054 a^2\epsilon.                       \tag{144.9}
\]
Because $|C_0|^2\ge(1-6.4^2a^2)D$ and $C\succeq.499a I$, some eigenvalue c of C satisfies
\[
                           .499\le c/a\le.57.                      \tag{144.10}
\]
Indeed otherwise every eigenvalue of $C(2C-bI)$ would exceed $.079a^2$. This spectral selection works even for arbitrarily small nonzero D.

## 5. Exclusion by a centered square

Take the unit eigenvector $v_0$ from (144.10), and write $z=x\cdot v_0$, $\xi=\nu\cdot v_0$, $y=\xi-cz$, $\mu=Ez^2$, $f=z^2-\mu$, $m_0=c/a$. In this direction
\[
 |\mu-1|\le8a^2,\quad \|y\|_2\le6.6a^2,\quad\|zy\|_2\le16.1a^2,\quad
 \|z\xi\|_2\le1.1a,\quad
 |E z^4-3\mu|\le6a^2 .
\]
Indeed the first uses S, and the last uses the fourth moment drift and Cauchy with the previous estimates. Thus $1.999\le E f^2\le2.001$.

Use $\mathsf H_2=z^2-1,\ \mathsf H_3=z^3-3z,\ \mathsf H_4=z^4-6z^2+3$. We need
\[
                       |E h\mathsf H_4|\le400a^2 .                 \tag{144.11}
\]
For detail $\|\mathsf H_3\|_2\le3$ by the moment bounds and $Ez^4\ge 3\mu-6a^2$, and $\|\mathsf H_3\|_4\le15$ by the twelfth and fourth moments. Let $X_0=X\cdot v_0$. Then
\[
 E X_0\mathsf H_3=(1-Rc)E z\mathsf H_3-R E y\mathsf H_3
                          -E (u-R)\xi\mathsf H_3,
 \qquad |E X_0\mathsf H_3|\le27a .
\]
Also $\mathscr D\mathsf H_4=-4\mathsf H_4+L_4$ with $L_4=4b\xi\mathsf H_3-12\xi^2\mathsf H_2$. Here $\|L_4\|_2\le200a$: use
\[
 E z^4 y^2\le\|zy\|_2\,\|z^3 y\|_2\le16.1a^2\cdot4,\qquad
 \|z^2\xi\|_2\le\|z^2 y\|_2+c\|z^3\|_2\le11a
\]
since $|y|\le1+c|z|$ and the eighth moment is bounded. Hence
\[
 E h\mathsf H_4
 = E[((AX)\cdot v_0)\mathsf H_3]+\tfrac14 E h L_4
\]
where the first expectation includes the polynomial factor. Replacing $AX$ there by $CX$ costs at most $6.4a\epsilon\cdot2.4\cdot15$ by Hölder. The remaining contributions are at most $27ca+\sqrt V\,200a/4$. This proves (144.11).

Since $\mathsf H_4+(6-2\mu)z^2$ differs from $f^2$ by a constant, (144.7) and (144.11) give
\[
 |E h f^2-4a m_0(1-m_0)|\le550a^2.
\]
Consequently, using $\|f^2\|_2\le18$ by the eighth moment,
\[
 \begin{aligned}
 E[(q-1)f^2]&\ge -(1-Q+E l^2)E f^2+2a E h f^2-2m v\|f^2\|_2\\
 &\ge [-2+8m_0(1-m_0)-.13]\,a^2.
 \end{aligned}
\]
Here $1-Q\le ba+8.8a^2D$ and the nonnegative $l^2 f^2$ term was discarded. Also
\[
 2E[f(bz\xi-\xi^2)]
 =2c(b-c)Ef^2+2(b-2c)E fzy-2E f y^2
 \ge [4m_0(1-m_0)-.01]a^2
\]
by (144.6), $|b-2c|\le .141a$, and $E|f|y^2\le E z^2y^2+\mu Ey^2$. But the sum of these last two expressions is $-\mathcal Q(f)$ by the drift of $z^2$. It is strictly positive, since $12m_0(1-m_0)-2-.14>.79$ throughout (144.10). This contradicts ordinary even stability and proves the statement.

## 6. Uppermost crossing application

At a positive B058 maximum at $\tau_{k,k+1}$ in prescribed dimension $N=k+1$, $k\ge10^8$, assume a full-rank convex chamber with $H=u-b$. S98s gives $k^{-1/2}-.793 k^{-3/2}\le b\le b_k\le k^{-1/2}+.413 k^{-3/2}$. Thus $\sqrt k<R<\sqrt k+1/\sqrt k$ and (144.0)'s first two bounds follow. By T132 §1's one-sided pressure and exterior comparison $U>r_k(\tau_{k,k+1})>\sqrt k$. More precisely, putting $r=r_k(\tau_{k,k+1})$,
\[
 W=k+R^2-(2R-b)U\le 1+(R-r)^2-r(b_k-b)\le1+1/k
\]
using $r^2-b_k r=k-1$ and $r<U\le R$. Thus the chamber must be a ball, incompatible with positive deficit at that mass. This excludes the full-rank favorable alternative at an **uppermost** maximizing crossing only, not a prescribed-dimensional theorem in the absence of the other crossings. The same argument works at a zero maximum if the corresponding non-strict $U\ge r$ is established.
