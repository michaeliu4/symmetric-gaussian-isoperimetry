# V60. Frozen switch and spectral pressure comparison across an entire lower branch in rank four

This is the geometric part; [V061](V061-RANK-FOUR-LOWER-BALL-ARC-SIGN-CERTIFICATE.md) supplies the scalar inequality. Use the stationarity and mass conventions of V57/V59. Fix a smooth compact centrally symmetric convex stationary core in rank four, ordinarily even volume-stable, satisfying
\[
 a:=\tau_{34}\le m\le.628,\qquad P=j_3(m),\qquad 0<b\le b_3(m).
\]
Here $P$ and $m$ are probability-normalized Gaussian perimeter and interior mass. By S59 and the monotone hazard comparison $b\ge b_4(a)=:\beta>.57659$ since $j_3(a)=j_4(a)$; by $b_3(.628)<.639$ and [V059](V059-RANK-FOUR-BALL-CONTACTS-AT-0628.md) II, we need only $b\le.638$. Indeed V59 II uses the unrestricted pressure envelope $W_3$, not its lower mass estimate, and S74 holds down to $a$. For $b\in[.57659,.615]$ use [R085](R085-RANK-FOUR-BALL-ARC-SUPPORT.md) for $r\le8.8$, and on $[.615,.638]$ use R82 for $r\le8$. In either case [S081](S081-BALL-ARC-SHORT-SUPPORT.md) gives $u\ge h=1.65$. All arguments below assume these inputs. The estimate does not use a free Gaussian coordinate.

**Angular gain at a fixed knot.** Set
\[
 R=r_4(a),\quad \beta=R-3/R,\quad c=8e^{-R^2/2},\quad p=R^3/16,\qquad
 \omega=(m-a)/c .
\]
Thus $R=2.04417960\ldots$, $.99<c<1$, $cp=j_4(a)=j_3(a)$, $\beta=.57659818\ldots$, $b_3(a)>.60627$ and $0\le\omega\le.0106$. Use the radial variables
\[
 t=r^2,\quad G=t-u^2,\quad X=x-u\nu,\quad
 g=e^{(R^2-t)/2},\quad L=t^2g/16,\quad
 W=\frac{1+R^2/2-(1+t/2)g}{8}.
\]
Then $cW=F_{\chi_4}(r)-a$, $W'(R)=p$. With normalized spherical and Gaussian boundary means $E_0,E$, radial projection gives
\[
 E_0 W=\omega,\qquad E_0(L/u)=P/c,\qquad E_0 f=(P/c)E[uf/L].
\]
Write
\[
 D=(r+2)/3,\quad s=(r-R)/D,\quad \tau=.04,\qquad
 \phi=.73s-.43s^2-.15s^3+.41s^4-.235s^5+.045s^6,\quad C=\phi'(R)/p.
\]
In particular $0<C<1.03$. This radial observable is even on $S^3$, so $E_0|\nabla_0\phi|^2\ge 8\operatorname{Var}_0\phi$ by the spherical harmonic gap. Projecting onto $W-\omega$ via $\operatorname{Var}_0(\phi-W)\ge0$ gives
\[
 E_0[8(2\phi W-W^2)-16\omega(\phi-CW)-|\nabla_0\phi|^2]
 \le 8(2C-1)\omega^2 .
\]
By $|\nabla_0r|^2=tG/u^2$ the boundary version has gradient cost $tG\phi'^2/u$ after multiplication by $u$.

Let $Y$ be any of the radial tests of V61 with $Y(R)=0$ and $0\le k=Y'(R)/p<.41$. Since $b_3=-j_3'$ and
$-j_3''=(1+2/r_3^2)/j_3>3$ throughout $[a,.628]$, the numerical cost above is more than paid by
\[
 P/c-p+[\beta+k(b-\beta)]\omega+8\tau(2C-1)\omega^2
 \le [\beta+k(b-\beta)-b_3(a)]\omega+[8\tau(2C-1)-3c/2]\omega^2\le0.
 \tag{60.1}
\]
The linear coefficient is strictly negative by $b\le.638$. This is where the difference of slopes of the two **explicit** profiles at their switch is crucial. No curvature lower bound on the unknown optimal profile is used.

**Combining normal curvature with the angular gain.** Define the radial divergence notation
\[
 M(f)=[1-bu+(1-4/t)u^2]f-G f'/r,\qquad H=u-b.
\]
The negative Gaussian surface divergence of $(Y+(r-u)\eta)X/L$, multiplied by $L$, equals
\[
 M(Y)+(r-u)M(\eta)+\eta G(\alpha-1/r),\qquad
 \alpha=\mathcal A(X,X)/G
\]
where $\mathcal A=D_\Sigma\nu$, and any unit tangent direction is allowed at $G=0$. Also $D_\Sigma u=H-uq$, $q=|\mathcal A|^2$, gives the exact signed identity
\[
 E[v(uq-H)-v'\alpha G/r]=0
\]
by one Gaussian integration by parts using $\nabla u=\mathcal A X$. The sign of the derivative term is **negative**. Choose $v\ge0$ radial. Even when $\eta-Lv'/r$ has either sign, the combination of $\alpha$ and $q$ is bounded below by its minimum on four vertices:
\[
 (\alpha,q)=(K H,\ell H^2),\qquad
 (K,\ell)\in\mathcal K=\{(0,1/2),(1/12,5/12),(1/4,1/3),(1,1/3)\}.
\]
Indeed $0\le\alpha\le H$, and $q\ge \alpha^2+(H-\alpha)^2/2$. The lower polygon consists of its tangent lines in $\alpha/H$ at $0,1/6,1/3$, extended by the horizontal tangent to $1$. The zero-curvature case is automatic.

For each $(K,\ell)$ form the numerator
\[
\begin{aligned}
 Q={}& L-pu +[\beta+k(b-\beta)]uW
       +M(Y)+(r-u)M(\eta)+\eta G(KH-1/r)\\
 &+L\{v[\ell uH^2-H]-v'KHG/r\}\\
 &+\tau\{8u(2\phi W-W^2)-16\omega u(\phi-CW)-tG\phi'^2/u\}.
\end{aligned}
\tag{60.2}
\]
By the preceding identities, $E[\min_{\mathcal K} Q/L]\le0$. The V61 test is designed to give a strict multiple of $(r-R)^2+G$ as a lower bound simultaneously for all vertices. This forces $r=R$ everywhere and hence the centered rank-four ball, necessarily at $m=a$, excluding every nonround core in this scope.

The pressure correction $k(b-\beta)$ and the angular centering $C W$ make $Q(r,r)$ vanish **to second order** at $r=R$ for every pressure, mass parameter and vertex. Indeed $v(R)=v'(R)=0$ in V61, while the first derivative of $L-p r+\beta rW$ vanishes, $M(Y)(r,r)'|_{r=R}=-(b-\beta)R Y'(R)$ and $\phi'(R)=CW'(R)$. This cancellation is algebraic, not a rounded equality.

The angular inequality, exact switch cancellation and four-vertex mixed curvature estimate were independently cold-read by the coordinator and Rank. The rank-four conclusion is subject to the fully checked rational signs in V061. Combining with V059, the only rank-four effective contact on the whole prospective rank-three arc is the centered round rank-four ball at the lower knot. This is one essential rank, not the full ball branch.
