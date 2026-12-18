# S-OPTION-14. The translated cubic also recovers the omitted normal slot

**Supplement only.** Use the ordinary T133/T240 positive-core setting at \(0<b\le.15\) after R253-ray-cost, R254-inward and T256. In particular use their bounds at \(z=0\), not at a varying dilation. There is a useful stronger conclusion
\[
 \boxed{\qquad c/\epsilon<.561+.709\sqrt D-.15D
                   <\min\{.601+3D,\ .620+2D,\ .671+D,\ .821\}.\qquad}
\]
No terminal contradiction is assumed or proved here. We use the method of R252-normal-column with a new coefficient: cancel **all** of the linear \(t\) against the signed pressure test, then keep \(1.3055 X-\gamma\) together. This sharpening is not needed if the ordinary terminal argument only requires \(c\le\epsilon\).

## 1. Pay the trace before fitting the omitted column

Use R253 notation \(j=E(\theta-a)^2/\epsilon,\ Y={\rm Var}(A+\theta\nu\nu^\top)/\epsilon,\ Y_p=E|\Psi-pE\Psi|^2/\epsilon\), and \(X=y(\Xi+\Lambda-v)/D\). Then
\[
 y>.841,\quad g=.496,\quad e=.0225,\quad
 J\le.95,\quad j\le.65,\quad H\le.68,\quad Y<1.261,\quad
 m^2\ge1-.0225[1+.16(.558+.295/.977)]>.974.
\]
In (253.2) apply (253.3) on fraction \(\beta=\mu m^2(1+D)/(2y)\) with \(\mu=1.3055\), allowed since \(\mu(1.16)<2(.841)\). The first Young cost after \((\lambda-2v_0)/2\) is \(<.0103w\). The remaining square-root terms are at most \(.0505\sqrt w\) by \(r\le.198\), hence after \(-.795w\) they cost \(<.00081\). Thus
\[
 Y_p\le 1.3055(.583)+.12375(.65)+.075(.279)+.01125(.68+1.261)+.00081<.886.
\]
In (253.2), \(Z_0\le1+.0225(2\cdot.68+.65)D\), and
\(Z_1\le D/(1+D)+.0225D(2D\cdot.68+.65)<1.015D\).
Therefore the mixed Cauchy term is at most \(.709\sqrt D\).
Since \(\delta\ge(.4735)^2 D/.504>.444D\) by R254,
\(\gamma\ge.46216+.444D\). Hence
\[
 \mu X-\gamma\le\mu\sqrt{\gamma/2}-\gamma
 \le \mu\sqrt{.46216/2}-.46216-.321(.444)D
\]
by concavity. Applying (253.2) as in (253.4) but with this common price, using \(1/(1+D)\le1-D/1.16\), gives
\[
 Y-\gamma+\lambda
 \le .6696+.124j+.709\sqrt D-.208D .                        \tag{1}
\]
For verification the constant term is bounded by
\[
 \mu\sqrt{.46216/2}-.46216+.075(.279)+.01125(.68+1.261)+.00081
 +.279(1.5+.021\mu)+.15(.516+.15\cdot.279)-.15(.487)\mu(.516)
 <.669593 ,
\]
and the downward slope is at least
\(.321(.444)+.15(.516+.15\cdot.279)/1.16-(.279/2)(.0225)(2.01)>.20835\).

## 2. Recover the geometric loss under the same scalar stability

Let \(B_m=F\Sigma^{-1}-aI,\ L_0=M(I-N)^{-1}\). The translated cubic and commutator in R254 at zero give
\[
 \rho\le.240,\quad \|\Sigma^{-1}\|\le1.070,\quad \|B_m\|\le.091,\quad
 \|B_m^\top-B_m\|\le1.006(1.070)(.240)c/2<.130c.
\]
Use a weak inequality if \(c=0\). Thus
\(\|N\|\le1.006(.240)^2+.0036<.062\) and
\(\|L_0\|\le a+\|B_m\|+bc/.938<.243\).
Put \(f=\nu^\top B_m\nu,\ Z=Ef^2/\epsilon,\ \sigma^2={\rm Var}(f)/\epsilon,\ n=E|B_m\nu|^2/\epsilon\).
By R248 §2,
\[
 |Ef|/\sqrt\epsilon\le \sqrt D(g+.093+.091\cdot.15)<.61\sqrt D,
 \qquad n\ge g^2(1-e)+2g\delta>.240+.440 D .
\]
Indeed \(\delta\le.555-.496+1.504(.0225)<.093\);
for the first bound use \(Ef=I(u(u-a)^2)-ac+B_m:C_0\), and for the second retain \(u^2\ge g^2 b^2+2gb(u-gb)\) inside \(I(u^2(u-a)^2)\).

Apply R252 §2 to the scalar \(f-Ef\). In its stability bound the coefficient of \(\sigma\) is at most
\(2\sqrt{.279+.295/.977}(.091+.61\cdot.15\cdot.16)<.162\).
The derivative uses \(A=L_0\Pi+(A-L_0\Pi)\), the latter error with mean-square \(\mathcal E\le1.261\epsilon\). Hence
\[
 1.97\sigma^2\le(.486\sqrt{n-Z}+.213)^2+.162\sigma,
\]
since \(2(.091)\sqrt{1.261}+.13\sqrt{.0036}<.213\).
Apply the tangent bounds at \(n-Z=.35^2,\ \sigma^2=.31^2\); use \(Z\le\sigma^2+.61^2D\). This gives
\[
 Z\le .105+.238(n-.240)+.284D .
\]

By orthogonal columns as in R252 §3, replacing \(L_0\) by \(F\Sigma^{-1}\) costs at most \(.15\sqrt{.0036\cdot.062}/.938<.0024\) in the scaled \(L^2\) norm of the normal column. Thus
\[
 Y\ge\mathcal E/\epsilon+.928(j+n-2\sqrt{j Z})-.0006
\]
by \( .99(.938)>.928\). Equation (246.2) yields
\(c/\epsilon\le \mathcal E/\epsilon-\gamma+\lambda+.047D\)
by \(2.07c^2/\epsilon\le2.07(.0225)D\).
In (1) maximize in \(\sqrt j\); the new terms are at most
\[
 \frac{.928^2 Z}{.928-.124}-.928 n
 \le - .11025+.00805D,
\]
using the affine upper bound on Z then the lower bound on n. This proves the displayed result by completing the square in \(\sqrt D\) (and \(D\le.16\) for the last constant). No second copy of the scalar radial slack was charged.