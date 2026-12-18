# R257-soft-square. One softened shell square, through .18

Keep the hypotheses and notation of R256-fit. We prove
\[
 D<.264,\quad\kappa<1.27,\quad t<.617,\quad\gamma<.604,\qquad\lambda<.31 .
 \tag{257.1}
\]
This is an **interior estimate**, not an exclusion. No pressure subdivision, rank enumeration, or computation of an unknown eigenvalue is required. Use the least \(z\in[0,1]\) with (256.1):
\[
 (D,\kappa,t,\gamma,\lambda)\le(d,k_0,t_0,\gamma_0,\lambda_0)
 =(.264+.106z,\ 1.27+.45z,\ .617+.070z,\ .604+.103z+.038z^2,\ .31+.145z).
\]
The set contains 1 by S-OPTION-16. The normal face is already strict by R256. Two gains in the other faces are to track the **fourth** spectral moment instead of the second, and to soften the predictor before paying the pressure error. We use T223 under the ordinary-stability argument of T244, not a spectral gap.

## 1. Size and operator prices

Use \(b_*=.18,\ g=.494,\ e=b_*^2k_0,\ r=\gamma_0-g+(2-g)e,\ R=g+.46\gamma_0\). As in S-OPTION-16 and R254, write
\[
 S=\Sigma^{1/2},\quad U=S^{-1}FS^{-1},\quad I(f)=\mathrm{tr}\Sigma f(U),\quad
 C_0=N-F\Sigma^{-1}F,\quad G=NF^{-1}-aI_n .
\]
We have \(U\succeq gbI_n,\ F\succeq .49bI_n,\ \|\Sigma\|\le 1.009\) by R27: the g test of S-OPTION-16 holds with \(L\le.166\) since \(.453\cdot.366<.166\), and \(3-Q\le2+.0324(1+.166)\). Hence
\[
 \delta=I[(u-gb)(u-a)^2]/(bD)\le\gamma-g+(2-g)e\le r,\qquad
 D\le\frac{(1-g)r}{(g-e)^2+Rr}<d.
\]
Indeed use the lower bound for \(\delta\) in S-OPTION-16 and \(1-y>.46\gamma D\), then monotonicity since \((g-e)^2>.46r^2\). For the strict sign the cleared margin \(d[(g-e)^2+Rr]-(1-g)r\) exceeds \(.002164-.003294z+.005129 z^3>0\) by expansion and the cubic minimum.

Put
\[
 \omega=.168+.135z,\quad P_0=.15+.083z,\quad K=1.123+.077z,\quad \rho=P_0+b_* .
\]
The translated cubic of R254 §§1–2 gives
\(\|U\|\le a+P_0,\ \|\Sigma^{-1}\|\le K\).
For precision the three signs used there are
\[
 \begin{split}
 2\omega(g-e)+R\omega^2-r&>.00197+.02876z-.02523z^2,\\
 K(1-ed)-1-\rho^2&>0,\\
 (P_0+b_*(y-g))(P_0-b_*y\omega)^2-(1-g)K b_*\omega^2&>0 .
 \end{split}
\]
For the second use concavity and endpoints. In the third use log concavity in y before subtraction and T260. At \(y=.70,1\) the margins in millionths exceed respectively \(218-279z+233z^3,\ 570-258z-185z^2\). The third sign at the actual b follows after dividing by b. Thus \(I[(u-gb)(u-a-\omega a)^2]\le b(1-g)\omega^2\) excludes a larger eigenvalue by the same increasing quotient with denominator \(1+u^2\) as R254.

Use
\[
 A_1=.218+.138z,\quad H_1=.108+.016z,\quad
 i=g^2 b_*^2+b_*(\rho+gb_*)r,\qquad N_1=i+e A_1^2 .
\]
Then
\[
 \|G\|\le A_1,\quad \operatorname{Sym}G\succeq-H_1I_n,\qquad
 E|G\nu|^2/D\le N_1,\qquad \sqrt{N_1}\le.1512+.062z .
 \tag{257.2}
\]
For the first two repeat R254 with
\[
 L_1=.0687+.0705z\ge Ked/(2gb_*),\quad
 L_2=.0222+.0124z\ge Ked/[2(P_0+.70 b_*)],\quad \alpha=.33 .
\]
Multiply out, or use endpoints after moving the denominators. In fact
\[
 \|G\|\le(1.228+.043z)\max\left\{
 \sqrt{\max(.0911^2,L_1^2)+L_1^2/\alpha},
 \sqrt{(P_0+L_2)^2+L_2^2/\alpha}\right\}
\]
by splitting \(J_0=S^{-1}C_0 S^{-1}\) at \(Kc/2\) before Cauchy, as in R251; this increasing convex expression fits \(A_1\) by endpoints. The Sylvester estimate of R254 gives the lower spectral price
\[
 (1-g)b+1.009K\rho c/4+c/(8\cdot.49 b)\le H_1
\]
by \(c\le b^2k_0d\) and endpoints. The third sign in (257.2) is R251 §3 unchanged: the slack \(r-\delta\) pays both mixed traces. For the last, the squared margin has nonpositive coefficients from degree two onward; use endpoints.

## 2. Fourth moment of the predictor

For Hilbert–Schmidt norm \(|\cdot|\), we claim
\[
 |G^\top G|\le H_4:=1.009K\big[.0593+.036z+Ked(2.20+1.25z)\big] .
 \tag{257.3}
\]
Indeed \(I((u-a)^2)=D-c\), and
\[
 (u-a)^2\le(a-gb)^2+(u-gb)(P_0-a+gb).
\]
Multiply by \((u-a)^2\) and sum. This yields
\[
 \operatorname{tr}(U-aI_n)^4\le Kd\big[b_*^2(1-g)^2+
                b_*r(P_0-b_*(.70-g))\big]\le(.0593+.036z)^2 .
\]
The first uses \(a\ge .70b\) and the increase in b of the resulting bound. The squared margin in the second is concave by expansion and positive at both ends.

Now \(S^{-1}GS=V_0=U-aI_n+J_0 U^{-1}\). By \(J_0^2\preceq KcJ_0\),
\[
 0\preceq V_0^\top V_0\preceq (U-aI_n)^2+W,\qquad
 W_{ij}=(J_0)_{ij}\frac{u_i(u_i-a)+u_j(u_j-a)+Kc}{u_i u_j}
\]
in the U basis. The absolute value of the fraction times \(b/b_*\) is at most \(2.20+1.25z\). The negative part costs at most \(2(1-g)/g\). For the positive part use the endpoint principle in each u to test \(gb,a+P_0\); indeed \(a\le b\) and the coefficient of \(1/u_i\) need not be positive, but when negative the function increases, still giving an endpoint maximum. For both low, both high, and mixed endpoints respectively use
\[
 \frac{2[L_1-b_*(.70-g)]}{g b_*},\quad
 \frac{2(P_0+L_2)}{P_0+.70b_*},\quad
 \frac{P_0+2L_2}{g b_*} .
\]
For both low combine terms before taking the positive part at \(b=b_*\); the price before maximizing is proportional to b. The other two prices follow by monotonicity of \(b/(P_0+.70b)\). All fit by multiplication. Since \(|J_0|\le Kc\le Kb^2 k_0d\), the triangle inequality and monotonicity of the Hilbert–Schmidt norm in positive order give (257.3), allowing \(1.009K\) for conjugation.

## 3. The softened square

Let \(u_0=.92\). In G297 (297.2) use \(u_0G\) as predictor. This replaces the leading gain by \(u_0(2-u_0)\), changes the residual term to \(2u_0G:\mathcal R\), and multiplies both pressure terms by \(u_0^2\). To pay the mixed pressure term use
\[
 E P(G^\top G:A)\ \ge\
 -\sqrt{v\epsilon}\,[H_4\sqrt{A_0}+A_1^2\sqrt{j_0}+
                  (a/b)A_1\sqrt{N_1}] ,
\]
where \(v=EP^2,\ A_0=1.015+.16z,\ j_0=.84+.28z\). Indeed \(A=V+pC-\theta\nu\nu^\top\) in R256; the pC term is nonnegative since \(E Pp=v\), and the other three terms follow by Cauchy, splitting \(\theta=(\theta-a)+a\) and using \(E|G\nu|^4\le A_1^2 D N_1\).

Thus \(X=y(\Xi+\Lambda-v)/D\ge\gamma-E(\lambda)\), where
\[
 \begin{split}
 W_0&=N_1+(.36u_0H_1+(1-u_0)^2)\gamma_0,\\
 B_0&=u_0^2 A_1^2/1.40-.36u_0H_1-.01134,\qquad L_0=.019+.031z,\\
 E(l)&=W_0+L_0\sqrt l+B_0l .
 \end{split}
\]
In detail use \(v\le\lambda\epsilon/2,\ a/b\ge.70\). For \(-.01134l\) retain \(y(\Lambda-v)/D\ge.35 b^2l\) and replace b by \(b_*\) in its combination with the residual charge \(2bu_0H_1(\gamma_0-l)\), increasing since \(u_0 H_1(\gamma_0-\lambda_0)>.35b_*\lambda_0\) (or use the pre-rounded H price proportional to b, as below). To see monotonicity without any endpoint issue use \(H(b)=(1-g)b+1.009 K\rho b^2 k_0d/4+bk_0d/(8\cdot.49)\) first; \(2u_0(1-g)(\gamma_0-\lambda_0)>.35\lambda_0\). Finally
\[
 .18u_0^2[H_4\sqrt{A_0}+A_1^2\sqrt{j_0}+A_1\sqrt{N_1}]/\sqrt2\le L_0
\]
by (257.2), \(\sqrt{A_0}\le1.008+.080z,\ \sqrt{j_0}\le.917+.154z\), and convexity (endpoints below .01885 and .04844).

## 4. Opposing faces

If \(\gamma=\gamma_0\), by T223.2
\[
 X\le s-\frac{(\lambda-\gamma_0/2)^2}{\gamma_0 s},
 \qquad s=\sqrt{\gamma_0/2}.
\]
Tangent \(E\) at \(\gamma_0/2\), with \(|E'(\gamma_0/2)|\le.071\) by \(s\ge.549,\ -.019<B_0<.025\). Completing the square costs at most \(.071^2\gamma_0s/4<.0006\). This gives the contradiction
\[
 \gamma_0\le s+W_0+L_0 s+B_0\gamma_0/2+.0006<\gamma_0 .
\]
For the strict sign bound the first s by \(.54955+.455(\gamma_0-.604)\) (tangent), and the second by \(.55+.065z\) (squaring). The margin by expansion exceeds
\(.000649+.00670z+.00542z^2-.00224z^3-.00022z^4\).

If \(\lambda=\lambda_0\), then T223.1 implies \(\lambda_0\le1.00405/4+E(\lambda_0)\) as in R254 §4. But
\[
 \lambda_0>.2511+W_0+L_0(.557+.131z)+B_0\lambda_0
              \ \ge .2511+E(\lambda_0),
\]
with margin above \(.00571+.0955z-.0207z^2-.00272z^3\).
Finally T259 gives \(t\le\sqrt{\gamma_0/2}(1+.146\sqrt{t_0}+.146^2 t_0/8)<t_0\): replace \(\sqrt{t_0}\) by \(.786+.045z\) and \(.146^2/8\) by .00267. The squared gap exceeds \(.00428+.01763z-.01958z^2-.00030z^3-.000001z^4\). By R256 and §1 every face at the same z is strict. Hence \(z=0\) and (257.1) follows.