# R265. Two pressures on one shell

**Interior estimate only.** Use the smooth positive maximizing contact and ordinary stability of S-OPTION-23 (S23), including T263, now restricted to \(.20\le b\le .22\). With its notation,
\[
 \boxed{\quad\gamma<.665,\qquad \kappa<.745,\qquad
 D<.313,\qquad\lambda<.34,\qquad t<.655.\quad}             \tag{265.1}
\]
The reciprocal estimate on \(X=y(\Xi+\Lambda-v)/D\) and the gapped odd estimate on \(\kappa\) can be used **simultaneously**, because their opposite errors live on the *same* field and are paid at different limiting displacements. This avoids a rank split or successive tightening of the normal fit.

## 1. Move one parameter

Use R263-moving-cost notation with \(B=.22,\ g=.490,\ s_*=1.013,\ \epsilon=b^2D\). By S23
\[
 .675<y<1-.367\gamma D,\qquad
 (D,\gamma,\lambda,\kappa)\le(.427,.89,.539,1.22).
\]
We have \(\sigma=.30\) from R262, \(U\succeq gbI,\ b\|F^{-1}\|\le2.062,\ 2b\operatorname{Sym}G\succeq-.052I\) (S23 row E and R27).
Take the least \(z\in[0,1]\) such that
\[
 \gamma\le\gamma_0=.665+.225z,\qquad
 \kappa\le k=.745+.475z .
\]
Use
\[
\begin{array}{lll}
 e=B^2 k,& \gamma_-=g-1.51e,& r=\gamma_0-\gamma_-,\\
 d_0=.32+.15z,& h=.194+.138z,& \omega=.218+.206z,\\
 K=1.095+.125z,& m=.257+.21z,& n=.202+.109z,\\
 \rho=h+B,& R=\rho+.009+.007z,& s=.022+.033z.
\end{array}
\]
R263 §1's geometric estimates yield
\[
\begin{gathered}
 D\le d_0,\quad\|\Sigma^{-1}\|\le K,\quad\|U\|\le a+h,\quad
 \|N\|<.34,\quad\|G\|\le m,\\
 E|G\nu|^2/D\le V:=g^2B^2+B(\rho+gB)(\gamma-\gamma_-)+em^2<n^2,\\
 \|L_0\|\le R,\quad\operatorname{Sym}L_0\succeq.41bI,\quad
 \|(L_0-aI)\nu\|_2/\sqrt D\le n+.009 .                         \tag{265.2}
\end{gathered}
\]
Here \(m\) is a matrix bound; \(L_0=M(I-N)^{-1}\). In particular \(\gamma\ge\gamma_-\) by S23 (1). To check all substitutions:

* As in R263, \(D\le(1-g)r/[(g-e)^2+(g+.367\gamma_0)r]\), since \((g-e)^2>.367r^2\). The cleared margin for \(d_0\) exceeds \(.00281-.01590z+.03533z^2>0\). The translated cube price \(2(g-e)\omega+(g+.367\gamma_0)\omega^2-r\) exceeds \(.00335-.01287z+.02909z^2>0\).
* \(K(1-ed_0)-1-\rho h\) is concave with both ends greater than .002. At \(y=.675,1\) the cubic \((h+B(y-g))(h-By\omega)^2-(1-g)KB\omega^2\) has respectively all positive coefficients, and lower bound \(.000691-.000470z-.000108z^2\); use log concavity in y and divide by b as in R263. Also \(s_*\rho^2+ed_0<.34\).
* For the \(J_0\) midpoint estimate of R263 use \(\alpha=.235,\ L_1=.0587+.0984z,\ L_2=.0185+.0168z\). The cleared margins \(2gB L_1-Ked_0,\ 2(h+.675B)L_2-Ked_0\) are concave, endpoints above .000012. As there, 
\[
 m^2>s_*K(1+\alpha)\max\{\max(.1122^2,L_1^2)+L_1^2/\alpha,\ (h+L_2)^2+L_2^2/\alpha\}
\]
by concavity of the three differences and endpoint margins \(>.00219\). The mixed-trace bound R251 §3 gives V with actual \(\gamma\) just as in R263, and \(n^2-V\) at \(\gamma=\gamma_0\) is concave with both endpoints above .00046.
* The Sylvester price \([s_*K\rho/4+B/.66]ed_0\) for \(\|L_0-U\|\) is below \(\min(R-\rho,.016)\) by convexity and endpoints. For the last root bound of (265.2) the additional cost over \(n\) is \(\le Be\sqrt{.427(.34)}/.66<.009\).

## 2. The reciprocal pressure

In the deterministic square of S-OPTION-18 §2 use predictor \(uG,\ u=.91\), and put \(F_u=u(2-u),\ H=G^\top G\). Apply the reciprocal estimate R263 §2 with \(s\) above and .41 in place of .435. Its V271 sign at \(D<.427\) is still valid: \(J\in[.9516,1.427]\), \(1.5(2-J)+1.125ab(2-J)^2/J<1.64<3/1.427\) and \(|L_0|^2\le1/.66<3/1.427-.5\). Thus
\[
 X\ge\gamma-E(\lambda),\qquad
 E(l)=A+(P-.06082)l+C\sqrt{l/2},
\]
where
\[
\begin{split}
 A&=F_u V+[.052u+(1-u)^2]\gamma+u^2B s(k+\gamma),\\
 P&=u^2 B(2.062)\gamma d_0\,[m^2/(8s)-.41(.20)/2],\\
 C&=u^2[Rmn+2s(R+B)(n+.009)].
\end{split}                                                     \tag{265.3}
\]
Indeed the pressure reciprocal is multiplied by \(u^2\), the \(\mathcal R\)-term by \(u\), and \(.06082=.052u+.675(.20)^2/2\) retains \(y(\Lambda-v)/D\).

At \(\gamma=\gamma_0\), A,P,C are bounded above by
\[
 A_*=.0826+.0826z,\qquad P_*=.0268+.0447z,\qquad C_*=.0232+.0681z .
\]
These are rounded endpoint chords: the three functions are convex because \(m^2/s\) is convex increasing (derivative positive at zero), and all multiplied factors are nonnegative increasing and convex. The actual endpoints for A are below .082521 and .165196, those for P below .026723 and .071444, and for C below .023129 and .091284. 

If \(\gamma=\gamma_0\), apply T223.2 as in R263 at \(l=\gamma_0/2\) with the upper expression for E. Its tangent slope has magnitude \(<.068\) by \(\sqrt{\gamma_0}>.815\). Thus the square completion costs less than .00085, forcing
\[
 \gamma_0\le \sqrt{\gamma_0/2}+A_*+(P_*-.06082)\gamma_0/2+
             C_*\sqrt{\gamma_0}/2+.00085 .
\]
But use \(\sqrt{\gamma_0/2}<.57773+.09187z,\ \sqrt{\gamma_0}/2<.4085+.065z\), both by squaring. The left minus this upper bound is
\(.00565445+.01016765z-.00945525z^2>0\), a contradiction.

## 3. The opposite pressure

Now suppose \(\kappa=k\). Set \(s_{\rm odd}=(1-v/D)/4+\gamma/2-X\). Apply V276 (276.3) with **no shift**, \(\omega_{\rm odd}=0,\ \sigma=.30\). This gives
\[
 s_{\rm odd}+.075\gamma\ \ge\ .15(.969 k+.097).
\]
For detail, its \(\delta<.068,\ \Psi>.0993\) by \(v/D\le.539B^2/2,\ \rho\le.552,\ K\le1.22\), and \(M_*\le\gamma+.51 b^2k\) by G306. Since \(h_{\rm odd}=1-b^2/4,\ \tau\le\min(1.0121,d_*)\), the net coefficient on k is at least
\[
 (1-B^2/4)^2-B^2\{.005+.30[2(1.0121)(1.068)+.11]^2/32\}>.9733.
\]
For the opposite bound retain actual \(\gamma\) in (265.3), and use \(y(\Lambda-v)/D+v/(4D)\ge .4625(.20)^2\lambda\), increasing .06082 to .06582. The upper expression for \(s_{\rm odd}+.075\gamma\) decreases in \(\gamma\) since
\[
 F_u B(\rho+gB)+.052u+(1-u)^2+u^2Bs+.539(P/\gamma)<.26<.425 .
\]
Thus substitute \(\gamma_-\) into A,P. Here \(P<.0325\); in fact \(P/\gamma\) has the increasing convex upper chord \(.0402+.0401z\) by endpoints and the argument in §2; multiply by \(\gamma_-\) and check at one. Consequently
\[
 s_{\rm odd}+.075\gamma
 \le .25-.425\gamma_-+ A(\gamma_-)+
                 C_*^2/[8(.06582-.0325)]<.15(.969k+.097).
\]
The last difference is concave in z, with both endpoint margins \(>.0131\), by direct substitution. This rules out the second face, so the least \(z\) is zero.

Finally substitute \(z=0\) in the size bound above, giving \(D<.31248\). If \(\lambda\ge.34\), T225 gives \(\lambda\le(1+B^2/8)/4+E(\lambda)\), impossible since the upper expression with \(A_*,P_*,C_*\) decreases there and its value at .34 plus \((1+B^2/8)/4\) is less than .333. T262 (the mean floor follows by S22 with these data) at .655 gives a right side below .65251, proving (265.1).
