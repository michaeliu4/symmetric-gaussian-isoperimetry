<!-- Hour 13 working checkpoint: equations and signs to audit independently. No global mixture or geometry claim. -->

# G144. Scalar transfer for V102 in the outer half-angle bin

This proves only the **second** inequality (102.3) with V103's .510 center, on
\[
                 .38<x\le .50,\qquad 0<s\le1.70 .
\]
Assume the V102 hypotheses, T142, the R176 real-angle result and T141–143. We use V102's own tapered hinge, not the variable one used for (143.3). This proof has no global angle assumption; it does not prove the gradient inequality.

## 1. Angular payment survives the change of hinge

Write \(t_i=\kappa_i/s\), \(t=\max t_i\), \(g(y)=28(y-.47)_+^4\) to .725 and \(g(.725)(y/.725)^2\) thereafter. The V102 hinge price is \(b s^3\nu_* J\) for \(\nu_*=\min(s,1)\),
\[
 J=\sum t_i(t_i-x)g(t_i),\qquad h_0(y)=g(y)/y .
\]
The global bound \(g(y)\le.226 y^2\), summing and using \(t_i\le x^{1/3}\), gives
\[
 0\le J\le .226\,x(x^{1/3}-x)\le.36(x-.066)^2 .
\]
Here nonnegativity follows from monotonicity of \(h_0\), and the final ratio is decreasing by dividing both sides by \(x^2\).

For sharper control write \(V=\sum t_i^2(t_i-x)^2\). The ratio \(J/V\), when \(V>0\), averages the secant slopes of \(h_0\) from x to each \(t_i\) under these weights. Up to .725 the function is convex by two derivatives; beyond it is linear through the origin with smaller slope. Thus if \(x\le X,\ t_i\le Y\), \(Y>X\), its secant slope is bounded by
\[
                  \frac{g(z_*)}{z_*(z_*-X)},\qquad z_*=\min(Y,.725).
\]
If t is large, Cauchy on the other entries bounds the fraction of the weights carried by the maximum by \(1-t^2\), since
\(V\ge t^2(t-x)^2/(1-t^2)\).
Consequently:
* For \(X=.40,\ t\le.64\), the slope is below .153. For \(t>.64\), the other entries are \(<.55\) by cubes; use at most .503 for t and .014 for the others. The resulting ratio is \(<.304\).
* For \(X=.50,\ t\le.66\), the slope is below .346. On \(.66<t\le.70\) the other entries are \(<.60\); use .560 and .134. For \(t>.70\) they are \(<.54\); use .726 and .032. Thus the ratio is \(<.390\).

If \(V=0\) the price is zero. In the band \(1.02\le s^{1/10}\le1.06\) the two T141 rows have the extra angular reserves \(.02050G/s,\ .02827G/s\) respectively by (143.5). These pay the full price since \(.065\cdot.304<.02050,\ .065\cdot.390<.02827\). The upper end of this band exceeds 1.70. Together with R176 and (143.1), this gives
\[
 4(1-Y)-\delta[h_L^2/d(sx)+sP_L]+(q-1)(f_L^2-f_*^2)+2Bf_*(f_L-f_*)
 \ \ge WG+N(x)+.0062{\cal D}+.02(s-1)_+^4+b s^3\nu_*J
\]
for the **unblended** trial.

## 2. Normalized support pays for the displacement

Now use V103 §B notation \(H=h_L,F=f_L,J=h_H-H,N=f_H-F,U=F-.510(.93s+.004225),V=N+.2205s\); the local symbols J,N,V no longer denote hinge, table price or variance. Use \(z=H_{\rm mean}/(s\,Eu)\) as in V102 and \(j=1-r\). The sector \(z\ge.93\) is absent by V102 §1. Moreover if \(x>.46\) then \(z<.86\): otherwise the first V102 aperture inequality implies \(t\le.764\) using \(a\le.065,\ell^2\le1.578\), and the third implies
\[
 x\le .764-\frac{(.764\cdot.86-.065)^2}{.764\cdot1.578-.065\cdot.86}
       <.46 .
\]
The monotonicities are those of V102 §1. Hence \(j>.15\) in the latter sector.

Use two sets of upper bounds \((X,c,d_0)=(.46,.0267,1.054),(.50,.0293,1.059)\), the second when \(x>.46\). Write \(u_0=.065X\). Then \(1/d(sx)\le d_0\) and, using \(a\ge b/2,\ .93-z\ge .4325j,\ z(.93-z)\le .93\cdot.4325j\),
\[
 2.4 b(.93-z)(zx-a)\le 2.4 b\cdot.4325 j(.93X-b/2)\le c j .
\]
The V103 change-of-value lower bound is now \(2U^2+jA+j^2B_1\), where
\[
 A=2(s^2-1)FN-T-cs^3+4UV,\qquad
 B_1=(s^2-1)N^2-d_0J^2[(s^2-1)_++u_0s]+2V^2,
\]
\[
 T=\begin{cases}
 (s^2-1)[2H(J_+-d_0J_-)+.5209s^2-p_0]+u_0s[2d_0H J_++ .5354s^2-p_0],&s\le1,\\
 (s^2-1+u_0s)(2d_0H J+.5239s^2+.0115-p_0),&s\ge1 .
 \end{cases}
\]
Indeed \(T\) bounds \(\delta[2H J/d(sx)+s(P_H-P_L)]\) above since \(0\le bx\le u_0\), the frozen D is in \([-.0115,.003]\), and \(J\ge0\) on the right to 1.70. The term \(2Bf_*jN\ge0\) is dropped. The center earns \(2(U+jV)^2\) by \(U>0\) and V103. The clipping term containing \((sx-4)_+\) vanishes.

Below 1 use \(R=0\) on \([0,.75]\), \(R=1\) thereafter. The three signs
\(U>0,\ 8B_1-R^2\ge0,\ A+RU\ge0\) suffice by completing the square. In degree six on intervals cut by \(0,22/47,.75,1\) the Bernstein coefficients are bounded below, over both X, by
\[
  (.148,0,0),\qquad (.077,1.29,.129),\qquad (.013,2.64,.00126).
\]
Above 1 use \(s=y^{20}\), multiply all signs by \(y^{30}\) and take degree 110. For the delay branch take \([1,1.00075]\); after the delay use intervals cut by \(1.00074,1.005,1.015,1.022,1.027\). This covers the switch at \(\sqrt{1.0015}\) through \(s=1.70\). For \(X=.46\), take \(R=2.6+1.95(s-1)\) in the same three signs. The two sets of minima exceed
\[
 (.00992,.429,.000685),\qquad (.00990,.552,.000677).
\]
For \(X=.50\), use the lower bound \(j>.15\); the four signs \(U,B_1,A+.30B_1,2U^2+.15A+.0225B_1>0\) suffice by monotonicity in j. The coefficient minima exceed
\[
 (.00992,.898,.255,.0171),\qquad (.00990,.952,.255,.0171).
\]
These are direct binomial expansions as in V103. Thus the change is nonnegative and the scalar estimate follows with room to spare in the \({\cal D}\) coefficient. No conclusion on the other chambers, the blended spatial estimate, or unrestricted profile follows from this transfer alone.
