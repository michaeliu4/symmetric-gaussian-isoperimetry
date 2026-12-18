# V112. Scalar comparison on the full right ray

Use V109 with V110 §3's amended weight and .516, and T146's exact prices (in particular \(c=.10\) for all \(x\le .50\)). Then the scalar inequality in (109.1) holds whenever \(s\ge1.70\), **all** x, for \(.065\le b\le .10\).

### 1. A linear cap for x

Put \(M=1.32\). With \(z_0=\min(.93,z)\),
\[
              x\le R-1.30 z_0,\quad
 R=1.53\ \text{always},\qquad R=1.495\ \text{if }y=a/b\le .68.
\]
Indeed use \(a_*=.10,.068\) respectively. The claim is automatic to \(z_0=.38\). Above that value use V102 §1 with \(\ell^2\) relaxed to M and a increased to \(a_*\). If \(t\le a_*/z_0\) use \(x\le t\le.264\), sufficient even at .93. Otherwise the same monotonicity as in V104 §1 gives
\[
 M^2 x\le a_*z_0(3M-2z_0^2)+(M-2a_*^2)(M-z_0^2)^{3/2}/\sqrt{M-a_*^2}.
\]
For \(A=M^2(R-1.30z)-a_*z(3M-2z^2)\), the degree-three and degree-six Bernstein minima of \(A,(M-a_*^2)A^2-(M-2a_*^2)^2(M-z^2)^3\) are respectively \(>.351,.00292\) and \(>.357,.00597\) using cuts \(.38,.60,.75,.79,.82,.84,.87,.93\).

### 2. Three radial lines

Write \(s_2=\min(s,2),\ L_+=1.04(s_2-1.70)+.79\min((s-2)_+,.5)\). For a band \((x_d,x_u]\) in the table below we have
\[
 4(1-Y)-WG\ge F_0,\qquad
 F_0=\begin{cases}
 1.084+.91(s_2-1.70),&x\le .10,\\
 1.12+.085(x_d-.10)+.18(b-.065)+L_+,&.10<x\le .50,\\
 1.175+L_+,&x>.50 .
 \end{cases}
\]
In the first row use R180 and nonnegative nodal heights, \(\delta\ge s^2-1\) and
\(\widetilde H/A_0\ge.99899(1-.083/4)/(1+.01/2.69)>.96\)
where \(A_0=4(1-\sqrt{2/(1+s^2)})/(s^2-1)\). The resulting lower bound \(.96(s^2-1)A_0\) is increasing, concave on [1.70,2], and suffices at both endpoints. In the second row use R188, with T145/T145a for the real-to-actual correction. In the last row apply T137's nodal chord and R183; for each \(j=1,2,3,4\), take \(n=\deg R_j\) in R177's right-hand Bernstein data and subtract the proposed line multiplied by \((s+1)^n\) from
\[
 \sum_{i=0}^n {n\choose i}(s-1)^i 2^{n-i}
       [R_j[0,i]+(b/.065)R_j[1,i]]/DR_j .
\]
The ordinary Bernstein minima in degree \(n+1\) exceed 1.55 on [1.70,2], [2,2.5], at both b endpoints. Beyond 2.50 use monotonicity of the real or nodal product tilt (pointwise in the tube parameter, including after cutoff). The file V112-aux.py reproduces the support and nodal coefficients.

On rows with \(\omega>0,\ 1.70\le s\le2,\ z_0\ge.70\) add the following to \(F_0\):
\[
              \frac{\omega}{s}\frac{(z_0x_d-.10)^2}{M-z_0^2}.
\]
Indeed V111, after subtracting \(s^5 W\le w\exp(.75\theta)\), leaves at least \(\omega V/s\) where \(V=\sum\alpha_i^4-x^2\). Cauchy applied to \(\alpha_i(\alpha_i-x)\) against \(z\alpha_i-a\) gives \(V\ge (zx-a)^2/(\ell^2-z^2)\) by \(\sum\alpha_i=z/a\); read the undivided inequality when the denominator vanishes.

### 3. Comparison after blending

On \(z\le.93\) replace z below .10 by .10 (blend unchanged, positive part decreases, and \((.93-z)(zx-a)\) increases). On \(z>.93\) use .93 and omit the positive square. Put
\[
\begin{split}
 X&=\min(x_u,R-1.30z),\qquad b_2=.2b-.01\le b^2,\\
 (D_0,D_1)&=(.004,0)\quad(x\le.10),\qquad (.00155,.106)\quad(x>.10),\\
 P^\#&=r(p_0+D_0)+(1-r)(.4489s^2+.08s s_2),\qquad d_0=1-.10s X\ (s\le4),\ \ .60\ (s>4).
\end{split}
\]
Here \(p_0\) is V101's unshifted low \(sP_0\), using .0065. Put \(u=.5,\ v=.01\), replacing u by .68 for the .15 row below, v by .0068 for the .25 row, so \(u b_2\le B\le v\). Use \(N_0=.001\) on the first row, \(c(X-b)^2\) otherwise: the active right node satisfies \(u_*\ge \ell_*+.5\ell_*^3>b\) by S98s. Take \(T_0=.02(s-1)^4\) to 3, \(.11s\) beyond. Finally \(J=.0871X\), except on \(x>.50,s\ge3\) use \(J=.151(1-X)\).

With the additional term in §2 included when indicated, it suffices to verify
\[
\begin{split}
 L={}&F_0-N_0-.0065(s+1)(s-.95)^2-T_0+(s^2-1)(f^2-.49^2)\\
 &+u b_2[.1077(s^2-1)+.977(f-.49)]+2(f-.516(sz+v))^2\\
 &-2.4s^3(.93-z)(b X z-u b_2)-b s^3J+rD_1 b(s^2-1)\\
 &-(s^2-1+bXs)P^\#-h^2(s^2-1+bXs^3/d_0)\ge0 .
\end{split}
\]
The square may be used through .93 since \(f\ge f_L>.516(.93s+.01)\) on the ray; omit it for the separate \(z>.93\) case. For the mean terms use \(.49^2-f_*^2\ge.1077 B,\ 2f_*\ge.977\), and \(S\ge.95\). Use \(D\le D_0-D_1 b\) from (110.1), dropping a favorable \(b^2 Xs\,rD_1\). On the special J rows use \(x^{1/3}\le1-(1-x)/3\) in \(.226x(x^{1/3}-x)\); the combined \(-b s^3 J-bxs P^\#\) is worst at X since \(P^\#/s^2\ge.18\) directly from the profiles. All other replacements \(x\to X\) have the unfavorable sign individually.

### 4. Exact scalar certificate

Use successive bands with upper endpoints
\[
 .10,.25,.30,.325,.35,.365,.375,.38,.40,.42,.44,.50,1,1
\]
(the final two are both \((.50,1]\), in order \(c=.15,.25\)); corresponding \(\omega\) are
\(0,0,.138,.42,.42,.47,.47,.47,.63,.615,.615,.54,0,0\).
Use b endpoints by concavity. For z use cuts
\[
 .10,.20,.30,.40,.475,.55,.65,.70,.75,.79,.82,.84,.87,.89,.91,.93,
\]
adjoining both \((R-x_u)/1.30,\ (R-x_d)/1.30\), retaining only feasible subintervals. With \(w=s^{1/20}\) multiply L by \(w^{30}d_0\), additionally by \(M-z^2\) where the extra term in §2 applies. Use degrees (8,135) in (z,w) on the first four rows, (8,110) on the last. Use ordinary coefficients about the left endpoint in w for the final ray. As in V104 extend the relevant *polynomial* on each checking interval.
\[
\begin{array}{c|c|c}
 s&w&\text{lower bound on nonzero coefficients}\\\hline
 [1.70,2]&[1.02688,1.03527]&.00114\\
 [2,2.5]&[1.03526,1.04689]&.1196\\
 [2.5,3]&[1.04688,1.05647]&1.146\\
 [3,4]&[1.05646,1.07178]&.7070\\
 [4,\infty)&[1.07177,\infty)&.0000406
\end{array}
\]
All coefficients are nonnegative. The accompanying V112.py uses integer-scaled binomial homographies and exact sign assertions before floating display, with V112.out recording the nonzero minima. This proves only the right-ray part of the scalar comparison, conditional on the cited inputs.