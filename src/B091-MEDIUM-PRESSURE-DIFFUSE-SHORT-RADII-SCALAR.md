# B091. The medium-pressure short-radii scalar comparison for x <= .10

**Scope.** Under V109/V110 and T146, use the amended support blend
\[
 r=\min\{1,((z-.10)_+/.83)^2\}
\]
and exact trial functions of V109, \(Ef\le.516,\ .065\le b\le.10\). Then the **scalar** part of (109.1) holds for \(0<x\le.10,\ 0<s\le1.70\), with all admissible z. This does not independently assert the derivative sign, other angular/radial regions, or the whole medium-pressure exclusion.

Write \(u=bx\le.01,\ q=s^2,\ y=s-1,\ S^2+uS=1,\ \delta=(s-S)(s+1/S),\ \mathcal D=(s+1)(s-S)^2\). Here u denotes this scalar, not the support function of the core. R180 supplies \(4(1-Y)\ge WG+.29\operatorname{dist}(x,I_*)^2+\delta\widetilde H\), which earns W and the full proposed N in this row. The hinge is zero, since \(\max_i\alpha_i\le x^{1/3}<.47\). As \(sx\le .17\), \(q-1+bxs^3/d_4(sx)=\delta/d_4(sx)\) exactly.

## 1. The baseline low trial

Let \(R_0,J,\epsilon_h,\epsilon_F,D\) be those of V100 (use V101's smaller .0065 primitive on the right and R180/V110 at the larger pressure). Then \(J(S)=DS^2\). Put \(f_c=.27+.22s\) and \(d_0=1.0015^{10}-1>.015\). Up to \(s=1\) the baseline residual beyond W and N is at least \(F_B(S)+\delta[J(s)-Ds^2]\). Above 1 it is at least
\[
 F_B(S)+\delta[J(s)-D]-us(f_L^2-f_c^2).
\]
These identities follow by subtracting the scalar trial based on \(f_c\) as in V100 (the discarded \(2Bf_*(f_L-f_c)\) is nonnegative). Here \(F_B(S)\ge0\) by the centered test identity (94.1).

The following bounds hold on the indicated radii:
\[
\begin{array}{c|c}
 \text{input}&\text{bounds}\\\hline
 \partial_s(\widetilde H-A)&\ge-.031\ (s\le1),\quad \ge-.015\ (.995\le s\le1.70)\\
 \epsilon'_F&\ge-.0044\ (s\le1),\quad\ge-.0015\ (.995\le s\le1.70)\\
 R'_0-\epsilon'_h&\ge.052\ (s\le1)\\
 R'_0&\ge .052\ (s\le1),\qquad \epsilon'_h\le0\ (.995\le s\le1.70).
\end{array}
\]
For the first row, use \(A=4/[R(R+\sqrt2)]\), \(|A'|<.903\) since \(s/R^3\le2/(3\sqrt3)\) and \((2R+\sqrt2)/(R+\sqrt2)^2\) decreases in R. The three factors in \(G_z/A\) of R182 have upper bounds \(1.00862,1.00148,1\); their lower derivative bounds are \(-.083\cdot .545/4,-.000612,0\). Multiply by \(d_z\le1.00135\) at the adjacent nodes. This gives \(\partial_s(d_zG_z/A)>-.012\) and \(d_zG_z/A<1.0115\). On \(s\ge.995\), \(1-B_z/R\ge-.0026\) so the first factor is at most \(1.000079\) and the product including \(d_z\) is \(<1.00292\); also \(A<1.004\) there. The tiny R166 adjustment is bounded below in derivative by \(-.00003\), and vanishes for \(s\ge.995\). These imply the first row. For the second, divide the quadratic numerator of \(\epsilon_F\) by \(s+1/S\): its derivative is bounded below by
\[
 -u c^2-\frac{2cBf_*+u|f_c(S)^2-f_*^2|+u c(.27+f_c(S))/S}{(s+1/S)^2},\qquad c=.22.
\]
Use \(|f_c(S)^2-f_*^2|<.00110,\ 1/S<1.006,\ B\le.01\). The third row uses
\(\epsilon_h'\le \max(0,h_L^2+1.98s h_L h_L')/98.01\). The attached first script checks the radial polynomial after the rational substitution \(s=2t/(1-t^2)\), using the lower rational \(\sqrt2\) endpoint in
\(-A'=4s(2R+\sqrt2)/(R^3(R+\sqrt2)^2)\). \(R_0'\ge .052\) alone is V100. Finally the same derivative numerator is negative for \(s\in[.995,1]\) by the left h, and for \(s\ge1\) by \(h_L=.905s^{-3/4}\) and \(us\le.017\).

Since \(D\le.004\), the derivative of \(J-Ds^2\) on the left is at least .0086. This pays \(.0065\mathcal D\) on both sides of S below 1. On \([S,1]\) the stronger estimates give at least \(.052-.015-.0015-.008=.0275\), hence \(J(1)-D\ge .0134u\) using \(S\ge.995\).

For \(1\le s\le1.70\), V100's radial bound with the reduction from .023 to .0065 yields
\[
 R_0(s)\ge .0595y+.02y^3/(s+1);
\]
the change in the primitive earns \(.0165 y\) since \(s^2-s^{1/5}\ge1.8(s-1)\). The sharper
\(R_0(s)\ge .103y+.02y^3/(s+1)\) for \(1\le s\le1.11\) is checked in the second script: multiply \(4+(q-1)(f_L^2-e^2-h_L^2-p_0-.103y)-.02y^4\) by \(t^{30}\) at \(s=t^{20}\), then square against \(4\sqrt{2/(1+s^2)}\). The two zeros at \(t=1\) on the delay branch are exactly removed. The debit \(us(f_L^2-f_c^2)\) is at most \(.031\,\delta y\) on the right, using \((1+y)(.98+.79y)/(2+y)\le .49+.68y\) for \(y\le.70\), and \((y-d_0)_+/y^2\le1/(4d_0)\). Thus the baseline alone pays \(.0065\mathcal D+T\) (the \(.02y^3/(1+s)\) term pays \(T\le.02y^4\)). For \(1\le s\le1.11\) retain the sharper surplus
\[
      \delta(.0101u+.080y)-.35u s(.98+.79y)(y-d_0)_+                 \tag{91.1}
\]
*after* the required costs. This uses \(s-S\le y+u/2,\ J(1)-D\ge.0134u\), the sharper .103 radial sign and the exact delay debit rather than .031.

## 2. Change from the low trial to the actual blend

There is no change if \(z\ge.93\). Otherwise put \(j=1-r,\ H=h_L,\ F=f_L,\ J_h=h_H-H,\ N_f=f_H-F,\ U=F-.516(.93s+.01),\ V=N_f+.21414s\). Then \(f-.516p\ge U+jV>0\) by \(.93-z\ge.415j\), \(B\le.01\), and the sign of U checked below. The contribution of the support pressure, divided by \(j s^3\), is at most
\[
 .92628u-.996 ab \ \le\ \min\{.00431,\ .92628u-49.8u^2\}.
\]
Indeed \(z(.93-z)/j\le .93\cdot .415\) (for \(z\ge.10\) use the increasing function \(z/(z+.73)\), and for \(z<.10\) use \(j=1\)). Use \(ab\ge b^2/2\ge50u^2\); the maximum of the resulting quadratic is \(<.00431\).

Expand the change in value terms, dropping the nonnegative \(2Bf_*jN_f\). With \(P_Hs=.5289q\), \(p_0=sP_0\) of V101, \(1/d_4(sx)\le1.018\), the change is at least \(2U^2+j A_1+j^2 B_1\). Up to 1 take
\[
\begin{split}
 T_1&=(q-1)\,[2H((J_h)_+-1.018(J_h)_-)+.5249q-p_0]\\
 &\quad+.01s[2.036H(J_h)_++ .5439q-p_0],\\
 A_1&=2(q-1)FN_f-T_1-.00431s^3+4UV,\\
 B_1&=(q-1)N_f^2-1.018J_h^2(.01s)+2V^2 .
\end{split}
\]
This is from the \(q-1\) and \(us\) pieces separately and \(-.015\le D\le.004\); the bracket multiplying .01s is nonnegative. Exact signs \(U>0,\ A_1,B_1\ge0\) on the three subintervals split at \(22/47,.75\) give this branch. 

Above 1, \(J_h\ge0\) and let \(T_1=\delta(2.036HJ_h+.5289q+.015-p_0)\), \(B_1=(q-1)N_f^2-1.018J_h^2\delta+2V^2\), \(A_1=2(q-1)FN_f-T_1-s^3(.92628u-49.8u^2)+4UV\). For the near-right interval, \(C_1=2U^2+\text{(91.1)}\). The degree/binomial check in the second script gives \(B_1>0,\ 4B_1C_1-A_1^2\ge0\) on 11 short t intervals and \(0\le u\le .01\). Radial/angle variables, not shapes, are used. The only zeros needed are structural at the central corner. Clear by \(t^{60}\) in the discriminant, \(t^{30}\) in \(B_1\). 
For \(1.11\le s\le1.70\) we can instead take \(\delta=q-1+.01s\) in these two coefficients, replacing the pressure bound with .00431. Now \(U>0,\ 8B_1-R^2\ge0,\ A_1+RU\ge0\), with \(R=2.85,2.55,2.5+3(s-1.4)\) on intervals split at 1.2 and 1.4. The second script checks these three polynomials after the same \(t^{30}\) clearing where necessary. Hence the lower change is \(2(U-jR/4)^2\) or greater. This closes the stated scalar sector.
