# R179. Rank, centered cubic and joint directional compression up to b=.25

Assume a positive T133 paired contact in the same notation as R166, with \(.22\le b\le p_0=.25\). Then
\[
 \begin{aligned}
 d a^2<&\min\{1.381,\ 1.369-.5(y-.80),\ 1.318-1.45(y-.85),\\
             &\hspace{34mm}1.230-2.18(y-.90),\ 1.105-2.95(y-.95)\},\\
 T<&.460,\qquad \mathcal Y<2.670,\qquad Z\prec .330 I .
 \end{aligned}
\]
If \(L\le\ell T\), the following row-specific caps sharpen this; the first is unconditional (R166):
\[
\begin{array}{c|rrrrrr}
\ell&1.385&1.34&1.30&1.20&1.10&1\\
T<&.460&.458&.455&.447&.432&.410\\
y_*&.69&.70&.712&.74&.77&.80
\end{array}
\]
These are necessary estimates only. In particular the derivative and integrated-pressure comparisons are not assumed here.

## 1. A single comparison retaining the radial Jacobi norm

Use R161, R173 and R176 notation: \(a=1/Eu,\ y=a/b,\ B=ab,\ Q=Eq,\ m=Es,\ X=1-Q,\ \Lambda=b^2L=X-B,\ \theta=s\chi,\ \mu=Eq\chi/Q\). Put \(\mathcal B=A+\theta\nu\nu^\top,\ C=E\mathcal B,\ V=E|\mathcal B-C|^2/b^2,\ V_A=da^2-1+B-\Lambda,\ r=J(s,s)/b^2,\ j=J(\theta,\theta)/b^2,\ z=EG/b^2\). At R166 one has \(y+L<1.293+.385(.534)<1.499,\ X<.089,\ m>.923,\mu<.396,\mathcal Y<2.823\). The R164 §1 calculation gives \(M\succeq g b(I-S)\), \(g=.483\): indeed \((1-X)/(2+X)^2>.208\) and \((1+.208 b^2)/(2+1.499 b^2)>.483\). The intermediate monotonicity there still holds: the initial \(S_e\ge b^2/[(2+X)^2(1+b^2/(2+X))]>b^2/4.52\) gives \(b^2/(2+X)\le2.26S_e\), and \(1+1.26S_e+4.52S_e^2\le(1+2S_e)^2\).

By R163 and Cauchy on H, \(.984375\le1-B+a^2\le na^2\le1.4925\). As in R173,
\[
 |C|^2\le1+.0625(2.823-.5)<1.146,\quad
 .981<1-.0625/(4m^2)\le a\,\operatorname{tr}C\le1+.0625(2.823)/4.
\]
Thus \(|C^\circ|^2<.502,\ \operatorname{tr}C/n<.266\). At either angular center \(c'=\mu,E\theta/m\) the R171 bound gives \(c'\ge m^3a>.786a\); hence \(\chi(\chi-c')^2\le(1-.786a)^2<.835\).

Use (176.1), \(H_*\le L+\sqrt{Lr}\) and the two-center argument of (176.2), with the G173 pair \((3.2,2.198)\). Jacobi Young with .09 on the centered angular contribution gives
\[
 j\le\frac{2(1.09)}{1.6875}(2.198k-3.2z+.25(.835) H_*)+
              (1+1/.09)(.396)^2 r .
\]
In (161.2) pay \(.38 j_B+.21 j\) for the mixed terms:
\[
 1.91375 V\le1.38(2z+T)+1.59j+
   (1.146+.502/.38+.5(.266)+.266^2/.21)L .
\]
Add 8.2 times \(T\le.288 V_A+z/(4\cdot.288)+(.16+.0625)L+.0625 j/(4\cdot.16)\), by the V117 signed projection. Use the displayed j bound and
\[
 T\ge k+(1-B/2)r-B\sqrt{Lr}+BL/2 .
\]
The coefficients of \(k,z,r,H_*\) on the right are below \(-.03139,-.00525,-2.06626,.64474\), respectively. Use \(B\ge.0242\) in the negative L term and \(B\le.0625\) for the mixed term. This proves
\[
 V_*/b^2\le V\le1.235 V_A+2.855 L ,
\]
since \(8.2(.288)/1.91375<1.235\), and
\[
 [1.146+.502/.38+.5(.266)+.266^2/.21+8.2(.2225)
 -6.82(.0242)/2+.64474+(.64474+6.82(.0625))^2/(4(2.06626))]/1.91375<2.855 .
\]
Here \(V_*\) is T157's tangent variance, bounded by using C in the minimizing problem and dropping the normal column.

## 2. Pressure and tangent constraints

Let \(E_0=1-y-.118 b^2\). B120, R166 and (117.4) give \(L\le2.109 E_0\) because \(2.10/(1-.25^4)<2.109\). Use precisely R173's piecewise w and \(e,\epsilon,D,C_1,J_1\) with \(g=.483\); by T157 §§1–2, B119 and B120,
\[
 \begin{gathered}
 K_1(da^2-1+B)\le F_1+Q_1L,\qquad K_1=C_1-1.235 b^2J_1,\\
 F_1=C_1[\epsilon(1-B)+e(1+b/\omega)E_0],\qquad
 Q_1=C_1(Db^2-be/\omega)+J_1 b^2(2.855-1.235 b^2).
 \end{gathered}
\]
For \(y\le.67\), the rank assertions are immediate from \(da^2\le2y\). Above .67, \(J_1>1.057,\ K_1>.939\); substituting each proposed rank bound into the last comparison gives left minus right strictly positive, the five minima exceeding .00130. For these checks use the companion R179.py's binomial transforms (ordinary tensor Bernstein), degrees (10,10) in \((b,y)\), endpoints \(\omega=.597,.76\) and \(L=0,2.109 E_0\) by separate affinity, y cuts \(.67,.69,.70,.712,.72,.74,.76,.77,.78,.80,.84,.89,.935,.965,1\).

For T use the signed R176 §2 calculation with \(A_0=.40,\ w_0=3.2,\ C_0=2.198/(4 w_0 A_0),\ h=p_0(1-.786p_0 y)^2/(4w_0 A_0)\). Thus
\[
 (1-C_0)T\le A_0(da^2-1+B)+J_+ L,\quad J_+=.13021+.03512 y .
\]
Indeed \(b(1-.786by)^2\) increases up to \(p_0\); the coefficient replacing \(J_0\) in R176 is
\[
 h+b^2[y+2w_0 A_0/1.6875-A_0]-C_0B/2+
             (h+.396p_0+C_0B)^2/[4C_0(1-B/2)] .
\]
It increases in b and at \(b=p_0\) is convex in y, with endpoint values below .147752 and .165308. For \(y\le.67\), insert \(da^2\le1.34\), giving for each proposed \((\ell,\tau)\) the margin
\(\tau(1-C_0-\ell J_+(.67))-.40(.34+.0625(.67))>.0118\).

For \(y\ge.67\), suppose \(T\ge\tau\) and \(l=L/T\le\ell\). Then \(l\le2.109 E_0/\tau\) as well. Put \(P_1=(1-C_0)K_1-l(A_0 Q_1+J_+ K_1)\). We have \(P_1>.360,\ \tau P_1-A_0 F_1>.00130\), incompatible with \(P_1T\le A_0 F_1\). Use the same cuts and degrees as above: the l endpoints are zero and **one of the two valid upper bounds**, using \(\ell\) below the stated \(y_*\), \(2.109 E_0/\tau\) above, again with the two endpoints in \(\omega\).

## 3. Shared normal and curvature directional estimate

Keep \(\xi=\sqrt{T-k}\le\sqrt{.460}<.68\) in both terms. By R166, R165, G173 and V119,
\[
 \begin{aligned}
 2v&\le m_0^2,\quad m_0=.799+1.033\xi,\qquad
 N_\chi\le N_0=[(4/3)(.460-\xi^2)+.25(.6371+.825\xi)]/1.6875 ,\\
 \mathcal Y&\le N_0+\frac{1.11(1.221)^2+(1+1/.11)(.25)^2 N_0 m_0^2/(2\cdot.911)}{.9088^2}
 <2.670 .
 \end{aligned}
\]
Indeed \(L\le1.385(.460)=.6371\), \(2\sqrt{.911}-1>.9088\). The last quartic sign has degree-eight Bernstein minima above .0204 on the intervals cut at \(0,.2,.4,.68\). Use R165 §§3–4 with \(z_0=.330\), increasing k in the derivative test only to .460; \(2.670(1-2z_0)>.62(.460)z_0\). At the upper endpoint, \(\sqrt{.62k}\le.5341(1-\xi^2/.92)\). The test is bounded above by
\[
 .25[.5341(1-\xi^2/.92)(.5831+.25(.5745)m_0)+.9387]<.330 ,
\]
where \(.9387>\sqrt{2.670(.330)}\). This cubic has degree-four Bernstein margins above .00072 on the two pieces cut at .25, proving the operator bound. No S98zzj refinement is used in this proof.