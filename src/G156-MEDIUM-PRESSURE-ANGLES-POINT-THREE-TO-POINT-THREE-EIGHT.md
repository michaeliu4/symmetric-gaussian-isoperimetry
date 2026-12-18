# G156. The medium-pressure blend down to cubic angle .30

Under G155's assumptions, the **second** sign of (109.1), with .516 center and the V110 §3 amended weight, also holds strictly on \(.30<x\le.38,\ 0<s\le1.70\). Again this is a scalar estimate, not an unrestricted theorem. The key strengthening is that large normalized mean curvature z forces angular variance and a clipped inward packet even though one only knows a weak bound for the individual principal fractions.

## 1. A support-conditioned angular gain

For \(z\ge.83\) we claim
\[
            4s(Y_x-Y)/V\ge ( .60,.71,.792,.867,.903,.937,.969 )
\]
respectively when \(s\ge(1.08,1.20,1.30,1.40,1.45,1.50,1.55)\). Here \(V>0\) since \(xz>.10\).

Use R187 with its identical notation \((l,u,q,P)\), \(z_0=.83\), **except** \(U=l(P-l)\) when \(P\le2l\) and \(U=P^2/4\) otherwise. This preserves \(V\le x(P-x)\le U\) and all its log-moment estimates. As before, \(p=\max\alpha_i\) lies in one of the indicated \([q,P]\) by the last V102 aperture and \(p\le x^{1/3}\): evaluating that aperture at \(q=.44,.49,.545\) gives \(x\le.29872,.32316,.34992\), respectively, below the row's lower angle. The lower bounds obtained by the R187 §2 reproduction rule, after multiplication by \(10^6\), are
\[
\begin{array}{rrrr|rrrrrrr}
 l&u&q&P&1.08&1.20&1.30&1.40&1.45&1.50&1.55\\\hline
 .30&.325&.44&.56&634939&755003&848247&934908&975768&1015009&1052666\\
 .30&.325&.56&.69&601677&713377&799730&879669&917252&953282&987796\\
 .325&.35&.49&.60&624824&739107&827513&909490&948095&985152&1020698\\
 .325&.35&.60&.705&612417&723660&809321&888418&925552&961123&995178\\
 .35&.38&.545&.63&612529&720947&804531&881892&918292&953218&986713\\
 .35&.38&.63&.725&604835&711182&792777&867969&903236&937007&969331
\end{array}
\]
In particular the loss after paying the V109 W table still permits (155.1), with \(z\) there replaced by \(Z=\max(.10,\min(z,.93))\), the x strips and the seven consecutive s intervals from the listed cuts through 1.70 as follows:
\[
\begin{array}{cc|rrrrrrr}
 l& X &\multicolumn{7}{c}{\mu_i}\\\hline
 .30&.35&.14&.21&.26&.32&.34&.36&.36\\
 .35&.38&.17&.25&.30&.36&.39&.41&.41
\end{array}
\]
Indeed subtract \(.36\exp(.78(1-1/s^2))\) and \(.34\exp(.74(1-1/s^2))\) respectively at each upper s endpoint. The \(Z\)-clipping decreases the Cauchy lower bound for V. Outside these enhanced regions T145a pays WG directly, so use \(E=0\) as in G155.

## 2. Minorant and signs

Take (155.2) **exactly**, with the following changes:
* Replace \(F_{184}\) by \(F_{189}\), i.e. the new linear-in-x polynomial in R189. Use the new E above.
* Take \(J_0=7(x^{1/3}-.47)^4\) by G142 §2 and \(t^2(1-t^2)\le1/4\). This is convex since \((y-.47)^3/y^2\) is increasing for \(y>.47\); separate concavity in x and b is preserved. At the x endpoints .30, .325, .35, .38 one may round the cube root up to .66944, .68754, .70474, .72432 respectively.
* On \(z\le.93\) the square remains justified since \(f\ge f_L>.516(.93s+.01)\): the minimum difference at the delay switch exceeds .001. For \(z\ge.93\), use \(Z=.93\) and **omit the positive square**; r is then one and the R term is zero as required. This case occurs only at \(x\le.325\): the G155 aperture with \(z_1=.93\) gives \(t<.6554\), then \(x<.32\).

Use the same clearing factors, degrees and binomial coefficient formula as G155 §3. For \(z\le.93\), below is the rectangle list. Split every Z interval at internal members of \(.83,.855,.88,.905,.92\). For \(z\ge.93\) evaluate at \(Z=.93\) on the stated x strip instead, dropping the fourth rectangle. The last three columns bound the minima of the Bernstein coefficients from below after taking all endpoints in b,x and all Z subintervals:
\[
\begin{array}{c|c|c|rrr}
 &s\text{ or }y&Z&(.30,.35]&(.35,.38]& z\ge.93,\ (.30,.325]\\\hline
 L&[0,1]&[.1,.93]&.00431&.00819&.00450\\
 \text{delay}&[1,1.00075]&[.1,.93]&.921&1.917&1.053\\
 R &[1.00074,1.0039]&[.1,.93]&.142&1.066&.428\\
 R &[1.0038,1.027]&[.1,.83]&15.99&16.05&-\\
 \mu_1 &[1.0038,1.0092]&[.83,.93]&1.195&3.222&1.778\\
 \mu_2 &[1.0091,1.0133]&[.83,.93]&1.703&4.227&3.093\\
 \mu_3 &[1.0132,1.017]&[.83,.93]&.647&2.935&4.547\\
 \mu_4 &[1.0169,1.0188]&[.83,.93]&2.218&4.409&7.790\\
 \mu_5 &[1.0187,1.0205]&[.83,.93]&2.606&4.554&10.743\\
 \mu_6 &[1.0204,1.0222]&[.83,.93]&4.136&5.540&16.037\\
 \mu_7 &[1.0221,1.027]&[.83,.93]&5.416&5.542&23.048
\end{array}
\]
Here R and the seven enhanced regions all use the post-delay branch. As in G155, the small rectangular overlaps are only for the polynomial check, not for applying a kernel bound past its domain. Optional arithmetic files G156-angular and G156-replay use exactly the two reproduction rules. This establishes strictness in the stated chamber only.