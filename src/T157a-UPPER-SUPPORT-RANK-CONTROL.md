# T157a. Upper-support rank control through pressure .20

At a T133 maximizing contact under R159's hypotheses let \(.15\le b\le.20,\ y=a/b\ge.90\). Use R159 and T157 notation. Then
\[
                        d a^2<1.275 .
\]
This bounds a normalized rank, not a profile or pointwise curvature. We do not need G170.

### 1. Quantitative inputs

With \(t=\sqrt{1-B}\), use the root's sphere-centered observation
\[
 b^2h_*=E(s-t)^2(s+t)=-J(s,1)+t\Lambda,
 \qquad
 h_*\le L+\sqrt{L(T-k)/.96},
 \quad
 v\le\frac12\big(\sqrt{(T-k)/.96}+\sqrt L\big)^2 .
\]
Indeed \(J(1,1)=\Lambda,\ J(s,s)/b^2\le (T-k)/(1-B)\), and the v inequality is V119 §1. In (159.5) replace h by \(h_*\), since on \(s>1.09\) the centered integrand dominates \((s-1)^2(s+1)\). Combining with (159.1) and maximizing in \(\sqrt L\) gives
\[
 T<2.09(1+.20/.657)(1-y)+.20T/(4\cdot1.75\cdot .96),
 \qquad T<2.811(1-y).
\]
Here \(2.09/\omega-1\ge1.75\). By (159.4) at \(c=1.28\), \(L\le2.29(1-y)\), so \(X\le.04(1+.229)<.05\). By R159 §2, \(M\succeq bI/(2+.05/(1-.2\cdot1.28))\succ.483 bI\).

Using \(m>.942\) from R159, \(h\le .229+.058+\sqrt{.229\cdot.2811/.96}<.547\), so \(m\ge(1+Q-b^2h)/2>.964\). In the notation \(\mu=Eqx/Q,\ \mathcal Y=Eqx^2/b^2\), V119 or R159 §3 give
\[
 \begin{split}
 N_x&\le [(4/3)\cdot .2811+.20\cdot .547]/1.75<.277,\\
 \sqrt Q\,\mu/b &\le [1.1811+.2\sqrt{.277\cdot.547/.95}]/(2\sqrt{.95}-1),
 \qquad \mu<.275,\quad\mathcal Y=N_x+Q\mu^2/b^2<2.05 .
 \end{split}
\]
The numerator uses \(T+y\le1+1.811(1-y)\). Hence \(Z\prec.23I\) since \(.20(\sqrt{.62\cdot.2811}+\sqrt{2.05\cdot.23})<.23\) as in R159 §4. Then \(S\preceq Z/(1-.20\cdot1.28)\prec.31I\). The two estimates at the end of T157 imply
\[
 |C|^2\le1+.04(2.05+\sqrt{2.05\cdot.547})/.964<1.13,\qquad
 \|C\|_{\mathrm{op}}\le(\sqrt{.23}+.2\sqrt{2.05\cdot.31})/.964<.664.
\]
In the first use \(Esx^2\le b^2(\mathcal Y+\sqrt{\mathcal Y h})\).

### 2. Sums of squares

In T157 §3 take **upper coefficients** \(\Omega=2.29,\ R_0=.90\) before doing weighted Cauchy, legitimate since \(1+|C|^2+2\mu^2<2.29,\ (\|C\|_{\mathrm{op}}+\mu)^2<.90\). In the V95/V118 ground calculation for \(s(W_0-C)\), \(|W_0-C|^2\le3.13\) by positivity, \(E q|\nabla W_0|^2\le3.574 b^2 k\) by V93, and \(s^3\le1.25t q+(s-t)^2(s+t)\) identically by completing a square. Thus
\[
 N\le[3.574 k+.626 h_*]/1.75,\qquad
 N_x\le[(4/3)k+.20h_*]/1.75 .
\]
From (157.3), paying its square root by \(1.4v+(\Omega N+\Omega R_0 N_x/(\Omega-R_0))/5.6\),
\[
 V_*/b^2\le3.08 k+.535 h_*+2.476 v
 \le3.08 T+3.10 L .
\]
The last inequality is completion of the square in \(\sqrt{T-k}\):
\[
 .535+1.238+\frac{(.535+2.476)^2}{4\cdot.96(3.08-1.238/.96)}<3.10 .
\]

### 3. The quarter tangent

Use (157.2) at \(g=.483,\ w=1/4\). Then
\[
 \epsilon\le.075(y/g-1),\quad 1+\beta-\epsilon\le D=.938+.375(y/g-1),
 \quad 1+\beta-\epsilon+ e\delta/b\le J_+=D+2.45(y-g)
\]
by \(e\delta/b=(9/(16g))(y-g)[2+b(y-g)/(1+bg)]\). Further \(e(1+b/\omega)<1.666,\ e/(b\omega)>8.40\). Substitution of (159.1), dropping \(-\epsilon B\), gives
\[
 d a^2\le 1+.075(y/g-1)+1.666(1-y)
     +b^2\left\{(1-y)\big[3.08\cdot2.811 J_+
      +2.29(D+3.10J_+-8.40)_+\big]-y\right\}.
\]
The bracket multiplying \(1-y\) exceeds 19 and has upper slope below 53, so the braces decrease on \([.90,1]\); the preceding terms together decrease too. At \(y=.90\) the braces are positive. Taking \(b=.20\) there gives \(<1.27444\), as claimed.