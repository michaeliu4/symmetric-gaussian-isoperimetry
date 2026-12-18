# S98zzzq. A single moving-frame comparison at the 15/16 crossing, effective dimension 16–20

**Scope.** A putative positive T133 strict maximizing contact at the 15/16 chord with smooth compact convex essential core, both ordinary and spare-line stability, \(16\le n=d+1\le20\). Use V217, V218, T211, R281 and S98zzzp. The construction is **identical throughout the dimension interval**. It proves the central and far-radius signs; the remaining signs used for the exclusion are exactly V219. Nothing is claimed here for larger n or for any different contact.

## 1. Setup and compression of the low modes

Use S98zzzb §§1–2 and S98zzzc §3 for the frame and centered test identities, with the spectral split of S98zzzg–h. As in S98zzzn let
\[
 \epsilon=a^2,\quad B=b/a,\quad p=au,\quad D_*=\epsilon S=(d+B)\epsilon-1,\quad
 L=a^2|Y|^2-1-D_*,\quad D=1+D_*+L-p^2,\quad r=1+BL/4.
\]
In particular \(EL=0\); L is not the dilation coefficient of V217. From V217,
\[
 .25910<b<.26195,\quad .2226<a<.2581,\quad
 1.003<B<1.18,\quad D_*<.20,\quad u>1.34,\quad p>.298,\quad
 \epsilon<.06662,\quad ab>.0576,\quad b^2/4<.01716.
\]
Take the regression \(K=a^{-1}E[(\nu/p)Y^\top]\Sigma^{-1}\), with
\[
 \|K\|<2.78,\quad\|K^{-1}\|<2.46,\quad
 \|K-1.533I\|<1.375,\quad\|K^{-1}-1.23I\|\le1.23
\]
by V218. The even test parameters throughout are
\[
 \alpha=.85,\quad\beta=.17,\quad\sigma=.90,\quad
 \theta=2(\sigma-r^{-2})/B,\quad h_5=(5/6)^4,\qquad
 \eta=\min(h_5L_+^5,L_+).
\]
The one radial centering credit is spent in S98zzzp (P.2), giving a total charge \(<.0177 EL^2\), by \(D_*<.20,\ \Lambda<.42(.2581-a)\). Pay \(.018L^2\) in every sign.

The position-orthogonal residual is odd. To use the same spectral weight in all five dimensions, T211 gives \(\lambda_{n+1}>1.790-.0072d\ge1.6532\); take \(\lambda=1.653\). In R281 (281.2–3) use \(s_0=.845,\ \|N\|<.26,\ \|F\|<.475,\ R_{\rm tr}=\operatorname{tr}(EA^2-N+bNF^{-1}N)\le\Gamma<.014\) by V217. For a first spectral floor \(\beta_0\), set
\[
 P_y=\frac{b^2}{.653^2(\lambda-\beta_0)}
  \left(R_{\rm tr}+\frac{(1-\beta_0)^2}{4b}\|F\|\right).
\]
This bounds the squared operator norm of the high projection of the position coordinates, and \(q_0=P_y/s_0\) bounds the low spectral mass fraction for each position-orthogonal component. Use \(\beta_0=0\) first (the comparison is non-strict and continuous at zero). Then \(P_y<.045981\) and the first eigenfunction tested against \((-\mathcal D-I)Y=-b\nu\) gives \(1-\lambda_1\le b\sqrt{.26/(.845-P_y)}<.15\). Reusing \(\beta_0=.85\) gives
\[
 (\lambda-\beta_0)q_0<.004630,\qquad
 \lambda-3(\lambda-\beta_0)q_0>1.635 .
\]

## 2. One global multiplier

Let \(x=L_-\) and \(G_0=.10x^2,\ m=\sqrt{.83}(1-G_0)\). There is no derivative singularity at zero since \(G_0'(0)=0\). The S98zzzh spectral split with Young factors 3 and 1.5, using \(\mathcal D x=-2x+2\epsilon B(1-p)\) and \(|\nabla x|^2=4\epsilon D\) for \(L<0\), allows the lower coefficients
\[
\begin{aligned}
 R&=.17+.166x^2-.0083x^4-jp^4D/r^6,\\
 \tau&=.35705+.0576/p-.01716/j+
 .83\big\{(1-G_0)[2xG_0'-\epsilon(2BG_0'(1-p)_++4G_0''D)\mathbf1_{L<0}]
 -3.306G_0+.4485G_0^2\big\}.
\end{aligned}
\]
Here \(.35705=.83(1.635)-1\). The coarser lower bound used for V219 is valid because \(D\le1.20-p^2-x\) when \(L<0\) and \(B(1-p)_+\le 2\):
\[
 \tau\ge.35705+.0576/p-.01716/j+.0575x^2-.0295x^4
             -.0443(1.20-p^2)\mathbf1_{L<0}.
\]
Require both coefficients positive in each algebraic completion. Neither \(j\) nor a choice of order for completing squares enters the globally differentiated multiplier.

## 3. Shared central signs

Use \(U=V=0\), with no further tangential correction. Apply the S98zzzg §4, S98zzzj §3 polar calculation at \(\gamma=2.46^{-2},2.78^2\), using the same j at both. Partition B at \(1,1.06,1.12,1.18\). For a pair \(B_0,B_1\) bound
\[
 \epsilon\le\epsilon_+=\min(.06662,(.26195/B_0)^2),\qquad
 1+D_*\le t_*=\min(1.20,(19+B_0)(.26195/B_0)^2).
\]
Use \(D_+=t_*+L_{\max}-p_{\min}^2\). Enclose the S98zzzl §3 coefficients as in S98zzzn §3 with \(4\beta=.68,\ 2\beta=.34,\ 40\beta=6.8\). In particular use the smallest of the five interval Bernstein coefficients for the polynomial in \(L_+\)
\[
 (2/\epsilon_++1.25B_0^2-B_1/p_{\min})L_+^4
 -[20-10B_0+2B_1(t_*-1)/p_{\min}]L_+^3-20(t_*-1)L_+^2.
\]
First use the rectangle lower bounds \(R_*,\tau_*\) in the two whole squares, then set \(c=B^2/(4R_*),\ d_0=.01716/\tau_*\). Keep \(2c\theta p^2=B(B\theta)p^2/(2R_*)\) in the gradient column \(C=C_0L+C_1z,\ z=z_1(p-r)\).
 For \(A>0\) use its lower bound, and \(X_0=D_+/(4A)\). In the resulting quadratic \(g L^2+m_* Lz+y z^2\), take
\[
 g=G-X_0|C_0|_{\max}^2,\quad y=Y-X_0|C_1|_{\max}^2,\qquad
 [m_-,m_+]=[H]-2X_0[C_0][C_1],
\]
where G and Y denote lower bounds and brackets denote intervals. This uses the upper bound \(X_0\) **before** expanding the squared column. Check \(A,g,y,4gy-\max(m_-^2,m_+^2)>0\). Alternatively when \(0\notin[L]\), form the interval \([k]=[z_1]([p]-[r])/[L]\) and check
\[
 f=\min_{k\in[k],\,m_*\in\{m_-,m_+\}} (g+m_*k+yk^2)>0
\]
by endpoints and the vertex, recording \(A,f,f,f\).


The counts for the shared pressure bands in order are
\[
 \begin{array}{c|c|rrr}
 L&p&1\text{–}1.06&1.06\text{–}1.12&1.12\text{–}1.18\\\hline
 [-.28,0]&[.83,1.348]&21&27&11\\
 [0,.35]&[.83,1.348]&39&44&15\\
 [.35,.50]&[1.015,1.15]&44&16&6
 \end{array}
\]
Here the first two upper p limits exceed \(\sqrt{1.20+.35}\). On the 223 rectangles the four recorded lower bounds exceed \(.00140,.000552,.000552,.000552\), respectively. No rank split is used.

## 4. The unbounded region

For \(L\ge1.20\) use S98zzzk §4 with \(U=V=1,\ \eta=L,\ I=1-(p/r)^3,\ J=1-(p/r)^2\). Uniformly \(p^2/r^2\le (L+1.20)/(1+.25L)^2\le10/7\), so \(|I|\le1,\ p^4D/r^6\le(4/27)(10/7)^3\). Take \(j=.37\), giving \(R>0,\ \tau>.3106+.0576/p\). Use
\[
 m_*=3.782-2.75/(1+.295L)^2
 \ \ge\ 2(1.375)(.90-r^{-2})+1.23B(.90),\qquad
 1.375B<1.623,\qquad .01716(2.78)^2<.133.
\]
Thus the lower bound after multiplication by \(p^2\) is
\[
\begin{aligned}
 &(6.379-.251/p)J^2+p^4[(5.103-.268/p)L^2-.68D]-.018p^2L^2\\
 &\quad-1.623|I|\sqrt D-.133 I^2D/(.3106+.0576/p)\\
 &\quad-[1.393p^4D/(1+.25L)^6+2.714m_*p^2\sqrt D+p^6m_*^2]/4.6 .
\end{aligned}
\]
Indeed \(.17(1.18)+.34(1.18)(.20)/1.20<.268\).
For \(p\ge1\), \(|I|\le.61L\) by the endpoints and \((L+1.20)m_*^2/L^2<8.69\) by the endpoint \(L=1.2\) and \(2Lm_*'\le11(4/27)<m_*(1.2)\). After division by \(p^4L^2\), complete \(2.714m_* p^2\sqrt D\) against \(p^4m_*^2D\). Using \(D/L^2<1.2\), the total loss is at most
\[
 .68(1.2)+.018+1.623(.61)(1.096)+.429(1.2)(.61)
 +(.35+8.69+2.714^2/4)/4.6<4.60<5.103-.268.
\]
For \(.298\le p\le1\), split at .33 and on the first interval replace \(6.379,5.103\) by \(.425(1.34/.33)^2,\ .34(1.34/.33)^2\) using \(p>1.34a\). Use \(|I|\le1,\ s=1/L,\ d'=L+1.20-p^2,\ D\le d',\ \sqrt D\le(d'+C_*^2)/(2C_*)\). Partition s at \(0,.04,.125,.20,.45,5/6\), with \(C_*=6,3.3,2.8,2,1.5\) respectively. Multiply by \(ps^2(.3106p+.0576)(s+.25)^6(s+.295)^4\). The degree-(14,10) Bernstein minima for the two p-intervals are \(>2.938\cdot10^{-9},\ >4.779\cdot10^{-9}\), respectively.

## 5. Assembly

The shared tests above leave only \(L\le1.20\) with \(p\le.83\), or \(L\le-.28\), or \(L\ge.35\) with \(p\le1.015\) or \(p\ge1.15\), or \(L\ge.50\). More precisely the last three positive-L sectors are \(\{L\ge.35,\ p\le1.015\}\), \(\{L\ge.35,\ p\ge1.15\}\), \(\{L\ge.50\}\). These are the V219 sectors with identical coefficients and the same single m, using the coarser \(\tau\) in §2. For the joins note that \(p^2\le1.20+L\) gives \(L>-1.12,\ p<.960\) if \(L\le-.28\), and \(p<1.55\) if \(L\le1.20\). There is no derivative atom in the Lipschitz taper at \(L=1.20\), used only in the first-order divergence. The positive margins and the signed centering credit yield the S98zzzb contradiction if \(EL^2>0\); otherwise \(|Y|\) is constant and the full-rank compact core is a sphere, not a strict contact.

S98zzzq.py and S98zzzq.out reproduce §§3–4 by rational inequalities. They do not replace the separate V219 proof and replay.
