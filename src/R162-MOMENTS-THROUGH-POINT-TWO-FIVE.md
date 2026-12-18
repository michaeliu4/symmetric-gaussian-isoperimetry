# R162. Moment transfer through one-quarter pressure

At a hypothetical positive T133 maximizing paired-hazard contact with
\(.20\le b\le p\), the following are **necessary** estimates, not a pressure exclusion:
\[
\begin{array}{c|rrrrrrrrrr}
p&T&\zeta/b&L/T&H_*&\mu/b&\mathcal Y&c&\|Z\|_{\rm op}&Q_{\min}&g\\\hline
.25&.600&1.406&1.545&1.697&1.942&4.025&1.40&.512&.903&.465\\
.22&.545&1.361&1.404&1.428&1.730&3.309&1.30&.373&.930&.476
\end{array}                                                        \tag{162.1}
\]
Here the values are strict upper bounds except the last two, which are strict lower bounds on \(Q=Eq\) and on \(M/b\) in the matrix order. The c column means \(Z\prec cM\). Read \(L/T<l\) as \(L\le lT\) if \(T=0\). All notations are R159–161, in particular
\[
 A=d\nu,\ q=s^2=|A|^2,\ H=u-b,\ a=1/Eu,\ B=ab,\ y=a/b,\ M=EA,\ Z=EA^2,\qquad
 \chi=\operatorname{tr}(A/s)^3,\quad \mu=Eq\chi/Q,\quad \mathcal Y=Eq\chi^2/b^2 .
\]
Use the same smooth convex, even-stable hypotheses and free-line tests as V117, T134 and B119. The estimates use no rank enumeration.

## 1. Two appearances of the same defect

We recall the identities, emphasizing which are not tied to the previous pressure cut. Write
\[
 T=E\mathrm{tr}\, A(A-a\Pi)^2/b,\quad X=1-Q=B+b^2 L,\quad
 H_*=E(s-\sqrt{1-B})^2(s+\sqrt{1-B})/b^2,\quad
 k=E(|\nabla A|^2-|\nabla s|^2)/b^2,\quad R=T-k .
\]
Then \(L,R\ge0,\ \tfrac12\le y<1,\ V_A=E|A-a\Pi|^2\le2y-1\) by S80, R139 and V119 §1. Put \(r_0=1-p^2\). As in R161 the positive form \(J\) obeys
\[
 J(s,s)/b^2\le R/r_0,\qquad H_*\le L+\sqrt{LR/r_0},\qquad
 v=\operatorname{Var}s/b^2\le(\sqrt L+\sqrt{R/r_0})^2/2 .
\]
Here \(E\mathrm{tr}\, A^3/b=\zeta/b=T+y-B(y+2L)\). B119 gives \(\omega\in(.597,.76)\), \(W(1)/b<(1+b/\omega)(1-y)-bL/\omega\) in T134 notation. In particular
\[
 T<2.09(1+b/\omega)(1-y)+b[(1-2.09/\omega)L+\sqrt{LR/r_0}].     \tag{162.2}
\]
As in (159.4), **when** \(Z\preceq c M,\ cp<1\), put
\[
 l=\frac1{(1-p^4)(1-pc)},\quad m_0=\frac{1+c}{1-p^4}.
\]
The Schur comparison (134.2) at zero and one then gives \(L\le lT,\ L\le m_0(1-y)\). Also \(M\succeq b I/[2+X/(1-pc)]\) by S80/T125 as in R159. For any floor \(M\succeq gbI\), (134.2) at zero improves c to \(p+\sqrt{T/g}\).

The second appearance of R is in a **shift before taking the square root**. Put \(D=.62 k-EG/b^2\ge0\) by V93. Just as in R161 §1, G170 and the ground test give
\[
 \begin{aligned}
 N_\chi&=Eq(\chi-\mu)^2/b^2\le (.371k+2D+p H_*)/(2-1.25p),\\
 \sqrt{j}=\sqrt{J(s\chi,s\chi)/b^2}
    &\le \sqrt{\tfrac{2}{2-1.25p}(.371k+2D+pH_*)}+\mu\sqrt{R/r_0}.
 \end{aligned}
\]
Indeed the angular derivative cost is \(\le.371k+2D\). Use \(s^3\le1.25q+(s-\sqrt{1-B})^2(s+\sqrt{1-B})\) for the cubic. The ground test centered at \(Es\chi/Es\) implies the first line, since \(\mu\) minimizes its q-weighted variance. Then center instead at \(\mu\), obtaining the second line via triangle inequality in J. This uses no numerical bounds on V129's operators. The signed projection in V117 §1 is
\[
 T\le\sqrt{(2y-1)(.62k-D)}+b\sqrt{Lj}+ B L .
\]
For constants \(\eta,r>0\), let
\[
 f=\frac{p^2}{2r(2-1.25p)},\qquad C=.155/\eta+.371 f,\quad F=fp.
\]
If \(2f\le1/(4\eta)\) we can discard D by two Young inequalities, leaving
\[
 T\le\eta(2y-1)+Ck+(F+r+p^2)L+(F+p\mu)\sqrt{LR/r_0}.            \tag{162.3}
\]
In particular the sign being used is on the *same D*; separate worst-case estimates on the two roots would be worse.

## 2. Short scalar elimination

Initially \(X<p^2+.38p\) by the nonnegative damping term in B119 (use \(\omega\le.76\)); hence \(M\succeq b(1-X)I/(2+X)\succ.390 bI\). This gives \(c=3\) since otherwise (134.2) would give
\(W(1)/b\ge.390(3-.25)^2/4>.5(1+.25/.597)\).
Use the following rows in order, taking **upper** inputs \(c,\mu_+\) on c and \(\mu\). The last column gives a strict upper bound for T.
\[
\begin{array}{ccc|ccc|rr}
p&c&\mu_+&\eta&r&\sigma&d_{\min}&T_+\\\hline
.25&3&1&.63&.10&.81&.7491&.842\\
.25&1.75&1&.48&.11&.65&.7172&.670\\
.25&1.50&.52&.48&.105&.41&.8026&.600\\
.22&1.40&.45&.43&.09&.31&.7891&.545
\end{array}
\]
Here \(2f-1/(4\eta)<-.026\) throughout. Replace \(2\eta(1-y)\) on moving it to the left of (162.3) by \(\sigma\) times its lower bound from \(L\le m_0(1-y)\) plus \(1-\sigma\) times the one from (162.2). Put
\[
 \alpha=\frac{2\eta(1-\sigma)}{2.09(1+b/\omega)},\quad
 A_0=F+r+p^2+\alpha b(1-2.09/\omega)-2\eta\sigma/m_0,\quad
 A_1=F+p\mu_++\alpha b .
\]
Then
\[
 (1-C+\alpha)T <\eta+A_0 L+A_1\sqrt{LR/r_0}-CR .
\]
This is separately affine in \(b,1/\omega\) after multiplication by \(1+b/\omega\). At each of the four endpoints complete a square and use \(L\le l T\). The column \(d_{\min}\) is a lower bound for
\[
 1-C+\alpha-l\max(0,A_0+A_1^2/(4r_0 C)).
\]
The four row minima before rounding lie respectively in \((.74915,.74916),(.71728,.71729),(.80266,.80267),(.78917,.78918)\). This proves \(T<\eta/d_{\min}<T_+\). All of these checks are rational. For the first two rows the floor using \(X<p^2+.38p\) gives \(c_{\rm next}\le p+\sqrt{T_+[2+(p^2+.38p)/(1-pc)]}<1.739,1.487\) respectively.

## 3. Reproducing the moment columns and transitions

For each triple \((p,c,T_+)\), set
\[
\begin{aligned}
 Q_- &= 1-p^2[1+(1-1/m_0)lT_+],\quad
 g_0=1/[2+(1-Q_-)/(1-pc)],\\
 H_+&=(l+\sqrt{l/r_0})T_+,\quad v_+=(\sqrt l+1/\sqrt{r_0})^2 T_+/2,\\
 u_+ &= 1+\left[1-\frac{1-p/(7r_0)}{2.09(1+p/.597)}\right]T_+,\\
 N_+ &= [(4/3)+pl+3p^2 l/(16r_0)]T_+/(2-1.25p),\\
 w_+ &= [u_++p\sqrt{N_+v_+/Q_-}]/(2Q_--\sqrt{Q_-}) .
\end{aligned}
\]
They give \(Q\ge Q_-,\ M\succeq g_0 bI,\ H_*\le H_+,\ v\le v_+,\ N_\chi\le N_+,\ T+y\le u_+,\ \mu/b\le w_+,\ \mathcal Y\le N_++Q_- w_+^2\).
Indeed use \(y+L\le1+(1-1/m_0)L\) and (162.2) completed in \(\sqrt L\) with \(2.09/\omega-1\ge1.75\). For the \(N_\chi\) estimate use \(4k/3\) instead of \(.371 k+2D\), by V93, and complete the square in \(\sqrt R\). For the last two use V119 §3:
\((2Q-\sqrt Q)\mu/b\le\zeta/b+p\sqrt{N_\chi v/Q}\); the analogous upper bound for \(\sqrt Q\,\mu/b\) also decreases in Q.

For the transitions, at \((.25,1.50,.670)\) we get \(p w_+<.516\), allowing the third row. At \((.25,1.50,.600)\) one obtains \(p+\sqrt{T_+/g_0}<1.388\), giving \(c=1.40\). At \((.22,1.40,.600)\), \(p w_+<.398\), allowing the fourth row, then \((.22,1.40,.545)\) gives \(p+\sqrt{T_+/g_0}<1.291\).
Finally use \((.25,1.40,.600),(.22,1.30,.545)\) for the printed outputs (162.1). The two bounds on \(N_++Q_- w_+^2\) are \(4.02398,3.30818\) rounded up. For \(\|Z\|_{\rm op}\) solve \(z\le p(\sqrt{.62 T_+}+\sqrt{\mathcal Y z})\), as in V117, using \(\mathcal Y=4.025,3.309\) as upper bounds. This completes the proof.