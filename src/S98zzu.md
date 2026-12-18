# S98zzu. Tilt the regression between the curvature and normal metrics

**Scope.** For a positive T133 contact, assume either S98zzl at the quarter-pressure ties \(17\le k\le21\), or S98zzt (corrected S98zzo and R184a) at the \(16/17\) tie. For the **one global** regression of R167 and a field h satisfying
\[
 q(h-.90)\le .085,\qquad q(h-.60)\ge-.110d(s),\qquad
 q=s^2=|A|^2,\quad d(s)=(1+s)(s-1)^2,
\]
we have
\[
                    b^2\|R_h\|_{\rm op}^2<.072 .
\]
This is a clipping price, not an integrated inequality. The bound needs neither R265 nor the derivative or radial comparison. The T175/V161 blend meets the scalar hypotheses even if the positive lift up to .00315 is applied to either arm on its indicated support. The lower sign is S98zzm §1. For the upper sign maximize \(s^2(.38315-u s-vs^2)\) for \((u,v)=(.155,.235)\) on \([0,1]\), and \((.35,-.04375)\) on \([0,1.32]\). By differentiation the maximizing arguments lie in \([.688,.689]\) and \([.850,.851]\); use the right endpoint in \(s^2\) and the left endpoint in the decreasing parentheses to get \(<.07846,.08492\) respectively. The remaining pieces are below .90.

## 1. The signed tilt

Use S98zzm notation \(M=EA,\ Z=EA^2=Eq\nu\nu^\top,\ S=E\nu\nu^\top,\ F=M+bS,\ H=Eqh\nu\nu^\top,\ D=M-bZ,\ R_h=HD^{-1}\). The following inputs hold, with columns in the order \((b_-,b_+,g,c,d_0)\):
\[
 (.22,.246,.471,.744,.690),\qquad
 (.25,.254,.477,.730,.660),
\]
where \(b_-\le b\le b_+,\ gbI\preceq M\preceq I/(2+b),\ Z\preceq cM,\ S\preceq cF,\ Ed(s)\le d_0 b^2\).
For the second row's radial moment, put \(x=\sqrt{J(s,s)}/b,\ P=.254,\ m=Es,\ y=a/b\). By S98zzt §2 and R184,
\[
 .97(1-2.198/5.12)^{-1}
   [.4(.33+P^2)+.1728(.36)-.415(x-.124)_+^2]
 \ge .97T\ge L,\qquad
 L\le .375-.705(x-.124)_+^2 .
\]
Consequently \(H_*\le L+.60x\le .375+.60(.124)+.60^2/(4\cdot.705)<.578\). Also \(m^2\ge.926-P^2(.60+.63)^2/2\), so \(m>.936\). As in S98zzl, 
\[
 Ed(s)/b^2=H_*+y[1-m+b^2L/(1+\sqrt{1-B})]<.578+.064+.012<.660 .
\]

The key saving is to compare H to a **combination** of S and Z before using the Loewner interval for the noncommuting norm test. Since \(Z\succeq S-bSF^{-1}S\succeq(1-bc)S\),
\[
             H\preceq .90 Z+.085 S\preceq 1.005 Z .
\]
In particular there is no operator-norm remainder from the low-s side of the radial law. This step is independent of the harmonic shape and applies to any upper affine bound on \(qh\) in the variable q.

## 2. One common pair of norm parameters

With \(J=D^{-1},\ C=D^{-1/2}ZD^{-1/2},\ K=D^{-1/2}HD^{-1/2}\), use S98zzm §§2–3. In the two rows respectively the eigenvalues t of C satisfy \(0<t<.911,.897\). Write
\[
 L_0(t)=.4(1+b_-t)^2/t+.6(2+b_-)(1+b_-t),\quad
 U_0(t)=(1+bt)/(gb),\quad l(t)=.59t-.04,\quad u(t)=1.005 t .
\]
Then \(L_0(C)\preceq J\preceq U_0(C),\ l(C)\preceq K\preceq u(C)\); the lower bound uses \(.110d_0 b_+/g<.04\) and \(.110d_0 b_+^2/g<.01\). Apply the squared contraction (M.2) and its J-metric completion with \(w=.072,\ \lambda=.69\) and multiplier .028. The coefficients \(A,2B_1,G\) of \(z^2,vz,v^2\) in
\[
 t(u-l)\{L_0(t)(wv-b^2\lambda z)^2-w b^2 U_0(t)(z-\lambda v)^2\}
 -.028t(uv-z)(z-lv)
\]
give the following strict lower bounds for the degree-(6,8) tensor Bernstein coefficients in \(b,t\) of \(A,G,(AG-B_1^2)/t\):
\[
\begin{array}{c|c|ccc}
 &t&A&G&(AG-B_1^2)/t\\\hline
17\!:\!21 &[0,.4]&.00001784&.00005905&.000000313\\
 &[.4,.911]&.00817470&.00038673&.000000767\\
16 &[0,.4]&.00002975&.00005620&.000000129\\
 &[.4,.897]&.00815990&.00037676&.000000803
\end{array}
\]
Here t divides the determinant because at zero only a single square survives. Thus \(b^2 K J K\prec w J\), as claimed. The companion BigInt replay records only these four elementary sign tests.
