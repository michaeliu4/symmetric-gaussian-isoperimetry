# S-OPTION-24. Exact damped regression first, reciprocal chord second

**Conditional exterior estimate.** At an S-OPTION-23 contact with \(.18\le b\le B\le.22\), assume
\[
 D\le.30,\qquad\gamma\le.65,\qquad\lambda\le.33,\qquad\kappa\le.80 .
\]
Then \(1-y>.578\gamma D\), improving to \(1-y>.607\gamma D\) when \(B=.20\). Neither an assumed lower bound for y beyond launch, nor an assumed fraction \(\lambda/\gamma\), is required. No new interior exclusion is inferred. Keep S23 notation, with \(W_{\rm ext}\) for T134's damped scalar functional, \(W=F^{-1/2}NF^{-1/2}\) for the normal regression in symmetric coordinates.

## 1. Two moments of the exterior profile

In T134 (134.1) use
\[
    \omega>.649,\qquad E_{\mu_1}t<s:=1.10.
\]
For the first estimate use exactly T134 §2 with .22 and .44 in place of .38 and .76. There \(F(.22)\in(.78612376,.78612378),\ F(.66)\in(.63315319,.63315320)\), by the same exponential sums, giving comparison mean \(>.64927\).

For the second use T134's simultaneous scaling at \(j=0,2,4\). In its notation let \(p(v)=av/(1+av)\), with v the outer integration variable. Then \(E_*v^6\le 8E_*v^4\), hence by Jensen
\[
 \frac{E_* v^4}{E_*v^2}\le\frac6{2-p(\sqrt8)}<3.72.
\]
Now \(E_*v^2p(v)\le p(\sqrt{3.72})E_*v^2\) and \(E_*p(v)\ge p(\sqrt{3.72})E_*v^2/3.72\), as in T134 by Cauchy and moment interpolation. In the \(j=0\) identity keep both \(2E_*p(t)\ge E_*p(v)\) and \(bv/(1+av)\ge p(v)\); thus
\[
 E_{\mu_1}t\le(3/4)\sqrt{E_*v^2}
 \le1.5/\sqrt{2-(1-2/3.72)p(\sqrt{3.72})}<1.100 .
\]

## 2. The exact predictor at the damped metric

Take \(g=.492,\ w=.435\), so \(gb I\preceq U,W,\ W\preceq wI\). Indeed S23 §2 at \(B=.22,\ \ell_0=.367,\ \omega_{\rm pencil}=.205,\ \rho=.400\) has margins \(>.00116,.000156,.000139\) for g and the two translated inequalities, giving \(w<.43409\) as the required upper bound. Since \(1.013w/(.479\cdot .18)<9\), R255 gives
\(\operatorname{Sym}J\succeq .47 bI,\ J=NF^{-1}\).

Put \(H=(J-aI)(I+sJ)^{-1}\). This is the optimal predictor on the regression part \(JM\) of \(Z=JM+\mathcal R\). Testing the Schur lower bound in T134.2 with H yields
\[
\begin{aligned}
 W_{\rm ext}(s)
 &\ge 2H:(Z-aM)-\operatorname{tr}H(M+sZ)H^\top\\
 &=\operatorname{tr}F(W-aI)^2(I-bW)(I+sW)^{-1}
          +(2\operatorname{Sym}H-sH^\top H):\mathcal R.
\end{aligned}
\]
In fact \(M=F^{1/2}(I-bW)F^{1/2}\) and \(H(M+sJM)=(J-aI)M\), so commutation of \(N,F\) is not needed. As \(I-sH=(1+sa)(I+sJ)^{-1}\),
\[
 2\operatorname{Sym}H-sH^\top H\succeq-Q_B I,\qquad
 Q_B=s^{-1}\big[(1+sB)^2/(1+.47sB)^2-1\big].
\]

Normalize the first trace by \(\mathrm{tr} F(W-aI)^2=\gamma bD\). On this probability law of the spectral coordinate x of W, (S13.1) gives
\[
 E(1/x)\ge \frac{1}{b\gamma}\left[1-\frac{e}{g^2(1-.30e)}\right],\qquad e=.80 B^2 .
\]
The damped fraction \((1-bx)/(1+sx)\) is **concave in \(1/x\)**. Use the chord with endpoints \(1/w,1/(gb)\). Thus for \(\gamma\le\gamma_0,\ z=\lambda/\gamma\ge z_0\),
\[
 \frac{W_{\rm ext}(s)}{\gamma bD}
 \ \ge\ P=1-\frac{s+B}{1+sw}
     \left[w+\frac{g B-w m}{1+s g B}\right]-B(1-z_0)Q_B,\qquad
 m=\frac{g}{\gamma_0}\left[1-\frac{e}{g^2(1-.30e)}\right].
\]
Indeed the bracket is positive and increases when replacing b by B in the displayed uses below. By §1 and T134 (134.1),
\[
                   \frac{1-y}{\gamma D}>\frac{P+z_0B/.649}{1+B/.649}
\]
using \(P>z_0\).

For \(z\ge.20\) set \((\gamma_0,z_0)=(.65,.20)\). Otherwise we may use \((.49,.12)\): in S23 §§2–3 the bounds \(u\le.059,\ \zeta\le.052,\ C=.1771\) give \(A>.826,\ H_{\rm slope}>.763\), hence \(2z\ge H_{\rm slope}^2(.492-1.508(.0484)(.80))>.25\) and \(\gamma\le .32/[.8A+.2H_{\rm slope}]^2<.49\). At \(B=.22\) the two P's exceed .70647 and .77447 and the two displacement quotients exceed .57825 and .60878. At \(B=.20\) these numbers are .73344 and .80412, .60778 and .64296. This proves both estimates.
