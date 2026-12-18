# R255-opposite-gram. A reciprocal lower bound for the noncommuting pressure map

This supplement is independent of the shell estimates. It is intended for simplifying the broad entrance at small positive pressures. It does **not** itself exclude a contact.

Let \(F,N\) be real symmetric positive matrices, \(f,K,w>0\), and suppose
\[
 F\succeq fI,\qquad F^2/K\preceq N\preceq wF.
\]
(The lower comparison follows from \(N\succeq F\Sigma^{-1}F\) if \(\|\Sigma\|\le K\).) Write \(r=\sqrt{wK/f}\ge1\), and \(J=NF^{-1}\). No commutation is required. Then
\[
 \boxed{\quad 2\operatorname{Sym}J\succeq
 \frac fK\left(2-\frac{1+r}4(r-3)_+^2\right)I .\quad}           \tag{255.1}
\]
In particular high relative ceilings \(N/F\) enter this lower bound only to power \(3/2\), and \(r\le 2+\sqrt5\) implies \(\operatorname{Sym}J\succeq0\).

**Proof.** For unit v write \(\mu=\langle Fv,v\rangle,\ \eta=\langle F^2v,v\rangle,\ \kappa=\langle F^{-1}v,v\rangle,\ h=\eta-f\mu,\ x=\sqrt{\mu/f}\).
Set \(P=wF-F^2/K\succeq0\). Then \(N-F^2/K=P^{1/2}ZP^{1/2}\) for \(0\preceq Z\preceq I\). Use \(2Z-I\) a contraction against \(P^{1/2}v,P^{1/2}F^{-1}v\) to get
\[
 2\langle v,Jv\rangle\ge w+\mu/K-\sqrt{(w\mu-\eta/K)(w\kappa-1/K)} .
\]
Cauchy on the spectral law of \(F\), with common factor \(\sqrt{F-fI}\), gives
\[
 h(1-f\kappa)\ge(\mu-f)^2.
\]
If h is zero then \(Fv=fv\) and the result is immediate. Otherwise the subtracted square root is at most
\[
 \sqrt{\Big(\mu(w-f/K)-h/K\Big)
       \Big(w/f-1/K-\tfrac{w}{fh}(\mu-f)^2\Big)}
 \le \sqrt{\mu/f}\,(w-f/K)-\sqrt{w/(Kf)}\,(\mu-f).
\]
Indeed \(\sqrt{(A-B)(C-D)}\le\sqrt{AC}-\sqrt{BD}\) for \(A\ge B\ge0,\ C\ge D\ge0\). Consequently
\[
 \frac{2K}f\langle v,Jv\rangle
 \ge r^2+x^2-(r^2-1)x+r(x^2-1)
 = 2+(1+r)(x-1)(x+2-r).
\]
Minimize for \(x\ge1\) to obtain (255.1). The cut \(2+\sqrt5\) follows by expanding \(2-(r+1)(r-3)^2/4=(r-1)(4r+1-r^2)/4\).

**A convenient scalar form.** For T133 use \(0<a\le b,\ f=gb,\ K/g=\beta,\ u=1/r=\sqrt{b/(\beta w)}\). The loss \(\zeta\) in \(2b\operatorname{Sym}(J-aI)\succeq-\zeta I\) can thus be taken as
\[
 \zeta=\frac{\beta w^2}4\big[u-5u^2+3u^3+(1+8\beta)u^4\big]
 \qquad\text{if }u\le1/3.
\]
For \(u\le1/4,\ \beta\le2.15\) one may use simply \(\zeta=.01435\beta w^2\). Indeed with fourth coefficient \(18.2\) the bracket is below \(.0574\): on \([0,.17]\) it is concave with value below \(.057308\) and derivative in \((0,.000474)\) at \(.133\); on \([.17,.25]\) the second derivative increases, and the first derivative starts negative, so test endpoints.

For example use \(g=.489,\ K=1.006,\ w=1.43\) from S-OPTION-12/13 for \(b\le.15\). Then \(\zeta<.061\), instead of .277 in the first step. Similarly at \(b\le.18\) **if** \(g=.48,\ K=1.009,\ w=1.75\) are available, then \(\zeta<.093\). For smaller w and larger u one can use (255.1) directly at the appropriate endpoint (or enlarge w to make \(u\le1/4\)). No pressure-specific upper bound is asserted without its input hypotheses.