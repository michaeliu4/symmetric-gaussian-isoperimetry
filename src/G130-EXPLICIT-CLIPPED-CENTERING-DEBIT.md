# G130. An explicit clipped centering for V92–94

Use the hypotheses of V88, including \(0<b\le10^{-14}\) and the ordinary minimizing-core inputs of T124–129 and R27. Thus no unknown smallness threshold is used in this lemma. It addresses the **dilation debit only**, not the entire pressure comparison. Write \(s=|A|,\ q=s^2,\ a_i=\kappa_i/s,\ x=\sum a_i^3,\ V=\sum a_i^4-x^2,\ G=s^4 V,\ K=|\nabla A|^2-|\nabla s|^2\). Put
\[
 \ell=.001,\qquad \mathcal A=\{|s-1|\le.01,\ x\le\ell\},\qquad
 S(v)^2+bv S(v)=1,\quad S(v)>0,\qquad
 D=(1+s)(s-S(x))^2,\quad W=x^2{\bf1}_{x>\ell}.
\]
Then
\[
  \Lambda=1-Eq-b/U\ \le\
    2.003 E[G;\mathcal A]+.0011 E K+10^{-6} E(D+W).                 \tag{130.1}
\]
Here \(U=E u\). This bound vanishes on each diffuse round pressure node. The explicit cutoff is intentionally conservative.

Indeed \(X=1-Eq\le 9.6 b^2,\ E(s-1)^2(s+1)\le 20 b^2,\ \zeta=E s^3 x\le 8.3 b\) by T124–126 and G121 (use \(3.093/.375<8.3\)). Let \(\bar x=\min(x,\ell),\ m=E(s\bar x)/E s,\ t=m S(m)\). Thus \(0<t\le m\le34 b\) by \(E s\ge1-15 b^2,\ E(s\bar x)\le4\zeta+\Pr(s<1/2)\le33.2b+80b^2\). Use \(s(\bar x-m)\) in even stability. As in V92 the Simons ground-state expansion, dropping the nonnegative \(K(\bar x-m)^2\), gives
\[
 2Z\le9\ell^{4/3}E K+b E s^3x(\bar x-m)^2,\qquad Z=E q(\bar x-m)^2 .
\]
In fact \(s^2|\nabla \bar x|^2\le9V{\bf1}_{x<\ell}K\le9\ell^{4/3}K\), since \(\sum a_i^4\le x^{4/3}\). On \(s>2\), \(s^3\le4D\); hence
\[
 Z\le.000451 E K+3b\ell^2 E D.                                   \tag{130.2}
\]

Apply V88 (88.1)–(88.2) with the *same* \(\eta=.001\) in the denominator \((1-\eta)m_0+\eta\kappa_i\), \(m_0=b(1-3b)/(2+X-6b)\), and the above t. Since \(1-B(1+Q)\le1\), one obtains
\[
 \Lambda\le2.0021 E[G+q(sx-t)^2;\mathcal A]
       +1001 b E[\textstyle\sum_i\kappa_i(\kappa_i-t)^2;\mathcal A^c].
\]
We used the first term of the denominator centrally and the second elsewhere, with \(q(sx-t)^2+G=\sum_i\kappa_i^2(\kappa_i-t)^2\).
Centrally
\[
 |sx-t|\le(1.01+mb/2)|\bar x-m|+m|s-S(x)| ,
\]
since \(|S'|\le b/2\). Therefore
\(q(sx-t)^2\le1.124 q(\bar x-m)^2+12m^2 D\) by Young with factors \(1.1,11\). Combining with (130.2) pays less than \(.0011 EK+10^{-12} ED\).

On the complement use R27, \(H\le\sqrt d s\le2s/b\), obtaining
\[
 \sum_i\kappa_i(\kappa_i-t)^2\le s^3 x+2312 b s.
\]
For \(|s-1|>.01\), \(s^3+2312 b s\le 11000 D\): use \(|s-S(x)|\ge .999 |s-1|\), \(s/|s-1|\le101\) and \(s+1\ge s\). Otherwise \(x>.001,\ s\le1.01\), so \(s^3 x+2312 b s\le1040 W\). As \(1001 b\cdot11000<.12\cdot10^{-6}\), these estimates prove (130.1).

The point is to charge only the near-diffuse angular variance G at full price. A pressure calculation with a positive cubic or higher tail budget can absorb the remaining terms. A calibration using \(K/(1+s)\) instead of K would require a weighted version of (130.2); no such replacement is silently made here.
