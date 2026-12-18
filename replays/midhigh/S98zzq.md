# S98zzq. A relative direction at the 16/17 crossing

Assume S98zzp. With \(R=\operatorname{tr}\mathcal R,\ \mathcal R=Z-S+bS F^{-1} S\succeq0\), the **normal** regression defect, one has
\[
 L\ge .97T>0\Longrightarrow R>.322\Lambda,\qquad
 T>0\Longrightarrow L<1.019 T .
\]
Here \(\Lambda=b^2L\). More generally \(R/b^2\ge \min(.322L,.3367 L-.0121T)\). There is no absolute lower cutoff on \(L\) or \(T\). Use the geometric identities of R242–246, S98zzd and S98zzf–g, not their pressure-specific constants. No pressure exclusion is asserted.

## 1. A short relative displacement bound

Set \(g=.48,\ p=au,\ t=a^2|x|^2,\ \epsilon=a^2,\ \delta=d\epsilon,\ \ell=t-p^2,\ l=p-1\). In the minimizing tangent frame of T157, let \(h_i,m_i,V_i\) denote total tangent mass, conditional mean curvature and unnormalized variance, so \(m_i\ge gb,\ \sum_i V_i=V_*\). For \(\psi(r)=r(r-a)^2\), its tangent remainder at \(m_i\) is
\((r-m_i)^2(r+2m_i-2a)\ge-2(a-gb)(r-m_i)^2\).
Thus
\[
 bT\ge gb\sum_i h_i(m_i-a)^2-2(a-gb)V_*
      =gb V_A-(2a-gb)V_* .
\]
Together with S98zzp §1 and \(L\le1.329T\), this gives
\[
 V_A\le T/g+(2/g-1)P^2(1.26V_A+3.45L),
 \qquad E\ell\le V_A+\Lambda<4.16T,\quad P=.254 .
\]
This avoids a separate angular-variance bootstrap. We also use
\(\delta\le\min(1.42,\,2.58-1.45y,\,3.50-2.50y)\), immediate below \(y=.747\), and above it the S98zzp §2 rank test on the same cuts with lower margins respectively .000872, .002076, .011427 after clearing \(K_1\).

Apply R242 §1 with \(J=3.20\), since \(Bp\le .025t+.646\epsilon\). Here \(\epsilon_0=\delta_0/(2k-.646)\ge P^2y_+^2,\ \lambda=.975/(2\epsilon_0),\ c_0=k/\lambda\). The upper bounds for \(E(t-J)_+^j/(\epsilon E\ell)\), or proportional inequalities at zero, follow on these successive y strips:
\[
\begin{array}{c|rrr|rrr}
 y_+&\delta_0&k&A_0&j=1&j=2&j=3\\\hline
 .83&1.420&16&1.88&.001446&.000437&.000194\\
 .86&1.377&14&1.85&.001989&.000649&.000311\\
 .90&1.333&13&1.83&.001806&.000602&.000295\\
 .94&1.250&11&1.77&.001828&.000650&.000340\\
 .987&1.150&9&1.67&.001863&.000715&.000404
\end{array}
\]
Specifically upper-bound
\[
 \frac{(J/A_0)^k e^{-\lambda(J-A_0)}}{\epsilon_0 J(A_0-c_0)}
 \sum_{i=0}^{k-1}\binom{k-1}i\frac{(j+i)!}{J^i\lambda^{j+i+1}}
\]
by replacing the exponential by the reciprocal of the first 51 terms at the positive argument. Use \(c_1=.002,\ c_2=.000715,\ c_3=.00041\) uniformly.

## 2. A quadratic–tangent normal field

Assume \(L>0,\ R\le .322\Lambda\). Set \(D_0=1+R/\Lambda,\ C=SF^{-1},\ C_0=C-aI,\ \tau=.244\). We have \(S\preceq.96F,\ Z\preceq.96M,\ .465bI\preceq M\) by S98zzp, so
\[
 \operatorname{Sym}(SM^{-1})\succeq.465b I,\qquad
 .465bI\preceq\operatorname{Sym}C\preceq1.067 I .
\]
In R245 §2 the normalized spectral variable in the second system is at most \(.96/(.465\cdot.25)<9\). In the first it is at most \(.96/[(1-.96P)(.465)(.25)]<11\), so for \(z\ge9\) use \(u^2+bu\ge(9(.465)(.25))^2+.25(9(.465)(.25))>2(10/14)^2\). The upper comparison of R245 §3 on its row for \(c=1\) improves since both b and m have increased.

Use R246's version of (244.2), with
\[
 \mu=.351,\quad \zeta=.343,\quad\kappa=.474,\quad
 X=a(x-u\nu),\quad f=-l[(1+\zeta l)\nu+\kappa X],\quad
 w=1-\mu l(1+\zeta l),\quad \eta=-\mu\kappa l .
\]
At \(t=J\) the coefficient \(\mathcal H=(w-pw')^2-2p^2(w'-\eta)^2-p^2(t-p^2)\eta'^2\) is \(A^2+p^2q_2(p)\), where \(A=1+\mu(1-\zeta)\),
\[
 q_2=2A\mu\zeta+\mu^2[(\zeta^2+\kappa^2)p^2-2(1-2\zeta+\kappa+(2\zeta-\kappa)p)^2-\kappa^2J].
\]
The leading coefficient exceeds .0311, discriminant below \(-.0000314\). Also \((p-w)^2=(A+\mu\zeta p)^2l^2\). With \(v=2E l^2/\Lambda\in[0,1],\ e_\ell=E\ell/\Lambda\), the first two terms of (244.2) divided by \(\Lambda\) are therefore at least
\[
 A^2-1+A\mu\zeta Bv-\frac{e_\ell\mu^2\kappa^2}4(J^2 c_1+2J c_2+c_3)
 >.51439+.00462v-.01216\,e_\ell/69 .
\]
As there, use \(|\nabla\log p|^2\le\ell/\epsilon,\ p^2\ell\le t^2/4\). The pure regression loss divided by \(\Lambda\) is at most
\[
 \mu^2\tau\!\left[
 \frac v2\left((1-\zeta)^2+\kappa^2J+
 \frac{\zeta^2(1-\zeta)^2}{\kappa^2-\zeta^2}\right)+P^2 e_\ell\kappa^2(Jc_1+c_2)
 \right]\le .02443 v+.000214\,e_\ell/69 .
\]

## 3. Angular comparison and finish

Let \(g_\nu=\nu^\top C\nu-E\nu^\top C\nu,\ s_g=-bE l g_\nu/\Lambda,\ \Gamma=b^2E|C_0\nu|^2/\Lambda\). By S98zzf §2 and S98zzj §2,
\[
 0\le\Gamma\le\tau D_0,\quad d_g=-b E qg_\nu/\Lambda\le\Gamma+.03452(.322),
 \qquad b^2(Eg_\nu^2+\mathcal Q(g_\nu))/\Lambda\le1.5\tau(D_0-\Gamma).
\]
Indeed \((1-.465)P^2<.03452\), and \(d_g/2<.875D_0Q\) by \(Q>.906\). By (243.5) with \(r=.616\),
\[
 s_g\le s_*=\frac{\Gamma+.03452(.322)+
 [.399(D_0-\Gamma)+1.5\tau(1-(1-r^2/2)v)/.399]/2}{2+r}.
\]
For (243.6), \(ab |E l A:C_0|/\Lambda\le .125\sqrt{(D_0-\Gamma)v}\). Indeed \(E|A-M|^2\le1-B-(1-B)^2/(\delta+a^2)\), increasing in B on this range. Use first \(B=P^2 y\) then enlarge \(\delta+a^2\) to \(d_0=2.58-1.45y+P^2 y^2\); putting \(v_0=1-P^2 y\), degree-six Bernstein coefficients of
\(.930(.125)^2 d_0-P^2y^2 v_0(d_0-v_0)\) exceed .000209 on the pieces cut at \(.5,.85,1\). Also \(b E l^2\nu^\top C_0\nu/\Lambda\le .120v\).

Thus by R246 §3, the mixed loss plus the net variance coefficient is bounded above by
\[
 2\mu\!\left[(1-\kappa+P^2\kappa/2)s_*+
 (\kappa-\zeta)(.120)v+
 \frac{.125\kappa}{2}(.93(D_0-\Gamma)+v/.93)+P^2\kappa D_0/2\right]
 +(.02443-.00462)v.
\]
This increases in \(D_0,\Gamma\), and at \(D_0=1.322,\Gamma=\tau D_0\) the two v endpoints give \(<.17758,.17680\). Hence
\[
 R/\Lambda>.33681-.012374\,e_\ell/69
 \ge .33681-.012374(4.16)T/(69(.25)^2 L).
\]
This proves the threshold-free claim; for \(L\ge.97T\) one has \(e_\ell<69\), a contradiction. Finally apply S98zzj §2's inverse comparison with \(1-B\ge.935,\ 1-bc\ge1-.254(.96)\), giving
\[
 L/T<\frac1{(1-.254(.96))(1+.935^2(1+.465(.25)^2)^2(.322))}<1.019 .
\]
This proves the ratio since \(L<.97T\) needs no further argument.
