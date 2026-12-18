# R275. The discounted lift beyond the bottom rank

For the hypothetical positive T133 contact on the 16/17 tie, with \(17\le d=n-1\le47\), one has
\[
             \boxed{\ \lambda_{n+1}(-\mathscr D)>1+\frac{16}{d+12}\quad\text{on odd functions}.\ }
\]
Together with R274 this holds on all \(16\le d\le47\); at \(d=16\), R274 gives the stronger \(1.58\). This is a necessary spectral inequality, not a contact exclusion. In particular, by S98zzv §4,
\[
 Z-M(I-S)^{-1}M\preceq(1+(d+12)/16)(Z-S+bSF^{-1}S)
\]
in its notation \(S=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ F=M+bS\).

### 1. Support and spectral floors

For the general claim it suffices to have R273's standing assumptions, \(17\le d\le47,\ 0<b\le.254,\ u\ge1.06\) and \(\lambda_1\ge.81\) on odd functions. To see that these last two additional bounds apply here, use S98zzt: on this tie \(.25<b<.254\),
\[
 S\preceq.73 F,\quad S\preceq.356 I,\quad M\succeq.477 b I .
\]
By S98zze §1 the odd spectral floor is at least \(1-.73b>.81\). For the support strengthen the elementary width argument of S98zzza §2 as follows. In any unit direction use \(x\) for the position coordinate, \(\nu_i\) for that component of the normal, \(N=.356,\ m_*=.0298,\ D_*=.602\). Then \(m_*\le b E x\nu_i\), \(E x^2=1-E\nu_i^2+bE x\nu_i\le1.017\) by completing the square in \(\sqrt{E\nu_i^2}\), and \(E|x\nu_i|\le D_*\). Suppose \(|x|\le c=1.06\). Pairing \(x^3\) with \(Lx=x-b\nu_i\) shows
\[
 E x^4\ge t_4=3(1-N+m_*-c^2N)-.254 c^2D_* >.649.
\]
Writing \(e_*=\exp(c^2/2)<1.754\), the positive Taylor terms through order six, Cauchy and \(E\mathscr D\exp(x^2/2)=0\) give the contradiction
\[
 1.426<1+(1-N+m_*)/2+t_4/8+t_4^2/(48\cdot1.017)
 \le E e^{x^2/2}
 \le(1+c^2)e_*N+.254(e_*-1)D_*-m_* e_*<1.390 .
\]
The exponential bound follows e.g. by Taylor through order eight with twice the next term. Thus the minimum support is greater than \(1.06\) by central symmetry.

### 2. Dimension uniform pointwise trade

Reuse R274 with \(\sigma=16/(d+12),\lambda=1+\sigma,\beta=.81,\rho=\lambda-\beta,\ m=1-\sigma,\ D=d+3,\ \omega=.23m D,\ \tau=D/3\), retaining \(T=u^2+.6|X|^2,\ h=(\max(T,\tau))^{-1/2}\) and the same formulas for \(\mathcal B,A_0,B_0\). For \(T\le\tau\), (274.1) follows even on replacing T by zero on the right, as \(3>2+4\cdot.23\). Otherwise the case \(2k>\sqrt T-b\) of R274 holds unchanged since \(\sqrt T\ge\sqrt{20/3}\), implying \(k>.45\sqrt T\) and
\(2(.8/T^2+.48/T+.16)/.6<1\). For \(2k\le\sqrt T-b\) one has \(\mathcal B\succeq q I\), \(q\ge H^2/d+d(k-H/d)^2/(d-1)\). As in R274, the square completion gives
\[
 T^2|\nabla h|^2-Tq\le
    \frac{(.6+.4u^2/d)^2}{.6}-T(u-.254)^2/d
 \le .6+.92/d-.649636\,T/d .
\]
Indeed before simplification the positive denominator is \(.6/(1-u^2/T)-.16(1-1/d)u^2/T\ge.6\), and the displayed middle expression decreases in \(u\in[1.06,\sqrt T]\) since \(1.6(1+2T/(3d))<2T(1-.254/1.06)\). Evaluate at 1.06.

It suffices to dominate the last upper bound by \(mD(v-.23)(1-v)^2,\ v=T/D\). On \([1/3,1/2]\) the latter takes its minimum at an endpoint and exceeds .411, while the former is below .400. On \([1/2,\infty)\), compare against \(.27mD(1-v)^2\) by completing a square:
\[
 \frac{(.649636D/d)^2}{4\cdot .27mD}
 \le\frac{(.649636\cdot20/17)^2}{4\cdot.27\cdot20\cdot13/29}
 <.061<.049636+1.028908/d .
\]
This gives (274.1).

### 3. Two expanded signs

Repeat R274 §2 with the tangent at 5 rather than 4.5, so \(j=.027>.254/(10-.254)\), \(\sigma_0=\sigma+j\lambda\). Use \(Et f^2\le 2d\) by the R273 compression since \(b^2+4\lambda<d/2\). The contradiction reduces to
\[
 0\le F+B_0\sqrt{2d\cdot .875\,\rho\,e}-w e,\qquad
 \begin{cases}
 F=\sigma/16-\lambda A_0+B_0(\lambda[d+j(d+25)]+\sigma_0^2/.4),\\
 w=1/16-A_0+B_0(d+(4\sigma_0-\rho)/1.6)+\beta/D-\beta\rho/(4\omega).
 \end{cases}
\]
Both signs \(F<-1/D^2,\ w>.005\) follow by expansion at \(r=d-17\in[0,30]\):
\[
\begin{aligned}
400000(d+12)^3(-FD^2-1)&=(3006071-10800r)r^3+183114113r^2+2377225645r+214445075,\\
18400D^2(d+12)^2(d-4)(w-.005)&=1058r^5+110864r^4+4447005r^3+80971967r^2+560233453r+42544925.
\end{aligned}
\]
As \(m^2\rho=m^2(1.19-m)\le4(1.19)^3/27<.25\) and \(d/D^2\le17/400\), the upper bound on the right times \(D^2\) is below \(-1+2\cdot.875\cdot.25\cdot17/(400\cdot.020)<0\). This proves the claim.