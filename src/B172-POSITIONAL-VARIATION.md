# B172. A positional reserve from the Gaussian divergence of the tangent position

**Scope.** A separate geometric trial for the T175–176 quarter-band derivative problem. It repairs T175a with no skew term on that jet; the price has not been placed into the common B168 ledger, and this does not give a global pointwise or integrated exclusion.

Let \(\Sigma\) be a smooth convex stationary boundary in the positive-pressure convention \(u=\langle X,\nu\rangle=H+b\), \(H=\operatorname{tr} A\). Use Gaussian boundary expectation \(E\), tangent dimension \(d\), \(a=(Eu)^{-1}\), \(p=au\), \(q=|A|^2\), \(B=ab\), \(\Lambda=1-B-Eq=b^2L\), \(v=p-B\), and \(l_-=(1-p)_+\). Assume the usual admissibility of the even centered support variation and of the bounded Lipschitz test below (automatically on a compact smooth contact). Then for every \(\eta\ge0\),
\[
\mathcal D_\eta:=\eta E\big[l_-^2 |X^\top|^2+2a l_- \langle AX^\top,X^\top\rangle\big]
=\eta E\big[l_-^2(d-uH)\big]
\le \frac{\eta d b^2}{2}L . \tag{B172.1}
\]
Both terms in \(\mathcal D_\eta\) are nonnegative. In a positive curvature slot of \(A\) with eigenvalue \(st>0\), the corresponding derivative integrand is exactly
\[
\eta\left(\frac{l_-^2}{a^2s^2t^2}+\frac{2l_-}{a s t}\right)(\partial_i v)^2 . \tag{B172.2}
\]
A zero curvature slot contributes a nonnegative original term in (B172.1); no inverse at that slot is used.

**Proof.** On \(\Sigma\), \(\nabla p=aAX^\top\) and the Gaussian tangential divergence satisfies
\[
\operatorname{div}_{\gamma,\Sigma}X^\top=d-uH-|X^\top|^2.
\]
Apply weighted integration by parts to \(l_-^2 X^\top\) and use \(\nabla(l_-^2)=-2 l_-\nabla p\); this gives the equality. Convexity and \(b>0\) imply \(uH\ge0\). Since \(p\) is even and \(Ep=1\), ordinary constrained stability on \(p-1\) gives \(2E(p-1)^2\le\Lambda\). In detail, with \(D=\Delta_\Sigma-X^\top\cdot\nabla\), stationarity yields \(Dp=(1-q)p-B\), so \(E(pq)=1-B\). For \(\mathcal L=D+1+q\), \(\mathcal L(p-1)=2p-B-1-q\). Thus \(0\le -E[(p-1)\mathcal L(p-1)]=\Lambda-2E(p-1)^2\), giving the bound in (B172.1). Squaring the component identity for \(\partial_i v\) gives (B172.2). The corresponding formula with the location multiplied by an auxiliary scalar cutoff is not claimed; multiplying by a new shape cutoff would generate additional gradient terms.

**Exact local test.** At T175a take \(\eta=.0011\), in the direction \(\partial_1s=1\). The T175a/T176 rational brackets give \(z\in(.96070,.96072)\), \(s\partial_1 z\in(.27040,.27041)\), \(t\in(.12961481,.12961482)\), \(s=.88\), \(a=.199\), \(b=.245\). Then \(l_->.1058\), \(2a s t l_->.0048\), and \((z+s\partial_1 z)/(ast)>54.2\). The additional derivative is strictly larger than
\[
.0011\cdot (54.2)^2\big[(.1058)^2+.0048\big]>.05167 .
\]
The old derivative at this jet exceeds \(-.04920\) by the conservative T176 lower test (an independent bracket on the raw value is stronger). Hence their sum exceeds .00247 (using the strict margins). On the genuine quarter-band domain of B170, \(d\le54\) and \(b\le.25\), so the total added term costs at most \(.00185625 L\). This is a conditional budget, not a new free term. In particular the proof cannot spend that support variance twice. For the T180 high-radius jet the raw derivative already has the right sign; this reserve is not claimed to repair the failed mixed skew taper there.

One can vary the amount by choosing \(\eta=\theta B/d\) at a fixed contact; (B172.1) then charges at most \(\theta B E(p-1)^2\). With \(\theta=.75\), the amount at T175a is greater than .0011. This parametrization can replace an existing dilation/support-variance allowance only if the ledger is redone accordingly. A possible benefit is that the rank-one boost tracks the direction responsible for the first obstruction, namely a large \(\partial_i H\) carried by a small positive principal curvature, instead of cutting off artificially in \(x,z\).

## Clipping the reserve cuts its price

Replace \(l_-^2\) in the divergence test by \(g(l_-)=\min(l_-^2,h_0^2)\) for \(0<h_0<1-B\), and use \(\eta E[g(l_-)|X^\top|^2+a g'(l_-)\langle AX^\top,X^\top\rangle]\) for \(\mathcal D_\eta\). The same exact identity gives its scalar price. Write \(M=d a^2\); \(M\ge1-B\) by \(H^2\le d|A|^2\) and Cauchy applied to \(H\), since \((1-B)^2\le M E q\le M(1-B)\). For \(t=l_-\in[0,1-B]\) on the supported side,
\[
a^2(d-uH)=M-p(p-B)=M-1+B+(2-B)t-t^2.
\]
After division by \(t^2\), the scalar integrand is no greater than its value at \(h_0\): the expression without clipping increases up to \(h_0\), and on \(t\ge h_0\) it is \(h_0^2((M-1+B)/t^2+(2-B)/t-1)\), a decreasing function. With \(M\le1.33\), \(B\le.0625\), choose \(h_0=.106\) and \(\eta=.028 a^2\). The resulting price is at most
\[
 .028[.33+.0625+1.9375(.106)-(.106)^2]\,E(p-1)^2
 <.01644\, E(p-1)^2 \le .000514\,L .
\]
At T175a, \(l_-<.106\) and \(\eta>.0011\), so the same local repair applies unchanged. The usual chain rule works across the Lipschitz clipping corner. This reduces the scalar bill by more than threefold without tapering the correction in the angular variable or changing the field geometry. It does not establish that the unspent B168 budget contains .000514 L; that needs an audit. The old unskewed T175 trial being repaired on one jet does not imply it is repaired on any full box.

## Reflections' self-priced alternative

For \(p<1\), take
\[
w(p)=\gamma a^2\frac{(1-p)^2}{M-p(p-B)},\qquad w(p)=0\quad (p\ge1).
\]
For \(t=1-p>0\), \(D=M-1+B+(2-B)t-t^2>0\) and \(2D-t(2-B-2t)=2(M-1+B)+(2-B)t>0\). Thus \(w\ge0\) is decreasing in \(p\). It extends continuously and locally Lipschitz at \(p=1\) also when \(M-1+B=0\); there the rational part is \(t/(2-B-t)\). Its exact price is
\[
E[w(d-uH)]=\gamma E(1-p)_+^2\le\gamma b^2 L/2 .
\]
In a positive curvature slot, the derivative gain is \((w/(ast)^2-w'(p)/(ast))(\partial_i v)^2\). At T175a put \(\gamma=.0154\). Here \(D\in(.5508,.5510)\), \(1-p\in(.1058,.10584)\), \(2p-B<1.740\). The coefficient, after factoring \(\gamma a^2|X^\top_1|^2\), exceeds
\[
\frac{(.1058)^2}{.5510}+
 (.199)(.88)(.12961481)\left[
 \frac{2(.1058)}{.5510}-
 \frac{1.740(.10584)^2}{(.5508)^2}\right].
\]
This gives a derivative gain \(>.04930\) (against the old \(-.04920\) lower bound), for a price at most \(.00048125L\). The two coefficients in the new derivative gain are not claimed to dominate those of the clipped polynomial term individually or on every other jet. The advantage here is the exact scalar price and the absence of any angular cutoff.
