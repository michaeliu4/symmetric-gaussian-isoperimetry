# S98q. An effective warm start for signed noncompact saddle candidates

This is a **necessary** estimate independent of any pressure cap for a convex core. Use the T114 regularity and nearest-foot assumptions, \(H=u+b,\ 0<b\le2\lambda,\ d=N-1\ge\lambda^{-2}/4,\ 0<\lambda\le10^{-16}\), perimeter \(P\le c=\pi^{-1/2}\) and mass \(1/2+\delta,\ |\delta|\le\lambda\). Neither a bound on \(b\sqrt d\) nor \(U>0\) nor a free coordinate is required. Use the established rank-two half gap \(I_2(1/2)>.58\). There is no exclusion from this note alone.

Write \(q=s^2=|A|^2,\ K=|\nabla A|^2-|\nabla s|^2,\ Q_0=Eq,\ X=1-Q_0,\ G=E(s-1)^2(s+1),\ J=Es^3,\ m=Es,\ p_3=\operatorname{tr}A^3,\ \mathcal Z=E\operatorname{tr}A^4/q\), with zero ratios at s zero. Then
\[
 |X|\le2\cdot10^{11}\lambda,\quad G\le3\cdot10^{11}\lambda,\quad
 EK\le30\lambda,\quad \mathcal Z\le10^{21}\lambda .                      \tag{q.1}
\]
A relative version, for \(B=|X|+\mathcal Z+\lambda^2\), is
\[
                        G+EK\le4000 B .                              \tag{q.2}
\]

## 1. The exact angular frame at zero and infinity

Take \(\Psi=xx^\top/t,\ t=|x|^2,\ z=d/t,\ \ell=1/\sqrt d,\ W=t-u^2\). Its norm is one and \(e=|\nabla\Psi|^2=2z-2W/t^2\). All fixed inverse moments through order 8 below are integrable by local area growth at the origin. Integrating the drift of \(t/2\) against \(F(z)/t\) gives
\[
 E[(z-1)F(z)]=E\big[(bu/t+2W/t^2)F(z)+2zW F'(z)/t^2\big].
\]
Truncate first near zero and infinity; the terms pass by the moment bounds and the stated local cutoffs. For \(L=\|z-1\|_4\), take \(F=(z-1)^3\) and use \(|u|\le\sqrt t\):
\[
 L^2\le b\ell\sqrt{1+L}\,L+2\ell^2(1+L)L+6\ell^2(1+L)^2.
\]
Dividing by \((1+L)^2\) gives \(L\le6\lambda\). The constant test and the displayed formula for e give
\[
             |E(e-2)|\le17\lambda^2,\qquad \|e-2\|_4\le13\lambda .
\]
For a unit vector v, \(\|x_v\|_8^2\le7+b\|x_v\|_8\) by the drift of \(x_v^8\). Thus \(\|E(g\Psi)\|_{\rm op}\le8\ell^2\|g\|_2\) by Cauchy and \(\|z\|_4\le1+6\lambda\). For \(g=1\) one may use \(E x_v^4\le(3+b\|x_v\|_4)^2\), hence \(2\ell^2\).

Write \(f^\circ=f-Ef\); in this note \(Q\) denotes the ordinary index. The centered tests \(\Psi^\circ,(s\Psi)^\circ\), using T114's cutoffs and s-ground-state expansion (V26 (26.2)), give
\[
 \begin{split}
 0\le Q_1&=Q(\Psi^\circ)\le X+17\lambda^2+4\ell^2(1+Q_0)
                         \le X+50\lambda^2,\\
 0\le Q_2&=Q((s\Psi)^\circ)
     \le -EK-b E p_3+E(e-2)q+70\lambda^2(1+J),\\
 |J-m|&\le |E(e-2)s|+100\lambda^2(1+J)+\sqrt{Q_1 Q_2}.                 \tag{q.3}
 \end{split}
\]
Indeed the first bound gives \(Q_0\le1+50\lambda^2\) on rearrangement. Centering the second diagonal adds at most \(2\|E s\Psi\|_{\rm op}(m+J)\). On the mixed term the added absolute value is at most
\(\|E\Psi\|_{\rm op}(m+J)+\|Es\Psi\|_{\rm op}(1+Q_0)+(1+Q_0)m\|E\Psi\|_{\rm op}\).
The uncentered mixed term is \(E s(e-1-q)\). At \(t=0\) use additional shrinking cutoffs: \(E q/t<\infty\) follows from \(J<\infty\) and the inverse moments. The former and \(EK<\infty\) follow for each fixed chamber as in S98p, since the nonzero matrix T is justified independently below. No fourth curvature moment enters.

Since \(E(e-2)q\le13\lambda J^{2/3}\), these inequalities force \(J\le2\): for \(J\ge2\), the last inequality would give \(J\le1.01+14\lambda+100\lambda^2(1+J)+\sqrt{34\lambda J}\). Thus \(EK+Q_2\le30\lambda\).

For the relative version, \(E|p_3|\le4\sqrt{\mathcal Z}+4G\) by splitting at 2 and \((\operatorname{tr}A^3)^2\le q\operatorname{tr}A^4\). Also \(E(e-2)(q-1)\le23\lambda\sqrt G\) by Cauchy with the factor \(s+1\), and \(|E(e-2)(s-1)|\le13\lambda\sqrt G\). Thus \(Q_2+EK\le400B+G\) and \(G=X+J-m\le500B+21\sqrt{BG}\). This gives \(G\le1600B\) and (q.2).

## 2. Effective exclusion of a nearly rank-one normal field

The elementary noise argument V26 §1 applied at this mass gives \(\operatorname{tr}T^2>.22\). Indeed \(f=2\,1_E-1\) has constant squared weight \(4\delta^2\), degree-two weight \(2P^2\operatorname{tr}T^2\); disagreement at correlation \(1/\sqrt2\) is at least \((3-12\delta^2-2P^2\operatorname{tr}T^2)/8\) and at most \((\pi/4)\sqrt{2/\pi}\,P\) by the rotation variation. Hence \(Q_0\ge\|T+bS\|_F^2>.2\), \(S=E\nu\nu^\top\).

Set \(N=(q-\sqrt{\operatorname{tr}A^4})^{1/2},\ p=E N^2\). We claim \(p\ge10^{-7}\). In S98p §3 notation,
\[
 E\|s(B-B_0)\|^2\le31 EK+4b J\le1000\lambda.
\]
Here B is that section's corrected tensor, **not** the scalar (q.2). At each point \(sB=A+s a\nu\nu^\top\), \(a=p_3/s^3\), is within squared Frobenius distance \(2N^2\) of a rank-two tensor: retain a largest-magnitude principal direction and the normal. Indeed \(q-\kappa_{\max}^2\le2N^2\), with max denoting absolute magnitude. Also \(q(1-a^2)\le10 N^2\): use \(1-|a|\le1-|\kappa_{\max}/s|^3+\sum_{i>1}|\kappa_i/s|^3\le(5/2)(1-\kappa_{\max}^2/q)\).
Let L project onto the leading two singular directions of \(B_0\). The least rank-two error gives
\[
 Q_0\|(I-L)B_0\|^2\le2000\lambda+4p,\quad
 E q\|(I-L)B\|^2\le6000\lambda+8p .
\]
For \(r=|(I-L)\nu|\) this implies \(E q r^2\le6000\lambda+18p\) and \(E|\nabla r|^2\le6000\lambda+8p\) since the tangent and normal columns are orthogonal before the left projection. Even stability gives
\(Q_0(Er)^2\le2E qr^2+2E q(r-Er)^2\le24000\lambda+52p\). Thus \(Er^2\le126000\lambda+268p\).

On the other hand let w be the conditional expectation of the chamber indicator on L's plane. Gaussian BV slicing and the ordinary Gaussian Cheeger bound give \(E_\gamma w(1-w)\le\sqrt{\pi/2}\,P Er\le Er\); the weaker factor \(\sqrt{\pi/2}\) suffices since \(y(1-y)\le\min(y,1-y)\). Coarea for w, its evenness, and concavity of the planar profile with half value \(>.58\), give
\[
 P\ge\int_0^1 I_2(\gamma_2(w>t))\,dt\ge.58(1-2|\delta|-4Er).
\]
Here the integrated absolute deviation of the level volumes from \(1/2\) is at most \(|\delta|+2E_\gamma w(1-w)\), by comparing each indicator with w. Therefore \(Er>.006\), proving the claimed bound on p.

## 3. A direct radial-normal polarization

Write \(n=N/s\) on \(s>0\), zero at zero. Then
\[
 n^2|\nabla s|^2\le1.5K,\quad q|\nabla n|^2\le2K,\quad |\nabla N|^2\le 7K.
\]
The first follows from V10's \( (q-\kappa_{\max}^2)|\nabla A|^2\le(3/2)qK\). For the second, put \(\alpha=A/s,\ z_4=\sqrt{\operatorname{tr}\alpha^4}\). Then \(n=\sqrt{1-z_4}\), and the squared norm of its gradient in the unit Frobenius sphere is
\((\operatorname{tr}\alpha^6/z_4^2-z_4^2)/(1-z_4)\le1+z_4\) wherever \(z_4<1\); extend by the Lipschitz and a.e. zero-gradient rules. The third follows by the product rule.
Set \(m_N=EN,\ w=N-m_N\). Stability gives \(E(1+q)w^2\le210\lambda\), hence \(m_N^2> .9\cdot10^{-7}\). Testing the scalar Simons equation against \(s n^2\) gives
\[
 E(1-q)N^2=-E[n^2|\nabla s|^2+2sn\nabla n\cdot\nabla s+n^2K+b n^2p_3]
                 \le 2EK+bJ\le64\lambda.
\]
Complete the square in \(n\nabla s\). These integrations use the standard q-weighted cutoffs, with a cutoff-gradient cross term bounded by \(2(E n^2|\nabla s|^2)^{1/2}(E q|\nabla\chi|^2)^{1/2}\). The s-zero cutoff can first be used on compact regular subsets as in V26. All terms are integrable, in particular \(E qN^2<\infty\) by the centered stability bound.

Polarize once more in the angular frame. Since \(E|w|^3\le4(J+m_N^3)<13\), the same computation as (q.3) gives
\[
 Q((w\Psi)^\circ)\le1000\lambda,\qquad
 |E(1-q)w|\le100\lambda+\sqrt{1000\lambda(X+50\lambda^2)}.
\]
Indeed the uncentered diagonal is at most \(E|\nabla w|^2+E w^2+E|e-2| w^2\le 500\lambda\); all centering corrections are \(O(\lambda^2)\) with constants below 200 using \(E(1+q)|w|\le\sqrt{(1+Q_0)E(1+q)w^2}\). Thus
\[
 m_N^2 X \le 274\lambda + 2m_N[100\lambda+\sqrt{1000\lambda(X+50\lambda^2)}]
 \quad\Longrightarrow\quad m_N^2 X\le 6000\lambda .
\]
The bounds on X and G in (q.1) follow from this and (q.3).

## 4. Hellinger loss at the diffuse node

Use \(Y_\alpha(s,b),Y\) as in T114 §3. The signed normal comparison gives \(EY\ge(c+b\delta)/P\ge1-4\lambda^2\). At \(s=1,b=0\), \(Y_\alpha\) is exactly the Hellinger affinity
\[
 Y_\alpha(1,0)=\int\sqrt{N_0 G_z}\,d\ell,\quad z=|\alpha|/\sqrt2,\quad
 N_0=e^{-w^2/2},\quad G_z=(1+zw)_+^{1/z^2}e^{-w/z},\quad d\ell=dw/\sqrt{2\pi}.
\]
For \(z>0\), \(J_z=\int G_z\,d\ell\in[1,e^{z^2/12}]\) by the one-term Stirling bounds at \(1/z^2\); gamma moments give \(\int wG_z=z J_z,\ \int w^2G_z=(1+2z^2)J_z\). Since \(J_z\le1+.087z^2\le1.044\), Cauchy applied to \(w(\sqrt{G_z}+\sqrt{N_0})\) and \(\sqrt{G_z}-\sqrt{N_0}\) gives
\[
 1+J_z-2Y_\alpha(1,0)\ge z^2/(1+\sqrt{2.088})^2\ge z^2/6,
 \qquad Y_\alpha(1,0)\le1-.019\alpha^2.
\]
The limit at zero is immediate.

Uniformly on \(0<s\le2\),
\[
 |\partial_s(Y_\alpha(s,0)-Y_0(s,0))|\le400|\alpha|.
\]
Indeed rescale \(w=st\) and differentiate only \(s^{-1}e^{-w^2/(2s^2)}\); the two remaining factors differ by at most \(8|\alpha||w|^3\) by the log expansion on \(|\alpha w|\le1/2\) and the unit bound elsewhere. Integration costs at most \(160s^2/\sqrt\pi\). Also \(|Y_\alpha(s,b)-Y_\alpha(s,0)|\le4b\) for all s by the Gaussian first absolute moment with the tilt, using \(\psi\le1\). Thus, including \(s=0\) by continuity and \(s>2\) by the trivial kernel bound,
\[
 Y_\alpha(s,b)\le \sqrt{2/(1+s^2)}-.009\alpha^2+5\cdot10^6(s-1)^2+4b.
\]
The expectation of the square-root factor is at most \(1+X/4+3G\) by its derivative \(-1/2\) at 1 and its bounded second derivative. Average over weights \(\alpha_i^2\), choosing any unit vector at \(s=0\); then \(E\sum_i\alpha_i^4\le2\cdot10^{20}\lambda\) by the above G bound. Finally \(q\le4\) through 2 and \(q\le4(s-1)^2(s+1)\) beyond 2, proving (q.1).

The decay scale obtained here is only \(O(\lambda)\), not the profile scale \(O(\lambda^2)\). The pressure coefficient and ambient dimension ratio are not identified. The next step requires a relative radial comparison.

**Status.** Working signed initial estimates; no coordinator certification or final instability asserted in this checkpoint.
