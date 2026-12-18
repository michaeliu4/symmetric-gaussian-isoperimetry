# S98j. Joint curvature derivatives by prefix majorization; no pointwise aperture

This is a general geometric tool, not an exclusion of every concentrated half winner. The coordinator and the Rank lane independently cold-checked the ordered-prefix contraction, the piecewise pressure derivative bound, and the integrated cancellation. Use a convex smooth hypersurface with \(s=|A|>0\), principal curvatures \(\kappa_i\) in decreasing order, \(a_i=\kappa_i/s,\ p_i=a_i^2\), and
\[
      c_i=1-(4/5)^{i-1},\qquad Y=\sqrt{2\sum c_i\kappa_i^2}.
\]
Thus \(0\le s^2-Y^2/2\le5\kappa_1^2\). Write \(\langle\cdot\rangle=\sum p_i(\cdot)\) for this section's **pointwise** weights.

**Joint derivative lemma.** If a spectral test h satisfies
\[
  |\partial_{\kappa_i}h|\le a_i d_i,\qquad
  d_1\ge d_2\ge\cdots\ge0,\qquad \langle d^2\rangle\le1,
\]
then
\[
                |\nabla h|^2+|\nabla Y|^2\le|\nabla A|^2.                      \tag{j.1}
\]
In particular h may be s itself. Locally Lipschitz sorted spectral tests given by smooth functions of the ordered eigenvalues are legitimate with the estimates interpreted almost everywhere. Indeed the ordered eigenvalues are locally Lipschitz by min–max. Where they are differentiable, the diagonal formulas for their derivatives hold in a principal frame: at a repeated eigenvalue the first-order splittings in each tangent direction are the ordered eigenvalues of the restricted derivative, so linear differentiability and direction reversal force them all to coincide. At \(Y=0\), \(\nabla Y=0\) almost everywhere there.

**Proof.** For each fixed k, the variables \(T_{iik}\) of the symmetric Codazzi tensor \(T=\nabla A\) have weights \(3-2\mathbf1_{i=k}\) in its norm square. These groups for distinct k are disjoint. Thus we need a two-row contraction in the dual metric \((1+2\mathbf1_{i=k})/3\) for the h and Y gradients in eigenvalue variables. Replacing the h row by \(a_i d_i\) can only increase its norm and the absolute cross term.

Set \(y=\langle c\rangle,\ t=y+2p_k c_k,\ D=3y-2\langle c^2\rangle-4p_kc_k^2\). When \(y=0\), just use the one-row estimate. Otherwise we prove \(D>0\); by the \(2\times2\) Schur complement it then suffices to show
\[
 \frac13\left(\langle d^2\rangle+2p_k d_k^2+
            \frac{2(\langle cd\rangle+2p_k c_k d_k)^2}{D}\right)
           \le\langle d^2\rangle.                                         \tag{j.2}
\]
In fact this holds for all decreasing nonnegative d with no normalization. Hold d fixed. The left side is convex in the ordered probability vector p by the quadratic perspective identity. Every such vector is a convex combination of probabilities uniform on the first j places, with weights \(j(p_j-p_{j+1})\) and a terminal zero. At \(j=1\) take the perspective term to be zero (both numerator and denominator vanish), valid in the convexity argument by Cauchy. The other terms then satisfy (j.2).

Fix a prefix \(j\ge2\). Write \(D_{jk},t_{jk}\) for D,t there, keeping k arbitrary. Increasing \(c_k\) in the extra k-term increases t and decreases D. For \(k>j\) the extra term is absent. We first verify
\[
              (j-1)D_{jj}\ge j t_{jj}^2,\qquad j t_{jj}\le j-1.            \tag{j.3}
\]
For \(L=(4/5)^j\), use \(\sum_{i\le j}(1-c_i)=5(1-L)\) and \(\sum_{i\le j}(1-c_i)^2=25(1-L^2)/9\). The first difference on the left minus the right equals
\[
      \frac{(4-5L)(5Lj+40L+4j-40)}{36j}.
\]
The second factor vanishes at \(j=2\); its forward increments are \(4-(j+4)L\ge0\). The second inequality follows by substitution. Hence \(D_{jk}\ge D_{jj}>0\), also proving positivity for every nontrivial ordered p.

Write \(\rho=t_{jk}/D_{jk}\). By Cauchy the left side of (j.2) is bounded above by the weighted average of \(d_i^2\), \(i\le j\), with weights
\[
            L_i=(1+2\mathbf1_{i=k})(1+2\rho c_i)/(3j).
\]
We show \(\sum_{i\le m} L_i\le m/j\) for every \(m\le j\), which proves (j.2) by summation by parts.

* If \(k>m\), use \(\rho\le t_{jj}/D_{jj}\le(j-1)/(j t_{jj})\) and \(m^{-1}\sum_{i\le m}c_i\le t_{jj}\).
* If \(k\le m\), it suffices that \(\rho(\sum_{i\le m}c_i+2c_k)\le m-1\). For \(m=1\) this is immediate. Otherwise \(\rho\le\max(1,t_{mm}/D_{mm})\): start at the m-prefix, bound by replacing \(c_k\) with \(c_m\) in the extra term, and note that each further coordinate adds \(c_i\) to \(j t\) and \(c_i(3-2c_i)\ge c_i\) to \(j D\). Thus (j.3) with j replaced by m proves the desired bound.

This finishes the contraction and (j.1).

## Pressure shift and integrated cancellation

Assume now compact centrally symmetric convex Gaussian stationarity \(H=u-b,\ b\ge0\) and ordinary even volume stability. Use normalized Gaussian surface expectation E, \(q=s^2,\ U=Eu,\ r=u/U,\ \chi=\sum a_i^3\). Set
\[
                       h=\sqrt{s^2+b s\chi+b^2}.
\]
This h satisfies (j.1) **without a curvature-ratio restriction**. Its eigenvalue derivatives are
\(a_i(s-b\chi+\frac32 b a_i)/h\).
When \(s\ge b\chi\) the parenthetical factors are nonnegative decreasing. Their weighted square average is
\(s^2+bs\chi+b^2(\frac94\langle a^2\rangle-2\chi^2)\le h^2\)
since \(\langle a^2\rangle\le\chi\). Otherwise put \(\delta=\chi-s/b>0\). Majorize their absolute values by \(b\max(\delta,\frac32 a_i-\delta)\), a decreasing sequence. The weighted square average divided by \(b^2\) is at most \(\delta^2+\chi(\frac94-3\delta)_+\), using \(a_i^2\le a_i\). For \(\delta\le3/4\) subtract \(s^2/b^2+(s/b)\chi=\delta^2-3\chi\delta+2\chi^2\), leaving at most \(9\chi/4-2\chi^2\le81/128\); for \(\delta>3/4\) use \(\delta^2\le1\) directly. Divide by h to obtain the required \(d_i\).

Since \(E|\nabla A|^2=E[(q-1)q+b\,\operatorname{tr} A^3]\), define \(\mathcal R=|\nabla A|^2-|\nabla h|^2-|\nabla Y|^2\ge0\). The two ordinary even tests \(h-(E h)r\) and \(Y-EY\) yield
\[
 E\mathcal R+2E(h-(Eh)r)^2+\frac bU(Eh)^2
       +E(1+q)(Y-EY)^2
       \le b E s\chi+b^2(1-Eq).                                          \tag{j.4}
\]
Indeed \(Lu=2u-b\) gives
\(E|\nabla h|^2\ge E(q-1)h^2+2E(h-(Eh)r)^2+\frac bU(Eh)^2\).
Inserting \(h^2=q+b s\chi+b^2\) cancels the full cubic \(b\operatorname{tr} A^3=bq s\chi\). The RHS has only \(b E s\chi\le b\sqrt{E q\,E\sum a_i^4}\) and \(b^2(1-Eq)\), so high curvature tails incur no cubic loss. No free-line test or width hypothesis occurs here.

For future use the first two h penalties in (j.4) can instead be replaced by \(E(1+q)(h-Eh)^2-E(q-1)h^2\) **only if** one keeps the corresponding \(E(q-1)h^2\) term balanced: equivalently use the raw form
\[
 E\mathcal R+E(1+q)[(h-Eh)^2+(Y-EY)^2]
       \le E[(q-1)q+b\operatorname{tr} A^3].
\]
The first form (j.4) is designed precisely to retain the cancellation. It does not by itself control the centered drift of h unless support fluctuations and the variation of \(Y-\sqrt2s\) are also priced.