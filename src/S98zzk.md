# S98zzk. Couple the affine Jacobi field to the angular projection

**Scope.** Positive T133 paired contacts at \(.22\le b\le P\le.25\). Use the unconditional R179 and S98zzj §3, then R246, then R179 with \(\ell=1\); there is no circular use of the gains here. In S98zzj notation
\[
 \|Z\|_{\rm op}<.310,\quad Z\prec c M,\quad S\preceq c F,\qquad
 (P,c)=(.23,.758),\ (.24,.778),\ (.25,.800).
\]
These are necessary bounds, not a contact exclusion. In R167-style clipping comparisons the worst product \(bc\) is now .20. The new ingredient is (K.1), valid without a smallness hypothesis.

## 1. Joint test

Use \(M=EA,\ S=E\nu\nu^\top,\ F=M+bS=E\nu x^\top,\ Z=EA^2=Eq\nu\nu^\top,\ s=|A|,\ q=s^2,\ m=Es,\ Q=Eq\). The position vector is \(x\). Write
\(W=A/s+\chi\nu\nu^\top,\ \chi=\operatorname{tr}(A/s)^3,\ C=E(sW)/m\).
For any unit e put \(\phi=s(W-C)e,\ \Phi=x_e\nu-Fe\); both are even and centered. Denote the ordinary Jacobi form by \(\mathcal Q\), and let
\(J(f,f)=E[|\nabla f|^2+(1-q)f^2]-B(Ef)^2\)
be the positive form of V117, summing ambient components if necessary. Assume \(J(\phi,\phi)\le2b^2 N\). With
\(t=e^\top Ze,\ w=E(sA)e\), for every \(\lambda\ge0\)
\[
 \begin{split}
 (1+2\lambda)t\le{}& b^2 N + (1+\lambda)^2 w^\top (QI-Z)^{-1}w\\
 &+\lambda |Fe|\sqrt{2 b^2 N\Lambda}
  +\lambda^2\left[\mathcal Q(\Phi,\Phi)/2+b^2e^\top Se/4\right].       \tag{K.1}
 \end{split}
\]
Here \(\Lambda=1-Q-B=b^2L\). Indeed \((\mathscr D+1+q)(x_e\nu)=2Ae+b\nu_e\nu\), so
\[
 \mathcal Q(\Phi,\Phi)=2Me\cdot Fe+(1-Q)|Fe|^2-b e^\top Fe .
\]
By \(\mathcal Q(\phi+\lambda\Phi,\phi+\lambda\Phi)\ge0\),
\[
 E|\phi|^2+\lambda E\phi\cdot(2Ae+b\nu_e\nu)
 \le b^2N+\lambda(Fe)\cdot E(q\phi)+\lambda^2\mathcal Q(\Phi,\Phi)/2 .
\]
Use \(|Eq\phi|=|J(1,\phi)|\le\sqrt{2b^2N\Lambda}\). The normal part on the left is at least \(-\lambda^2 b^2 e^\top Se/4\). Since \(\Pi\phi=Ae-s\Pi Ce\) the remaining part is
\((1+2\lambda)t-2(1+\lambda)w\cdot Ce+(Ce)^\top(QI-Z)Ce\);
minimizing in Ce gives (K.1).

## 2. Retain the square in the pressure elimination

Use \(T\le.410,\ L\le .992T<.407,\ Q>.919\) by R246 and R179, using \(y+T<1.293,\ y=a/b\). Put \(z=\sqrt{J(s,s)}/b\in[0,.662]\), since \(z^2\le(T-k)/.9375\) by R176 (176.1). As there, with \(k=EK/b^2\), set
\[
 k\le k_0=.410-.9375z^2,\quad v_s=\operatorname{Var}(s)/b^2\le v_0=(.638+z)^2/2,\quad
 H_*\le H_0=.407+.638z.
\]
In (K.1) one can take
\(N=(2.374 k_0+.25 H_0)/1.6875\).
Indeed the two G173 directional and V95 ground identities give
\[
 J(\phi,\phi)/b^2\le2.374k+.25H_*+.3125 E|\phi|^2/b^2 ,
\]
and \(J(\phi,\phi)\ge2 E|\phi|^2\).

For the sharper operator bound use R179 §3 with these inputs. Specifically the corresponding bounds for \(N_\chi,\mathcal Y\) are
\[
 N_\chi\le n_0=[4 k_0/3+.25H_0]/1.6875,\qquad
 \mathcal Y\le n_0+\frac{1.11(1.221)^2+(1+1/.11)(.0625)n_0 v_0/.919}{.917^2}<2.47 .
\]
At .310 the R165 §§3–4 projection is bounded by
\[
 .25[.5042 (1-.9375 z^2/.82)(.6165+.25(.557)(.638+z))+.8751]<.310,
\]
since \(2.47(1-.620)>.62(.410)(.310)\). To check these two scalar signs, the left-over degree-eight Bernstein minima on \([0,.25],[.25,.662]\) exceed \((.02000,.02411)\) and \((.00135,.00459)\), respectively.

For the directional argument the key improvement to R179 §2 is to keep its completed square. Put \(C_*=2.198/5.12\), \(h=.25(1-.786(.25)y)^2/5.12\). Before dropping the square in z one has
\[
 (1-C_*)T\le .40(da^2-1+B)+J_+ L-C_*(1-B/2)(z-z_*)^2,\qquad
 z_*=\frac{(h+.396(.25)+C_* B)\sqrt L}{2C_*(1-B/2)},
\]
where \(J_+=.13021+.03512y\) bounds the completed coefficient as in R179. The numerator increases upon taking \(B=y/16\) and then \(y=1\) (combine h with \(C_* y/16\)). Thus \(z_*\le.121,\ C_*(1-B/2)>.415\).
For a generalized eigenvector \(Ze=c_*Me,\ c_*\ge c\) put \(r=|Me|^2/t\). R166 §1 gives
\[
 r\le \frac{P\,T}{c(c-P y)^2}
 \le r_0-r_1(z-.121)_+^2,\qquad
 \begin{array}{c|rrr}
 P&c&r_0&r_1\\\hline
 .23&.758&.3754&.533\\
 .24&.778&.3663&.518\\
 .25&.800&.35405&.498
 \end{array}
\]
Indeed apply \(da^2\le\min(1.769-.5 y,2.5505-1.45y)\) by R179 in the positive part. With \(B=y/16,\ L=.407\) this affine envelope divided by \((c-Py)^2\) is maximized at the meeting point \(y_c=.7815/.95\): the two numerator lines there after dividing by \(1-C_*\) have value \(<.400197\), slopes in \((-.282,-.281)\), \((-.949,-.946)\) respectively; direct differentiation gives increasing then decreasing. For the subtracted term use \((c-Py)^2\le(c-P/2)^2\).

## 3. Scalar endpoints

Use \(\lambda=.145\). By S98zzj, \(S\preceq1.172 M,\ \|S\|\le.427,\ c_*<.906\). Therefore
\[
 |Fe|/\sqrt t\le\sqrt{r_0}+P\sqrt{.427(1.172)/c}<.80,\quad
 \mathcal Q(\Phi,\Phi)/t\le2\sqrt{.3754}(.80)+.081(.80)^2-.22/.906<.791 .
\]
Also \(b^2 e^\top Se/t<.097\). Apply Young to the first mixed term on the right of (K.1) with coefficient .026 on \(b^2N\); after division by t all three penalties besides this .026 are bounded by
\[
 .145^2\left[.791/2+.097/4+.80^2(.0625)(.407)/.052\right]<.0155 .
\]
By the same mean chord and \(w\)-Cauchy of S98zzj §1 with \(\eta=.177\), the resulting inequality is
\[
 1.29\le.0155+
 \frac{1.026 P N}{.471(.451)}
       \left[\frac{.451+.471P}c-r\right]
 +1.145^2\frac{(.919-P^2v_0)r/.823+P^2v_0(1-r)/.177}{.609}.
\]
In the last term the replacements use \(r\le.3754<.823,\ Q\ge.919\). Check the affine endpoints \(r=0,r_0-r_1(z-.121)_+^2\). In ascending P order the degree-six Bernstein coefficients of left minus right exceed respectively \((.54,.0104),(.50,.0102),(.46,.0138)\) on the pieces cut at \(z=0,.121,.25,.40,.662\). All checks here can use the ordinary substitution \(z=l+(u-l)x\) followed by \(x^j\mapsto\binom ij/\binom nj\) for coefficient i at degree n. This proves the contradiction, and \(S\preceq c F\) follows as in S98zzj.
