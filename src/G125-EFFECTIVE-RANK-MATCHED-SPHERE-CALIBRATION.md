# G125. Effective one-sided sphere matching for compact convex half cores

## 1. Reduction to an ordinary scalar sign

Use G122–123's setting: a fixed-ambient half minimizer with a compact smooth convex essential factor of rank \(n=d+1\), \(d\ge78,\ H=u-b,\ 0<b\le.06454\), with the ordinary even volume stability and T129 regression input. Put
\[
 a=1/\sqrt d,\quad r_*=\operatorname{med}\chi_n,\quad
 s_*=\sqrt d/r_*,\quad b_*=r_*-d/r_*,\quad x=b/a,\quad x_*=b_*/a,\quad
 p_*=\rho_n(r_*),\quad c_*=1/\sqrt\pi,\quad \gamma=p_*/c_*,
 \quad R=b/2+\sqrt{d+b^2/4}.
\]
The core minimizes in its own rank by padding improvements, so B038 gives \(b\ge b_*\). Use G123 for the upper pressure bound. Thus
\[
 a\le1/\sqrt{78}<.11323,\quad .9978\le s_*<1,\quad
 .3326\le x_*\le .3362,\quad x_*\le x\le.438,\quad b\le.05,\quad
 1+.054a^2\le\gamma\le1+.056a^2\le1.00072.                             \tag{125.1}
\]
Indeed the median bounds in G122 and Gaunt–Merkle (arXiv:2002.01884, preceding Theorem 3.1) give
\(d+1/3<r_*^2<d+1/3+2/[9(d+1)]\) by \(e^{-t}\le1-t+t^2/2\). Then \(x_*=(r_*^2-d)s_*\). The G122 telescope with its first term retained gives
\((1-1/(d+1)^2)/(12d)\le L_d\le 1/(12d)\).
Writing \(q_*=r_*^2-d\), the log-density loss from the mode to the median is at most \(q_*^2/(4d)\), giving the lower bound for \(\gamma\). The upper follows by exponentiating G122's \(\log\gamma\le a^2/18+a^4/162\).

Use **G121's exact spline** \(h,k\): \(h(s_*)=1.215,\ k(s_*)=.2692/s_*,\ k'=-(1+.089s)(h')^2\), with
\[
\begin{array}{c|rrrrrrrrrrr}
 \text{right endpoint}&.2&.4&s_*&1.03&1.65&2&2.5&3&4&5&\infty\\
 h' &0&-.12&-.265&-.8&-.4&-.3&-.2&-.14&-.10&-.06&0 .
\end{array}
\]
Write \(f=.455+.35s,\ f_*=f(s_*),\ H_*=h^2-.455^2-sk,\ P=.1225s+.3185-k\), and use the same
\[
 S=(1-s^2)H_*+\frac bR(2f_* f-f_*^2)
       -b\alpha s^2\left[\frac{s h^2}{1-b\min(\alpha s,4)}+P\right]
       -2.8 b s(s-4)_+ .
\]
But now use **T127's original tilt \(1.5b\)**:
\[
 Y=\int_{\mathbb R}(p_*+.75b\,\operatorname{sgn}t)e^{-t^2/2-bt}
                  \psi(\alpha st)^{1/\alpha^2}\,dt
   =\gamma\,Y_{\rm V87}(s,\alpha,b;C),\qquad C=1.5/\gamma ,
\]
where \(\psi(z)=(1+z)_+e^{-z}\), with the usual limit at zero. In particular \(1.498<C\le1.5\).
Define
\[
 L=S_s^*/Y_s^*,\qquad W(s,\alpha,b)=S-L(Y-1),\qquad
 D(s,b)=W_\alpha(s,a,b),\qquad
 \delta(s,b)=\mathbf1_{.8\le s\le1.2}\max(0,D(s,b)).
\]
Stars on partial derivatives denote the contact \((s_*,a,b_*)\). The integrated test required is
\[
              \alpha^2 W \ \ge\ \tfrac12 a\delta(s,b)(\alpha^2-a^2).
                                                                         \tag{125.2}
\]
Indeed summation over \(\alpha_i=\kappa_i/s\) kills the right side **identically**, since \(\sum_i\alpha_i^2=d a^2=1\), including any zero curvatures. Thus (125.2), the signed normals with positive weights \(p_*\pm .75b\), and the centered comparison of G121 would force a sphere as soon as (125.2) holds everywhere. No support regularity beyond the original hypotheses is needed.

Here we prove (125.2) on \(.8\le s\le1.2,\ 0\le\alpha\le.35\). We prove also
\[
             4\le L\le4+2.5a^2,\qquad 0\le\delta\le.38a.               \tag{125.3}
\]
Consequently it suffices externally to check \(W\ge0\) on \(s\le.8\) or \(s\ge1.2\), away from the endpoints if \(\delta\) is taken nonzero there, and \(W\ge.0025\) for \(.8\le s\le1.2,\ \alpha\ge.35\), since \(.19/78<.0025\). The endpoint convention is immaterial if the central bounds include both endpoints.

## 2. Exact contacts and size of the first derivatives

Use \(v=s-s_*,\ w=b-b_*\); these letters are distinct from the ODE variables of G124. By (125.1), \(0\le w\le.106a\). At \(\alpha=a,\ s=\sqrt d/R\), G121's sphere identities now give
\[
 S=-\frac bR(f-f_*)^2,\qquad
 Y=\frac{p_*-1.5 b(F_n(R)-1/2)}{\rho_n(R)}.
\]
At the contact the derivatives of the spline terms in \(S_s\) cancel on either side:
\[
 S_s^*=-2s_*-b_*a[3h_*^2+b_*a h_*^2/s_*+s_*P_*],
 \qquad
 S_\alpha^*=-b_*s_*^2[h_*^2/s_*^3+P_*].
\]
Hence \(W^*=W_s^*=0\), and differentiation **along** the sphere gives \(W_b^*=\tfrac12 L b_* R'(b_*)\ge .332a\) once \(L\ge4\). The change in tilt is deliberate: the b derivative is now strictly favorable on the one-sided domain.

Here and below use G124's quartic expression for \(Y/\gamma\). The coordinate \(F=\sqrt{2/(1+s^2)}\), and the coefficients \(f_i,J_i\) of that expression, are unrelated to the affine \(f\) in S. The simple rational bounds needed appear in §5. Write \(t_*=(1-s_*)/a^2=x_*s_* /(1+s_*)\in[.166,.169]\). They give
\[
 1.18\le(-S_s^*-2)/a^2\le1.23,\qquad
 0\le(-Y_s^*-.5)/a^2\le.02 .
\]
For the latter, \(F'(s_*)=-.5-t_*a^2[.249,.251]\) by the mean value theorem, \(.059\le\sum x_*^i f_i'\le.065,\ |\sum x_*^iJ_i'|<.13\), and the remaining error divided by \(a^2\) is at most \(.83a^4\) before multiplying by \(\gamma\). This proves the L bound in (125.3). In particular \(4\le L\gamma\le4.04\).

Similarly \(D(s_*,b_*)\ge .095a\). In fact,
\[
 D/a=-x B_2-L\gamma\Big[2 f_0+x f_1+a^2\sum_{i=0}^3(4-i)x^i J_i+r_\alpha/a\Big],\quad
 B_j(s)=\frac{s^3h^2}{(1-ab s)^j}+s^2P ,
                                                                         \tag{125.4}
\]
with G124 residual r evaluated at \(\alpha=a\) (so \(\rho=a\)). At contact \(B_2<1.477/.994^2+.172\), \(-2f_0>.1665,\ f_1<.00001\), the J sum is below .064 and \(|r_\alpha/a|\le4.3a^4\), enough for the lower bound.
On the entire central interval the same J sum is at least \(-.048\), \(f_1\ge-.021\). For \(s\le.85\) use \(-2f_0\le.152,\ B_2\ge.90\); thereafter \(-2f_0\le.1682,\ B_2\ge1.06\). In either case (125.4) gives \(D/a<.38\), proving the remaining bound in (125.3).

## 3. The effective central comparison

We use the following bounds justified in §§4–6; \(W\) and its derivatives in this display are at \(\alpha=a,\ b_*\le b\le .438a\):
\[
\begin{array}{ll}
 W_{bb}(s_*,a,b)\ge3.7,\qquad W_{\alpha b}(s_*,a,b)\ge-1.75;\\
 W_{ss}(s,a,b_*)\ge0,\ 2.6,\ 1
 &\text{respectively on }(.8,s_*),(s_*,1.03),(1.03,1.2);\\
 W_{sb}\in[-.78,0],\quad W_{\alpha s}\le0\ (s<s_*),\quad
 W_{\alpha s}\ge-.33\ (s>s_*) .
\end{array}                                                            \tag{125.5}
\]
At \(s=1.03\), the one-sided s derivative of \(W(s,a,b_*)\) has downward jump at most .029. The excess slope gained between \(s_*\) and 1.03 over a unit second derivative is at least \(1.6(1.03-s_*)\ge.048\), which pays that whole jump. At \(s_*,b_*\) the s derivative is continuous. Integrate first in s at \(b_*\) and then in b, using for \(W_b\) its lower estimate at \(s_*\) and the mixed derivative bound. This order uses only continuity of \(W_b\) through the corners, not differentiability of the spline there. Similarly integrate (125.4) from \(s_*\). We obtain
\[
 \begin{aligned}
 W(s,a,b)&\ge .5v_+^2+.332 a w+1.85w^2-.78 v_+ w,\\
 D(s,b)&\ge .095a-1.75 w-.33v_+\ge-.86w-.33v_+ .
 \end{aligned}                                                         \tag{125.6}
\]

The needed divided difference estimate, valid for \(\alpha\in[0,.35]\), is
\[
 W(s,\alpha,b)\ge W(s,a,b)+D(s,b)(\alpha-a)+.15(\alpha-a)^2.            \tag{125.7}
\]
To verify this for \(\alpha\le.16\) take half the second derivative. In the S term the only negative contribution is \(-b^2s^4 h^2/(1-b\alpha s)^3\ge-.009\). From the quartic expression and (124.G) the lower bound on the full half derivative is at least
\[
 -.009+4[.071-6(.019)(.16)^2-3(.04)(.16)(.05)-.08(.05)^2]
       -4.04\cdot11(.16)^4>.15 .
\]
At \(\alpha\in[.16,.35]\), use divided differences centered at a instead. The quartic factors have divided remainders \(\alpha^2+2a\alpha+3a^2\le.242\), \(\alpha+2a\le.578\) for powers four and three. For the V87 residual at \(\alpha\), use G124's \(|R_i|\le.4\) and the maximum principle directly, yielding \(|r(\alpha)|\le.582\alpha^6\) since \(b/\alpha\le.3125\). Thus the divided remainder of r has absolute value at most
\[
 .582\frac{.35^6}{(.35-.114)^2}+
 \frac{.8(.114)^6}{.046^2}+\frac{4.3(.114)^5}{.046} .
\]
Here \(\alpha^6/(\alpha-.114)^2\) has its maximum at one of the interval endpoints, larger at .35. Subtract 4.04 times this bound from
\(-.009+4[.071-.019(.242)-.04(.05)(.578)-.08(.05)^2]\);
the result exceeds .16, proving (125.7).

Finally
\(\alpha^2(\alpha-a)-a(\alpha^2-a^2)/2=(\alpha-a)^2(\alpha+a/2)\ge0\).
Use that identity on \(D_+\) and absorb the negative part by completing the square in (125.7). It suffices that \(W(s,a,b)\ge (.86w+.33v_+)^2/.60\). This follows immediately from (125.6) and \(a\ge w/.106\): the remaining quadratic has positive leading coefficients and negative discriminant. This proves (125.2) on the claimed central sector.

## 4. The b derivatives of the G124 remainder

At \(\alpha=a,\ b\le.438a\), the G124 estimates also give
\[
 \|r_b\|\le1.7a^5,\quad \|r_{sb}\|\le1.75a^5,\quad
 \|r_{bb}\|\le7a^4,\quad\|r_{\alpha b}\|\le6a^4 .
\]
Indeed differentiate G124's equation \(\mathscr L r=\mathcal R\) (here \(\mathscr L,\mathcal R\) stand for the L,R of G124, to avoid collision). The geometric sums from (124.H) bound
\((\|\mathcal R_b\|/a^5,\|\mathcal R_{sb}\|/a^5,
  \|\mathcal R_{bb}\|/a^4,\|\mathcal R_{\alpha b}\|/a^4)\)
by \((1.6,8,6.4,5.025)\) using \(b/a\le1/2\). For the b derivatives at the left endpoint \(s=0\), G124's explicit exponential remainder gives \(|r_b(0)|<b^5,\ |r_{bb}(0)|<5b^4\) by the same differentiated degree-six tail. Mixed derivatives there vanish. The forcing in \(\mathscr L r_b=\mathcal R_b-(aL_2+2bL_3)r\) and its s derivative are bounded by \(1.7a^5,8.25a^5\), respectively, using the same coefficient derivatives as in G124. Thus \(\|\partial_y r_b\|\le3.5a^5,\ \|\partial_s\partial_y r_b\|\le11.1a^5\) by the backward estimate. The two second-derivative forcings after division by \(a^4\) are bounded by
\[
 6.4+a^2[1.6+2(.5\cdot3.5+1.7+1.7)]<7,
\]
\[
 5.025+a^2[1.625+(.5\cdot8.9+4.3+4.3)
       +2(.5\cdot11.1+.75\cdot3.5)+.5(.5\cdot3.5+1.7)]<6,
\]
respectively. The maximum principle gives the stated estimates.

## 5. Small coefficient bounds

The following rational bounds on the G124 expansion are listed for reproducibility. Let \(I=[.8,1.2],\ I_-=[.8,1],\ I_*=[.9978,1]\). Entries are closed intervals or absolute upper bounds; primes denote s derivatives, \(i=0,\ldots,4\).
\[
\begin{array}{c|ccc}
 I&\text{value}&\text{first}&\text{second}\\\hline
 F& & & .286\\
 f_0&[-.0841,-.071]&[-.10,.035]&.411\\
 f_1&[-.021,.028]&[.066,.144]&.388\\
 f_2&[-.579,-.428]&[.33,.4]&[-.241,0]\\
 J_0&[-.012,.019]&.082&.54\\
 J_1&[0,.04]&.106&.54\\
 J_2&[0,.08]&.115&.54\\
 J_3&[0,.15]&.156&.54\\
 J_4&[-.135,0]&.238&.54
\end{array}
\quad
\begin{array}{c|cc}
 I_*&\text{value}&\text{first}\\\hline
 f_0&[-.08334,-.08328]&[-.022,-.0208]\\
 f_1&[-.00062,.00001]&[.124,.1251]\\
 f_2&[-.501,-.4989]&[.373,.376]\\
 J_0&.0035&.082\\
 J_1&.026&.087\\
 J_2&.073&.033\\
 J_3&.146&.054\\
 J_4&.095&.173
\end{array}
\]
Also \(F''\in[.249,.251]\) on \(I_*\); \(f_0'\le-.0208,\ J_i'\ge0\) on \(I_-\); \(f_0\ge-.076\) on \([.8,.85]\).

All of these are univariate coefficient estimates using G124's same change of variable, here denoted \(\xi=s/(1+\sqrt{1+s^2})\). For F, \(f_0,f_1,f_2,J_0,\ldots,J_4\) in that order the denominators are \((1+\xi^2)^m\) with \(m=1,7,5,3,13,11,9,7,5\), increasing m by two per s derivative. Multiply each expression by this denominator and divide its degree-\(2m\) Bernstein coefficients by those of the denominator, using the binomial formula of V87 §3. The minima and maxima of the ratios bound the functions since all denominator coefficients are positive. Take \(\xi\in[.3507,.41422]\) and \([.41356,.4684]\) for I, the first alone for \(I_-\), \([.41356,.41422]\) for \(I_*\), and \([.3507,.36758]\) for \([.8,.85]\). It suffices to take both endpoints each of \(C\in[1.498,1.5]\) and \(\sqrt2\in[1.414213562373095,1.414213562373096]\).

## 6. Spline and derivative details for (125.5)

On the three consecutive intervals of (125.5), write \(z=ab\le .00563\); let \(B_j\) be as in (125.4) and put
\(T=(1-s^2)H_*\).
Then
\[
 \begin{aligned}
 &T''-4F''\ge .147,\ 2.72,\ 1.16 \text{ respectively},\\
 &|B_1''|\le7,\quad 3\le B_2'\le5.15,\quad
 B_2\ge.90\ (s\ge.8),\qquad B_2\ge1.06\ (s\ge.85).
 \end{aligned}                                                        \tag{125.8}
\]
For clarity, use initially the reference spline with \(s_*=1\), extending its middle formula down to .9978, and \(z=0\). Put \(t=s-1,\ F_u=1-t/2+t^2/8+t^3/16,\ p=1+s^2\). On these intervals \(F''=(2s^2-1)F/p^2\le(2s^2-1)F_u/p^2\) by V87. The lower/upper Bernstein bounds for the stated reference polynomials are:
\[
\begin{array}{c|c|c|c|c}
 &l& p^2(T''-l)-4(2s^2-1)F_u\ (\deg 7),\ {\rm lower}
       &B_0'\ (\deg 4)& B_0''\ (\deg 3)\\\hline
 [.8,1]&.156&.020&[3.08,4.33]&[6.10,6.30]\\
 [.9978,1.03]&2.75&.170&[3.64,3.71]&[1.87,2.18]\\
 [1.03,1.2]&1.19&.098&[4.19,4.93]&[3.82,4.69]
\end{array}
\]
For the true spline the constant h shifts on the same formula pieces are at most \(.000584,.00176,.00176\) in absolute value. The k shifts are at most \(.00044,.00095,.00095\), by integrating \(k'\). Hence the changes in \(T''\) have absolute values bounded by
\(4|h||\Delta h|+2|\Delta h|^2+6s|\Delta k|+8s|h'||\Delta h|\),
less than .009 on the left and .03 elsewhere. The resulting changes in \(B_0',B_0''\) are at most .04 and .10 by the product rule. Also
\(0<(s^3h^2)'\le7,\ |(s^3h^2)''|\le18,\ s^3h^2\le2.8\).
Restoring the denominators therefore changes \(B_2'\) from \(B_0'\) by a nonnegative amount at most \(.014\cdot7+.0116\cdot2.8\), and \(B_1''\) from \(B_0''\) by at most \(.007\cdot18+.0116\cdot7+.00007\cdot2.8\). At .8 and .85 the reference \(B_0\) is \(>.9077,>1.0694\), respectively; the first-piece shifts and monotonicity give (125.8). The derivative jump at 1.03 is exactly
\[
 (1-s^2)[.8h-.48s(1+.089s)]
      -z[.8s^3 h/(1-zs)-.48s^2(1+.089s)] >-.029
\]
by substitution.

Here are final bounds for combining these entries; all partial derivatives below are at \(\alpha=a\), with x in (125.1). Set \(\lambda=L\gamma\). The \(ss\) derivative differs from \(T''-4F''\) in absolute value by at most
\[
 .00563\cdot 7+.04\cdot.286+
 4.04[a^2(.411+.438\cdot.388+.438^2\cdot.241)
          +.54a^4/(1-.438)+4.4a^6]<.086 .
\]
This gives the three \(W_{ss}\) bounds. For \(W_{sb}/a\) one has
\[
 2f_*\mu (b/R)'/a-B_2'
 -\lambda[f_1'+2x f_2'+a^2\sum i x^{i-1}J_i'+r_{sb}/a],
 \qquad\mu=.35.
\]
The first term lies in \([.55,.57]\); the square bracket lies in \([.27,.51]\), using §4 and §5. Thus \(-.78\le W_{sb}\le0\).
For \(W_{\alpha s}/a\) replace the first two terms by \(-xB_2'\), and the bracket by
\(2f_0'+x f_1'+a^2\sum(4-i)x^i J_i'+r_{s\alpha}/a\).
The latter is at most .142 everywhere and at least \(-.18\) on \(s\le s_*\), sufficient for (125.5).

Finally at \(s=s_*\) the pure b second derivative of S is bounded below by \(-.06\) by differentiating \(b/R\) twice and using \(a^2\le1/78\); the second derivative of \(Y/\gamma\) is at most
\[
 2(-.4989)+a^2[2(.073)+6(.438)(.146)]+7a^4<-.989 .
\]
Similarly \(S_{\alpha b}\ge-1.69\) from
\(-B_2-2ab s^4 h^2/(1-zs)^3\), and
\[
 \partial_{\alpha b}(Y/\gamma)
 \le .00001+a^2[3(.026)+4(.438)(.073)+3(.438)^2(.146)]+6a^4
 <.005 .
\]
These complete (125.5). All coefficient verifications are for low-dimensional scalar functions or elementary one-variable polynomial inequalities; no configurations of candidate hypersurfaces are enumerated. The hypotheses and the complementary scalar regions in §1 remain essential.
