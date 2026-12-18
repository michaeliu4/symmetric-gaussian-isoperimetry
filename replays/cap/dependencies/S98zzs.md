# S98zzs. A concave inverse bootstrap at high rank (corrected S80 chord)

**Statement.** A T133 positive maximizing paired-hazard contact cannot have \(n\ge58,\ b\ge.25083\), nor \(n\ge56,\ b\ge.25910\). In particular, for this rank range the 15/16 and 16/17 pressure chords cannot occur by B158 and S98s. This is not a dimension-57 witness by itself: the separate lower pressures, in particular the first quarter chords, are not addressed here.

Use the identities and notation of V117, R176, S98zzb. Only their pressure-independent geometric steps are used except for S98zzn. No tangential rank table and no search over contacts are needed. The mechanism is to use *opposite* bounds on the same displacement deficit \(L\) in a scalar concavity test, without iterating separate operator, Jacobi and moment caps to convergence.

## 1. Trace chord

In the first range, by R27 we work at \(b_0=.25083\le b\le P=.278\) since \(2/\sqrt{59}<P\). Recall \(a=1/Eu,\ y=a/b\ge1/2,\ B=ab,\ Q=E q,\ X=1-Q=B+b^2L,\ T=E\operatorname{tr}A(A-a\Pi)^2/b,\ Z=EA^2,\ M=EA\).
By S98zzn and T134, \(L<(1+.756/b)(1-y)<2.02\). S80 gives \((n+1)B\le2+b^2L\) and
\[
 y\le Y(L)=\frac{2/b_0^2+L}{59},\quad
 V_A=E|A-a\Pi|^2\le(2y-1)(1-B)-b^2(1-y)L .
\]
The latter right side increases in y; substitute \(b=b_0,\ y=Y(L)\) to obtain
\[
 V_A\le1-58 b_0^2Y(L)+57 b_0^2Y(L)^2\le.091+.0114L. \tag{S.1}
\]
Indeed the endpoint values of the convex quadratic are \(<.074949,.086524\). Thus \(y<.612,\ B<.042,\ a<.16,\ Q>.803\), using \(a\le(2/b_0+b_0 L)/59\) by monotonicity. For the second range replace \(b_0\) by .25910 and the denominator 59 by 57; (S.1) has the coefficients 56 and 55 instead of 58 and 57, with endpoints \(<.04374,.05193\), so the same upper bounds hold. Both ranges have \(b\le2/\sqrt{57}<P\).
 
We do not need any preliminary rank estimate. Indeed, with \(k,z,j\) as below, by V117 \(z\le.62 k\) from V93, \(k\le T,\ j\le1.08 k+\zeta/b\) and
\[
 T\le\sqrt{V_A z}+b\sqrt{Lj}+BL
 \le\sqrt{.115(.62)T}+.278\sqrt{2.02(2.08T+.9375)}+.042(2.02).
\]
Here \(\zeta/b=E s^3\chi/b=T+y-B(y+2L)\le T+.9375\) by \(y\le1,b\ge.25\); at \(T=1.36\) the increasing concave right side is \(<1.164\). Thus \(T<1.36\) and
\[
 \mu=E q\chi/Q
 \le[b(T+y)+4/27]/Q<.87
\]
because \(s^2\le s^3+4/27,\ 0\le\chi\le1,\ E s^3\chi/b=T+y-B(y+2L)\).

## 2. Two scalar inequalities

First, for any \(M\succeq g bI,\ a\le A_+\), (134.2) gives \(Z\preceq cM\) with \(c=A_++\sqrt{T/g}\), by charging any eigenvalue exceeding a to its own mass at least gb. If \(Pc<1\), (159.4) gives
\[
 M\succeq b[2+X/(1-Pc)]^{-1} I,\qquad (1-P^4)(1-Pc)L\le T. \tag{S.2}
\]
The second inequality also follows with 1 replacing \(1-P^4\) directly by the positive normal Schur remainder and the exact inverse formula S98zzd §2. At first \(M\succeq bQI/(2+X)\succ.365bI\) by S80. Thus \(c\le .16+\sqrt{1.36/.365}<2.10\), and (S.2) gives \(M\succ .40b I\).

Second, set \(r=J(s,s)/b^2,\ k=E(|\nabla A|^2-|\nabla s|^2)/b^2,\ z=E|A^2-s\chi A|^2/b^2\). For both angular centers \(c'=\mu,E(s\chi)/Es\) suppose \(\chi(\chi-c')^2\le h_0\); initially take \(h_0=1\). By the pressure-independent calculation (176.1–2) with the G173 pair \((w,c_0)=(3.2,2.198)\), \(H_*\le L+\sqrt{Lr}\),
\[
 \begin{aligned}
 k&\le T-(1-B/2)r+B\sqrt{Lr}-BL/2,\\
 T&\le\sqrt{V_A z}+B L+b\mu\sqrt{Lr}
 +b\sqrt{\frac{2L}{2-1.25P}(c_0 k-wz+P h_0 H_*)}.
 \end{aligned}
\]
With \(u>0,\ C=c_0/(4wu),\ H=P h_0/(4wu)\) pay \(u V_A+z/(4u)\) for the first root and \([c_0 k-wz+P h_0 H_*]/(4wu)+2wu P^2 L/(2-1.25P)\) for the last. Complete in \(\sqrt r\), dropping the favorable \(-CBL/2\). Thus at upper bounds \(B_+,\mu_+\) we have
\[
 (1-C)T\le u V_A+J_+ L,\qquad
 J_+=H+B_++\frac{2wuP^2}{2-1.25P}
 +\frac{(H+P\mu_++C B_+)^2}{4C(1-B_+/2)}.                   \tag{S.3}
\]

## 3. Concavity instead of a spectral iteration

Use the two rows **in order**:
\[
\begin{array}{c|rrrr|rr|rr|rr}
 u &B_+&\mu_+&h_0& V_A\ \text{ceiling}
 &A_+&g&J_+<& T\ \text{ceiling }D(L)&L_-&L_+\\\hline
 .48&.042&.87&1&.091+.0114L&.16&.40&.29608&.069+.47L&.25&2.02\\
 .40&.039&.39&.80&.094&.15&.45&.21905&.066+.384L&.17&.25
\end{array}
\]
The T ceilings are (S.3). Since \(P(A_++\sqrt{D(L_+)/g})<1\), (S.2) forces
\[
 (1-P^4)\left[1-P A_+-P\sqrt{D(L)/g}\right]L-D(L)\le0 .
\]
But the left side is concave for \(L\ge0\) and its endpoint values on \([L_-,L_+]\) exceed \(.00378,.00953\) and \(.00528,.03469\), respectively (substitute and square against positive quantities). Each row therefore forces \(L<L_-\).

To verify entry into row two: \(L<.25,\ T<.187\) by the first row, so \(y<.578,\ a<.15,\ B<.039,\ Q>.941,\ V_A<.094\) by §1; \(\mu<.39\) by the same elementary moment bound, and \(M\succ .45 bI\) already by \(Q/(2+X)\). By R176,
\[
 r\le (T-k)/(1-B)\le T/.922,\quad
 v=\operatorname{Var}s/b^2\le(\sqrt L+\sqrt r)^2/2 .
\]
Hence \(m^2=Q-b^2v>.905\). The same Cauchy lower bound using \(H_{\rm mean}\chi\ge s\) (as in R171) gives \(c'\ge m^3a>.85a\); thus \(\chi(\chi-c')^2\le(1-.85a)^2<.80\) (the interior local maximum is at most \(4/27\)). This checks all inputs. Consequently
\[
                              L<.17,\qquad T<.132 .
\]

## 4. The signed gap

Now \(v<.313,\ m>.961,\ H_*<.327\) by the actual roots in §3 at \(L=.17,\ T=.132\). By the radial identity and R162's two-center angular inequality with the G170 pair \((2,1.611)\),
\[
 h=E(s-1)^2(s+1)/b^2=H_*+y[1-m+b^2 L/(1+\sqrt{1-B})]<.355,
 \qquad
 j=J(s\chi,s\chi)/b^2
 \le\left[\sqrt{\frac{2(1.611T+P H_*)}{2-1.25P}}+
 .39\sqrt{T/.922}\right]^2<.57.
\]
In S98zzb (B.1) take the reverse prices \(\beta=.133,\) curvature remainder .105, radial price .176. To check the transfer, (A.3) of S98zza applies since \(b\ge .20\) and \(b/2\le a\le b\). For \(R=2,3\),
\[
 P[3\sqrt\pi/(4\sqrt{2R})+.15(2/R)]
 +.15[15\sqrt{2\pi}/(8R^{3/2})+.15(6/R^2)]<.510,\ .330
\]
respectively. Hence \(0\le\nu<.255\) and the F tangent signs hold by S98zy §1. The two tangent remainder bounds stay .138 and .252; \(.138+.15(.252)<.176,\ .812/3+.15(2/27)<.288\). Substituting \(p_0=P,\ a=.15\) into S98zza's three estimates in the opposite direction gives \(f_1>.10003,\ \beta_{\rm raw}>.13389\), half angular curvature \(>-.10420\). The printed margins follow by \(3.14159265<\pi<3.14159266\) and degree-eleven Taylor lower bounds for \(\exp(-u),\ 0\le u\le .51\).

As \(x_{\rm ref}/b\ge1-.913b^2\) by S98s as in S98zza, \(.351<\delta=x_{\rm ref}/b-y<.5\). Also
\[
 \frac{\sqrt{V_A z}+b\sqrt{Lj}/2}{1-B}
 \le \frac{\sqrt{.094(.62)(.132)}+.278\sqrt{.17(.57)}/2}{.961}<.14.
\]
Thus (B.1) requires
\[
 .351[(1-P^2)f_1+b_0(.133-.105(.351))]
 \le .14 f_1+P[.183(.17)+.176(.355)].
\]
The left side uses monotonicity in \(\delta\) and the right bounds a convex combination. Already at \(f_1=.099\) the difference exceeds .000650, and it increases thereafter. This is the desired contradiction.
