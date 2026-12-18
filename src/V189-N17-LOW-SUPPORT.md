# V189. Low support of S98zzzb via two reciprocal differences

In S98zzzb take \(.32\le p\le .82,\ L\le 1/2\). Since \(0\le D=1+\epsilon S+L-p^2\), necessarily \(L\ge -.94\).
Keep the V188 choice \(j=1/4,\ U=1,\ V=0,\ c=0\), overestimating \(d_0\) by \(d=.082\). The denominator proof of V188 is unchanged since \((1.041+L)/(1+L/4)^2\) increases on this whole range, and for negative L use
\[
 r=1+BL/4\ge 1+1.05L/4,\qquad
 (1.041+L)/(1+1.05L/4)^2\le 1.041
\]
instead of the positive-L estimate. Here \(r=r_0,\ B=b/a\).

Use \(I=1-(p/r)^3,\ J=1-(p/r)^2,\ \eta=L_+^4,\ T=L-\eta\); I and J are positive since
\(r-p\ge 1+(1.05/4)(p^2-1.041)-p>0\)
for \(L\le0\), and \(r\ge1\) otherwise. Multiplying the Schur sign by \(p^2\) gives the requirement \(A>0,\ 4A\widehat E>(\widehat P+|\widehat C|\sqrt D/p)^2\), where (taking the harmless lower replacements in \(\widehat E\))
\[
\begin{split}
 A&=1.15-d\sigma^2p^6(2.20)^2,\quad \widehat P=2.06p^3|\sigma-r^{-2}|,\\
 \widehat C&=B(1+.15I)+p^5(.68T-\sigma B)+2d\sigma p^4 I,\\
 \widehat E&=.85(32-B/p)J^2/4
  + D\{(I/2-.2125 I^2)/p^2-d(2.18)^2 I^2-2.72p^4 L_+^3\}\\
 &\quad +.17 Bp^3 T(L-2(p-1))+.17p^4 L_+^4[(32-B/p)L-.082 B/p]
 -.019 p^2 L^2-1.03 B I\sqrt D .
\end{split}
\]
Indeed \(p^2 h=I,\ 2p z=-J\). The positive term \((I/2-.2125 I^2)/p^2\) originally has a factor \(B^2\ge1\). It increases with I on \([0,1]\). Also \(.68T-\sigma B<0\), and T is increasing through \(L=1/2\).

For arithmetic, V189.py encloses these expressions on rational rectangles in (L,p), taking \(B\in[1,1.05]\), with D as in V188 and splitting if the naive lower bound for I is negative. Bisect in L if its width exceeds three times the p-width, otherwise in p. Stop when both A and the determinant margin are above .0001 or the rectangle has negative D upper bound. With initial L strips \([-.94,0],[0,.5]\) the terminal counts are 49 and 18, maximum depths 10 and 6, determinant minima above .01112 and .02039. Here \(\widehat C=p^2 C\), so the Schur test uses \(\widehat C/p\) with p replaced by its lower bound in that division; this explicit factor, noted in review by Rank, corrects the initial draft. This is only the indicated part of S98zzzb.