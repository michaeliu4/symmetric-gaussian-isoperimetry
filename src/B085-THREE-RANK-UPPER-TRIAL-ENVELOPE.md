# B085. A uniform upper trial envelope for Gaussian symmetric profiles in dimension at least nine

For every \(N\ge9\) and \(0\le v\le1\),
\[
              I_N(v)\le .57-2.20(v-.5)^2 .
\]
The same bound holds for the best available round-cylinder profile \(J_N\), since the proof exhibits a candidate of rank \(1,2\) or 9. This is an upper trial inequality, not a lower slicing estimate. In particular it supplies no symmetry of slices of an antipodally symmetric set.

Write \(u=\min(v,1-v)\), \(g(u)=.02+2.2u(1-u)\).

1. **\(0\le u\le.35\).** Use the centered strip or complement, \(u=2\Phi(-r),\,j=2\phi(r)\). The derivative of \(g(2\Phi(-r))-2\phi(r)\) as r increases is \(j(r)[r-2.2+4.4u]\). The bracket is strictly convex for \(r>0\) because its derivative is \(1-4.4j(r)\), strictly increasing. Its larger zero lies in \([1.99,2.01]\), and it tends to \(+\infty\). Thus the only possible interior minimum is at that zero. At \(u=.35\) we have \(r>.93\) and \(g(.35)-j(.93)>.00273\). At the zero, \(g(2\Phi(-2.01))-j(1.99)>.00324\) using monotonicity. At infinity the gap tends to .02.
2. **\(.35\le u\le.43\).** Use the disk complement, \(j=u\sqrt{-2\log u}\). Put \(R=.02/u+2.2(1-u)>0\). The equivalent squared margin is \(R^2+2\log u\); its derivative is at most \(-4.4R+2/.35<0\) because \(R\ge R(.43)\). The margin at .43 exceeds .00339.
3. **\(.43\le u\le.50\).** Use rank nine at round mass \(1-u\), writing \(\delta=.5-u\). At half mass its radius exceeds \(\sqrt{25/3}\), so \(b_0=R-8/R>\sqrt3/15>.115\). This median bound also follows by evaluating the chi CDF at \(\sqrt{25/3}\). The mode perimeter is \(c\,4096\sqrt2\,e^{-4}/105\le c e^{1/96}\), \(c=1/\sqrt\pi\). The pressure derivative \(db/dR\le2\) beyond the mode, and the log density second derivative is at most \(-1\) there. Thus half-mass loss is at least \(b_0^2/8>1/600\) in log perimeter. Hence \(j_9(.5)\le c e^{.00875}<.56915\). The profile equation \(j_9''=-(1+8/R^2)/j_9\) gives \(j_9''<-1\) on the larger-side arc. Therefore
\[
 g(u)-j_9(1-u)\ge .00085+.115\delta-1.70\delta^2>0,
                 \qquad 0\le\delta\le.07,
\]
by concavity and its endpoint values.

The sibling BigInt replay uses rational Taylor integrals to enclose the one-dimensional Gaussian CDF and chi CDF, a logarithmic atanh expansion on the disk piece, and elementary rational bounds on \(\pi\). All eleven directed margins are strictly positive; no ambient-dimensional enumeration is involved.
