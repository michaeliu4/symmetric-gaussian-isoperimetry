## R63 (Rank). A projective normal balancing lemma and pressure improvement

Continue R59's hypotheses. For any smooth odd ambient-valued map \(Y:\Sigma\to\mathbb R^m\), \(m\ge2\), whose image spans, choose \(B\in SL(m)\) minimizing \(E|BY|\). Such a minimum exists because \(\inf_{|e|=1} E|e\cdot Y|>0\) gives coercivity in operator norm, and we may take the positive symmetric polar factor. Put \(s=|BY|,\ Z=BY\otimes BY/s\), with \(Z=0\) at zero. First variation by \(\exp(\epsilon D)B\) for symmetric traceless \(D\) gives
\(EZ=(Es)I/m\). The even functions are Lipschitz, and
\[
 |Z|^2=s^2,\quad \operatorname{tr} Z=s,\qquad
 |\nabla Z|^2=2|\nabla(BY)|^2-|\nabla s|^2
\]
almost everywhere (the identity at a positive-measure zero level is the vanishing of derivatives there). Apply ordinary stability to \(Z-sI/m\) and put \(k=(m-1)/(m+1)\). This yields
\[
 E|\nabla s|^2\le(1+k)E|\nabla(BY)|^2-kE(1+q)s^2. \tag{63.1}
\]
For \(Y=\nu,\ m=n\), \(D(B\nu)=-qB\nu\), so \(E|\nabla s|^2\le E(q-k)s^2\).
Consequently at a pressure contact where \(Q_a(f)\ge0\) for all even \(f\),
\[
 a\ge \frac{2n}{n+1}\frac{E s^2}{(Es)^2}. \tag{63.2}
\]
The multiplicative gain is strict unless \(M=I/n\): if \(s\) is constant, the Gauss image covering the whole sphere forces \(B=I\), then balancing forces isotropy. Under ordinary stability \(M=I/n\) alone need not be identified with \(T=U I/n\) by this argument, so (63.2) is not itself a roundness statement.

More generally for any \(B\), not necessarily balanced, and \(Y=\nu\), the identity for \(Q_a(Z)+Q_a(s)\) gives
\[
 2E s^2\le a\big[\|EZ\|_F^2+(Es)^2\big].
\]
In particular \(E \nu_e^2\le a(E|\nu_e|)^2\) for every unit vector \(e\) by a rank-one map. Such pressure tests are **not** being imposed on arbitrary volume-stable cores.


The centered support and balanced polar vector identities were separately checked. The quantitative curvature consequence still assumes the pressure contact stability when (Q_a) is used.
