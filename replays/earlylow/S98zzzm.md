# S98zzzm. A joint pressure–support centering inequality

Use S98zzzl §1 notation and the ordinary even stability calculation from S98zzzc §3. This is a **centering lemma**, not an exclusion. We use it for the T133 contact at 16/17 and effective n=28 or 29, conditional on the necessary V210 aperture (including its (287.1) bounds).

## 1. Pointwise compensation

Suppose
\[
 1.168\le B\le1.311,\qquad D_*\le.315,\quad p\ge.2513,\quad
 p^2\le1+D_*+L,\qquad r=1+BL/4.
\]
Then
\[
 \frac{p-1}{2pr^2}(p-r)^2+
 2(p/r-1)(1.5+.5/r)(r-1)^2
 \le .104(p-1)^2+.608(r-1)^2 .                                   \tag{M.1}
\]
The point is to keep the two products as a single quadratic. We have \(r>.589\) and \(p^2/r^2\le1.39\). For \(L\ge0\) the latter follows from \(1/[1.168(1-1.168\cdot1.315/4)]<1.39\); for negative L, \((1.315+L)/(1+1.311L/4)^2\) increases up to 0. Thus the first multiplier is at most \(1.39(2/27)<.104\).

If \(p\le r\), either both terms are nonpositive, or \(1<p\le r\) and \((p-r)^2\le(r-1)^2\). The case \(r=1\) is direct. For \(p>r>1\), set \(w=(p-1)/(r-1)>1\). We need only check
\[
 2(p/r-1)(1.5+.5/r)-.104(2w-1)\le.608 .
\]
For \(w\ge1.6\) use \(p/r<1.18\), and for \(r\ge1.44\) use \(p/r<1.167\) by the decreasing bound \(\sqrt{1.315+4(r-1)/1.168}/r\). In the remaining range use \(4(p/r-1)\le4(w-1)(.44/1.44)\) and check the resulting affine expression at 1.6.

If \(r< p\le1\), use \(p/r\le1/(1-.315\cdot1.311/4)<1.116\) by the two bounds \(p\le1\) and \(p\le\sqrt{1.315+4(r-1)/1.311}\); then the first term is nonpositive and \(2(.116)(1.5+.5/.589)<.608\).

Finally let \(q=1-r>0,\ t=p-1>0\). Then \(2t+3q\le.315\). On each ray out of the origin both multipliers on the left of (M.1) increase, so take \(t=.1575x,\ q=.105(1-x),\ 0\le x\le1\). After multiplying by \(2pr^2\), positivity reduces to the degree-five polynomial
\[
 2pr^2(.104t^2+.608q^2)-t(t+q)^2-2p q^2(t+q)(3r+1).
\]
Its degree-five Bernstein coefficients on \([0,.5]\) and \([.5,1]\) have respective minima
\(714095994213/5120000000000000,\ 352028273373/2560000000000000\), both positive. This proves (M.1).

## 2. Retain the moment through centering

Let \(\alpha=.85,\ 0<\beta\le.215,\ u_2=E\ell^2/S\). As in S98zzzl §1, \(v<.36B^2,\ 1.93<u_2<2.017,\ \xi\ge0\). Put \(Z=F-B\ell/4,\ \epsilon Z=p-r\). In the exact two-mean identity of S98zzzc §3 expand \(1/r+1/(2r^2)\) about 1. Then
\[
 \frac{c_1+c_2}2=
 \frac1{2S} E\left[\frac{p-1}{2pr^2}Z^2+
 \frac{B^2}{8}(p/r-1)(1.5+.5/r)\ell^2\right]
 +\frac{1.5}{16}B^2u_2-.375B\xi.
\]
By (M.1), this is at most \(B^2J_0(u_2)-.375B\xi\) with
\[
 J_0(u)=.052(.36)+(.019+1.5/16)u .
\]
Also \(c_2\ge-B^2u_2/32\). After the single radial credit the normalized charge is bounded by
\[
 .85\max\{(B^2u_2/32)^2,\ (\ B^2J_0(u_2)-.375 B\xi\ )_+^2/.75\}
 +\beta[1.047 B\xi-\xi^2]
 \le \tfrac43(.85)B^4J_0(u_2)^2 .
\]
For the constant alternative, divide by \(B^4\) and bound by
\(.85(2.017/32)^2+.215(1.047)^2/(4(1.168)^2)<.047\).
For the other use convexity in \(\beta\) and check 0 and .215. At .215 the linear coefficient in \(\xi\) is negative, but the quadratic coefficient can be positive. On the interval where the positive part is active, the maximum is at an endpoint (or at zero if concave). At the nonzero endpoint and beyond use the constant alternative. No second radial credit is available.

As in S98zzzl, \(J_0(u)^2/u\) increases on this range. We have \(D_* B^4<.29960(1.181)^4\) and \(<.31459(1.195)^4\) at n=28 and 29 respectively: after each breakpoint use the decreasing \((d+B)(.25342)^2 B^2-B^4\). Therefore the total charge, relative to \(EL^2\), is bounded by
\[
 \frac83(.85)\frac{J_0(2.017)^2}{2.017}
 \begin{cases}
 .29960(1.181)^4&n=28,\\
 .31459(1.195)^4&n=29
 \end{cases}
 <\begin{cases}.040&n=28,\\ .044&n=29.\end{cases}
\]
No claim is made here about the remaining scalar or operator signs.
