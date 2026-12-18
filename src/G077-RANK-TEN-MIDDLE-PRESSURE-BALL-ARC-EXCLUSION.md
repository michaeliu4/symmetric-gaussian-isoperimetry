# G077. Rank-ten middle-pressure exclusion on the entire prospective ball arc

This is Geometry's G76, distinct from the earlier repository file G076 for ranks 15–16. Its interval is `m ∈ [τ34, τ23]`, under the contact conditions of [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md). S76 and T90 mean [S083](S083-BALL-ARC-RANKS-11-14-AND-RANK-10-OUTER-STRIPS.md) and [T090](T090-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-TO-TAU23.md), respectively. The circumradius input R84 is [R086](R086-BALL-ARC-LONG-SUPPORT-RANKS-10-13.md); for the short supports S77 and S77a see [S084](S084-MODERATE-PRESSURE-BALL-ARC-SUPPORT.md) and [S088](S088-RANK-TEN-INTERMEDIATE-SHORT-SUPPORT.md). Stability independently replayed all six exact quartic rows (176 endpoint cells each) and both sets of short-support signs. See [replay](G077-rational-sign-replay.md).

## G76. Filling the pressure gap in rank ten on the χ₃ arc

**Scope.** In (74.1) there is no contact of effective rank \(n=10\) with \(.53\le b\le.56\). Combined with S76, this removes rank ten from the G74 transfer. No conclusion for ranks four to nine is asserted here. This is a mixed curvature calibration with a substantial auxiliary polynomial sign calculation, not an enumeration of candidate bodies.

**The additional geometric test.** Use S76 and T90, with the same notation and constants \(n=10,\ d=9,\ H=u-b,\ t=r^2,\ X=x-u\nu,\ G=t-u^2,\ L=r\rho_{10}(r),\ T=1-F_{10}(r)\). Thus
\[
 M(f)=[1-bu+(1-10/t)u^2]f-G f'/r=-L\operatorname{div}_\gamma(fX/L)
\]
for a radial function \(f\). Take \(Y,\eta,v\) as in S76, and add the multiplier \(\zeta(r)(r-u)^2\) to \(Y+(3-u)\eta\). Its significance is that the derivative in \(u\) vanishes along the radial poles and grows with the tilt, without a pole singularity. Indeed \(\nabla(r-u)\cdot X=G/r-A(X,X)\). Thus in addition to the S76 contributions the new divergence supplies
\[
 (r-u)^2 M(\zeta)+2\zeta(r-u)\big[A(X,X)-G/r\big].
\]
The coefficient of \(A(X,X)\) is still nonnegative. The same two lower supporting lines for \(q\) therefore work. More explicitly, put \(p=b-\lambda,\ Z=.5286162+p(T-.382365)\). We have \(0<p\le.606<b_3(a)\) throughout. For \(K=0,1/18,\ \ell=(1-2K)/8\), write
\[
\begin{aligned}
 C_K={}&L-Zu+M(Y)+(3-u)M(\eta)+K\eta HG\\
 &+(r-u)^2M(\zeta)+2\zeta(r-u)G(KH-1/r)\\
 &+L\left\{v(\ell uH^2-H)+u\left[(d-t+bu)v'/r+(G/t)(v''-v'/r)\right]
                 +w[G-d(1-bu/2)]\right\}.
\end{aligned}
\]
S76's radial projection, support equation, q lower bounds and S71 trace yield \(E[\min_K C_K/L]\le0\) if \(\eta,\zeta,v,w\ge0\). We contradict this with a positive lower bound for both quartics.

**Parameters.** Bound \(h\le u\le r\le11.8\) by R84 and S77 (S77a in row 3). Set \(D=(r+4)/4,\ s=(r-4)/D,\ J=(r+4)^{15}\). Put \(k=k_0+k_1s,\ Y=Y_0-k(b-b_0)\). The rows give \([b_0,b_1]\), \(h\), then simultaneous strict lower coefficient bounds for the four radial weights and for the angular quartics defined below.

    row   b₀      b₁      h       weights     quartics
     1   .530    .540    2.14      .000018     .000446
     2   .540    .545    2.10      .000018     .000146
     3   .545    .5475   2.075     .000018     .000094
     4   .5475   .550    2.05      .000018     .000122
     5   .550    .555    2.02      .000018     .000286
     6   .555    .560    1.98      .000018     .000397

Each integer in the next table is to be divided by \(10^{12}\). The four polynomials \(Y_0,\eta,v,\zeta\) are in ascending powers of \(s\).

    1 Y  174919683800 179925726900 -350076037700 44645506800 -531235099800 283680326700 1474032443500 -1118603085400 -906810190500 1034339243800 21893869000 -301515481000 86310246100 7335325100 -4100623900
      η  22245776300 38031208500 -99119824500 -129184446900 158870737200 71186864500 -20579389900 150676946800 -270695518200 -126901473000 315390650500 -57293883400 -93572538100 50251069700 -7396848600
      v  924559000 -5940902200 -22615146600 88634421400 352100197800 406578112900 432084233800 467989039600 341606497100 236570831000 96822550300
      ζ  5025113100 277690500 -4812763100 51521005300 -11485726300 -139420014300 79640914000 124824837100 -120206545800 -13241451700 52256459400 -21952629700 2971986000
      k₀,k₁,w,λ  117985364200 1267555700 1954184300 132076256200
    2 Y  164944972739 179091691642 -366645755310 122856056026 -509972129491 53673429140 1559128815041 -809637055391 -1125225038811 852388572809 209966393995 -286001909681 31642583041 21824389404 -4623335275
      η  21078413737 42141659180 -95522189246 -164235948123 175488827434 173591165557 -121740946407 25321363146 -76392115489 -91108078852 158005654527 -11073194134 -54087760317 23597763551 -2862681718
      v  1248360623 -4417596605 -31829195129 41801632770 289679779920 354161732456 380947623223 434747880994 340935237551 241303883013 95632559880
      ζ  4651428858 233501233 -4732559020 52430727140 -10043120126 -148074436356 80896263155 139132760788 -128883245661 -18359997264 58438286361 -23830602446 3141063534
      k₀,k₁,w,λ  161141733219 6218149793 2488142794 96836712964
    3 Y  150226669870 179306536756 -400664761656 242911684290 -416886749331 -324392956833 1556816969997 -321184097732 -1306300552807 581971000772 397604942411 -256687492139 -25292983290 38499838707 -6047924843
      η  18633433064 46696233848 -77185384596 -197402923207 150007217602 274552606869 -173224486977 -110944487848 90107745053 -36497713711 6231573463 23323481737 -11887477226 -1490815950 1114398821
      v  1854321352 -397311845 -38700881777 -22066460505 190865549994 261115817371 278464904496 337494846981 268597296698 192745582948 78627039318
      ζ  4296404489 227536922 -7499345938 50738898326 4141772589 -151666902697 60001949879 154185578439 -121835372271 -28990497522 61651452764 -23757467256 3024342247
      k₀,k₁,w,λ  107456872502 -54407134152 3242179074 40324794565
    4 Y  139421963984 184296652669 -451639332800 337275275163 -234838576350 -711180712783 1361685764651 303542813436 -1323015107295 137502476789 545343088386 -147820961020 -91693921052 44540618137 -4733362536
      η  16185561890 51057779011 -51407384465 -235515557571 68976723386 410623876443 -96235314162 -335597153236 137868961556 117559169615 -109047961771 11414452677 33725355904 -20824273074 3790635675
      v  2435965873 5943193059 -32639025993 -71112377462 87716700927 158813124973 170471976212 226255405460 185187860958 138081215726 58219582996
      ζ  3967868884 -190127973 -9979620418 51717365287 18592593020 -160774029964 37122022887 176037166282 -114350075567 -43712690424 66380647264 -23608995996 2830364179
      k₀,k₁,w,λ  95130095143 -48164727669 4026974860 -6494954106
    5 Y  129257874300 194154365600 -498812828000 405565964100 -44010632900 -1048768520200 1108724264000 892260370900 -1249600481000 -303389833400 625397238100 -21155837700 -136180066900 37031360200 -1223262800
      η  13514557700 53430040000 -19690730900 -253804593000 -42601418600 487291368000 50582750800 -479521328500 95221761400 220918128900 -152503774300 1801674900 52502410400 -28914203200 5006524100
      v  2894692800 12327559400 -19404890200 -97215211200 15797682600 90372760000 110909636800 196302464700 205219683600 154921015000 57375350600
      ζ  3719390200 -736902400 -13916117600 53168896700 39524065200 -173593329400 4066944800 207855919600 -104166167100 -65537829100 74522441600 -24088098000 2667966700
      k₀,k₁,w,λ  87003941100 -44049559900 4870682400 -51000000000
    6 Y  130480915000 196164608100 -511330540500 419650094600 14600038200 -1070819323300 968906619500 912331583900 -1120591758600 -306363217100 572195898500 -28950802800 -122580990000 38820229700 -2770659400
      η  13033397300 53196435400 -11290460600 -234431258800 -50435383700 422456241900 24730752600 -388486852300 140102750500 148341818400 -172055933200 33276159400 51243006200 -33368326600 5915378800
      v  2831562800 13045740600 -15990295600 -98236031200 6838100200 74251325300 98582242700 198106421400 220501984400 159431807700 53745206200
      ζ  3583382600 -325803400 -15099058600 46300517400 45936883100 -152584055500 -12023485400 183315929000 -80492578700 -59252027600 61008500700 -18882697100 2021960400
      k₀,k₁,w,λ  85516842600 -43296478000 5258920300 -46000000000

**Scalar verification recipe.** It suffices to check both pressure endpoints in each row after subtracting \(\delta u(k+L\ell v)\), \(\delta=(b_1-b_0)^2/4\). This is the chord correction for the nonnegative quadratic coefficient \(u(k+L\ell v)\) of \(b\) in \(C_K\); in particular the derivative of \(k\) enters only affinely in \(b\).

There is only one transcendental function in this even rank. Write \(g=e^{-r^2/2}/384\), so \(L=r^{10}g,\ T=384g\sum_{i=0}^4(t/2)^i/i!\). At each integer \(y=2,\dots,12\), intersect \([y-.5,y+.5]\) with \([h,11.8]\), then bisect that interval into equal halves. Use the two replacements
\[
 g_*= \sum_{i=0}^{31} a_i(r-y)^i\ \pm10^{-29},\quad
 a_0=\operatorname{round}_{38}\left(\frac1{384}\sum_{i=0}^{340}\frac{(-y^2/2)^i}{i!}\right),\quad
 i a_i=-y a_{i-1}-a_{i-2}\quad(i\ge1),
\]
with \(a_{-1}=0\) and rounding to the nearest multiple of \(10^{-38}\). Indeed the degree-31 Fourier Gaussian Taylor error is at most \(31!!\,2^{-32}/(384\cdot32!)\), and the seed error is bounded by \((10^{-38}+72^{341}/(384\cdot341!))e^{6+1/8}\) in the truncated series. Their sum is less than \(10^{-29}\). Both \(L\) and \(T\) use the **same** replacement; the expression is affine in \(g\). Let
\[
 P_K=C_K-\delta u(k+L\ell v)-10^{-6}
\]
with these substitutions. The pressure chord applies to the true \(g\) before replacing it.

For each half-interval \([l,q]\), write
\[
 B_i(f)=\sum_{j=0}^i [x^j]f(l+(q-l)x)\binom ij/\binom{64}j,\qquad 0\le i\le64 .
\]
The weight column bounds \(B_i(Jf)/B_i(J)\) from below for \(f=\eta,\zeta,v,k\). For the last column form the quartic
\[
 P_i(z)=B_i\big(tJ P_K(h+(r-h)z)\big)/B_i(tJ),\qquad 0\le z\le1
\]
where the argument shown replaces \(u\) alone. The degrees in \(r\) are at most 64. The last column bounds all coefficients \(B^{[4]}_j(P_i)\) in degree four on the 64 equal subintervals of \([0,1]\), over both signs, both pressure endpoints and both \(K\)'s. Here \(B^{[4]}\) is the displayed binomial formula with 64 replaced by 4 and the interval changed accordingly.

For transparent details of the arithmetic, \(J s^j=4^j(r-4)^j(r+4)^{15-j}\), \(J(s^j)'=8j4^j(r-4)^{j-1}(r+4)^{14-j}\); differentiate once more for \(v''\), subtracting \(15J(s^j)'/(r+4)\) from the derivative of the last expression. Equivalently the coefficient of a monomial \(r^m\) in the radial check is \([x^m](1+lx)^{64-i}(1+qx)^i/\binom{64}m\). Compute the quartic by interpolation at \(z=0,1,2,3,4\) or by direct multiplication. If \((1+\xi)^4P_i(\xi/(1+\xi))\) has ascending coefficients \(A,B,C,D_1,E_1\), its initial degree-four Bernstein list on the unit interval is \((A,B/4,C/6,D_1/4,E_1)\). Six halvings give the indicated last column. Specifically a list \((a,b,c,d,e)\) has left child
\[
 \left(a,\ (a+b)/2,\ (a+2b+c)/4,\ (a+3b+3c+d)/8,\ 
 (a+4b+6c+4d+e)/16\right),
\]
and the right child is obtained by reversing input and output. One may stop on an interval as soon as the stated bound holds. All bounds still hold if \(A,B,C,D_1,E_1\) are separately rounded **down** to multiples of \(10^{-15}\) before halving. Hence the radial Bernstein reconstruction gives \(P_K>0\). The two affine Gaussian replacements and pressure interpolation show \(C_K>10^{-6}\) throughout, a contradiction.
