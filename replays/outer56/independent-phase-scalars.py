from fractions import Fraction as F
for k,r0,r1,p0,p1 in [(5,'2.24519','2.26645','.53797552','.54352304'),(6,'2.45662286658','2.47198','.54352303','.54716683')]:
    r0,r1,p0,p1=map(F,(r0,r1,p0,p1))
    low=(1+(k-1)/r1**2)/p1;high=(1+(k-1)/r0**2)/p0
    assert 3<low<high<F('3.4')
    assert k-1<r0*r0<r1*r1<k+1
    print(f'chi{k}: 3 < {float(low)} <= bprime <= {float(high)} < 3.4; strict stability window verified')
for k,r in [(6,F('2.47197185377463640493643421284834430838698477372')),(7,F('2.6632324746840749427116409423039301655560370342176264'))]:
    assert k-1<r*r<(r+F('1e-47'))**2<k+1
    print(f'next knot sphere rank {k}: strict stability window verified with enlarged 1e-47 radius bracket')
