"""Direct rational brackets for the numerical illustration in dimension three."""
from fractions import Fraction as F
from math import factorial
def atan(d,n):
    return sum(F((-1)**i,(2*i+1)*d**(2*i+1)) for i in range(n))
def check():
    pi0,pi1=16*atan(5,20)-4*atan(239,21),16*atan(5,21)-4*atan(239,20)
    lo=F('0.7978845608028653558')
    hi=lo+F(1,10**19)
    assert lo*lo*pi1<2<hi*hi*pi0
    assert F('.564185')**2*pi1<1<F('.564195')**2*pi0
    def approx(k,x,cdf,up):
        return (1 if k==2 else hi if up else lo)*x**(k-1+int(cdf))*sum((-x*x/2)**j/(factorial(j)*(k+2*j if cdf else 1)) for j in range(36+int(up)))
    def bracket(k,m):
        x,y=F(0),F(3)
        assert approx(k,x,True,True)<m<approx(k,y,True,False)
        for _ in range(30):
            z=(x+y)/2
            if approx(k,z,True,True)<m:x=z
            else:
                assert approx(k,z,True,False)>m
                y=z
        assert x*x>k-1
        return approx(k,y,False,False),approx(k,x,False,True)
    for k,cut in [(1,F('.7063')),(2,F('.6462'))]:
        for sign in [1,-1]:
            m=cut+sign*F(1,20000)
            a,b=bracket(k,m)
            c,d=bracket(k+1,m)
            assert (b<c if sign==1 else d<a)
        print("tau",k,"rounds to",float(cut))
    for k,m,j in [(1,'.67','.49647'),(2,'.67','.49139'),(3,'.67','.49255'),(3,'.50','.57834')]:
        a,b=bracket(k,F(m))
        assert F(j)-F(1,200000)<a<b<F(j)+F(1,200000)
        print("j",k,m,"rounds to",j)
if __name__=='__main__':
    check()
