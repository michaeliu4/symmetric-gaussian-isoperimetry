from fractions import Fraction as F
def q(x):return F(str(x))
def rootbox(x,n):
    den=10**24;lo,hi=0,2*den
    while F(hi,den)**n<x:hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if F(m,den)**n<x:lo=m
        else:hi=m
    return F(lo,den),F(hi,den)
def power(x,a,b):
    if a<0:
        lo,hi=power(x,-a,b);return 1/hi,1/lo
    return rootbox(x**a,b)
def pos(name,x):assert x>0,(name,x);print(name,float(x),x)
for center,a,b in [('.6155722066725',-7,10),('1.1328838852958',9,50)]:
    l,h=power(F(2),a,b);c=q(center);r=q('1e-12')
    pos('power lower '+center,l-(c-r));pos('power upper '+center,c+r-h)
pos('all-distinct signed reserve',q('.2079')-q('.077761')/q('1.14')**2-q('.006')-q('.099')*q('1.225')-q('.04675')/3)
pos('extra hinge payment',q('2.4')*q('.925')-q('1.225')*q('1.056'))
# Uniform binomial remainder bound: all relevant |binom(q,j)| <= 2 for j>=3,
# because the subsequent ratio |q-j|/(j+1) < 1 for q=-.7,.18,1.82.
for exponent in [q('-.70'),q('.18'),q('1.82')]:
    coefficient=exponent*(exponent-1)*(exponent-2)/6
    assert abs(coefficient)<2
    pos('32-term remainder allowance '+str(exponent),q('3e-14')-2*q('.341')**33/(1-q('.341')))
def PL(s):
    # Direct outward evaluation of original T175 delayed radial formula.
    a0,a1=power(s,-91,50);h0,h1=power(s,-17,5)
    I=q('1.06')*q('.623')**2/q('1.58')
    z=F(0);zz=F(0)
    for delay,coef in [(q('1.015'),q('.2765')),(q('1.18'),q('.0976'))]:
        if s>=delay:
            u,v=power(delay,91,50)
            z+=coef*(1-a1*v)/q('1.82');zz+=coef*(1-a0*u)/q('1.82')
    return (q('.2079')*a0+I*(a0-h1)+q('.0549')*(1-a1)/q('1.82')+z,
            q('.2079')*a1+I*(a1-h0)+q('.0549')*(1-a0)/q('1.82')+zz)
for s in [q('1.14'),q('1.18')]:
    lo,hi=PL(s);pos('PL floor '+str(s),lo-q('.2079'));pos('PL pre-join ceiling '+str(s),q('.274')-hi)
    print('PL interval',s,float(lo),float(hi))
# ODE barriers on the post-1.18 arm; the height term decreases in radius.
_,hup=power(q('1.18'),-17,5)
pos('PL .367 upper barrier',q('1.82')*q('.367')-(q('.65')**2+q('.0065')+q('1.06')*q('.623')**2*hup))
pos('PL .2079 lower barrier',q('.65')**2+q('.0065')-q('1.82')*q('.2079'))
pos('PH over PL before 1.18',q('.55')-q('.274')-q('.20')/q('1.14'))
pos('PH over PL after 1.18',q('.55')-q('.367')-q('.20')/q('1.18'))
# The high radial height has its minimum at 1.18 on the joined interval.
pos('PH floor',q('.67')**2+q('.1225')*(1-q('.125')*q('1.18'))-q('.55'))
pos('PH derivative through 2.4',(q('.735')**2-q('.67')**2)*q('1.18')/q('2.4')**2-q('.1225')*q('.125'))
# Pure-support t=.72 cap, checked by squaring a positive difference.
pos('pure .72 support cap',(q('.96')-q('.25')*q('.72'))**2-(q('1.302')-q('.25')**2)*(1-q('.72')**2))
pos('pure .72 angular threshold',(1-q('.72')**2)**3-46*(q('.38')-q('.72')**3)**2)
pos('mixed .97 support cap',(q('.65')-q('.25'))**2-q('1.302')*(1-q('.97')**2))
pos('B201 high .94 slot cap',(q('.65')-q('.25')*q('.94'))**2-(q('1.302')-q('.25')**2)*(1-q('.94')**2))
for z,slot,xcap in [(q('.925'),q('.72901'),q('.510')),(q('.96'),q('.691'),q('.452'))]:
    _,rr=power((q('1.302')-q('.217')**2)*(q('1.302')-z*z),1,2)
    pos('T204 support slot '+str(z),slot-(q('.217')*z+rr)/q('1.302'))
    _,vv=power(1-z*z/q('1.302'),3,2)
    pos('T204 angular cap '+str(z),xcap-q('.25')*q('1.125')/z-vv)
g=lambda t:q('.33')*q('.73')**2*(t-q('.18'))**3/q('.55')**3
pos('pure hinge .099',q('.099')-q('.691')*g(q('.691'))-q('.00146'))
pos('global 2.10 denominator',1-q('.25342')*q('2.10')-q('.4678'))
pos('unsigned to signed budget',q('.035')-q('.006')-q('.04675')*q('.62'))
