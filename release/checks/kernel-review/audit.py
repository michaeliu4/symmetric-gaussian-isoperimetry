"""Independent arithmetic and root-set checks. No binary replay or certificate imports."""
from fractions import Fraction as F
from itertools import product, pairwise
from pathlib import Path
from collections import Counter
from hashlib import sha256
import json

if not __debug__:
    raise SystemExit("Assertions required")
affine = Path(__file__).resolve().parent.parent / "affine"
inputs = affine / "inputs"
jobs = json.loads((inputs / "jobs.json").read_text())
original = json.loads((inputs / "original.json").read_text())
assert len(jobs) == len(set(j["id"] for j in jobs)) == 1857
assert {j["program"] for j in jobs} == set(original)
for name, digest in original.items():
    src = affine.parents[2] / "src" / (name + ".cpp")
    if src.is_file():
        assert sha256(src.read_bytes()).hexdigest() == digest
    text = (inputs / (name + ".cpp")).read_text()
    assert text.count('#include "monitor.hpp"') == 1
    if name in ("T203", "T205"):
        assert text.count('check64(') in (3,5)
        continue
    for piece in ['#include "directed.hpp"', '#include "psd.hpp"', 'a.lo()>up(.21727)||a.hi()<down(.1431)',
                  'c.l[j]=b.u[j]=.5*(b.l[j]+b.u[j]); if(!(b.l[j]<b.u[j] && c.l[j]<c.u[j]))abort();',
                  'atof(argv[2+2*i])-1e-12', 'atof(argv[3+2*i])+1e-12',
                  'A(.25082999999,.25342000001,5)']:
        assert text.count(piece) == 1, (name, piece)

def cuts(segments):
    return list(pairwise(map(F, segments.split())))

def pairs(segments):
    return [tuple(map(F, seg.split())) for seg in segments.split(',')]

u = F(1,2**53)
assert (1-u)**64*(1+512*u)>1
assert (1+u)**4-1<8*u
N=2**32
assert (1+F(4,N))**(3*91) < F('1.000001')
assert (1+F(2,N))**91 < 2*(1-F(2,N))
assert (N*N+N-2)//(N-1)==N+2
assert 2**9*(1-F(2,N))>3

def pow_close(base, exponent, val, rel='1e-15'):
    x, q, y, delta = map(F, (base, exponent, val, rel))
    assert 0 < y*(1-delta)
    assert (y*(1-delta))**q.denominator < x**q.numerator < (y*(1+delta))**q.denominator

# Aperture, shift cutoffs and non-rational constants.
lo, hi = F('.1431'), F('.21727')
bmin, bmax = F('.25083'), F('.25342')
assert 47*lo**2+bmax*lo == F('.998712072') < 1
roof = lambda y:F('1.291')-F('.95')*(y-F('.84'))
for L,H,M,D in [('.87','.90','1.256','1.35'),('.90','.98614','1.207','1.80')]:
    for y in (F(L),F(H)):
        assert F(M)-F(D)*(y-F(L)) <= roof(y)
assert hi/bmax > F('.84') and 27*hi**2 > F('1.27451614') > roof(hi/bmax)
assert lo/bmax>F('.55') and 47*F('.1458')**2 < 1
assert F('.25082999999') + 4*u < bmin and F('.25342000001') - 4*u > bmax
for c in map(F, ('.69','.71','.73')):
    assert (1+8*u)*c*F('.2508299') < c*bmin
assert F('.25819888974')**2 < F(1,15) < F('.25819888975')**2
pow_close('15','-1/2','.2581988897471611')
for base,exp,val in [
    ('1.75','.18','1.1059789184343471'),('1.75','-.70','.6758858679716275'),
    ('1.015','1.82','1.0274677445588032'),('1.18','1.82','1.3515286403384088')]:
    pow_close(base,exp,val,'4e-16')
for exp,val in [('-.70','.6155722066725'),('.18','1.1328838852958')]:
    pow_close(2,exp,val,'5e-13')
for base,i in [('1.015',4412940360),('1.18',5804771309)]:
    assert F(i,2**32)**50 < F(base)**91 < F(i+1,2**32)**50
for n, r, eps in [(15,'.140001','3e-14'),(30,'.372','1e-13'),(32,'.340001','3e-14')]:
    r=F(r)
    for q in map(F,('-.7','.18','1.82')):
        coeff=1
        for j in range(1,n+2):
            coeff*=abs(q+1-j)/j
        # Subsequent factors have modulus <1 for each q.
        assert coeff*r**(n+1)/(1-r)<F(eps)
assert max(1-F('1.139999')/F('1.75'),F('2.400001')/F('1.75')-1) < F('.372')
assert F('.248034')-F('.002199')<F('.245836')<F('.250232')<F('.248034')+F('.002199')
assert F('.19')+2*F('.025')+32*u < F('.241')
assert F('.20')+2*F('.02')+32*u < F('.241')
assert F('.249')+2*F('.02')+32*u < F('.29')
assert F('.35')+F('.02')+32*u < F('.375')
print('Aperture, coefficient powers, remainders, cap and pressure margins passed.')

# Independent geometric restrictions used when building the seed products.
for xmax,T,R in [('.25820','.56','.12'),('.30','.62','.11'),('.38','.69','.105')]:
    x,t,r=map(F,(xmax,T,R))
    assert (1-t*t)**3>47*(x-t**3)**2
    assert 1-t*t>46*r*r
for xmax,hmin,hmax in [('.2582','.09','.265'),('.30','.097','.31'),('.38','.085','.39')]:
    x,h,H=map(F,(xmax,hmin,hmax))
    assert (1-45*h*h)**3>2*x*x
    assert H-F(4,27)*H**3>x
assert F('1.14106')**2 > F('1.302')
assert F('.14')/F('.2582')>F('.54')
assert F('.14')/F('.30')>F('.4666')
assert F('.14')/F('.38')>F('.3684')
assert F('.30')**3+F('.47')**3+F('.16')<F('.30')
assert F('.245')+F('.38')**3<F('.30')
for t,h in [('.30','.09'),('.50','.068')]:
    assert 1-F(t)**2-F('.73')**2 > 46*F(h)**2
assert F('1.14')**2<F('1.302')
assert F('.62')+F('.223')<1 and (1-F('1.14')**2/F('1.302'))<F('.002')
assert F('.25342')/F('1.14')<F('.223')
assert F('.25820')-F('.223')>F('.002')
assert F('.38')-F('.50')**3 < F('.635')**3
assert F(7,30)>F('.233')
assert F('.90')/bmax*F('.30')-F('.30')**2/2>1
assert F('.053')/F('.50') == F('.106') and F('.059')/(F('.30')+F('.20')*F('.94')**8)<F('.15')
assert F('.23')*F('.06')/F('.90') < F('.016')
assert F('.124') < F('.053')/(F('.30')+F('.20')*F('.94')**8) < F('.053')/F('.30') < F('.177')
assert F('.059')/F('.50') == F('.118')
xi=(F('.30')-F('.25820'))/F('.12180')
assert F('.93')+F('.03')*xi*(F('1.35')-F('.35')*xi)>F('.94')
# T203-206 fixed support caps, with the .72901 correction.
for z,cap in [('.925','.72901'),('.96','.691')]:
    m,a,z,cap=map(F,('1.302','.217',z,cap))
    assert m*cap>a*z and (m*cap-a*z)**2>(m-a*a)*(m-z*z)
    X=F('.510') if z==F('.925') else F('.452')
    rhs=X-F('.25')*F('1.125')/z
    assert rhs>0 and rhs**2>(1-z*z/m)**3
assert 1-F('.5')**2-F('.73')**2>45*F('.069')**2
assert (1-45*F('.075')**2)**3>2*F('.452')**2
assert 1-F('.712')**2>46*F('.103')**2
for z,H in [('.925','.29'),('.96','.28')]:
    assert F(H)*(F(z)/F('.25')-F(H)/4)>1
print('Root-domain bounds passed.')

short=cuts('0 .2 .33 .5 .6 .7 .72 .73 .76 .77 .8 .84 .87 .9 .94')
middle=cuts('.94 .966 1 1.015 1.06 1.11 1.14')
long=cuts('1.14 1.18 1.23 1.29 1.32 1.36 1.44 1.55 1.9 2.4')
right=cuts('1 1.015 1.06 1.11 1.14')
left=cuts('.94 1')[0]
seams=cuts('1.14 1.18 1.23 1.29 1.32 1.36 1.44 1.55 1.72 1.9 2.1 2.4')
low=pairs('.14 .25, .25 .25819888975, .25819888974 .25820')
trans=cuts('.2582 .30 .38')
kchart=cuts('.1458 .38')[0]
# t upper, R lower and upper, third coordinate lower and upper.
def angular(x):
    if x in low:
        return ('.56','.12','.56',*x)
    if x==trans[0]:
        return ('.62','.11','.62',*x)
    return ('.69','.105','.69',*x)

mixed=('.50','.34','.73','.069','.29')
pure=('.712','.103','.712','.075','.28')
middle1=('.69','.105','.69','.085','.39')
middle2=('.62','.11','.62','.097','.31')
midpure=('.69','.105','.69','.085','.30')
required=[]
def emit(program, label, g, limits, e, s):
    t,r0,r1,x0,x1=limits
    tslot=('.18',t) if g else (0,'.18')
    box=tuple(map(F,(*tslot,r0,r1,x0,x1,*e,*s)))
    required.append((program,label+g,box))
def emit_both(program,label,limits,e,s):
    for g in range(2):
        emit(program,label,g,limits,e,s)

for j,s in enumerate(middle):
    E=pairs('0 .15, .106 13/60, 13/60 .39, -.016 0, -.212 0') if j<2 else pairs('0 .15, 0 13/60, 13/60 .39, -.212 0')
    for i,x in enumerate(low):
        p,base=('R197',0) if i==0 else ('R196',(i-1)*1000)
        for k,e in enumerate(E):
            emit_both(p,base+100*j+10*k,angular(x),e,s)
for j,s in enumerate(long):
    for i,x in enumerate(low):
        for k,e in enumerate(cuts('-.212 0 13/60 .33 .39')):
            emit_both('R198',i*1000+j*100+k*10,angular(x),e,s)
    for i,x in enumerate(trans):
        for k,e in enumerate(pairs('-.212 0, 0 13/60, 13/60 .36, .33 .56, .53 .592')[:4+i]):
            emit_both('R199',i*1000+j*100+k*10,angular(x),e,s)
for j,s in enumerate(short):
    for i,x in enumerate(low):
        for k,e in enumerate(pairs('0 .1088, .1088 .177, .124 13/60, 13/60 .39, -23/1500 0, -.212 -23/1500')):
            emit_both('R200',10000*i+100*j+10*k,angular(x),e,s)
    for k,e in enumerate(pairs('0 .0426, .0068 .1136, .1088 .177, .124 13/60, 13/60 .592, -23/1500 0, -.212 -23/1500')):
        code=100*j+10*k
        emit_both('R201',code,angular(trans[0]),e,s)
        if j<12:
            for g in range(2):
                other=10000+code
                special=other+g==11100
                emit('R202' if special else 'R201',other,g,angular(kchart if special else trans[1]),e,s)
        else:
            if j==12:
                emit_both('R202',10000+code,angular(kchart),e,('.87','.892'))
            for zone in range(2,5):
                emit_both('R202',10000*zone+code,angular(kchart),e,('.892','.90') if j==12 else s)
    for k,e in zip((0,1,4,5),pairs('0 .0071, .0071 .035, -23/1500 0, -.182 -23/1500')):
        emit_both('T206',100*j+10*k,mixed if k<2 else pure,e,s)
# T192 splits the upper hinge once more, T194 covers the high t arm.
for g,limits in [(0,('.18','.47','.73','.09','.16')),(1,('.30','.47','.73','.09','.16'))]:
    emit('T192',0,g,limits,(0,'.06'),left)
required.append(('T192',1,tuple(map(F,'.30 .50 .38 .73 .068 .16 0 .06 .94 1'.split()))))
emit_both('T193',0,('.5','.233','.73','.16','.30'),(0,'.06'),left)
required.append(('T194',1,tuple(map(F,'.50 .69 .105 .635 .085 .30 0 .06 .94 1'.split()))))
for k,e in enumerate(pairs('.04 .15,.106 13/60,13/60 .592')):
    emit_both('T195',10*k,middle1,e,left)
for k,e in enumerate(pairs('-.016 0,-.21 0')):
    emit_both('T198',10*k,midpure,e,left)
for k,e in enumerate(pairs('0 .15,.105 13/60,13/60 .592,-.016 0,-.21 0')):
    emit_both('T200',400+10*k,middle2,e,left)
for j,s in enumerate(right):
    emit_both('T197',10*j,midpure,('-.21',0),s)
    emit_both('T200',100*j+30,middle2,('-.21',0),s)
    for k,e in enumerate(pairs('.08 .118,.08 13/60,13/60 .592')):
        code=100*j+10*k
        emit_both('T200',code,middle2,e,s)
        for g in range(2):
            emit('T199b' if code+g==101 else 'T199',code,g,middle1,e,s)
for j,s in enumerate(right+[left]):
    emit_both('T204',100*j+30,pure,('-.016' if j==4 else '-.182',0),s)
    if j==4:
        emit_both('T204',440,pure,('-.182',0),s)
    emit_both('T204',100*j,mixed,(0,'.035'),s)
    if j in (2,3):
        emit_both('T204',100*j+10,mixed,(0,'.035'),s)
    if j<2:
        assert F('.118')*(F('1.14')-s[1])/F('.14')>F('.035')
for j,s in enumerate(seams,5):
    emit_both('B201-seam' if j<=8 else 'B203-seam',100*j,mixed,(0,'.035'),s)
# Reconstruct every active wedge, using the exact radial maximum instead
# of the four rounded-up decimal caps in the generator.
meet=1+F('.14')*F('.014')/F('.045')
for (i,(x,y)),(j,(s,t)),arm,skew in product(enumerate(trans),enumerate(right),range(1,7),range(2)):
    v=max(s,min(t,meet))
    cap=min(F('.031')*(v-1),F('.014')*(F('1.14')-v))
    a,b=F(0),F('.08')
    if arm==1:b=min(b,cap/F('.16'))
    if arm==2:y=min(y,F('.2582')+cap/F('.18'))
    if arm==3:x=max(x,F('.38')-cap/F('.017'))
    if arm==4:a=max(a,F('.08')-cap/F('.025'))
    if arm==5:t=min(t,meet)
    if arm==6:s=max(s,meet)
    if skew:a=max(a,F('.118')*(F('1.14')-t)/F('.14'))
    else:b=min(b,F('.118')*(F('1.14')-s)/F('.14'))
    if a>b or x>y or s>t:continue
    code=10000*i+1000*arm+100*j+10*skew
    emit_both('T201c',code,(*angular(trans[i])[:3],x,y),(a,b),(s,t))
print('Reconstructed roots:', sorted(Counter(p for p,_,_ in required).items()))
available={j['id']:j for j in jobs}
for name in ['T203','T205']:
    key,= [k for k,j in available.items() if j['program']==name]
    assert available.pop(key)['args']==['0','0']
assert available.pop('LARGE16:T201c-pilot')['args']==available['T201c:65']['args']
roots={}
for key,j in available.items():
    a=j['args']
    assert len(a) in (11,12,17)
    assert a[0].isdigit() and int(a[0])<50000
    if len(a)>=12: assert a[11].isdigit() and 0<int(a[11])<=15000000
    if len(a)>12:assert all(0<F(x)<100 for x in a[12:])
    assert all(abs(F(x))<=3 for x in a[1:11])
    # Discard 2e-15 of the C++ padding. This covers
    # argument conversion, padding-literal conversion and final rounding.
    assert 12*u < F("2e-15")
    box=tuple(F(x)+F('9.98e-13')*(1 if i%2 else -1) for i,x in enumerate(a[1:11]))
    program=j['program']
    if program in {'R196','R197','T197','T199','T199b','T200','T201c','T204'}:
        assert F('.859999') < box[8] <= box[9] < F('1.140001')
    elif program in {'R198','R199'}:
        assert F('1.139999') < box[8] <= box[9] < F('2.400001')
    elif program in {'B201-seam','B203-seam'}:
        base=1 if program=='B201-seam' else 2
        assert F('.659999') < box[8]/base <= box[9]/base < F('1.340001')
    roots.setdefault((program,int(a[0])),[]).append(box)
for name,code,box in required:
    options=roots.get((name,code),[])
    candidates=[s for s in options if all(s[k]<=box[k]<=box[k+1]<=s[k+1] for k in (0,2,4,6,8))]
    assert len(candidates)==1,(name,code,box,options)
    options.remove(candidates[0])
assert len(required)==1854 and not any(roots.values())
print('All 1,854 affine root boxes contain the required exact domains. One duplicate pilot and two Q32 jobs accounted for.')

# Forest parity and the exact Q32 inverse boundary.
assert (N*N+2)//3<2**63 and N*N//2==2**63
for prog,ns in [('T203',5),('T205',13)]:
    saved=affine.parents[2]/'replays'/'midhigh'/'large16'/(prog+'.out')
    if not saved.is_file():
        continue
    rows=[tuple(map(int,line.split())) for line in saved.read_text().splitlines() if line.strip()]
    assert [(s,t) for s,t,*_ in rows]==list(product(range(ns),(0,1,2,3,5,6)))
    roots=0
    for s,t,v,k,h in rows:
        r=7*(1+int(prog=='T205' and t<4))
        assert v>=r and (v-r)%2==0 and 0<=k<=(v+r)//2 and 0<=h<=60
        roots+=r
    print(prog,'historical forest parity checked:',len(rows),'rows and',roots,'roots')
for p in ('directed.hpp','monitor.hpp','psd.hpp','prepare.py','method.tex','inputs/jobs.json'):
    print(sha256((affine / p).read_bytes()).hexdigest(),p)
print('Current generated inputs, ordered by C++ filename',
      sha256(b''.join(p.read_bytes() for p in sorted(inputs.glob('*.cpp')))).hexdigest())
