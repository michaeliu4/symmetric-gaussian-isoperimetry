"""Independent exact interface checks for the five low knots.

Run from anywhere with Python 3.10+ (without -O). Pass the bundle root as
the sole argument if this file is moved away from release/checks/low.
Uses only standard library. Changes no files. See README.md for scope.
"""
import ast, csv, sys
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
base = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]
src, rep = base/'src', base/'replays'
def qs(s): return tuple(map(Q,s.split()))
def data(file):
    """First literal table of witnesses, using original token order."""
    for stmt in ast.parse(file.read_text()).body:
        if isinstance(stmt, ast.Assign) and getattr(stmt.targets[0],'id',None) in ('rows','R','data') and isinstance(stmt.value,ast.List):
            return ast.literal_eval(stmt.value)
        if isinstance(stmt,ast.For):
            v=stmt.iter
            if isinstance(v,ast.Call) and getattr(v.func,'id',None)=='enumerate': v=v.args[0]
            if isinstance(v,ast.List) and isinstance(v.elts[0],ast.Constant) and isinstance(v.elts[0].value,str):
                return ast.literal_eval(v)
    raise ValueError(file)
def brsqrt(x):
    den=10**36
    y=isqrt((x*den**2).__floor__())
    return Q(y,den),Q(y+1,den)

# Independent chi computation. Machin's formula brackets pi between
# alternating partial sums. Use only positive sums for the two functions.
def angle(n):
    return sum(Q((-1)**i,2*i+1)*(Q(16,5**(2*i+1))-Q(4,239**(2*i+1))) for i in range(n))
C1=(brsqrt(2/angle(29))[0],brsqrt(2/angle(28))[1])
def chi(j,r):
    """Rational enclosures of density, CDF. A geometric series bounds
    each remainder because future successive ratios only decrease."""
    c=prod(range(j-2,0,-2))
    lo,hi=C1 if j%2 else (1,1)
    def pos(shift):
        v=total=Q(1)
        for i in range(1,65):
            v*=r*r/(2*i+shift)
            total+=v
        ratio=r*r/(130+shift)
        assert 0<ratio<1
        return total,total+v*ratio/(1-ratio)
    e0,e1=pos(0)
    s0,s1=pos(j)
    f=lo*r**(j-1)/c/e1
    g=hi*r**(j-1)/c/e0
    return f,g,f*s0*r/j,g*s1*r/j

# Every bracket is verified at both ends. For the density, use the
# decreasing branch above the mode, independently of R216's implementation.
gates={}
for k,low,high,*bounds in data(src/'R216.py')[:5]:
    l,h,x,X,u,U=map(Q,bounds)
    for row,side in ((low,0),(high,1)):
        mass,r,s,y,z=qs(row)
        A,B,C,D=chi(k,r),chi(k,s),chi(k+1,y),chi(k+1,z)
        assert r*r>k-1 and y*y>k and r<s and y<z
        assert max(A[3],C[3])<mass<min(B[2],D[2])
        if side==0:
            assert B[0]>C[1] and y-k/y>l and 1/r<X and 1/(r*r-k+1)<U
            assert r-(k-1)/r>qs('.34097613 .32284333 .30730903 .29380950 .28193793')[k-9]
        else:
            assert D[0]>A[1] and s-(k-1)/s<h and 1/z>x and 1/(z*z-k)>u
    if k in (9,10):
        bmax,xmin,cut,improved=qs('.334926 .3152452 .336 .3181009' if k==9 else '.317666 .3007431 .3188 .3037788')
        assert z-k/z<bmax<cut and 1/z>xmin
        assert xmin+(3-h)*(cut-bmax)>improved
    gates[k]=l,h,x,X
assert set(gates)==set(range(9,14))
print('PASS 20 chi quantile enclosures, 10 density comparisons, R216 and R323 gates')

# d=n-1. The labels below describe the terminal comparisons and were
# independently assigned by their hypotheses, before reading CSV rows.
last={9:34,10:38,11:42,12:46,13:48}
def module(k,n):
    t=n-k
    if k<=10:
        if n>=24: return 223
        if t>=13: return 225
        if n==10: return 'R143-shifted'
        return [247,247,247,246,243,241,236,234,233,231,230,228][t-1]
    if k==13: return 217 if n>=26 else 240 if n>=18 else 239 if n==17 else 238
    return 218 if n>=26 else 220 if n==25 else 244 if t>=5 else 245 if t==4 else 242
ledger={}
for r in csv.DictReader((base/'contact-ledger.csv').open()):
    k,n=int(r['k']),int(r['effective_n'])
    if 9<=k<=13:
        assert (k,n) not in ledger and int(r['tangent_d'])==n-1
        ledger[k,n]=(r['selected'],int(r['trace_term_restored']))
assert set(ledger)=={(k,n) for k in last for n in range(k+1,49)}
types=[{'R143-shifted'},{223,225,228,230,231,233,234,236,241,243,217,218,220},{247,242,238},{246,244,239,240},{245}]
counts=[0]*5
restored=0
for k,n in ledger:
    assert min(48,(4/gates[k][0]**2).__floor__()-1)==last[k]
    if n>last[k]:
        assert (n+1)*gates[k][0]**2>4 and ledger[k,n]==('cap',0)
        continue
    b=module(k,n)
    entry,=[i for i,s in enumerate(types) if b in s]
    counts[entry]+=1
    trace=int(b in {241,243,246,239,240,244,245})
    selected='R143-shifted' if (k,n)==(9,10) else 'B'+str(b)
    assert ledger[k,n]==(selected,trace), (k,n,b)
    restored+=trace
    assert (base/'reports/direct-ten.md' if (k,n)==(9,10) else src/f'B{b}.md').is_file()
assert counts==[1,108,14,28,2] and restored==34 and len(ledger)==185
print('PASS 185 = 32 removed + 153 assigned, counts',counts,'trace correction relevant to',restored)

# Every final exterior price gives a contradiction if D>0. For a split
# pressure use the tighter D itself or the upper endpoint on the lower part.
def margins(k,rows):
    _,b,x,_=gates[k]
    out=[]
    for row in rows:
        a,d,slope=qs(row)
        out.append(x-a-d*slope)
    return out
slacks=[]
for k,rows in {
    9:['.22521 .238 .296','.23633 .252 .286','.24247 .257 .274','.246 .234 .275','.2515 .225 .278','.2622 .190 .2693','.268 .169 .2746'],
    10:['.22521 .238 .272','.23183 .256 .255','.23683 .253 .247','.240 .230 .244','.2452 .222 .247','.2541 .180 .2386','.260 .166 .2431'],
    11:['.22017 .230 .226','.219 .235 .238'],
    12:['.22308 .259 .206','.219 .235 .223'],
    13:['.21569 .223 .228','.2116 .223 .231','.18732 .210 .241']
}.items(): slacks.extend(margins(k,rows))
for k,rows in {
    9:['17 .258 .2600 .2704','14 .275 .2652 .2755','13 .282 .2500 .2588','12 .289 .2494 .2581'],
    10:['18 .2509 .2331 .2459','15 .266 .2353 .2428','14 .273 .2121 .2182','13 .279 .2146 .2208']
}.items():
    cut,high_floor=qs('.336 .3181009' if k==9 else '.3188 .3037788')
    _,b,x,_=gates[k]
    for row in rows:
        dim,a,s,t=qs(row)
        slacks.extend([x-a-s*(dim*a*a+cut*a-1),high_floor-a-t*(dim*a*a+b*a-1)])
    if k==10:
        # R323 IV applies only above .248. III covers the piece below it.
        a=Q('.248')
        slacks.append(x-a-Q('.2459')*(18*a*a+b*a-1))
assert len(slacks)==38 and min(slacks)>0
print('PASS 38 final displacement comparisons, minimum slack exceeds',int(min(slacks)*10**9),'x 10^-9')

# In d>=d_min, a cannot exceed alpha(D), root of d_min a^2+l a=1+D.
# For the decreasing signed support compare at the right endpoint and
# use the derivative there for a lower bound at all smaller D.
for k,params in {
   11:'.1239 .251 .426 .1115 .159 .410 .160 .251 18 .08682',
   12:'.1195 .223 .394 .1086 .148 .382 .150 .2457 18 .08428',
   13:'.11489 .19710 .390 .104 .139 .385 .145 .2389 19 0'
}.items():
    l,b,x,_=gates[k]
    e,f,cap,D0,Dm,r,D1,a1,dim,exception=qs(params)
    d=k+4
    def root_test(D,n):
        a=x-(e+cap*f)*D
        assert a>0 and n*a*a+l*a>1+D
    root_test(D0,d)
    if exception: root_test(exception,d-1)
    rad=brsqrt(l*l+4*d*(1+Dm))[1]
    assert x-(rad-l)/(2*d)-e*Dm>0 and (1/rad+e)/f>r*D0/(Dm-D0)
    assert x-(e+cap*f)*D1>a1 and dim*a1*a1+l*a1>1+D1
l,b,x,_=gates[13]
assert 16*Q('.251')**2+b*Q('.251')<Q('1.079')
assert 16*Q('.2519')**2+b*Q('.2519')<Q('1.087')
for D,r in [qs('.079 .398'),qs('.087 .26')]:
    a=x-(Q('.11485')+Q('.20689')*r)*D
    assert 16*a*a+l*a>1+D
print('PASS signed support lines, active-dimension cutoffs and exceptional excess seams')

# Check the V238 residual against the actual corrected certificate tables,
# not an array copied from the audit. Read variable names from the unpack.
# The unnormalized amount removed is 2*kappa*zeta*j. We independently
# majorize its ratio to 2*sigma/b by evaluating the factors of
# (c/2 + err/(4omega*A*a*b) - A*a*b*tau^2) * t*q/C0 *
# j*(j+a*b)/(j*(j+a*b)+2*a*a). All denominators are positive.
tables={
    'S99u':('earlylow/S99u.py',4), 'S99w':('earlylow/S99w-decimal.py',6),
    'G286':('earlylow/G286-decimal.py',2),'G287':('earlylow/G287-decimal.py',2),
    'R236':('earlylow/R236-decimal.py',6),
    'R229':('mid13/R229-portable.py',3),'R230':('mid13/R230-portable.py',2),
    'R232':('midlow/R232-portable.py',6),'R233':('midlow/R233-portable.py',4),
}
slacks=[[],[]]
for tag,(script,n) in tables.items():
    file=rep/script
    rows=data(file)
    assert len(rows)==n
    keys=next([a.id for a in node.targets[0].elts] for node in ast.walk(ast.parse(file.read_text()))
        if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Tuple)
        and {'a0','a1','A','be','z','j','c'}<={getattr(a,'id','') for a in node.targets[0].elts})
    for i,row in enumerate(rows):
        middle=tag in ('R229','R230','R232','R233')
        if isinstance(row,str): v=dict(zip(keys,qs(row),strict=True))
        else: v=dict(zip(keys,map(lambda a:Q(str(a)),row[1:]),strict=True)); v['tie']=row[0]
        k=int(v.get('tie',9+i if tag[0]=='G' else 13))
        l,h=gates[k][:2]
        if tag.startswith('S'):
            l,h=qs('.3349 .341' if k==9 else '.31766 .3229')
        a,b,A,c,z,j,beta=[v[o] for o in ['a0','a1','A','c','z','j','be']]
        t=v.get('t',1); q=v.get('q',v.get('q0')); tau=v.get('tau',0)
        C0=2*(z+beta) if tag=='S99u' else 2*(z*(1+t)+t*beta+v['al'])+v['al']**2
        assert 0<a<b and min(l,A,c,t,q,z+beta,j)>0 and C0>=2*t*(z+beta)
        if tag=='S99u':
            K=Q('1.5' if c==1 else '1.991')
            trace=0
        else:
            four,C=qs({'S99w':'19.6 2.66','R236':'21.6 2.84' if i in (0,3) else '19.6 2.66',
                'G286':'23.48 3.26','G287':'27.28 3.78','R229':'19.92 0','R230':'23.92 3.26',
                'R232':'23.76 3.26','R233':'19.72 2.5682'}[tag])
            if tag=='R229': C=v['Cang']
            if tag=='R233': C+=Q('.27')*v['nu']
            if tag=='G287':
                assert 2*v['psi']>Q('1.703')*h*v['psi']**2 and v['F']>0 and v['o']>0
            K=1+c-C/(four*A)-v.get('o',0)
            err=Q('.00004') if tag=='R229' or (tag=='R236' and i in (0,3)) else 0
            trace=err/(four*A*a*l)
        assert c/2>A*b*h*tau*tau and b*h<1
        loss=(c/2+trace-A*a*l*tau*tau)*t*q/C0*j*(j+b*h)/(j*(j+b*h)+2*a*a)
        coarse=(c+2*trace)*q/(4*(z+beta))
        assert 0<loss<coarse
        assert K-coarse>Q('1.802' if middle else '.462'),(tag,i)
        slacks[middle].append(K-loss)
assert list(map(len,slacks))==[20,15]
print('PASS V238 reserves on 20 + 15 program rows. Direct reserves exceed',
      *(int(min(arr)*10**6) for arr in slacks),'x 10^-6')

# Taper and support geometry. Check the literal B cuts and rectangle
# envelopes against p^2 <= 1+D_*+L by a finite grid of exact breakpoints.
# Additional boxes at k=9,10 are V248 and T239a/T239, which bisect B
# internally, with T239 starting at L=.58. The tail uses a separate sign.
def boxes(script,m,M):
    file=rep/script
    cuts=next(ast.literal_eval(n.value) for n in ast.parse(file.read_text()).body if isinstance(n,ast.Assign) and getattr(n.targets[0],'id',None)=='cuts')
    c=[Q(str(v)) for v in cuts]
    assert c[0]<=m and c[-1]>=M and all(a<b for a,b in zip(c,c[1:]))
    return [tuple(Q(str(x)) for x in row[:4]) for row in data(file)]
def cover(params,scripts,additional):
    m,M,D,pmin,H=qs(params)
    regions=[qs(line) for line in additional]
    for script in scripts: regions.extend(boxes(script,m,M))
    xx=sorted({x for row in regions for x in row[:2]}|{pmin**2-1-D,H})
    yy=sorted({y for row in regions for y in row[2:]}|{pmin,Q('2')})
    assert all(0<a<b for _,_,a,b in regions) and 1+D+H<4
    for x,X in zip(xx,xx[1:]):
        for y,Y in zip(yy,yy[1:]):
            if pmin**2-1-D<=x<H and y>=pmin and y*y<1+D+X:
                assert any(i<=x and X<=j and u<=y and Y<=v for i,j,u,v in regions), (params,x,X,y,Y)
common=['-.28 .25 .92 1.348','.25 .45 1.015 1.15']
cover('1.022 1.191 .228 .347 1.60',['earlylow/S99ya-warm.py','earlylow/V247-warm.py'],
    ['-.16 .25 .95 1.37','.25 1.60 .90 1.18','.25 1.60 1.18 1.35','.58 1.60 1.35 1.685'])
cover('1.018 1.16 .195 .35 1.50',['midlow/V245-exact.py'],common)
cover('1.09 1.15 .125 .35 1.50',['midlow/V245a-exact.py'],common)
cover('1.017 1.106 .169 .362 1.30',['mid13/V243-exact-flint-cached.py'],
    ['-.28 .35 .83 1.348','.35 .50 1.015 1.15'])
for debit,weight,cost in [qs('.06619 .305 .021'),qs('.065 .245 .016'),qs('.065 .202 .01313')]:
    assert debit*weight<=cost
print('PASS all four moving-field domain joins, including the .58 start and .362 floor')

# G270a and G270c are missing labels, so check the three actual uses
# directly against the angular square of G267.
for row in ['.272 .84 .54 .732 .20 1.42 .145 .254',
            '.304 .87 .57 .595 .13 1.60 .2294 .254',
            '.333 .86 .57 .595 .155 1.60 .235 .257']:
    A,m,nu,hc,xc,j,chi,expected=qs(row)
    large=A==Q('.304')
    t=Q('.978') if A==Q('.272') else Q('.960')
    p,l,C,omega,a0=qs('.341 .3176 2.78 4.89 .30')
    bmin,bmax=(qs('.084 .104') if large else
                ((Q('.14')*Q('.31766') if A==Q('.272') else Q('.266')*l),A*p))
    r=C/(4*omega*a0); h=p*hc/(4*omega*a0); z=(h+p*nu)**2/(4*r)
    neg=chi*m*m-A*m-(A-chi*m)**2/(4*chi)
    assert xc+Q('1.182')*neg>0 and Q('2.20')+Q('1.25')*neg>0
    J=(1-r)*bmax+(omega-1)*a0*p*p+t*h+z
    H=(1-r)*bmin*m*m+a0*l*l*omega*j+2*z-xc*p
    B=2*r*bmax*t+2*h+p*nu
    E=r*(2-bmax)-Q('2.20')*p
    assert E>0 and 4*H*E>B*B and 2-r>Q('1.526') and J<expected
print('PASS the three restricted G267 substitutions')

# Count and reject truncated or failed archived adaptive records. This
# inventory is deliberately separate from the new exact calculations.
for name,expected,colnumbers in [
    ('earlylow/T239-flint.py.log',(4,1193),(0,2,3,4)),
    ('earlylow/T239a-flint.py.log',(5,6185),(0,2,3,4)),
    ('earlylow/S99ya-warm.py.log',(38,20809),(2,4,5)),
    ('earlylow/V247-warm.py.log',(50,26088),(3,5,6)),
    ('earlylow/V248.py.log',(18,7105),(3,5)),
    ('mid13/V243-exact-flint-cached.log',(35,13358),(2,4,5)),
    ('midlow/V245-exact.replay.log',(80,62477),(2,4,5)),
    ('midlow/V245a-exact.replay.log',(24,9614),(2,4,5))]:
    result=[qs(l) for l in (rep/name).read_text().splitlines()]
    assert (len(result),sum(row[colnumbers[0]] for row in result))==expected
    assert all(row[i]>0 for row in result for i in colnumbers)
for name,expected in [('earlylow/S99y.py.log',(939,25)),('mid13/S99t.py.log',(274,1)),
                      ('midlow/S99v.replay.log',(545,25)),('midlow/T238.replay.log',(156,0))]:
    rec=(rep/name).read_text().splitlines()
    assert (sum(int(l) for l in rec if l.isdigit()),sum('/' in l for l in rec))==expected
    assert all(Q(l.split()[0])>0 for l in rec if '/' in l)
print('PASS inventory of completed moving-field records (counts, not a leaf replay)')

# Direct endpoint arithmetic for the complementary p>=1 tails.
# For k=13 and k=11,12 use D_x/L^2 <= (L+c-1)/L^2.
# The upper comparison for M^2*(L+c)/L^2 decreases since
# 2L*M' <= 4/27 times the derivative coefficient, less than M.
for trow in [
    # H, c, M0, M1, slope, D/L², bound on M²(L+c)/L², g1, g2, g3, g4, debit, loss, available
    '1.20 1.169 2.918 1.98 .277 1.158 5.35 .68 1.095 .286 2.544 .014 3.303 4.184',
    '1.50 1.195 2.38 1.55 .29 .754 3.18 .64 1.212 .356 2.668 .018 2.50 3.292'
]:
    H,c,M0,M1,u,cap,mcap,g1,g2,g3,g4,debit,loss,credit=qs(trow)
    M=M0-M1/(1+u*H)**2
    assert 4*M1*Q(4,27)<M and M*M*(H+c)<mcap*H*H
    assert (H+c-1)<cap*H*H
    assert 1-1/(1+u*H)**3 < Q('.61')*H
    # Upper bound p/r<=sqrt(4/(4-c)). Handles the sign of 1-(p/r)^3.
    assert (4/(4-c))**3 < (1+Q('.61')*H)**2
    assert g1*cap+debit+g2*Q('.61')*brsqrt(cap)[1]+g3*cap*Q('.61')+(Q('.30')+mcap+g4**2/4)/Q('4.6') < loss < credit
# Early-knot low-ratio sign: the negative branch of I uses the smaller
# growth coefficient .2555. For L>=1.6, (L+1.235)/(1+.2555L)^2 decreases.
H,c,u=qs('1.60 1.235 .2555')
assert 1-2*u*c<=u*H and ((H+c)/(1+u*H)**2)**3<(1+Q('.45')*H)**2
assert 1-1/(1+Q('.29775')*H)**3<Q('.45')*H
M=Q('2.625')-Q('1.92')/(1+Q('.29775')*H)**2
assert 2*Q('3.84')*Q(4,27)<M<Q('1.745')
assert (H+c-1)/H**2<Q('.717') and (H+c-1)/H<Q('1.147')
assert Q('.64')*Q('.717')+Q('.021')+Q('1.477')*Q('.45')*Q('.847')+Q('.171')/Q('.310')*Q('.45')*Q('1.147')+(Q('1.419')*Q('.717')/Q('1.4')**6+Q('1.745')**2*(H+c)/H**2+Q('1.37')**2/H**2)/Q('4.6')<Q('2.26')
assert Q('.870')**2*Q('2.176')*Q('2.19')**2/(4*Q('6.95'))<Q('.287')
assert Q('2.26')+Q('.287')<Q('2.887')-Q('.247')
print('PASS endpoint arithmetic for the three high-support tails')
