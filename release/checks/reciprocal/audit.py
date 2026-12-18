"""Independent reciprocal-tail run with a rational hgap and integer power checks."""
from fractions import Fraction as F
from pathlib import Path
import os, tempfile, subprocess
D=Path(__file__).resolve().parent
root=D.parents[2]
N=2**32
c=F('1.28')-F('.35')*F('2.65')*(1-F('.125')*F('2.65'))
q,r=divmod(c*N,1)
assert c==F(42223,64000) and 0<r<1
print('exact coefficient',c,'narrow enclosure',q,q+1,flush=True)
def change(a,b):
    global s
    assert s.count(a)==1,(name,a)
    s=s.replace(a,b)
if not __debug__:raise ValueError('Run without -O')
with tempfile.TemporaryDirectory() as u:
    p=Path(u)
    for name in ('T208','T209','T210'):
        s=(root/'src'/(name+'.cpp')).read_text()
        change('hgap=.89*h-(1.28-.35*2.65*(1-.125*2.65))',f'hgap=.89*h-R({q}LL,{q+1}LL)')
        change('auto w=N*k;',r'assert(abs(v*100000000-k)<0.00001 && abs(k)<2000000000LL); auto w=N*k;')
        change('return {I(min(min(f,g),min(h,k))>>J),I((max(max(f,g),max(h,k))+N-1)>>J)};',r'''LQ l=min(min(f,g),min(h,k))>>J,u=(max(max(f,g),max(h,k))+N-1)>>J;
 assert(l>=numeric_limits<I>::min() && u<=numeric_limits<I>::max()); return {I(l),I(u)};''')
        change('return {I((LQ(N)*N)/x.b),I((LQ(N)*N+x.a-1)/x.a)};',r'''assert(x.b>0); auto lo=LQ(N)*N/x.b,hi=(LQ(N)*N+x.a-1)/x.a; assert(hi<=numeric_limits<I>::max());return {I(lo),I(hi)};''')
        change('static unordered_map<I,R> cache;',r'assert((k==7&&n==10)||(k==91&&n==50));assert(x>0);static unordered_map<I,R> cache;')
        change('return cache[key]=R(max(I(0),y-d),y+d);',r'''cerr<<x<<" "<<k<<" "<<n<<" "<<max(I(0),y-d)<<" "<<y+d<<endl;return cache[key]=R(max(I(0),y-d),y+d);''')
        (p/'check.cpp').write_text(s)
        cmd=[os.environ.get('CXX','c++'),'-O2','-std=c++20','-fno-fast-math','-ffp-contract=off','-fsanitize=undefined,float-cast-overflow','-fno-sanitize-recover=all','-I'+str(D/'include'),'check.cpp','-o','check']
        subprocess.run(cmd,cwd=u,check=True)
        z=subprocess.run(['./check','0','5'],cwd=u,capture_output=True,text=True)
        assert z.returncode==0,z.stderr[-660:]
        powers=set()
        for line in z.stderr.splitlines():
            x,k,n,lo,hi=map(int,line.split())
            assert 0<=lo<hi and lo**n*N**k<=x**k*N**n<=hi**n*N**k
            powers.add((x,k,n,lo,hi))
        rows=[tuple(map(int,line.split()[:5])) for line in z.stdout.splitlines()]
        assert [row[:2] for row in rows]==[(i,j) for i in range(6) for j in range(5,8 if name=='T209' else 7)]
        assert len(powers)>0
        for row in rows: print(name,*row)
        print(name,'PASS,',len(powers),'power enclosures,',len(rows),'rows,',sum(r[2] for r in rows),'visits',flush=True)
