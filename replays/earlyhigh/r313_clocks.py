from feedback import I,pos,records,P,mi,ma
import json,re
src=(P/'angular_exterior.py').read_text();ns={};exec(src[src.index('def angular('):src.index('# S99l strengthened')],{'I':I},ns);angular=ns['angular']
txt=(P/'original/R313.md').read_text();chunks=re.findall(r'\\begin\{array\}.*?\\end\{array\}',txt,re.S);chunk=next(x for x in chunks if 'resid.' in x);k=9
for idx,line in enumerate(chunk.splitlines()):
 ls=[v.strip() for v in line.split('\\\\')[0].strip().split('&')]
 if len(ls)!=11 or not all(re.fullmatch(r'[\d.]+|-|',v) for v in ls):continue
 if ls[0]:k=int(ls[0])
 c,m,nu,ga,res,j,Tcap,ccap,mcap,vcap=ls[1:];m,nu,ga,res,j,Tcap,ccap=map(I,[m,nu,ga,res,j,Tcap,ccap])
 l,p,Y,M,A,B,Delta,xplus=map(I,['.3349','.341','.9763','1.46','.264','.0901','.00029','.3329'] if k==9 else ['.3176','.3229','.9785','1.47','.259','.0837','.00012','.3159'])
 Dc,Lc,rem=angular(l,p,'2.78','4.896','.732','.285','.978',B,m,nu,ga,Delta,j='1.368')
 label=f'R313/{k}/{idx}';pos(label+'/Dcoef',I('.570')-Dc);pos(label+'/Lcoef',j-Lc);pos(label+'/square',rem)
 if c=='-':K=1+I('.756')/l;X=(p+I('.756'))*xplus-I('.756')*I('.142');g=(1-X)/(2+X)
 else:c=I(c);K=(1+c)*(p+I('.756'))/(p+I('.756')+I('.244')*l*c);X=p*p*(I('.142')/p+K*(Y-I('.142')/p));g=1/(2+X/(1-p*c))
 ys=mi(I('.77'),(1+K*Y)/(2+K));Tp=I('.570')*(M-1+B)+j*K*(Y-I('.77'))
 def fun(y,w):return I('.570')*(2*y-1+w*w*y*(1-2*y+K*(Y-y)))+j*K*(Y-y)
 def deriv(y,w):return I('.570')*(2+w*w*(1+K*Y-2*(2+K)*y))-j*K
 vals=[Tp]
 for lo,hi,w in [(I('.142')/p,ys,p),(ys,I('.77'),l)]:vals.extend([fun(lo,w),fun(lo,w)+(hi-lo)*deriv(lo,w)/2,fun(hi,w)])
 T=ma(*vals);co=A+(T/g).sqrt();L=mi(T/(1-p*co),(1+co)*(p+I('.756'))*(Y-I('.142')/p)/(p+I('.756')+I('.244')*l*co))
 mm=(1-B-p*p*(L+(L.sqrt()+(T/(1-B)).sqrt())**2/2)).sqrt();vv=(A+p*T/(1-B))/mm
 pos(label+'/T',Tcap-T);pos(label+'/c',ccap-co)
 if mcap!='-':pos(label+'/mean',mm-I(mcap))
 if vcap!='-':pos(label+'/virtual',I(vcap)-vv)
 print(label,'T,c,m,v',*[float(v) for v in [T,co,mm,vv]],flush=True)
for k in [9,10]:
 l,p,Y,c,K,B,T,goal,Xgoal=map(I,['.3349','.341','.9763','1.31','2.105','.0901','.463','.834','.15931'] if k==9 else ['.3176','.3229','.9785','1.34','2.14','.0837','.450','.851','.14464'])
 j=I('.340' if k==9 else '.300');y=I('.62');L=K*(Y-y);X=p*p*(y+L)
 clock=(1+c)*(p+I('.756'))/(p+I('.756')+I('.244')*l*c);pos(f'R313/{k}/clock',K-clock)
 low=I('.570')/(1-p*c-j)*(2*y-1+p*p*y*(1-2*y+K*(Y-y)));pos(f'R313/{k}/low-cut',L-low)
 # The derivative is decreasing in y; testing y=.62 proves increasing on [0,.62].
 pos(f'R313/{k}/low-derivative',2+p*p*(1+K*Y-2*(2+K)*y))
 mm=(1-X-p*p/2*(L.sqrt()+(T/(1-B)).sqrt())**2).sqrt();pos(f'R313/{k}/mean-refined',mm-goal);pos(f'R313/{k}/X',Xgoal-X)
(P/'logs/r313-clocks.json').write_text(json.dumps(records,indent=2));print('TOTAL',len(records),'FAIL',sum(not v['pass'] for v in records));assert all(v['pass'] for v in records)
