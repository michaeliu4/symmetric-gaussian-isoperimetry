"""Independent exact-radical checks of final angular/moment clock tables."""
from feedback import I,pos,records,P
import json,re
# Avoid executing angular_exterior when importing its formula.
src=(P/'angular_exterior.py').read_text();ns={};exec(src[src.index('def angular('):src.index('# S99l strengthened')],{'I':I},ns);angular=ns['angular']
configs={
 'R316':{9:(20,'1.47','.0925','.620','.00033','.560'),10:(21,'1.47','.0855','.620','.00012','.560')},
 'R318':{9:(19,'1.50','.096','.604','.00049','.560'),10:(20,'1.47','.088','.604','.00029','.560')},
 'R320':{9:(18,'1.485','.098','.595','.001','.561'),10:(19,'1.430','.089','.595','.00017','.561')},
 'R322':{9:(17,'1.485','.101','.585','.001','.561'),10:(18,'1.430','.092','.585','.00045','.561')},
 'R324':{9:(16,'1.485','.104','.580','.00252','.564'),10:(17,'1.430','.094','.580','.00045','.561')},
 'R326':{9:(15,'1.485','.108','.565','.00252','.564'),10:(16,'1.430','.097','.565','.00118','.564')}}
for name,conf in configs.items():
 path=P/'original'/f'{name}.md'
 if not path.exists():path=P.parent.parent/'src'/f'{name}.md'
 txt=path.read_text();chunks=re.findall(r'\\begin\{array\}.*?\\end\{array\}',txt,re.S)
 chunk=next(x for x in reversed(chunks) if 'resid.' in x)
 k=9
 for idx,line in enumerate(chunk.splitlines()):
  if '&' not in line:continue
  ls=[x.strip() for x in line.split('\\\\')[0].strip().split('&')]
  if not all(re.fullmatch(r'[\d.]+|-|',v) for v in ls):continue
  if ls[0]:k=int(ls[0])
  c,m,nu,ga,resid,j0,Tb,cb,mb,vb=ls[1:]; m,nu,ga,resid,j0,Tb,cb,mb,vb=map(I,[m,nu,ga,resid,j0,Tb,cb,mb,vb])
  d,mc,B,hc,Delta,Dco=conf[k]; mc,B,hc,Delta,Dco=map(I,[mc,B,hc,Delta,Dco]);l,p,Y=map(I,['.3349','.341','.9763'] if k==9 else ['.3176','.3229','.9785'])
  t=I('.962' if name=='R326' else '.967')
  Dcoef,Lcoef,rem=angular(l,p,'2.74','4.90',hc,'.281',t,B,m,nu,ga,Delta)
  label=f'{name}/{k}/{idx}';pos(label+'/Dcoef',Dco-Dcoef);pos(label+'/Lcoef',j0-Lcoef);pos(label+'/square',rem)
  A=(mc/d).sqrt();r=((1+4*d/(p*p)).sqrt()-1)/(2*d)
  if c=='-':K=I('3.39')
  else:c=I(c);K=(1+c)*(p+I('.756'))/(p+I('.756')+I('.244')*l*c)
  L=K*(Y-r);X=p*p*(r+L);T=Dco*(mc-1+p*A)+j0*K*(Y-A/p)
  pos(label+'/upper-endpoint',T-j0*K*(Y-r))
  g=(1-X)/(2+X) if c=='-' else 1/(2+X/(1-p*c))
  cout=A+(T/g).sqrt();msq=1-X-p*p/2*(L.sqrt()+(T/(1-p*A)).sqrt())**2;mm=msq.sqrt();vv=(A+p*T/(1-p*A))/mm
  for key,cap,actual in [('T',Tb,T),('c',cb,cout),('virtual',vb,vv)]:pos(label+'/'+key,cap-actual)
  pos(label+'/mean',mm-mb)
  print(label,'T,c,m,nu',*[float(x) for x in [T,cout,mm,vv]],flush=True)
(P/'logs/moment-clocks.json').write_text(json.dumps(records,indent=2));print('TOTAL',len(records),'FAILURES',sum(not r['pass'] for r in records))
assert all(r['pass'] for r in records)
