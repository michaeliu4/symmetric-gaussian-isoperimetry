from feedback import I,pos,records,P
import ast,json
mod=ast.parse((P/'angular_exterior.py').read_text());rows=ast.literal_eval(next(n.value for n in mod.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets)))
for row in rows:
 name,k,*v=row;d0,F,G,el,hs,Bm,Bp,t,hchi,Delta,ga,m,nu,D,Lrat,a,slope=map(I,v)
 p=I('.341' if k==9 else '.3229');Q=1-Bp
 Td={ 'R314':['.735','.735'],'R315':['.745','.720'],'R317':['.710','.691'],'R319':['.7119','.685125'],'R321':['.7165','.69025'],'R323':['.711','.690'],'R325':['.714','.685'],'R327':['.720','.690']}[name.split('-')[0]][k-9]
 T=I(Td)*D;L=Lrat*D;J=I('4.77' if name=='R314' else '4.60')
 mean2=Q-p*p*(L+(L.sqrt()+(T/Q).sqrt())**2/2)
 pos(name+f'/{k}/mean',mean2-m*m)
 debit=I(0) if name=='R314' else 2*Bm
 num=a+p*(T-debit*L+p*(J*L*T).sqrt())/Q
 pos(name+f'/{k}/center',nu-num/mean2.sqrt())
 pos(name+f'/{k}/L-monotonicity',p*(J*T/L).sqrt()/2-debit)
 print(name,k,'m',float(mean2.sqrt()),'nu',float(num/mean2.sqrt()),flush=True)
# The actual-center switch is made only after the first witness of S99s.
for k,D,aa,j in [(9,'.246','.277','.318'),(10,'.236','.268','.277')]:
 p=I('.341' if k==9 else '.3229');D,aa,j=map(I,[D,aa,j]);Q=I('.905');L=I('.48')*D;T=(I('.564')+I('.48')*j)*D
 mm=Q-p*p*(L+(L.sqrt()+(T/Q).sqrt())**2/2)
 nn=(aa+p*(T-I('.15')*L+p*(I('4.60')*L*T).sqrt())/Q)/I('.92')
 pos(f'S99s/{k}/phase-II-mean',mm-I('.92')**2);pos(f'S99s/{k}/phase-II-center',I('.42')-nn)
 print('S99s phase II',k,float(mm.sqrt()),float(nn),flush=True)
(P/'logs/actual-centers.json').write_text(json.dumps(records,indent=2));print('TOTAL',len(records),'FAIL',sum(not v['pass'] for v in records));assert all(v['pass'] for v in records)
