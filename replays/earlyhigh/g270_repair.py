from feedback import I,pos,records,P
import json
for name,A,m,nu,Bm,Bp,t,hc,xc,j,Lcap,chi in [
 ['G270a','.272','.84','.54',I('.14')*I('.31766'),I('.272')*I('.341'),'.978','.732','.20','1.42','.254','.145'],
 ['G270c','.304','.87','.57','.084','.104','.960','.595','.13','1.60','.254','.2294'],
 ['R322-general','.333','.86','.57',I('.266')*I('.3176'),I('.333')*I('.341'),'.960','.595','.155','1.60','.257','.235']]:
 A,m,nu,Bm,Bp,t,hc,xc,j,Lcap,chi=map(I,[A,m,nu,Bm,Bp,t,hc,xc,j,Lcap,chi]);l,p=I('.3176'),I('.341');r=I('2.78')/(4*I('4.89')*I('.30'));h=p*hc/(4*I('4.89')*I('.30'));z=(h+p*nu)**2/(4*r)
 braces=chi*m*m-A*m-(A-chi*m)**2/(4*chi)
 pos(name+'/covariance-X',xc+I('1.182')*braces);pos(name+'/covariance-Y',I('2.20')+I('1.25')*braces)
 J=(1-r)*Bp+I('3.89')*I('.30')*p*p+t*h+z
 al=(1-r)*Bm*m*m+I('.30')*l*l*I('4.89')*j+2*z-xc*p
 be=2*r*Bp*t+2*h+p*nu;ep=r*(2-Bp)-I('2.20')*p
 pos(name+'/K',2-r-I('1.526'));pos(name+'/L',Lcap-J);pos(name+'/square',al-be*be/(4*ep))
 print(name,'braces',float(braces),'J alpha beta epsilon residual',*[float(x) for x in [J,al,be,ep,al-be*be/(4*ep)]],flush=True)
(P/'logs/g270-repair.json').write_text(json.dumps(records,indent=2));assert all(r['pass'] for r in records)
