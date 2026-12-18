"""Fixed-k low-lambda replacement in amended G313b, direct rational expansion."""
from independent_exact import q,bern,z,R,D
B=q('.0625');j=q('.31');a1=q('1.10')*q('1.044');C=a1+j/2
d=q('1.08');t=2*d+q('.39');p=q('.061')
V=q('.128')+q('.17')*D
omega=(q('.140')+q('1.2')*R+q('.17')*D)/2
T0=q('.0022')+q('1.82')*q('.25')*omega**2
wf=q('.51')+q('.10')*D
slope=C*(-2*B*wf-B*(q('.60')-q('.5')*D)-T0)
slope+=a1*(2*p+2*d*B*wf-t*t*B*V*V/2)+(2+j)**2*B/32-j*B/4
values=[v for pz in bern(slope,R,0,q('.072')) for v in bern(pz,z,0,q('.26'))]
assert min(values)>q('.066')
print('Exact derivative lower bound:',float(min(values)))
