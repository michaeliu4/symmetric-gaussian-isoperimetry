from fractions import Fraction as Q
rows=[
('0.10',15,54,'7.664','7.599',False),
('0.35',10,17,'14.742','14.892',True),
('0.30',17,24,'12.879','14.942',True),
('0.25',24,33,'12.468','14.884',True),
('0.20',33,46,'11.949','14.757',True),
('0.18',46,54,'13.282','14.870',True),
('0.188',51,51,'15','15',True),
('0.186',52,52,'15','15',True),
('0.184',53,53,'15','15',True)]
for sigma,d0,d1,l,r,hardy in rows:
    sigma=Q(sigma)
    for d,bound in ((d0,Q(l)),(d1,Q(r))):
        C=Q('.38')**2+4*(1+sigma)
        k=d+C/2
        assert k>16*(1-sigma)
        F=sigma*k/(1-sigma)+(1-sigma)*C*(d+C/4)/(4*(k-16*(1-sigma)))
        assert F<bound
        if hardy: assert (bound-F)**2>64*(1+sigma)/d*(1+2*(1+sigma)/(d-4))
    print(sigma,d0,d1,'strict endpoint bounds',l,r)
