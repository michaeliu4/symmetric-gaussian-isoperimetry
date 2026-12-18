from fast import F,P,comb,Bv,fastgrid
# Compare the implementation with monomial expansion at every index.
D=96
for l,h in [(F(0),F(1)),(F(1,12),F(1,5)),(F(11,5),F(12,5)),(F(99,10),F(10))]:
 for a,b in [(l,(l+h)/2),((l+h)/2,h)]:
  grid=fastgrid(a,b)
  q=grid[0]
  A,B=int(q*a),int(q*b)
  for j in range(D+1):
   actual=Bv((grid,),P([0]*j+[1]))
   # q^D (1+t)^(D-j) ((A+B t)/q)^j
   for i,v in enumerate(actual):
    assert v==q**(D-j)*sum(comb(j,t)*comb(D-j,i-t)*A**(j-t)*B**t for t in range(max(0,i+j-D),min(i,j)+1))
print(8*(D+1)**2,'Bernstein transformations matched')
