import sys
exec(open(sys.argv[1]).read().split('import sys')[0])
G186=json.load(open(sys.argv[2]))

rows169=[[105,40,1690,950,3880],[120,40,1610,770,3800],[125,45,1700,840,3320],[135,45,1660,740,3020],[147,50,1685,718,2880],[172,55,1660,526,1910]]
def ver():
 global rows181
 olds=rows181
 c=list(map(R,[0,'.7',1,'1.015','1.18','1.55','2.50']))
 ss=sorted(set(c)|set([R(i,100) for i in range(106,171,2)])|{R(i,1000) for i in (790,810,820,830,935,938,950,960,970,980,990,995,1005,1010,1020,1025,1040,1050)}|set(cuts)|{R(i,100) for i in (76,77,80,84,87,90,92,93,94,108,110,115,135,140,155)})
 ss=[t for t in ss if t>=R('.77')]
 old=[(l,u,j,h,charge(l,u,j,h)) for l,u in zip(ss,ss[1:]) for j in range(13) for h in range(2) if not (j<4 and l>=R('.93') and u<=R('1.10'))]
 rows181=olds+rows169
 weightcheck()
 charge.cache_clear()
 charge.__wrapped__.cache_clear()
 bad=[]
 for l,u,j,h,z in old:
  a=charge(l,u,j,h)
  if a>z and not (R('.94')<=l<u<=R('1.10') and j>=4):
   bad.append((float(l),float(u),j,h,*map(float,a),*map(float,z)))
 assert not bad
 print('fee changes: 0')
ver()

cert([1,2,3],range(4,13),lo=R('.94'),hi=R('1.10'))
