from fractions import Fraction as F
E1=((0,2),(0,5),(1,4),(1,5),(1,6),(2,6),(3,4),(3,6))
E2=((0,2),(0,6),(1,3),(1,4),(1,6),(2,5),(3,5),(4,6))
def ok(E,x):
 v={0}
 for _ in range(7):
  for i,s in enumerate(E):
   if x>>i&1 and v.intersection(s):v.update(s)
 return 1 in v
def rows(E):
 S={x for x in range(256) if ok(E,x)}
 return [(x.bit_count(),sum((x^(1<<i)) not in S for i in range(8))) for x in sorted(S)]
a,b=rows(E1),rows(E2)
def slope(data,u,r=1):
 t=[(u**k*(1-u)**(8-k),k,d) for k,d in data]
 q=sum(z for z,k,d in t)
 h=sum(z*d for z,k,d in t)/q
 g=sum(z*d*((k-d)*r*(1-u)/u+(8-k)*u/(1-u)-k-(8-k)*r) for z,k,d in t)/q+h*h
 return q,h,g
if __name__=='__main__':
 for A in [a,b]:
  print([(k,len(s),sum(s),sum(x*x for x in s)) for k in range(2,9) for s in [[d for i,d in A if i==k]]]);print(slope(A,F(1,2)))
 for j in range(5,100):
  u=j/100;v=slope(a,u);w=slope(b,u)
  if j%10==0 or v[2]*w[2]<0:print(u,v,w)
 for r in [F(i,10) for i in range(1,21)]:
  for u in [F(i,20) for i in range(4,20)]:
   v=slope(a,u);w=slope(b,u)
   if v[2]*w[2]<0:print('FOUND',u,r,v,w)

