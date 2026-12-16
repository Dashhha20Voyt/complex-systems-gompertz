import itertools as I,math,sys
def search(n,m):
 allE=list(I.combinations(range(n),2));seen={}
 lp=2**m;ones=(1<<lp)-1
 bits=[sum(1<<j for j in range(lp) if j>>i&1) for i in range(m)]
 levels=[sum(1<<j for j in range(lp) if j.bit_count()==k) for k in range(m+1)]
 for E in I.combinations(allE,m):
  deg=[sum(i in e for e in E) for i in range(n)]
  if any(k<2 for k in deg[2:]) or min(deg)<2 or deg[0]>deg[1] or deg[2:]!=sorted(deg[2:]):continue
  # Bit j = connected under configuration of up edges encoded by j
  v=[ones]+[0]*(n-1)
  for _ in range(n-1):
   for mask,(i,k) in zip(bits,E):
    v[i]|=v[k]&mask;v[k]|=v[i]&mask
  F=v[1]
  if not F:continue
  imp=sorted((((F>>(1<<i))^F)&(ones^bits[i])).bit_count() for i in range(m))
  if not min(imp):continue
  # directed adjacency pairs at distance one in connected set by up-count are fixed.
  # compare squared degree of the induced configuration graph
  count=[sum((F>>(j^(1<<i)))&1 for i in range(m)) for j in range(lp) if (F>>j)&1]
  Z=sum(x*x for x in count)
  key=(tuple(deg),tuple((F&l).bit_count() for l in levels))
  if key in seen and seen[key][2]!=Z:
   print(n,m,key,seen[key],(E,imp,Z),flush=True);return True
  seen[key]=(E,imp,Z)
 print(n,m,'none',len(seen),flush=True)
for n,m in [(5,6),(5,7),(6,7),(6,8),(6,9),(7,8),(7,9),(7,10)]:
 if search(n,m):break

