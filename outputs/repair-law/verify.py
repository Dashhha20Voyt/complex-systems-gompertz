from net import *
def verify():
 errors=[]
 with (O/'limits.csv').open() as f:
  for row in csv.DictReader(f):
   x=float(row['x'])
   if x not in [0.,1.,2.]:continue
   n=int(row['n']);p=.2;u=.8;t=float(row['time']);b=float(row['scale'])
   # Forward generator, explicit absorbing state. Direct failure mass remains
   # representable even when the survival probability rounds to one.
   Q=np.zeros((n+1,n+1))
   for j in range(n):
    Q[j,j]=-(n-j)*p-j*u
    Q[j+1,j]=(n-j)*p
    if j:Q[j-1,j]=j*u
   v=expm(Q*t)[:,0];M=float(row['M'])
   S=m.exp(M*m.log1p(-v[n]));h=M*p*v[n-1]/v[:-1].sum()/b
   errors.append((abs(S-float(row['S'])),abs(h/float(row['hazardX'])-1)))
 print('Independent forward generator checks:',len(errors))
 print('Max absolute survival error, max relative hazard error:',np.max(errors,axis=0))
 assert np.max(errors)<1e-7
if __name__=='__main__':verify()

