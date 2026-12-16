"""Rational enclosures for the finite-channel worked example."""
from fractions import Fraction as Q

def exponential(x):
    """Enclose exp(x) using positive terms, a geometric tail and inversion."""
    x=Q(x)
    if x<0:
        low,high=exponential(-x)
        return 1/high,1/low
    assert x < 60
    total=term=Q(1)
    for j in range(1,121):
        term=term*x/j
        total+=term
    return total,total+(term*x/121)/(1-x/122)

def moment_bound(theta):
    # exp(z)-1-z <= z^2 exp(abs(z))/2 from the integral remainder
    return Q(41*theta**2,2*8192)*exponential(Q(abs(theta),8192))[1]

def main():
    Hlow=40*(exponential(-7)[0]+(exponential(-3)[0]-exponential(-8)[1])/2)
    Hhigh=40*(exponential(-7)[1]+(exponential(-3)[1]-exponential(-8)[0])/2)
    assert Q('1.025')<Hlow<=Hhigh<Q('1.026')
    empty=2*exponential(-32+moment_bound(32))[1]
    first=exponential(moment_bound(1))[1]
    second=exponential(moment_bound(2))[1]
    assert empty<Q('1e-11') and first<Q('1.0026')
    assert second*empty<Q('0.00001')**2
    assert second-1+empty<Q('0.0102')
    assert exponential(-Q('1.0026')*Q('1.026'))[0]>Q('.35')
    ratio_error=Q('.0102')*Q('1.026')/Q('.35')
    assert Q('.99999')-ratio_error>Q('.966')
    assert Q('1.0026')+ratio_error<Q('1.034')
    assert exponential(-Q('.966')*Hlow)[1]<Q('.372')
    early = 40*exponential(-7)[1]
    assert exponential(-Q('1.034')*early)[0]>Q('.962')
    assert Q('.966')*exponential(5)[0]/Q('1.034')>138
    print('All rational enclosures passed.')
    print('Upper bounds on empty probability, first and second moments:',
          *[float(x) for x in (empty,first,second)])
if __name__=='__main__':main()

