"""Numerical examples for the analytical derivation; these are not tests on mice."""
import mpmath as mp

mp.mp.dps=60


def ratio(S,start=0):
    a,b,c=(S(start+i) for i in (1,2,3))
    return mp.log(b/c)/mp.log(a/b)


def matrix_survival(Q):
    return lambda t: sum(mp.expm(Q*t)[0,j] for j in range(Q.cols))


if __name__=="__main__":
    a,b,c=map(mp.mpf,["2.5978e-4","2.9316e-5","1.1619e-4"])
    seq=mp.matrix([[-a,a,0],[0,-b,b],[0,0,-c]])
    print("Sequential, unequal rates",mp.nstr(ratio(matrix_survival(seq)),18))
    lam,q=mp.mpf(".1"),mp.mpf(".05")
    def S(t):
        x=lam*t
        return mp.exp(-q*t-x)*(1+x+x*x/2)
    print("Shift counterexample",[(a,mp.nstr(ratio(S,a),9)) for a in range(5)])
    back=mp.mpf(".005")
    Q=mp.matrix([[-lam,lam,0],[back,-(back+lam),lam],[0,back,-(back+lam)]])
    print("Positive recovery in both directions",mp.nstr(ratio(matrix_survival(Q)),15))
    assert ratio(S,0)<ratio(S,2) and ratio(matrix_survival(Q))>mp.mpf(5)/3
