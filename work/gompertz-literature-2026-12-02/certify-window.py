"""Exact rational enclosures certify the rounded illustrative interval endpoints."""
from fractions import Fraction as F
import json, pathlib

def exp_bounds(x,N=100):
    assert x>=0 and x<F(N+2)
    term=F(1);total=term
    for j in range(1,N+1):
        term*=x/j;total+=term
    next_term=term*x/(N+1)
    return total,total+next_term/(1-x/(N+2))

e48lo,e48hi=exp_bounds(F('4.8'))
e96lo,e96hi=exp_bounds(F('9.6'))
etaUhi=(1+F('.8')*F('1.775')*6/F('8.325'))/e48lo
etaxhi=F('1.775')/F('8.325')/e48lo
Uhi=F('0.00001')*(F('11.475')/F('.8')*(e96hi-1)+F('1.775')*12)
assert etaUhi<F('.016653') and etaxhi<F('.001755') and Uhi<F('2.11790')
u=F('2.11790')/100
_,euhi=exp_bounds(u,40)
lo=(1-F('.016653'))*(1-F('.001755'))/euhi
hi=(1+F('.016653'))*(1+F('.001755'))
_,esurvhi=exp_bounds(F('2.11790')**2/2,80)
survlo=1/esurvhi
assert lo>F('.9610') and hi<F('1.0185') and survlo>F('.1061')
out=dict(method='Exact fractions, positive exponential Taylor series and geometric bound on the tail.',
    exponential_remainder='tail after N <= term(N+1)/(1-x/(N+2)); x>=0 and x<N+2',
    rational_certificates=dict(etaU_below_0016653=True,etax_below_0001755=True,
        U_below_211790=True,hazard_ratio_above_09610=True,
        hazard_ratio_below_10185=True,survival_above_01061=True),
    explanatory_decimals=dict(ratio_lower=float(lo),ratio_upper=float(hi),survival_lower=float(survlo)),
    statement='Endpoint bounds plus monotonicity certify the whole interval [6,12].')
root=pathlib.Path(__file__).resolve().parents[2]
(root/'outputs/gompertz-quantitative-2026-12-02/window-certificate.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
