"""Compute S(t) with constant stage-transition rates. All time units must agree.

python law.py --alpha 0.03841987 --beta 0.02958330 --gamma 0.11907172 7 14 21 28
"""
import argparse
import numpy as np


def survival_from_rates(days, alpha, beta, gamma):
    days = np.asarray(days,dtype=float)
    if np.any(~np.isfinite(days)) or np.any(days < 0):
        raise ValueError('Times must be finite and nonnegative')
    rates = np.asarray([alpha,beta,gamma])
    if not np.all(np.isfinite(rates)) or np.any(rates < 0):
        raise ValueError('Rates must be finite and nonnegative')
    k = alpha+beta
    gap = abs(k-gamma)
    before = np.exp(-k*days)
    if gap == 0:
        return before*(1+alpha*days)
    after = alpha*np.exp(-min(k,gamma)*days)*(-np.expm1(-gap*days)/gap)
    return before+after


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for rate in ('alpha','beta','gamma'):
        parser.add_argument('--'+rate,required=True,type=float)
    parser.add_argument('days',nargs='+',type=float)
    args = parser.parse_args()
    result = survival_from_rates(args.days,args.alpha,args.beta,args.gamma)
    for day, probability in zip(args.days,result):
        print(f'{day:g}\t{probability:.8f}')
