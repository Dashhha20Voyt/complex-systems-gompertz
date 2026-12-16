"""Sensitivity to unknown group composition for an approximate published donor curve.

Hammond 2019, doi:10.1111/nph.15922, Fig. 2 and Results: stem PLC in
P. taeda; outcomes >=60 days after rewatering. Mortality 0.24 at 70 PLC
and 0.76 at 90 (rounded); LD50 = 80.2. Duan 2023, doi:10.1111/pce.14639,
Sect. 3.3: separate P. massoniana groups, approximately 50, 85, 100 PLC,
12 follow-up plants each, assessed on day 15. No target fit. These
conditional bounds are not confidence intervals and assume an exact mean.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.special import expit, logit
from scipy.stats import binomtest

slope = (logit(.76)-logit(.24))/20

def donor(plc):
    return expit(slope*(plc-80.2))

for d, reported in [(50,.03), (60,.09), (70,.24), (90,.76)]:
    assert abs(donor(d)-reported)<.005

def expectation_bounds(mean, minimum, step):
    grid = np.linspace(minimum,100,round((100-minimum)/step)+1)
    probs = donor(grid)
    constraints = np.vstack([np.ones_like(grid),grid])
    bounds = []
    for sign in [1,-1]:
        fit = linprog(sign*probs, A_eq=constraints,b_eq=[1.,mean],bounds=(0,None),method='highs')
        assert fit.success
        bounds.append(sign*fit.fun)
    return bounds

rows=[]
for nominal,dead in [(50,0),(85,9),(100,12)]:
    ci=binomtest(dead,12).proportion_ci(method='exact')
    for minimum in [35.4,0.]:
        bounds=expectation_bounds(nominal,minimum,.05)
        assert np.allclose(bounds,expectation_bounds(nominal,minimum,.1),atol=.00002)
        rows.append(dict(assumed_mean=nominal,assumed_minimum=minimum,
            forecast_if_all_equal=donor(nominal),lower=bounds[0],upper=bounds[1],
            deaths=dead,total=12,day15_lower95=ci.low,day15_upper95=ci.high))
with Path(__file__).with_name('group_transfer.csv').open('w',newline='',encoding='utf-8') as fp:
    writer=csv.DictWriter(fp,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row['assumed_mean'],row['assumed_minimum'],*[round(100*row[key],1) for key in
          ['forecast_if_all_equal','lower','upper','day15_lower95','day15_upper95']])
print('donor around LD50 after illustrative displacement',donor(80.2+np.array([-15.6,15.6])))
