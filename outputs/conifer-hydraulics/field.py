"""Transfer published root vulnerability curves to two independent studies.

Stout & Sala 2003, Table 1, DOI 10.1093/treephys/23.1.43.
Domec et al. 2004, Tables 2 and 3, DOI 10.1007/s00442-004-1621-4.
Baker et al. 2019, Table 3, DOI 10.1093/aobpla/plz056.
No fit to field conductivity or mortality. Inputs are published group summaries.
"""
import csv
from math import exp
from pathlib import Path
from statistics import mean

out = Path(__file__).resolve().parent
# Positive tension = minus water potential in MPa. Values are (slope, |P50|).
curves = {'pine': [(4.590, .905), (2.444, 1.071)],
          'douglas': [(1.215, 1.454), (1.424, 2.652)]}
# Domec 2004 Table 3 minimum predawn leaf and shallow-soil potentials,
# measured peak percentage loss of root conductivity (PLC) and reported SE.
# The inverse reconstruction of root water potential from PLC is deliberately unused.
field = [('pine','old',-.8,-1.8,42,5),('pine','intermediate',-.9,-1.8,59,6),
         ('pine','young',-1.6,-2.7,76,5),('douglas','old',-.4,-.5,29,7),
         ('douglas','young',-.8,-1.4,49,8)]

def plc(tension, a, midpoint):
    return 100/(1 + exp(-a*(tension-midpoint)))

def predict(sp, tension):
    return [plc(tension,*pars) for pars in curves[sp]]

def export(name, rows):
    with (out / name).open('w',newline='',encoding='utf-8') as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

for pars in curves.values():
    for a,b in pars:
        assert plc(b,a,b)==50 and plc(b+.1,a,b)>50
rows = []
for sp,age,leaf,soil,observed,se in field:
    rip,slope = predict(sp,-leaf)
    soil_prediction = mean(predict(sp,-soil))
    rows.append(dict(species=sp,stand_age_group=age,predawn_leaf_MPa=leaf,
        shallow_soil_MPa=soil,observed_PLC=observed,observed_SE=se,
        leaf_riparian=rip,leaf_slope=slope,leaf_average=mean([rip,slope]),
        soil_average=soil_prediction,early_season_species_mean={'pine':36,'douglas':24}[sp]))
export('field.csv',rows)
for column in ['leaf_average','leaf_riparian','leaf_slope','soil_average','early_season_species_mean']:
    errors = [r[column]-r['observed_PLC'] for r in rows]
    print(column,'MAE',round(mean(map(abs,errors)),2),'bias',round(mean(errors),2))
print('site estimates',[(r['species'],r['stand_age_group'],round(r['leaf_average'],1),r['observed_PLC']) for r in rows])
# Evaluate the *donor* curves at the independent Idaho experimental root P50.
# This assesses the calibration of the physiological threshold, not field embolism.
bench=[]
for sp, tension, low, high in [('pine',1.59,1.09,2.11),('douglas',4.59,3.75,5.44)]:
    r,s = predict(sp,tension)
    bench.append(dict(species=sp,Idaho_root_abs_P50_MPa=tension,Idaho_CI_low=low,
        Idaho_CI_high=high,Idaho_fitted_PLC=50,Montana_riparian_PLC=r,
        Montana_slope_PLC=s,Montana_mean_PLC=mean([r,s])))
export('independent_lab.csv',bench)
print('lab transfer',[(r['species'],round(r['Montana_mean_PLC'],1)) for r in bench])
