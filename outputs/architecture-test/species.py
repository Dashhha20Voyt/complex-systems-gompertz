"""One row per binomial name. A positive flag means at least one matrix."""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
t = pd.read_csv(ROOT/'exact.csv')
t['same_first'] = t.ties>0
t['different_future'] = t.distinct>0
t['opposite_direction'] = t.opposite>0
t['error_above_one'] = t.scalar_error10max>1+1e-8
out = t.groupby(['db','species']).agg(
    matrices=('id','size'),ties_any=('same_first','max'),different_any=('different_future','max'),
    opposite_any=('opposite_direction','max'),max_gap5_pp=('max_gap5','max'),
    scalar_error_over_one_any=('error_above_one','max'),
    min_linear_dimension=('linear_coordinates','min'),max_linear_dimension=('linear_coordinates','max'),
    max_sufficient_for_tolerance=('sufficient','max')).reset_index()
assert len(out)==427 and out.different_any.sum()==188 and out.opposite_any.sum()==7
out.to_csv(ROOT/'species.csv',index=False,encoding='utf-8-sig')

