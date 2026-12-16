"""Transfer a calibrated risk coefficient between randomized arms of VACURG."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
MONTHS = np.arange(1, 37)
ARMS = ("placebo", "thiotepa", "pyridoxine")


def load():
    d = pd.read_csv(OUT / "bladder1.csv", na_values=".")
    visits = pd.read_csv(OUT / "visits.csv")
    last = d.groupby("id").last()
    ids = last.index[last.stop > 0].to_numpy()
    d = d[d.id.isin(ids)].sort_values(["id", "enum"]).reset_index(drop=True)
    visits["id"] = ids[visits.subject.to_numpy() - 1]
    arm = np.select([visits.thiotepa == 1, visits.pyridoxine == 1], ARMS[1:], ARMS[0])
    assert np.array_equal(arm, d.treatment)
    for left, right in [("time", "stop"), ("id", "id"), ("number", "number"), ("size", "size")]:
        np.testing.assert_equal(visits[left].to_numpy(float), d[right].to_numpy(float))
    recorded = d.rtumor.notna()
    np.testing.assert_equal(d.rtumor[recorded].to_numpy(), visits.count2[recorded].to_numpy())
    assert (visits.count2[d.status != 1] == 0).all()
    assert np.array_equal(visits.groupby("id").count2.cumsum(), visits["count"])
    d["found"] = visits.count2
    return d


def arrays(d, mode):
    mats = {}
    for arm, cohort in d.groupby("treatment"):
        ids = sorted(cohort.id.unique())
        if arm == "pyridoxine":
            ids.sort(key=lambda i: sha256(f"lesion-transfer-1|{i}".encode()).digest())
        final = cohort.groupby("id").last().loc[ids]
        risk = (final.stop.to_numpy()[:, None] >= MONTHS)
        death = ((final.stop.to_numpy()[:, None] == MONTHS)
                 & final.status.isin([2, 3]).to_numpy()[:, None])
        burden = np.zeros_like(risk, dtype=float)
        for i, patient in enumerate(ids):
            previous = 0
            for row in cohort[cohort.id == patient].itertuples():
                active = (row.start < MONTHS) & (MONTHS <= row.stop)
                if mode == "history":
                    burden[i, active] = previous
                else:
                    u = MONTHS[active] - row.start
                    a = float(mode)
                    burden[i, active] = row.found * (u**(a+1)-(u-1)**(a+1)) / ((a+1)*(row.stop-row.start)**a)
                previous += row.found
        mats[arm] = (risk, death, burden)
    return mats


def summarize(mats, weights):
    risk, died, burden = (weights @ x for x in mats)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (np.cumprod(1-died/risk, axis=-1), np.cumsum(burden/risk, axis=-1))


def evaluate(mats, swapped, resamples=3000):
    rng = np.random.default_rng(81451)
    target = mats["pyridoxine"]
    groups = [mats["placebo"], mats["thiotepa"]]
    groups += [tuple(a[which::2] for a in target) for which in (swapped, 1-swapped)]
    stats = []
    for group in groups:
        n = len(group[0])
        sampling = rng.multinomial(n, np.full(n, 1/n), size=resamples)
        stats.append(summarize(group, np.vstack([np.ones(n), sampling])))
    (s0, m0), (sa, ma), (_, mb), (sb, _) = stats
    denom = m0[:, 23]-ma[:, 23]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        k = (np.log(sa[:, 23])-np.log(s0[:, 23]))/denom
        pred = s0*np.exp(k[:, None]*(m0-mb))
    rows = []
    for j in range(len(MONTHS)):
        err = pred[:, j]-sb[:, j]
        finite = np.isfinite(err[1:])
        lo, hi = np.quantile(err[1:][finite], [.025, .975]) if finite.any() else (np.nan,np.nan)
        rows.append(dict(month=j+1, placebo=s0[0,j], training_survival=sa[0,j],
                         prediction=pred[0,j], observed=sb[0,j], error_lo=lo, error_hi=hi,
                         target_AUC_difference=(m0-mb)[0,j],
                         training_AUC_difference=(m0-ma)[0,j],
                         target_at_risk=groups[3][0][:,j].sum(),
                         target_events=groups[3][1][:,:j+1].sum()))
    logdiff=np.log(sa[:,23]/s0[:,23])
    desc = dict(k=k[0], k_lo=np.nanquantile(k[1:],.025), k_hi=np.nanquantile(k[1:],.975),
                denominator=denom[0], numerator=logdiff[0], numerator_lo=np.nanquantile(logdiff[1:],.025),
                numerator_hi=np.nanquantile(logdiff[1:],.975),
                denominator_lo=np.nanquantile(denom[1:], .025),
                denominator_hi=np.nanquantile(denom[1:], .975),
                mean_abs_error_24=np.abs(pred[0,:24]-sb[0,:24]).mean(),
                baseline_abs_error_24=np.abs(s0[0,:24]-sb[0,:24]).mean(),
                max_prediction_24=pred[0,:24].max(),
                increasing_months_24=np.count_nonzero(np.diff(np.r_[1,pred[0,:24]])>1e-10),
                n_target=len(groups[3][0]))
    return rows, desc


if __name__ == "__main__":
    d = load()
    curves, tests = [], []
    for mode in ("1", "0.5", "2", "history"):
        mats = arrays(d, mode)
        for swap in (0, 1):
            rows, summary = evaluate(mats, swap)
            curves += [dict(mode=mode, reversed_split=swap, **r) for r in rows]
            tests.append(dict(mode=mode, reversed_split=swap, **summary))
    pd.DataFrame(curves).to_csv(OUT/"clinical-curves.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT/"clinical-summary.csv", index=False)
    print(pd.DataFrame(tests).round(4).to_string(index=False))
