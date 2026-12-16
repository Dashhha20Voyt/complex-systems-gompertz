"""Reproduce the individual landmark predictions from Churgin et al., Fig. 3 source data.

python test_movement.py path/to/worm.zip
Writes CSVs alongside this script. Only train on other genotypes.
"""
import csv
import hashlib
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

OUT = Path(__file__).resolve().parent
HORIZON = 7
MODELS = {
    "age": ["age"],
    "level": ["age", "level"],
    "slope": ["age", "level", "slope"],
    "mean": ["age", "level", "mean"],
    "mean_slope": ["age", "level", "mean", "slope"],
    "spont_level": ["age", "spont_level"],
    "spont_slope": ["age", "spont_level", "spont_slope"],
    "both_levels": ["age", "spont_level", "level"],
    "both_slopes": ["age", "spont_level", "level", "spont_slope", "slope"],
    "evoked_timing": ["age", "level", "latency", "duration"],
    "response_control": ["age", "level", "level_sq", "responded"],
    "response_adjusted": ["age", "level", "level_sq", "responded", "latency", "duration"],
}


def build(archive, window):
    examples, flow = [], []
    prefix = "SourceData_Figure3/Lifespan/Lifespan_"
    groups = sorted(Path(i).stem.removeprefix("Lifespan_") for i in archive.namelist()
                    if i.startswith(prefix) and i.endswith(".csv"))
    for group in groups:
        def table(key):
            name = f"SourceData_Figure3/{key}/{key}_{group}.csv"
            return pd.read_csv(archive.open(name), header=None)
        death = table("Lifespan")[0].to_numpy()
        spontaneous = table("SpontaneousLocomotion").set_index(0)
        stimulated = table("StimulatedLocomotion").set_index(0)
        grid = np.arange(1., spontaneous.index.max()+0.1, 0.5)
        latency = table("ResponseLatency").set_index(0).reindex(grid).to_numpy()
        duration = table("ResponseDuration").set_index(0).reindex(grid).to_numpy()
        spontaneous = spontaneous.reindex(grid).to_numpy()
        stimulated = stimulated.reindex(grid).to_numpy()
        assert stimulated.shape == spontaneous.shape == (len(grid), len(death))
        assert np.isfinite(death).all()
        counts = dict(total=len(death), reference=0, crossed=0, lived_to_landmark=0, complete=0)
        for i, t_death in enumerate(death):
            def reference(series):
                early = series[(grid >= 2) & (grid <= 4), i]
                return np.nanmedian(early) if np.isfinite(early).sum() >= 3 else np.nan
            ref, evoked_ref = reference(spontaneous), reference(stimulated)
            if not (ref > 0 and evoked_ref > 0):
                continue
            counts["reference"] += 1
            low = (spontaneous[:, i] <= ref / 2) & (grid > 4)
            # B is known at the second consecutive low reading.
            crosses = np.flatnonzero(low[1:] & low[:-1]) + 1
            if not len(crosses):
                continue
            b = crosses[0]
            assert grid[b] < t_death
            counts["crossed"] += 1
            landmark = grid[b] + window
            if t_death <= landmark:
                continue
            counts["lived_to_landmark"] += 1
            end = b+int(2*window)+1
            v = stimulated[b:end, i]
            free = spontaneous[b:end, i]
            if len(v) != 2*window+1 or not np.isfinite(v).all() or not np.isfinite(free).all():
                continue
            counts["complete"] += 1
            s = np.arange(len(v))/2
            # Pixel offset allows observed zeros. Normalization uses early measurements only.
            z = np.log((1+v)/(1+evoked_ref))
            free_z = np.log((1+free)/(1+ref))
            weights = (s-s.mean())/np.sum((s-s.mean())**2)
            # Use timing only as a behavioral descriptor. All eligible records have timing.
            timing = np.array([latency[end-1, i], duration[end-1, i]])
            assert np.isfinite(timing).all() and (timing >= 0).all()
            examples.append(dict(group=group, animal=i+1, B=grid[b], age=landmark,
                                 residual=t_death-landmark, level=z[-1], mean=z.mean(), slope=weights@z,
                                 spont_level=free_z[-1], spont_slope=weights@free_z,
                                 level_sq=z[-1]**2, responded=float(timing[1]>0),
                                 latency=np.log1p(timing[0]), duration=np.log1p(timing[1])))
        flow.append(dict(group=group, window=window, **counts))
    return pd.DataFrame(examples), flow


def survival(train, test, features):
    # Discrete-time hazard with a separate intercept for each day, plus standardized
    # predictors. Fixed ridge penalty; intercepts receive a tiny stabilizing penalty.
    z = train[features].to_numpy()
    center, sd = z.mean(axis=0), z.std(axis=0)
    sd[sd==0] = 1
    z = (z-center)/sd
    q = (test[features].to_numpy()-center)/sd
    t = train.residual.to_numpy()
    day = np.arange(1, HORIZON+1)
    row, col = np.where(t[:,None] > day-1)
    design = np.column_stack([np.eye(HORIZON)[col], z[row]])
    event = (t[row] <= day[col]).astype(float)
    penalty = np.r_[np.full(HORIZON, 0.0001), np.ones(len(features))]
    def objective(coef):
        linear = design@coef
        loss = np.sum(np.logaddexp(0, linear)-event*linear) + np.dot(penalty,coef**2)/2
        grad = design.T@(expit(linear)-event) + penalty*coef
        return loss, grad
    fit = minimize(objective, np.zeros(design.shape[1]), method="L-BFGS-B", jac=True,
                   options={"ftol":1e-12, "maxiter":500})
    assert fit.success, fit.message
    hazard = expit(fit.x[:HORIZON] + (q@fit.x[HORIZON:])[:,None])
    return np.cumprod(1-hazard, axis=1)


def main(path):
    scores, flows, predictions = [], [], []
    with zipfile.ZipFile(path) as archive:
        for window in (2,1):
            df, flow = build(archive, window)
            flows.extend(flow)
            for mode in ("leave_genotype_out","N2_to_mutant"):
                for g, test in df.groupby("group"):
                    if mode == "N2_to_mutant" and g == "N2":
                        continue
                    train = df[df.group != g] if mode=="leave_genotype_out" else df[df.group=="N2"]
                    truth = test.residual.to_numpy()[:,None] > np.arange(1,HORIZON+1)
                    for model, feats in MODELS.items():
                        pred = survival(train, test, feats)
                        scores.append(dict(window=window, mode=mode, group=g, model=model, n=len(test),
                                           brier=np.mean((pred-truth)**2),
                                           curve_mae=np.mean(np.abs(pred.mean(axis=0)-truth.mean(axis=0))),
                                           obs_7=truth[:, -1].mean(), pred_7=pred[:, -1].mean()))
                        for k, row in enumerate(test.itertuples()):
                            predictions.append((window,mode,g,row.animal,row.age,row.residual,model,*pred[k]))
    pd.DataFrame(flows).to_csv(OUT/"flow.csv",index=False)
    scores = pd.DataFrame(scores)
    scores.to_csv(OUT/"scores.csv",index=False)
    with (OUT/"predictions.csv").open("w",newline="") as out:
        w = csv.writer(out)
        w.writerow(["window","mode","genotype","column_id","landmark_age","residual","model",
                    *[f"S{j}" for j in range(1,HORIZON+1)]])
        w.writerows(predictions)
    print("Source SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    print(pd.DataFrame(flows).groupby("window").sum(numeric_only=True))
    print(scores.groupby(["window","mode","model"])[["brier","curve_mae"]].mean().round(5))
    print(scores.query("window == 2 and mode == 'leave_genotype_out'").pivot(
        index="group", columns="model", values="brier").round(5))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
