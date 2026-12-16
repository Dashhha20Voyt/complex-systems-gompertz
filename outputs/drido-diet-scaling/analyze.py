"""Cage-held-out temporal-scaling forecasts. Run with Python, NumPy and pandas."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
DIETS = ["AL", "1D", "2D", "20", "40"]
PROBS = np.array([0.25, 0.5, 0.75])


def load_cohort():
    df = pd.read_csv(OUT / "cohort.csv", dtype={"HID": str, "Diet": str})
    assert len(df) == 937 and df.MouseID.is_unique and not df.isna().any().any()
    assert df.Died.dtype == bool and df.Died.sum() == 924
    assert df.groupby("HID").Diet.nunique().eq(1).all()
    assert df.groupby("HID").Cohort.nunique().eq(1).all()
    df["split"] = ""
    for (cohort, diet), group in df.groupby(["Cohort", "Diet"]):
        def rank(pen):
            key = f"DRiDO-diet-scaling-v1|{cohort}|{diet}|{pen}"
            return hashlib.sha256(key.encode()).hexdigest()

        train, test = sorted(group.HID.unique(), key=rank)
        df.loc[group.index, "split"] = np.where(group.HID == train, "train", "test")
    assert df.groupby("HID").split.nunique().eq(1).all()
    assert df.groupby(["Diet", "split"]).HID.nunique().eq(12).all()
    return df


def km_quantiles(group, blocks, block_weights, origin):
    """KM on weighted original cohorts; all mice of a pen move together."""
    times, tid = np.unique(group.SurvDays.to_numpy() - origin, return_inverse=True)
    bid = blocks.get_indexer(group.Cohort)
    assert times.min() >= 0 and bid.min() >= 0
    shape = (len(blocks), len(times))
    exits, deaths = np.zeros(shape), np.zeros(shape)
    np.add.at(exits, (bid, tid), 1)
    np.add.at(deaths, (bid, tid), group.Died.astype(int))
    result = []
    for weights in np.array_split(block_weights, max(1, len(block_weights) // 500)):
        counts = weights @ exits
        risk = counts[:, ::-1].cumsum(axis=1)[:, ::-1]
        events = weights @ deaths
        hazards = np.divide(events, risk, where=risk > 0, out=np.zeros_like(events))
        surv = np.cumprod(1 - hazards, axis=1)
        # Numerical slack treats an exact KM level as reached, without interpolation.
        qs = []
        for p in PROBS:
            reached = surv <= 1 - p + 1e-12
            assert reached.any(axis=1).all(), "quantile not estimable"
            qs.append(times[reached.argmax(axis=1)])
        result.append(np.stack(qs, axis=-1))
    return np.concatenate(result)


def forecasts(data, weights, origin=180, reverse=False, pooled=False):
    blocks = pd.Index(sorted(data.Cohort.unique()))
    estimates = []
    for split in (["test", "train"] if reverse else ["train", "test"]):
        part = data if pooled else data[data.split == split]
        estimates.append(np.stack([
            km_quantiles(part[part.Diet == d], blocks, weights, origin) for d in DIETS
        ], axis=1))
    train, test = estimates
    speed = train[:, :1, 1] / train[:, :, 1]
    predicted = train[:, :1, [0, 2]] / speed[:, :, None]
    observed = test[:, :, [0, 2]]
    return train, speed, predicted, observed


def bounds(samples):
    return np.quantile(samples, [.025, .975], axis=0)


def main():
    d = load_cohort()
    d.sort_values(["Diet", "Cohort", "HID", "MouseID"]).to_csv(OUT / "split.csv", index=False)
    rng = np.random.default_rng(140126)
    nblock = d.Cohort.nunique()
    original = np.ones((1, nblock))
    boot = rng.multinomial(nblock, np.full(nblock, 1 / nblock), size=20000)
    train, speed, pred, obs = forecasts(d, np.vstack([original, boot]))
    log_ratio = np.log(pred / obs)
    se = log_ratio[1:].std(axis=0, ddof=1)
    z = abs((log_ratio[1:, 1:, :] - log_ratio[0, 1:, :]) / se[1:, :])
    cutoff = np.quantile(z.max(axis=(1, 2)), 0.95)
    lower, upper = np.exp(log_ratio[0] - cutoff * se), np.exp(log_ratio[0] + cutoff * se)
    err = pred - obs
    elo, ehi = bounds(err[1:])
    clo, chi = bounds(speed[1:])
    stats = []
    for i, diet in enumerate(DIETS):
        dg = d[d.Diet == diet]
        for j, p in enumerate([25, 75]):
            stats.append(dict(diet=diet, percent_dead=p, n_train=sum(dg.split == "train"),
                n_test=sum(dg.split == "test"), train_median=train[0, i, 1],
                speed=speed[0, i], speed_lo=clo[i], speed_hi=chi[i],
                predicted_days=pred[0, i, j], observed_days=obs[0, i, j],
                error_days=err[0, i, j], error_lo=elo[i, j], error_hi=ehi[i, j],
                ratio=pred[0, i, j]/obs[0, i, j],
                simultaneous_ratio_lo=lower[i, j] if i else np.nan,
                simultaneous_ratio_hi=upper[i, j] if i else np.nan))
    results = pd.DataFrame(stats)
    results.to_csv(OUT / "results.csv", index=False, float_format="%.8g")
    sensitivity = []
    for label, data, args in [
            ("reverse", d, dict(reverse=True)), ("pooled_descriptive", d, dict(pooled=True)),
            ("origin182", d, dict(origin=182)),
            ("censor_missing", d.assign(Died=d.Died & ~d.COE.eq("Missing (MSG)")), {})]:
        _, c, fitted, truth = forecasts(data, original, **args)
        for i, diet in enumerate(DIETS):
            for j, p in enumerate([25, 75]):
                sensitivity.append((label, diet, p, c[0, i], fitted[0, i, j], truth[0, i, j],
                                    fitted[0, i, j] / truth[0, i, j] - 1))
    pd.DataFrame(sensitivity, columns=["check", "diet", "percent_dead", "speed",
        "predicted_days", "observed_days", "relative_error"]).to_csv(
        OUT / "sensitivity.csv", index=False, float_format="%.8g")
    print(results.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
