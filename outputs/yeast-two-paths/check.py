"""Reproduce the graphic-data analysis with Python, Pillow, numpy, pypdf."""
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from PIL import Image
from pypdf import PdfReader

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1] / "work" / "yeast-two-paths"
BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12993945.1/"
# Origins of the replicate-age axes, and centres of the top and bottom borders.
PANELS = {"WT": (133, 621, 189, 1143), "sir2D": (2477, 2964, 188, 1142),
          "fob1D": (133, 620, 1513, 2467), "sis2D": (1272, 1759, 1504, 2459)}
AGES = np.arange(50)


def save(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def inputs():
    WORK.mkdir(exist_ok=True, parents=True)
    paths = []
    for suffix in ["fig05.jpg", ".sapp.pdf"]:
        name = "pnas.2534452123" + suffix
        path = WORK / name
        if not path.exists():
            urlretrieve(BASE + name, path)
        paths.append(path)
    return paths


def palettes(image):
    # Tick centres on the wild-type vertical colour bars read from the image.
    # These are display units. The renderer clips values at both ends.
    y = np.arange(290, 436)
    result = []
    for x, hi_y, low_y, hi, low in [(490, 301.5, 411.5, 500, 250),
                                     (978, 302.0, 415.0, 750, 500)]:
        rgb = np.median(image[y, x-2:x+3], axis=1)
        v = hi + (y-hi_y)*(low-hi)/(low_y-hi_y)
        result.append((rgb, v))
    return result


def read_panel(image, params, bars, n, offset):
    x0, x1, top, bottom = params
    yy = np.rint(top + 3 + (np.arange(n)+offset)*(bottom-top-6)/n).astype(int)
    values, lengths = [], []
    for origin, (palette, units) in zip([x0, x1], bars):
        x = np.rint(origin + (AGES+0.48)*7.90).astype(int)
        samples = np.stack([image[yy[:, None], x[None, :]+dx, :] for dx in (-1, 0, 1)])
        rgb = np.median(samples, axis=0)
        blank = rgb.min(axis=2) > 200
        has_background = blank.any(axis=1)
        length = np.where(has_background, blank.argmax(axis=1), len(AGES))
        within = AGES[None, :] < length[:, None]
        index = ((rgb[:, :, None, :]-palette)**2).sum(axis=3).argmin(axis=2)
        values.append(np.where(within, units[index], np.nan))
        lengths.append(length)
    end = np.minimum(*lengths)
    data = np.stack(values, axis=-1)
    data[AGES[None, :] >= end[:, None]] = np.nan
    return data, end, np.abs(lengths[0]-lengths[1])


def thresholds(data, percentile):
    early = data[:, 1:5]
    return np.nanquantile(early[:, :, 0], percentile), np.nanquantile(early[:, :, 1], 1-percentile)


def first_signals(data, upper, lower, repeat):
    n = len(data)
    abnormal = np.stack([data[:, :, 0] >= upper, data[:, :, 1] <= lower], axis=-1)
    first = np.full((n, 2), 99, dtype=int)
    returns = np.zeros((n, 2), dtype=bool)
    for age in range(5 + repeat, len(AGES)):
        triple = abnormal[:, age-repeat+1:age+1, :].all(axis=1)
        first = np.where((first == 99) & triple, age, first)
        normal = (~abnormal[:, age-repeat+1:age+1, :]) & np.isfinite(data[:, age-repeat+1:age+1, :])
        returns |= (first < age-repeat+1) & normal.all(axis=1)
    return first, returns


def drift_table(wt):
    # Damage orientation: high Srp40 and low heme. Avoid spanning gaps or endpoints.
    rows = []
    for channel, name, sign in [(0, "Srp40", 1), (1, "iRFP", -1)]:
        a = wt[:, 5:, channel]*sign
        for lag in (0, 1):
            x = a[:, :a.shape[1]-1-lag]
            delta = a[:, 1+lag:] - a[:, lag:-1]
            valid = np.isfinite(x) & np.isfinite(delta)
            cuts = np.unique(np.quantile(x[valid], np.linspace(0, 1, 11)))
            for idx, (lo, hi) in enumerate(zip(cuts[:-1], cuts[1:])):
                use = valid & (x >= lo) & ((x < hi) if idx < len(cuts)-2 else (x <= hi))
                if use.any():
                    rows.append(dict(channel=name, lag=lag, bin=idx, low=lo, high=hi,
                                     slices=int(use.any(axis=1).sum()), pairs=int(use.sum()),
                                     mean_increment=float(delta[use].mean())))
    return rows


def evaluate(panels, pct, repeat, tag, both_initial=False):
    source, source_end, _ = panels["WT"]
    upper, lower = thresholds(source, pct)
    good = source_end > 5
    source = source[good]
    source_end = source_end[good]
    first = first_signals(source, upper, lower, repeat)[0].min(axis=1)
    early = np.mean(source[:, 1:6, 1], axis=1)
    median = np.median(early)
    median_srp = np.median(np.mean(source[:, 1:6, 0], axis=1))
    def stratify(data):
        codes = (np.mean(data[:, 1:6, 1], axis=1)>median).astype(int)
        if both_initial:
            codes += 2*(np.mean(data[:, 1:6, 0], axis=1)>median_srp)
        return codes
    stratum = stratify(source)
    n_strata = 4 if both_initial else 2
    rates = np.zeros((n_strata, 5))
    for block in range(5):
        opportunities = np.zeros(len(source), dtype=int)
        events = np.zeros(len(source), dtype=int)
        for a in range(6+5*block, 11+5*block):
            if a < 5+repeat:
                continue
            opportunities += (source_end > a) & (first >= a)
            events += first == a
        for group in range(n_strata):
            keep = stratum == group
            if opportunities[keep].sum() < 10:
                keep = np.ones(len(source), dtype=bool)
            if not opportunities[keep].sum():
                raise ValueError("No living source observations for a required age bin")
            rates[group, block] = events[keep].sum()/opportunities[keep].sum()
    summaries, curves = [], []
    for name, (traces, ends, disagreement) in panels.items():
        good = ends > 5
        data, end = traces[good], ends[good]
        weights = np.bincount(stratify(data), minlength=n_strata)/len(data)
        first_target, returns = first_signals(data, upper, lower, repeat)
        # Labels and later target readings appear only on the evaluation side.
        predicted = np.ones(n_strata)
        errors, baseline_errors = [], []
        for a in range(6, 31):
            if a >= 5+repeat:
                predicted *= 1-rates[:, (a-6)//5]
            s_pred = predicted @ weights
            actual = np.mean(end > a)
            baseline = np.mean(source_end > a)
            errors.append(abs(s_pred-actual))
            baseline_errors.append(abs(baseline-actual))
            curves.append(dict(setting=tag, genotype=name, divisions=a, forecast=s_pred,
                               observed=actual, wt_survival=baseline))
        summary = dict(setting=tag, genotype=name, landmark_slices=len(end), upper=upper, lower=lower,
                       wt_early_heme_median=median, high_early_heme_share=weights[1::2].sum(),
                       endpoint_agreement_within_one=np.mean(disagreement<=1),
                       no_signal=np.mean(first_target.min(axis=1)==99),
                       srp40_signal=int((first_target[:, 0]<99).sum()), srp40_return=int(returns[:, 0].sum()),
                       heme_signal=int((first_target[:, 1]<99).sum()), heme_return=int(returns[:, 1].sum()),
                       mae=np.mean(errors), baseline_mae=np.mean(baseline_errors))
        summaries.append(summary)
    return summaries, curves


def published_bounds(pdf):
    embedded = PdfReader(pdf).pages[10].images[["/Im10", "/Im0"]].image.convert("RGB")
    im = np.asarray(embedded)
    assert im.shape[:2] == (1340, 2234)
    rows = []
    for name, x in zip(["WT", "fob1D", "sir2D", "sis2D"], [370, 875, 1375, 1870]):
        fractions = []
        for top, bottom in [(84, 560), (717, 1193)]:
            ink = (im[top+4:bottom-4, x:x+110].max(2)<100).mean(1)
            ids = np.where((ink > .58) & (ink < .78))[0]
            runs = [r for r in np.split(ids, np.where(np.diff(ids)>1)[0]+1) if len(r)>=3]
            assert len(runs) == 1, (name, runs)
            mid = np.mean(runs[0])+4
            fractions.append(mid/(bottom-top))
        # Frechet bound on the intersection of the two 'no event' fractions.
        lower = max(0, sum(fractions)-1)
        rows.append(dict(genotype=name, no_srp40=fractions[0], no_heme=fractions[1],
                         neither_min=lower, neither_max=min(fractions),
                         neither_min_with_3px_each=max(0, lower-6/476)))
    return rows


def early_state_check(panels, tag):
    """Finite displayed groups. Bound for any common survival conditional on the four early states."""
    wt, n, _ = panels["WT"]
    mid = np.median(np.mean(wt[n>5, 1:6], axis=1), axis=0)
    weights, survival = {}, {}
    for name, (trace, end, _) in panels.items():
        good = end > 5
        early = np.mean(trace[good, 1:6], axis=1)
        code = (early[:, 0]>mid[0]).astype(int)*2 + (early[:, 1]>mid[1]).astype(int)
        weights[name] = np.bincount(code, minlength=4)/len(code)
        survival[name] = np.mean(end[good]>20)
    rows = []
    for a,b in [("fob1D","sir2D"), ("sis2D","sir2D"), ("fob1D","sis2D")]:
        distance = np.abs(weights[a]-weights[b]).sum()/2
        diff = abs(survival[a]-survival[b])
        rows.append(dict(setting=tag, first=a, second=b, tv_distance=distance,
                         observed_gap_at_20=diff, minimum_max_error=max(0, diff-distance)/2))
    return rows


def main():
    fig, pdf = inputs()
    image = np.asarray(Image.open(fig).convert("RGB"))
    assert image.shape == (4083, 3449, 3)
    bars = palettes(image)
    all_results, all_curves, early_checks = [], [], []
    for n, offset, pct, repeats, name in [(96, .5, .95, 3, "main"), (64, .25, .95, 3, "grid64"),
                                       (160, .75, .95, 3, "grid160"), (96, .5, .90, 3, "90pct"),
                                       (96, .5, .95, 2, "2div"), (96, .5, .95, 4, "4div")]:
        panels = {k: read_panel(image, v, bars, n, offset) for k,v in PANELS.items()}
        summaries, curves = evaluate(panels, pct, repeats, name)
        all_results.extend(summaries)
        all_curves.extend(curves)
        if name in {"main","grid64","grid160"}:
            early_checks.extend(early_state_check(panels, name))
        if name == "main":
            save("drift.csv", drift_table(panels["WT"][0]))
            extra, extra_curves = evaluate(panels, pct, repeats, "both_initial", both_initial=True)
            all_results.extend(extra)
            all_curves.extend(extra_curves)
    save("forecast.csv", all_curves)
    save("scores.csv", all_results)
    save("author_bounds.csv", published_bounds(pdf))
    save("early_state_check.csv", early_checks)
    (OUT/"sources.json").write_text(json.dumps({p.name: {"url": BASE+p.name,
           "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in (fig,pdf)}, indent=2))


if __name__ == "__main__":
    main()
