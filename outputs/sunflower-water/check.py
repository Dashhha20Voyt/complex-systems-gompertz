"""Reproduce the two partial observations. Neither dataset supplies a complete forecast row."""
import csv
import hashlib
import io
import zipfile
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from PIL import Image

OUT = Path(__file__).resolve().parent
DATA = OUT.parents[1] / "work" / "sunflower-water"
HOST = "https://pmc-oa-opendata.s3.amazonaws.com/"
FILES = {
    "late.jpg": "PMC4407653.1/exbotj_erv029_f0001.jpg",
    "paired.webp": "PMC13577751.1/erag294f5.webp",
    "stewart.zip": "PMC13577751.1/erag294_supplementary_data.zip",
}


def graph_2015():
    a = np.asarray(Image.open(DATA/"late.jpg").convert("RGB"), dtype=int)
    assert a.shape[:2] == (568, 711)
    r, g, b = a[:107].transpose(2, 0, 1)
    # Colour and location from original Fig. 1A. Work only in the two daylight
    # windows, away from the legend and axes; do not infer an onset from night.
    rows, durations = [], []
    for chroma in (8, 12, 16):
        blue = (b-r > chroma) & (b-g > chroma)
        pink = (r-g > chroma) & (r-b > chroma)
        day = {}
        for start in (23, 47):
            xs = [x for x in range(75, 685) if start <= (x-75)*48/609 <= start+1]
            measurements = []
            for mask in (pink, blue):
                trace = [np.flatnonzero(mask[:, x]) for x in xs]
                assert min(map(len, trace)) > 0
                # y=107 is 0 W, y=6 is .03 W. Column centres approximate
                # five-minute signals; outputs are means of the plotted traces.
                measurements.append(np.mean([(107-np.median(y))*.03/101 for y in trace]))
            day[start] = np.asarray(measurements)
        baseline, unilateral = day[23], day[47]
        rows.append((chroma, *baseline, *unilateral, unilateral[0]/unilateral.sum(),
                     unilateral.sum()/baseline.sum(), unilateral[0]/baseline.sum()))
        # Auxiliary daylight-only clock. Compare to the same phase on the preceding
        # day, which was measured, but was not a continuously fully watered control.
        def total(x):
            values = [np.flatnonzero(mask[:, x]) for mask in (pink, blue)]
            if any(not len(y) for y in values):
                return np.nan
            return sum(107-np.median(y) for y in values)
        grid = np.arange(585, 685)  # after onset of unilateral watering and lights-on
        delta = 609/48
        present = np.asarray([total(x) for x in grid])
        previous = np.asarray([0.5*(total(x-304)+total(x-305)) for x in grid])
        for width in (.5, 1.):
            xs, ratios = [], []
            for idx, x in enumerate(grid):
                window = (grid > x-delta*width) & (grid <= x)
                if x < grid[0]+delta*width:
                    continue
                u, v = present[window], previous[window]
                if not (np.isfinite(u).all() and np.isfinite(v).all()):
                    continue
                xs.append(x)
                ratios.append(u.sum()/v.sum())
            xs, ratios = np.array(xs), np.array(ratios)
            assert xs[-1] == 684
            for threshold in (.75, .8, .85):
                above = np.flatnonzero(ratios >= threshold)
                if ratios[-1] >= threshold:
                    u = 0.
                elif not len(above) or np.any(np.diff(xs[above[-1]:]) != 1):
                    u = np.nan  # left censoring or gap
                else:
                    u = (xs[-1]-xs[above[-1]+1])/delta
                durations.append((chroma, width, threshold, ratios[-1], u))
    return rows, durations


def graph_2026():
    a = np.asarray(Image.open(DATA/"paired.webp").convert("RGB"), dtype=int)
    assert a.shape[:2] == (3220, 1600)
    # In panel A the yellow circles at Recovery all lie in the same column.
    # Calibrate with the 0 and 100% reference ticks on the right, independently
    # of symbol colour, using black/purple horizontal strokes near the right axis.
    xaxis = 1342
    ar = a[:1065, xaxis]
    dark = (ar.max(axis=1) < 165) & (ar.min(axis=1) < 130)
    def tick(lo, hi):
        y = np.flatnonzero(dark[lo:hi]) + lo
        assert y.size and np.ptp(y) < 11
        return np.mean(y)
    y100, y0 = tick(158, 177), tick(1028, 1045)
    results = []
    for x in (1202, 1204, 1206):
        r, g, b = a[:1020, x].T
        ys = np.flatnonzero((r > 145) & (g > 145) & (b < 130))
        runs = np.split(ys, np.where(np.diff(ys)>1)[0]+1)
        centres = [np.mean(y) for y in runs if len(y)>=3]
        assert len(centres)==7
        results.append(100*(y0-np.asarray(centres))/(y0-y100))
    return np.median(results, axis=0)


def write(name, headers, rows):
    with (OUT/name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(headers)
        writer.writerows(rows)


if __name__ == "__main__":
    DATA.mkdir(parents=True, exist_ok=True)
    for name, remote in FILES.items():
        if not (DATA/name).exists():
            urlretrieve(HOST+remote, DATA/name)
        print(name, hashlib.sha256((DATA/name).read_bytes()).hexdigest())
    rows, durations = graph_2015()
    write("flow_2015.tsv", ("colour_cutoff", "wet_23_to_24_W", "dry_23_to_24_W",
          "wet_47_to_48_W", "dry_47_to_48_W", "wet_fraction_final", "total_ratio", "wet_over_reference_total"), rows)
    write("daylight_episodes_2015.tsv", ("colour_cutoff", "mean_window_h", "cutoff",
          "final_ratio", "final_observed_episode_h_approx"), durations)
    pct = graph_2026()
    write("recovery_2026.tsv", ("rank_in_panel_A", "percent_of_control_approx"), enumerate(np.round(pct,1),start=1))
    with zipfile.ZipFile(DATA/"stewart.zip") as z:
        name, = [s for s in z.namelist() if s.endswith(".csv")]
        stream = io.StringIO(z.read(name).decode("utf-8-sig"))
        next(stream)
        raw = csv.DictReader(stream)
        inds = {r["plant_id"] for r in raw}
        print("Dataset S1:", raw.fieldnames, "plant IDs:",len(inds))
    print("2015:", rows[1], "\n2026 percentages:",np.round(pct,1))
