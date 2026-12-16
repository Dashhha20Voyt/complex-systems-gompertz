"""Reproduce the two outcome audits and verify the shock-model counterexample."""

import csv
import hashlib
import json
import math
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / 'inputs'


def read(name):
    with (INPUT / name).open(encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source))


def save(name, rows):
    with (ROOT / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def calendar_day(text):
    return date.fromisoformat('20' + text[2:])


def plant_cells(rows, strict, use_duration):
    cells = defaultdict(lambda: [[], []])
    for row in rows:
        born = calendar_day(row['Germination Date'])
        if row['Dead Date'] != 'NA':
            dead = calendar_day(row['Dead Date'])
        elif use_duration:
            dead = born + timedelta(days=int(row['Lifespan (days to dead)']))
        else:
            continue
        assert dead >= born
        for age in range(1, 57):
            start = born + timedelta(days=age)
            if start >= dead or start.day not in (1, 15):
                continue
            key = (row['Block'], start)
            if strict:
                key += (row['Genotype'], row['Mat'])
            cells[key][int(age > 28)].append((row['PotID'], (dead-start).days <= 14))
    return {key: pair for key, pair in cells.items() if all(pair)}


def plant_summary(cells):
    if not cells:
        return None
    weighted = [0., 0.]
    total_weight = 0.
    counts = [0, 0]
    deaths = [0, 0]
    ids = set()
    for young, old in cells.values():
        weight = len(young) * len(old) / (len(young) + len(old))
        total_weight += weight
        for i, group in enumerate([young, old]):
            events = sum(died for _, died in group)
            weighted[i] += weight * events / len(group)
            deaths[i] += events
            counts[i] += len(group)
            ids.update(identity for identity, _ in group)
    risks = [value / total_weight for value in weighted]
    return dict(cells=len(cells), plants=len(ids), blocks=len({key[0] for key in cells}),
                young_visits=counts[0], old_visits=counts[1], young_deaths=deaths[0],
                old_deaths=deaths[1], risk_young=risks[0], risk_old=risks[1],
                difference=risks[1]-risks[0])


def plants():
    rows = read('arabidopsis_individuals.csv')
    assert len(rows) == len({row['PotID'] for row in rows}) == 418
    results = []
    for strict in (True, False):
        for use_duration in (False, True):
            cells = plant_cells(rows, strict, use_duration)
            extra = dict(match='block_date_genotype_maternalT' if strict else 'block_date',
                         use_duration_for_missing_date=use_duration)
            summary = plant_summary(cells)
            if summary is None:
                print('No age overlap:', extra)
                continue
            leave = [plant_summary({key: pair for key, pair in cells.items() if key[0] != block})
                     for block in {key[0] for key in cells}]
            diffs = [s['difference'] for s in leave if s is not None]
            results.append(dict(**extra, **summary,
                                leave_block_min=min(diffs, default=None),
                                leave_block_max=max(diffs, default=None)))
    save('plant_contrasts.csv', results)
    return results


def rotifer_intervals(group, use_unconfirmed_zero=False):
    histories = []
    for row in group:
        alive = [day for day in range(1, 29) if row[str(day)] == '1']
        zeros = [day for day in range(1, 29) if row[str(day)] == '0']
        event = row['censor'] == '1' or (use_unconfirmed_zero and bool(zeros))
        assert alive == list(range(1, max(alive) + 1))
        if event:
            assert min(zeros) == max(alive) + 1
        histories.append((min(zeros) if event else max(alive), event))
    intervals = []
    for start, end in [(1, 8), (8, 15)]:
        survival = 1.
        n_start = sum(t > start or (t == start and not evt) for t, evt in histories)
        total_events = 0
        for day in range(start+1, end+1):
            risk = sum(t >= day for t, _ in histories)
            events = sum(t == day and evt for t, evt in histories)
            if risk == 0:
                if survival > 0:
                    return None
                break
            survival *= 1 - events / risk
            total_events += events
        intervals.append((1-survival, n_start, total_events))
    (q1, n1, d1), (q2, n2, d2) = intervals
    return dict(n_start1=n1, d1=d1, n_start2=n2, d2=d2, risk_week1=q1,
                risk_week2=q2, difference=q2-q1)


def conditional_rotifer_interval(group, rng):
    """Resample whole animals within their observed plate, keeping both weeks together."""
    split = defaultdict(list)
    for row in group:
        days = [row[str(day)] for day in range(1, 29)]
        observed = row['censor'] == '1'
        end = days.index('0') + 1 if observed else days.count('1')
        split[row['plate']].append((end, observed))
    replicates = 5000
    risk_sets = np.zeros((replicates, 14), dtype=int)
    deaths = np.zeros_like(risk_sets)
    days = np.arange(2, 16)
    for animals in split.values():
        ends, observed = np.asarray(animals).T
        weights = rng.multinomial(len(animals), np.full(len(animals), 1 / len(animals)),
                                  size=replicates)
        risk_sets += weights @ (ends[:, None] >= days)
        deaths += weights @ ((ends[:, None] == days) & observed[:, None].astype(bool))
    conditional = 1 - np.divide(deaths, risk_sets, where=risk_sets>0,
                                out=np.full(risk_sets.shape, np.nan))
    def product(window):
        x = conditional[:, window]
        # If everyone already failed, the survival product remains zero.
        return np.where((x == 0).any(axis=1), 0, np.prod(x, axis=1))
    diff = product(slice(0, 7)) - product(slice(7, 14))
    return np.nanquantile(diff, [.025, .975])


def animals():
    groups = defaultdict(list)
    seen = set()
    for row in read('rotifer_survival.csv'):
        if row['generation'] != 'F1':
            continue
        key = (row['strain'], row['maternal_age'])
        identity = key + (row['plate'], row['well'])
        assert identity not in seen
        seen.add(identity)
        groups[key].append(row)
    results = []
    rng = np.random.default_rng(20261214)
    for (strain, mother), group in sorted(groups.items()):
        plates = {row['plate'] for row in group}
        summary = rotifer_intervals(group)
        leave = [rotifer_intervals([row for row in group if row['plate'] != plate])
                 for plate in plates]
        diffs = [s['difference'] for s in leave if s is not None]
        lo, hi = conditional_rotifer_interval(group, rng)
        results.append(dict(strain=strain, mother=mother, n=len(group), plates=len(plates),
                            **summary, leave_plate_min=min(diffs, default=None),
                            leave_plate_max=max(diffs, default=None),
                            conditional_lo=lo, conditional_hi=hi,
                            difference_if_ambiguous_zero_is_death=rotifer_intervals(group, True)['difference']))
    save('animal_contrasts.csv', results)
    return results


def model():
    # Time in units of 1/lambda, common rate = 1-d(t); H is the integral of d.
    scenarios = [('rising', lambda t: 1., lambda t: 0., lambda t: t),
                 ('flat', lambda t: 0., lambda t: 0., lambda t: 0.),
                 ('declining', lambda t: 2*t, lambda t: 2., lambda t: t*t)]
    results = []
    for name, d, deriv, H in scenarios:
        def survival(t):
            return math.exp(-t) * (2-math.exp(-H(t)))
        def hazard(t):
            u = math.exp(-H(t))
            return 1-d(t)*u/(2-u)
        for k in range(1, 50):
            t = k/100
            eps = 1e-5
            u = math.exp(-H(t))
            slope = u*(2*d(t)**2-(2-u)*deriv(t))/(2-u)**2
            assert abs((hazard(t+eps)-hazard(t-eps))/(2*eps) - slope) < 1e-8
            assert abs(-(math.log(survival(t+eps))-math.log(survival(t-eps)))/(2*eps)-hazard(t)) < 1e-8
            assert (slope > 0)-(slope < 0) == {'rising':1,'flat':0,'declining':-1}[name]
        q1 = 1-survival(.25)/survival(0)
        q2 = 1-survival(.5)/survival(.25)
        results.append(dict(model=name, risk_first_quarter=q1, risk_second_quarter=q2, difference=q2-q1))
    save('mathematical_check.csv', results)
    return results


if __name__ == '__main__':
    for file, meta in json.loads((INPUT/'provenance.json').read_text()).items():
        assert hashlib.sha256((INPUT/file).read_bytes()).hexdigest() == meta['sha256']
    for section in (model, plants, animals):
        for row in section():
            print({k:round(v,5) if isinstance(v,float) else v for k,v in row.items()})
