"""Recompute the plant warning test and the fly age contrasts using the standard library.

Plant source: Quarles & Roach, https://doi.org/10.5061/dryad.0v9n6j4
Fly source: https://pmc.ncbi.nlm.nih.gov/articles/PMC8301005/, §3.5–3.6, Figs 4 & 6.
Run with python outputs/function-duration/check.py from any working directory.
"""

import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean


HERE = Path(__file__).resolve().parent
PLANTS = HERE.parent / 'organism-history' / 'inputs' / 'Quarles_Size and Physiology Data.csv'


def load_plants():
    # The tab-delimited archive contains a second, unrelated column also named Month.
    # Stop at the empty header preceding the embedded month legend.
    histories = defaultdict(dict)
    with PLANTS.open(encoding='utf-8-sig', newline='') as source:
        raw = csv.reader(source, delimiter='\t')
        header = next(raw)
        header = header[:header.index('')]
        for values in raw:
            if not values or not values[1].isdigit():
                continue
            row = dict(zip(header, values))
            visits = histories[row['Individual']]
            month = int(row['Month'])
            assert month not in visits
            visits[month] = row
    return histories


def assess_plants(histories, last_month=12):
    monthly = defaultdict(Counter)
    excluded = []
    for plant, visits in histories.items():
        months = sorted(visits)
        deaths = [m for m in months if visits[m]['Mortality'] == 'dead']
        if deaths and any(visits[m]['Mortality'] == 'alive' for m in months if m > deaths[0]):
            excluded.append(plant)
            continue
        for m in months:
            current, following = visits[m], visits.get(m + 1)
            if m >= last_month or current['Mortality'] != 'alive' or not following:
                continue
            if following['Mortality'] not in {'dead', 'alive'}:
                continue
            group = (current['Block'][0], current['Competition Treatment'], current['Age'], m)
            c = monthly[group]
            c['known_next_status'] += 1
            if current['Total Leaf #'] in {'', '.'}:
                c['missing_leaf_count'] += 1
                c['deaths_missing_leaf_count'] += following['Mortality'] == 'dead'
                continue
            warning = float(current['Total Leaf #']) == 0
            death = following['Mortality'] == 'dead'
            c.update({'assessed': 1, 'warnings': int(warning), 'deaths': int(death),
                      'warned_deaths': int(warning and death)})
    return monthly, excluded


def write_year(histories, excluded):
    # Calendar-confirmed endpoints: May 2016 (month 0) to May 2017 (month 12).
    groups = defaultdict(Counter)
    for plant, visits in histories.items():
        if plant in excluded:
            continue
        initial, final = visits[0], visits[12]
        if initial['Mortality'] != 'alive' or final['Mortality'] not in {'alive', 'dead'}:
            continue
        group = (initial['Block'][0], initial['Competition Treatment'], initial['Age'])
        groups[group].update({'n': 1, 'dead': int(final['Mortality'] == 'dead')})
    with (HERE / 'plant_year.tsv').open('w', encoding='utf-8', newline='') as dest:
        writer = csv.writer(dest, delimiter='\t')
        writer.writerow(['block', 'competition', 'entry_age_years', 'plants', 'deaths_at_12_months'])
        for (block, treatment, age), c in sorted(groups.items()):
            writer.writerow([block, treatment, 1 if age == 'young' else 6, c['n'], c['dead']])


def write_plants(monthly):
    summary = defaultdict(list)
    for (block, treatment, age, month), counts in monthly.items():
        summary[(block, treatment, age)].append((month, counts))
    fields = ['known_next_status', 'missing_leaf_count', 'deaths_missing_leaf_count',
              'assessed', 'warnings', 'deaths', 'warned_deaths']
    with (HERE / 'plant_blocks.tsv').open('w', encoding='utf-8', newline='') as dest:
        writer = csv.writer(dest, delimiter='\t')
        writer.writerow(['block', 'competition', 'entry_age_years', *fields,
                         'months', 'mean_month_warning_pct', 'mean_month_death_pct'])
        for (block, treatment, age), entries in sorted(summary.items()):
            pooled = sum((c for _, c in entries), Counter())
            measured = [c for _, c in entries if c['assessed']]
            standardized = [100 * mean(c[k] / c['assessed'] for c in measured)
                            for k in ('warnings', 'deaths')]
            writer.writerow([block, treatment, 1 if age == 'young' else 6,
                             *(pooled[f] for f in fields), len(measured),
                             *(round(v, 3) for v in standardized)])
    return sum((c for (b, _, _, _), c in monthly.items() if b == '3'), Counter())


def fly_comparisons():
    # Observed proportions of males lacking movement 5 h after relief. Percentages
    # reported as ranges are retained. The source does not supply raw values for all cells.
    with (HERE / 'fly_groups.tsv').open(encoding='utf-8') as source:
        groups = list(csv.DictReader(source, delimiter='\t'))
    by_condition = defaultdict(dict)
    for group in groups:
        key = (group['line'], group['flow'], group['hours'])
        by_condition[key][group['age_days']] = (float(group['pct_low']), float(group['pct_high']))
    for (line, flow, hours), ages in by_condition.items():
        ordered = sorted(ages, key=lambda a: int(a.split('-')[0]))
        young, old = ages[ordered[0]], ages[ordered[-1]]
        print(f'{line} {flow} {hours} h: old minus young [{old[0]-young[1]:.1f}, '
              f'{old[1]-young[0]:.1f}] percentage points (reported proportions)')


if __name__ == '__main__':
    histories = load_plants()
    monthly, excluded = assess_plants(histories)
    write_year(histories, excluded)
    totals = write_plants(monthly)
    print('Plant individuals:', len(histories), 'excluded for inconsistent status:', sorted(excluded))
    print('Block 3:', dict(totals))
    for b in sorted({key[0] for key in monthly}):
        c = sum((v for k, v in monthly.items() if k[0] == b), Counter())
        print(f"Block {b}: {c['warned_deaths']}/{c['deaths']} deaths with measured leaves flagged")
    extended, _ = assess_plants(histories, last_month=13)
    extra = sum((v for k, v in extended.items() if k[0] == '3'), Counter())
    print('Block 3, including the final visit absent from the calendar legend:', dict(extra))
    fly_comparisons()
