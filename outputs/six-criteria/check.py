"""Reproduce the leaf and hearing counts. Python 3, standard library only."""
from collections import defaultdict, Counter
import csv
from datetime import date, timedelta
import hashlib
import io
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parent
NS = {'x': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
ORIGIN = date(1899, 12, 30)


def save(name, rows):
    with (ROOT / name).open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def read_leaves():
    path = ROOT / 'inputs' / '41467_2024_48814_MOESM15_ESM.zip'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == '4051a68856ea630ff17e5a5a2a51f51d717d772bab91aea7a80c48e0eddec7d7'
    with zipfile.ZipFile(path) as archive:
        inner = archive.read('Source Data/Fig1.xlsx')
    with zipfile.ZipFile(io.BytesIO(inner)) as workbook:
        strings = [''.join(t.itertext()) for t in ET.fromstring(workbook.read('xl/sharedStrings.xml'))]
        sheet = ET.fromstring(workbook.read('xl/worksheets/sheet3.xml'))
    records = []
    for row in sheet.findall('.//x:row', NS):
        data = {}
        for cell in row.findall('x:c', NS):
            v = cell.find('x:v', NS)
            if v is not None:
                data[cell.attrib['r'].rstrip('0123456789')] = (
                    strings[int(v.text)] if cell.get('t') == 's' else v.text)
        records.append(data)
    header = records.pop(0)
    assert [header[k] for k in 'ABDEF'] == ['Leaf_id','Emergence_date','Plant_id','Senesece_date','Longevity']
    assert len(records) == len({row['A'] for row in records}) == 3334
    by_plant = defaultdict(list)
    for row in records:
        born, end = int(row['B']), int(row['E'])
        assert end-born == int(row['F']) and end >= born
        by_plant[row['D']].append((born, end))
    return by_plant


def partition(identifier):
    return hashlib.sha256(('six-leaf-v1:' + identifier).encode()).digest()[0] % 2


def leaf_analysis(by_plant, strip_prefix=False, confirmed_dates=False):
    windows = defaultdict(lambda: [0, 0])
    total = Counter()
    complete_dates = defaultdict(set)
    visits = {t for records in by_plant.values() for born,end in records for t in (born,end)}
    for plant, records in by_plant.items():
        half = partition(plant[1:] if strip_prefix else plant)
        cohorts = defaultdict(list)
        for born, end in records:
            cohorts[born].append(end)
        for born, ends in cohorts.items():
            if len(ends) != 2:
                total['other_cohorts'] += 1
                continue
            total['pairs'] += 1
            if ends[0] == ends[1]:
                total['both_same_visit'] += 1
                end = ends[0]
                if any(b <= end and e > end+7 for b,e in records):
                    total['other_leaf_beyond_week'] += 1
                if (any(b <= end and e > end+7 for b,e in records)
                        and any(end < b <= end+28 for b,_ in records)):
                    total['other_leaf_and_new_leaf'] += 1
            for age in [28, 56]:
                start = born+age
                if min(ends) <= start:
                    continue
                if confirmed_dates and not (start in visits and start+7 in visits):
                    continue
                event = ends[0] == ends[1] and ends[0] <= start+7
                windows[half,start,age][0] += int(event)
                windows[half,start,age][1] += 1
                complete_dates[start].add((half,age))
    matched = sorted(t for t, cells in complete_dates.items() if len(cells) == 4)
    summary, dated = [], []
    for half in [0,1]:
        for t in matched:
            (h1,n1),(h2,n2) = windows[half,t,28], windows[half,t,56]
            dated.append(dict(half=half, start=(ORIGIN+timedelta(days=t)).isoformat(),
                              early_n=n1, early_events=h1, later_n=n2, later_events=h2,
                              difference=h2/n2-h1/n1))
        sub = [d for d in dated if d['half']==half]
        years = {d['start'][:4] for d in sub}
        leave = [mean(d['difference'] for d in sub if d['start'][:4] != y) for y in years]
        summary.append(dict(split='numeric_id' if strip_prefix else 'plant_id', half=half,
                            require_calendar_visits=confirmed_dates,
                            dates=len(sub), early_events=sum(d['early_events'] for d in sub),
                            early_n=sum(d['early_n'] for d in sub),
                            later_events=sum(d['later_events'] for d in sub),
                            later_n=sum(d['later_n'] for d in sub),
                            early_risk=mean(d['early_events']/d['early_n'] for d in sub),
                            later_risk=mean(d['later_events']/d['later_n'] for d in sub),
                            difference=mean(d['difference'] for d in sub),
                            leave_year_min=min(leave),leave_year_max=max(leave)))
    if not strip_prefix and not confirmed_dates:
        save('leaf_dates.csv',dated)
    return total, summary


def mouse_analysis():
    # Table 1, 16 kHz, left and right ear thresholds; 101 codes >100 dB SPL.
    # Animal-specific thresholds at P21, P25, P30, P40 respectively.
    mice = {'mutant': {383:[(75,75),(100,85),(101,90),(101,90)],
                       400:[(5,30),(15,15),(40,15),(15,35)],
                       406:[(45,10),(45,10),(50,50),(80,65)]},
            'control':{385:[(20,15),(15,10),(20,10),(15,10)],
                       411:[(10,10),(20,10),(10,10),(20,5)]}}
    rows = []
    ages = [21,25,30,40]
    for group, records in mice.items():
        for threshold in [50,60,70]:
            for i, (start,end) in enumerate(zip(ages,ages[1:])):
                eligible = [r for r in records.values() if max(r[i]) < threshold]
                events = sum(min(r[i+1]) >= threshold for r in eligible)
                rows.append(dict(group=group, threshold_db=threshold, age0=start, age1=end,
                                 eligible=len(eligible),new_bilateral=events))
    return rows


if __name__ == '__main__':
    plants = read_leaves()
    total, rows = leaf_analysis(plants)
    _, alternative = leaf_analysis(plants, strip_prefix=True)
    _, dated = leaf_analysis(plants, confirmed_dates=True)
    print('Plant IDs',len(plants),dict(total))
    save('leaf_summary.csv', rows+alternative+dated)
    print(rows+alternative+dated)
    save('mouse_summary.csv', mouse_analysis())
    print([x for x in mouse_analysis() if x['threshold_db']==60])
