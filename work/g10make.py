from pathlib import Path
w=Path(__file__).parent
out=w.parent/'outputs/resource-law'
intro=(w.parent/'outputs/remodelling-law/report.py').read_text(encoding='utf8').split('from pathlib import Path')[0].replace(' IX ',' X ')
(out/'report.py').write_text(intro+(w/'g10body.py').read_text(encoding='utf8'),encoding='utf8')
(w/'print_g10.cjs').write_text((w/'print_g9.cjs').read_text(encoding='utf-8-sig').replace('remodelling-law','resource-law').replace('renewal.','resource.'),encoding='utf8')
(w/'g10qa.py').write_text((w/'g9qa.py').read_text(encoding='utf-8-sig').replace('remodelling-law','resource-law').replace('renewal.pdf','resource.pdf').replace('g9','g10').replace('==13','==11').replace('range(13)','range(11)').replace('5*632','4*632'),encoding='utf8')

