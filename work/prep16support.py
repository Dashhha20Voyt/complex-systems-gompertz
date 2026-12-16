from pathlib import Path
import json
src=Path('outputs/trees-animals')
out=Path('outputs/reserve-test')
base=(src/'prepare12.py').read_text(encoding='utf-8-sig')
body=base[:base.index('def trees(k):')]+base[base.index('def mice():'):base.index("if __name__=='__main__':")]
body+="""
if __name__ == '__main__':
 get()
 data = pd.concat([mice(), human('G'), human('H')], ignore_index=True)
 data.to_csv(P/'analysis16_mammals.csv',index=False)
"""
(out/'mammals.py').write_text(body.replace("O/'downloaded.json'","O/'mammal_downloads.json'"),encoding='utf8')
for name in ['urls','hashes']:
 d=json.loads((src/(name+'.json')).read_text())
 d={k:v for k,v in d.items() if not k.endswith(('_PLOT.zip','_TREE.zip'))}
 (out/(name+'.json')).write_text(json.dumps(d,indent=2))
for n in ['order','transfer','diagnostics']:
 f=out/(n+'.py')
 f.write_text(f.read_text().replace('analysis12.csv','analysis16_mammals.csv'),encoding='utf8')
(out/'requirements.txt').write_text((src/'requirements.txt').read_text().split('openpyxl')[0].strip()+'\n')

