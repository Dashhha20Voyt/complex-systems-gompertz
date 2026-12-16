from pathlib import Path as P
a=P('outputs/structural-rates');b=P('outputs/joint-failure')
s=(a/'predict.py').read_text();p=s[s.index('def gaps'):s.index('plants();coral()')].replace("for col,name in [('# Rosettes','rosettes'),('Total Leaf #','leaves')]", "for col,name in [('# Rosettes','rosettes')]").replace("        run('Plantago',name+'_continuous','F',g,h)","").replace("[('area',1),('radius',.5)]","[('area',1)]").replace("[('volume',1),('length',1/3)]","[('volume',1)]").replace("        run(sp,'sqrt_crown','F',v,h,.5)","")
(b/'panels.py').write_text(s[s.index('import pandas'):s.index('def run')]+p)
for n in ['models.py','layout.py','rates.csv','scores.csv','groups.csv','curves.csv','dryad.json','fia.json','inputs.zip','OR.csv.gz','WA.csv.gz']:
 (b/(('old_' if n.endswith('.csv') else '')+n)).write_bytes((a/n).read_bytes())
P('work/print_g27.cjs').write_text(P('work/print_g26.cjs').read_text().replace('structural-rates','joint-failure').replace('rates.','joint.'))

