from pathlib import Path
W=Path(__file__).parent
O=W.parent/'outputs/stage-transfer'
s=(W/'g4note.py').read_text(encoding='utf8')
exec(s[s.index('css='):s.index('def cartoon(')].replace(' IV ',' VII '))
import inspect
s=(W/'g4note.py').read_text(encoding='utf8')
a=(W/'g3note.py').read_text(encoding='utf8')
style=css+'@media print{section:last-child .refs{font-size:9.55pt;line-height:1.29}}'
intro='css='+repr(style)+'\npages=[]\n'+s[s.index('def page('):s.index('def rows(')].replace(' IV ',' VII ')+a[a.index('def eq('):a.index('def plot(')]
f=O/'report.py'
f.write_text(intro+(W/'g7body.py').read_text(encoding='utf8'),encoding='utf8')
exec(compile(f.read_text(encoding='utf8'),str(f),'exec'),{'__file__':str(f)})


