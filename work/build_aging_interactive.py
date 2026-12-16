from pathlib import Path
d=Path('outputs/mathematical-lectures')
s=(d/'lectures.html').read_text(encoding='utf8').split('<body>')[1].split('</body>')[0]
t=Path('work/aging-interactive-template.html').read_text(encoding='utf8')
assert s.count('<section ')==52 and s.count('data:image')==13
(d/'aging-interactive.html').write_text(t.replace('__BOOK__',s),encoding='utf8')
