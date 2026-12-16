from pathlib import Path as P
import json
p=P('outputs/viability')
w=[json.loads(s) for f in sorted(P('work').glob('search24_*.txt')) for s in f.read_text(encoding='utf8').splitlines() if s]
assert len(w)==len(set(x['id'] for x in w))==341
(p/'web.jsonl').write_text(''.join(json.dumps(x,ensure_ascii=False)+'\n' for x in w),encoding='utf8')
for name in ['central.txt','template.html']:
    f=p/name
    s=f.read_text(encoding='utf8').replace('Кифитца','Keyfitz')
    if name=='template.html' and 'value="finch"' not in s:
        s=s.replace('<option value="anchor">','<option value="finch">Цитируют проверку гипотезы Финча · 24</option><option value="anchor">')
        s=s.replace("s==='all'||s==='notes'","s==='all'||s==='finch'&&r[12].split(' · ').includes('finch')||s==='notes'")
        s=s.replace('<h2>Какие механизмы уже удалось проверить</h2>','<p>Истоки гипотезы обсуждаются в работах Калеба Финча. Для растений есть и прямой способ оценить обособленность модулей по тому, насколько связаны пути переноса воды между частями организма. <a href="https://press.uchicago.edu/ucp/books/book/chicago/L/bo3684707.html">Книга Финча</a> · [[finch09]] · [[sector]] · [[dieback]]</p><h2>Какие механизмы уже удалось проверить</h2>')
        s=s.replace('показатели темпа жизни','показатели темпа жизни').replace('Для поиска по неразобранным ссылкам','Для поиска по остальным ссылкам')
    f.write_text(s,encoding='utf8')
