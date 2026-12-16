from pathlib import Path
from PIL import Image
from pypdf import PdfReader
import zipfile,hashlib
W=Path(__file__).parent
O=W.parent/'outputs/reliability-extension'
p=PdfReader(O/'extension.pdf')
assert len(p.pages)==11
assert all(str(i+1).zfill(2) in x.extract_text()[:100] for i,x in enumerate(p.pages))
links={a.get_object().get('/A',{}).get('/URI','') for x in p.pages for a in x.get('/Annots',[])}
assert len(links)>=15
s=(O/'lean-check.txt').read_text(encoding='utf8')
assert 'Exit 0' in s and s.count('depends on axioms: [propext, Classical.choice, Quot.sound]')==11
assert hashlib.sha256((O/'Reliability.lean').read_bytes()).hexdigest() in s
for j in range(2):
 sheet=Image.new('RGB',(3*391,2*555),'#c3c4c5')
 for k in range(6):
  i=j*6+k+1
  if i>11:break
  sheet.paste(Image.open(W/f'nxqa-{i:02}.png').resize((388,551)),(391*(k%3),555*(k//3)))
 sheet.save(W/f'nxsheet{j}.png')
readme="""Продолжение доказательства по теории надёжности. 8 декабря 2026 г.
Основной текст — extension.pdf или автономная версия extension.html.
Файлы previous/ содержат предыдущую записку о максимальном потоке для сравнения предпосылок. Нумерация страниц и литературы в двух записках независима.
Запустите python checks.py в распакованном каталоге (Python 3.9+, без дополнительных пакетов). Скрипт перезапишет curves.csv и выведет параметры численного примера. Таблица содержит модельные величины. Поля S — вероятность дожития, h — интенсивность смерти, g — аналитическое приближение, fixed — фиксированное p, mixed — общая случайная вероятность отказа, shared_gate — общий обязательный узел. Все проверки используют синтетические параметры.
Reliability.lean содержит 11 алгебраических лемм. Для проверки выполните lake env lean /абсолютный/путь/Reliability.lean из подготовленного проекта mathlib v4.24.0 с Lean 4.24.0. В lean-check.txt приведены хеш, статус и список аксиом компилятора. Вероятностные конструкции, предельные переходы и дифференцирование математических ожиданий остаются обычными аналитическими доказательствами. Более ранние проекты Lean не менялись.
"""
with zipfile.ZipFile(O/'proofs.zip','w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('README.txt',readme)
 for f in ['extension.pdf','extension.html','Reliability.lean','lean-check.txt','checks.py','curves.csv']:z.write(O/f,f)
 for f in ['derivation.pdf','derivation.html','check.py','model_checks.csv']:z.write(O.parent/'network-law'/f,'previous/'+f)
with zipfile.ZipFile(O/'proofs.zip') as z:assert z.testzip() is None
print(len(p.pages),len(links),(O/'proofs.zip').stat().st_size)

