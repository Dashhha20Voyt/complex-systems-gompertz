from pathlib import Path
import zipfile,hashlib,csv,subprocess,sys
from PIL import Image
W=Path(__file__).parent
O=W.parent/'outputs/overlap-law'
readme="""Когда общие узлы меняют закон смертности. Часть V, 8 декабря 2026 г.
Текст и доказательства в overlap.pdf и автономном overlap.html. В previous/ находится часть IV. Ссылки и обозначения относятся к каждой части отдельно. example.html и example.png иллюстрируют точное решение для конечных сетей без ремонта. Схема условная, формула доступна в раскрываемом разделе HTML и в examples.py. Иллюстрация и все сетевые примеры модельные.

Для воспроизведения запустите python checks.py из распакованного архива (стандартная библиотека Python 3.10+, без -O). Программа перезапишет три вычисленных CSV рядом с собой. Контрольный вывод в calculations.txt. Скрипт python examples.py отдельно создаёт example_curves.csv для иллюстрации.
graphs.csv даёт точное выживание в t=1 для трёх семейств и вычисляет B по списку сечений. Индекс n задаёт ε=1/n. В первой сети одна пересекающаяся группа из n пар и n²−n раздельных пар. Во второй n независимых групп по n пар. В третьей n² независимых групп по n троек с общей парой в каждой группе.
curves.csv содержит расчёт для n групп с n периферическими каналами в каждой, ε=1/n, f=1, c=A=1. finite — численное решение уравнений конечной цепи с поглощением, survival — вероятность дожития. Метод униформизации, шаг 0,025, скорость 2+nμ. limit — теорема 2, интегрирование уравнения для W методом Рунге — Кутты 4-го порядка. weak_overlap — предсказание для другой архитектуры без существенного перекрытия. Проверка при μ=0 использует точное выживание. Погрешности приводятся на сетке. Дополнительно проверены сравнения для W на 36 сочетаниях параметров.
bounds.csv содержит максимальное отношение R с учётом округления для трёх возрастов x,y,z и минимальное отношение H(b)/H(a) для пары a,b. factor_positive и factor_nonpositive — нижние границы худшего из множителей относительного расхождения в этих точках при указанных знаках α. В расчёте нет подгонки структурных параметров, значений p статистического теста или оценок выборочной неопределённости. Проверяется совместимость точечных таблиц с предельным семейством одинаковых групп. Используются только строки observed.csv для приведённых в отчёте возрастов, остальные сохранены для сопоставления с частью IV.
observed.csv содержит выбранные годовые вероятности смерти q при дожитии до возраста age. rounding_half_width — половина последнего разряда.
men, women — Social Security Administration, Annual Statistical Supplement 2025, таблица 4.C6, 2022 period life table, колонки Death probability. Возрасты 20–80 через 5 лет.
https://www.ssa.gov/policy/docs/statcomps/supplement/2025/4c.html
dogs — Teng et al., Scientific Reports 12, 6415 (2022), таблица 2, общая популяция домашних собак Великобритании. Возрасты от 2 до 14 лет. Извлечены годовые вероятности смерти, возраст представлен левой границей интервала.
https://doi.org/10.1038/s41598-022-10341-6
Лицензия статьи CC BY 4.0, https://creativecommons.org/licenses/by/4.0/

Lean 4.24.0 и mathlib v4.24.0. В подготовленном проекте выполните lake env lean /абсолютный/путь/Overlap.lean. Протокол с SHA256 исходника и списком аксиом находится в lean-check.txt. Проверены 11 отдельных утверждений о суммах, группировке, повторном учёте, производных и неравенствах. Для числовых проверок достаточно q ≤ −ln(1−q) ≤ q/(1−q) по интегрированию 1/(1−u). Вывод вероятностных пределов, свойство положительной связи, предельные переходы, связь с эмпирическими данными и полные доказательства теорем не формализованы. Аналитические доказательства приведены в отчёте. Независимой рецензии не было. Литература подобрана по теме, приоритет не установлен.
"""
(O/'examples.py').write_text("""import csv,math as m
from pathlib import Path
def h(t,L):
    u=m.exp(-.1*t);v=m.exp(-.1*L*t)
    return (100/L)*.1*(u*(1-v)+L*v*(1-u))/(1-(1-u)*(1-v))
with Path(__file__).with_name('example_curves.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['t','L1','L10','L100'])
    for j in range(401):w.writerow([j/100,*[h(j/100,L) for L in (1,10,100)]])
""",encoding='utf8')
subprocess.check_call([sys.executable,str(O/'examples.py')])
digest=lambda:[hashlib.sha256((O/f).read_bytes()).digest() for f in ('graphs.csv','curves.csv','bounds.csv')]
old=digest()
(O/'calculations.txt').write_bytes(subprocess.check_output([sys.executable,str(O/'checks.py')]))
assert digest()==old
for f,n in [('observed',39),('graphs',12),('curves',1288),('bounds',3),('example_curves',401)]:
 assert len(list(csv.DictReader((O/(f+'.csv')).open())))==n
s=(O/'lean-check.txt').read_text(encoding='utf8')
assert 'Exit 0' in s and 'sorry' not in s and s.count("'Overlap.")==11 and hashlib.sha256((O/'Overlap.lean').read_bytes()).hexdigest() in s
files='overlap.pdf overlap.html example.png example.html examples.py example_curves.csv Overlap.lean lean-check.txt checks.py observed.csv graphs.csv curves.csv bounds.csv calculations.txt'.split()
with zipfile.ZipFile(O/'materials.zip','w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('README.txt',readme)
 for f in files:z.write(O/f,f)
 z.write(O.parent/'growing-networks/growth.pdf','previous/growth.pdf')
with zipfile.ZipFile(O/'materials.zip') as z:assert z.testzip() is None
print((O/'materials.zip').stat().st_size)
im=Image.open(O/'example.png');im.thumbnail((540,640));im.save(W/'g5preview.png')

