from pathlib import Path
import zipfile,hashlib,csv,subprocess,sys
from PIL import Image
W=Path(__file__).parent
O=W.parent/'outputs/growing-networks'
readme="""Универсальность и различия в старении растущих сетей. Часть IV. 8 декабря 2026 г.
Основной отчёт — growth.pdf. Автономная версия с векторной графикой — growth.html. Отдельная схема — regimes.png. В previous/ приложена часть III для сравнения предпосылок. Нумерация формул и источников независима.

Как воспроизвести результаты
Распакуйте архив. Запустите python check.py (стандартная библиотека Python 3.10+, без -O). Программа читает observed.csv и перезаписывает три производные таблицы в своём каталоге. Числа в CSV записаны с десятичной точкой. Контрольный вывод дан в calculations.txt.

Данные и происхождение
observed.csv содержит 39 вручную отобранных табличных оценок. Это годовые вероятности смерти q при дожитии до указанного возраста. Поле rounding_half_width равно половине единицы последнего опубликованного разряда. Это допуск на округление, а не стандартная ошибка.
men, women — Social Security Administration, Annual Statistical Supplement 2025, таблица 4.C6, 2022 period life table, колонки Death probability. Возрасты 20–80 через 5 лет.
https://www.ssa.gov/policy/docs/statcomps/supplement/2025/4c.html
dogs — Teng et al., Scientific Reports 12, 6415 (2022), таблица 2, общая популяция домашних собак Великобритании, колонка годовой вероятности смерти, возрасты от 2 до 14 лет. Извлечены только числовые оценки, возраст представлен левой границей интервала.
https://doi.org/10.1038/s41598-022-10341-6
https://pmc.ncbi.nlm.nih.gov/articles/PMC9050668/
Лицензия статьи CC BY 4.0, https://creativecommons.org/licenses/by/4.0/

triples.csv — все 36 равноотстоящих троек в каждой группе. ratio = H(y)^2/(H(x)H(z)), H = -log(1-q). ratio_upper представляет максимально возможное отношение с учётом округления. factor и factor_rounding — нижние границы наилучшего множителя отклонения для этих трёх точек без поправки и с поправкой на округление. Значения не являются p-значениями. Зависимость троек, агрегирование и погрешность первичных данных не позволяют трактовать их число как число независимых отвержений.
extrapolation.csv — годовые накопленные риски и расчёт двух моделей. Для индексов 0,4,8 берутся наблюдения A,B,C. Первая модель A(C/A)^(j/8). Для второй z=(C-B)/(B-A), b=(B-A)/(z-1), прогноз A-b+b z^(j/4). Поле later равно единице на четырёх старших возрастах, использованных для оценки экстраполяции. Разбиение разведочное. Подгонки структурных параметров по возрастам смерти нет.
convergence.csv — исключительно модельные расчёты. case обозначает правило замены или пример с перекрытием из отчёта, n задаёт ε=1/n, t обозначает возраст. finite — результат расчёта для конечной модели, limit — теорема. Для перекрывающихся сечений используется униформизация с поглощением, шаг 0,01, скорость 3, 18 членов ряда. Два варианта роста рассчитаны по формуле выживания одного блока. Все ошибки сходимости относятся к сетке. Проверяется также пример неидентифицируемости на с. 9.

Проверка Lean
Из подготовленного проекта mathlib v4.24.0 с Lean 4.24.0 выполните lake env lean /абсолютный/путь/Growth.lean. Протокол с хешем исходника и списком аксиом находится в lean-check.txt. Проверены восемь утверждений. Это производная предельной интенсивности при заданных производных E и V, формула и знак кривизны, алгебра двух причин, нижняя граница множителя ошибки и три рациональные проверки. В последних использованы нижняя и верхняя оценки q ≤ −ln(1−q) ≤ q/(1−q), следующие из интеграла 1/(1−u) от 0 до q. Связь с исходными данными, доказательство сходимости и вероятностная модель изложены аналитически. Полной формализации нет.

Статус
Подтверждена условная математическая универсальность в пределах указанных предпосылок. Данные не содержат графов, скоростей перестройки или времени ремонта по особям. Объяснение межвидовых различий остаётся проверяемой гипотезой. Поиск литературы был целевым, приоритет результата не установлен.
"""
files='growth.pdf growth.html regimes.png Growth.lean lean-check.txt check.py observed.csv triples.csv extrapolation.csv convergence.csv calculations.txt'.split()
hashes=lambda:[hashlib.sha256((O/f).read_bytes()).digest() for f in files[-4:-1]]
start=hashes()
(O/'calculations.txt').write_bytes(subprocess.check_output([sys.executable,str(O/'check.py')]))
assert hashes()==start
for f,n in [('observed',39),('triples',108),('extrapolation',39),('convergence',2412)]:
 assert len(list(csv.DictReader((O/(f+'.csv')).open())))==n
s=(O/'lean-check.txt').read_text(encoding='utf8')
assert 'Exit 0' in s and 'sorry' not in s and s.count('depends on axioms')==8 and hashlib.sha256((O/'Growth.lean').read_bytes()).hexdigest() in s
with zipfile.ZipFile(O/'materials.zip','w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('README.txt',readme)
 for f in files:z.write(O/f,f)
 z.write(O.parent/'structural-criteria/criteria.pdf','previous/criteria.pdf')
with zipfile.ZipFile(O/'materials.zip') as z:assert z.testzip() is None
im=Image.open(O/'regimes.png');im.thumbnail((720,740));im.save(W/'g4preview.png')
print((O/'materials.zip').stat().st_size)

