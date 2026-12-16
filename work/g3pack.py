from pathlib import Path
import zipfile,hashlib,csv
from PIL import Image
O=Path(__file__).parent.parent/'outputs/structural-criteria'
readme="""Строение системы и возрастная смертность. Часть III. 8 декабря 2026 г.
Текст с аналитическими доказательствами и ссылками — criteria.pdf или автономный criteria.html.
networks.png показывает обе сети и их модельные кривые. Наблюдений за организмами в расчётах нет.

Воспроизведение
Распакуйте архив. Запустите python check_graphs.py и python block_limit.py в Python 3.10+ без дополнительных библиотек и без флага -O. Скрипты проверяют равенства через assert и перезаписывают соответствующие CSV рядом с собой. Десятичный разделитель — точка.
check_graphs.py перебирает все 256 состояний каждой сети, сопоставляет достижимость и логические выражения, считает свойства графов и производные с точной рациональной арифметикой. Траектории считаются численно методом униформизации. В коде вершины 0 и 1 — S и T. Бит 0 соответствует первому ребру в списке.
counts.csv содержит число живых состояний при k исправных рёбрах и суммы структурных признаков без весов. В обозначениях таблиц B означает K в тексте. B_sum — сумма K, B2_sum — сумма K². Буква B в поле graph обозначает вторую сеть.
initial.csv даёт точные дроби при p=13/20, δ=μ=1. H — вероятность начальной работоспособности, h — интенсивность смерти, E_D и E_R — средние D и R, var_B — дисперсия K, h_prime — производная h, mu_critical — порог μ при данном составе группы.
curves.csv содержит траектории, S — доля доживших в изначально жизнеспособной группе, t — модельное время.
block_limit.py решает уравнения для состояний 1,…,n одного блока с поглощением в нуле. Суммарная скорость потери при k рабочих элементах равна kδ, ремонта — (n−k)μ. Независимость даёт интенсивность системы на шкале s как Mₙ/n, умноженное на интенсивность одного блока в t=s/n. В blocks.csv столбцы h_scaled, limit, relative_error — эта величина, предельное выражение из теоремы 1 и их отношение минус единица. Параметры δ=1, p=1/2, Mₙ=2ⁿ. Числа в таблице отчёта округлены по модулю максимального отклонения на сетке.

Lean 4.24.0 и mathlib v4.24.0
Запустите lake env lean /абсолютный/путь/GraphCheck.lean в подготовленном проекте mathlib указанной версии. В lean-check.txt указаны SHA256 исходника, статус и аксиомы семи утверждений.
Формально проверены тождество полиномов, два конечных перебора для булевых функций, знаки алгебраических выражений, три условных алгебраических вывода. Перевод графов в эти функции проверяется также Python. Вывод формулы входящих весов дан на с. 6. Вероятностная модель, предельные переходы, спектральный аргумент и достаточность признаков доказаны аналитически. Это частичная формализация.
"""
s=(O/'lean-check.txt').read_text(encoding='utf8')
assert 'Exit 0' in s and s.count('depends on axioms')==7 and hashlib.sha256((O/'GraphCheck.lean').read_bytes()).hexdigest() in s
for name,n in [('blocks',3216),('curves',802),('counts',18),('initial',2)]:
 assert len(list(csv.DictReader((O/(name+'.csv')).open())) )==n
with zipfile.ZipFile(O/'materials.zip','w',zipfile.ZIP_DEFLATED) as z:
 z.writestr('README.txt',readme)
 for f in 'criteria.pdf criteria.html networks.png GraphCheck.lean lean-check.txt check_graphs.py block_limit.py blocks.csv curves.csv counts.csv initial.csv'.split():z.write(O/f,f)
with zipfile.ZipFile(O/'materials.zip') as z:assert z.testzip() is None
im=Image.open(O/'networks.png');im.thumbnail((720,800));im.save(O.parent.parent/'work/g3preview.png')
print((O/'materials.zip').stat().st_size)

