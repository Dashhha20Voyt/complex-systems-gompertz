"""Build a concise Russian mathematical report and a reproducible evidence bundle."""
import csv
import hashlib
import html
import io
import json
import pathlib
import re
import shutil
import sys
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'work' / 'gompertz-report-deps'))
sys.stdout.reconfigure(encoding='utf-8')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pypdfium2 as pdfium
from PIL import Image as PILImage, ImageOps, ImageDraw
from pypdf import PdfReader
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, PageBreak, Table, TableStyle,
    KeepTogether, Flowable,
)

OUT = ROOT / 'outputs' / 'gompertz-universality-v2'
TMP = ROOT / 'tmp' / 'pdfs' / 'gompertz-universality-v2'
OUT.mkdir(parents=True, exist_ok=True)
TMP.mkdir(parents=True, exist_ok=True)
FIG = OUT / 'figures'
FIG.mkdir(exist_ok=True)
manifest = json.loads((OUT / 'sources.json').read_text(encoding='utf-8'))
sources = manifest['sources']

for name, file in [('TimesRU', 'times.ttf'), ('TimesRUBold', 'timesbd.ttf'),
                   ('TimesRUItalic', 'timesi.ttf'), ('TimesRUBoldItalic', 'timesbi.ttf')]:
    pdfmetrics.registerFont(TTFont(name, 'C:/Windows/Fonts/' + file))
pdfmetrics.registerFontFamily('TimesRU', normal='TimesRU', bold='TimesRUBold',
                             italic='TimesRUItalic', boldItalic='TimesRUBoldItalic')
pdfmetrics.registerFont(TTFont('MathSymbols',str(ROOT / 'work' / 'gompertz-report-deps' /
    'matplotlib' / 'mpl-data' / 'fonts' / 'ttf' / 'STIXGeneral.ttf')))

def pdf_text(text):
    # These two characters are absent in the Windows Times New Roman face.
    for character in ['\u223c','\u226a']:
        text = text.replace(character, '<font name="MathSymbols">'+character+'</font>')
    return text

PAGE_W, PAGE_H = A4
MARGIN = 48
WIDTH = PAGE_W - 2 * MARGIN
styles = {
    'body': ParagraphStyle('Body', fontName='TimesRU', fontSize=11.4, leading=15.0,
                           alignment=TA_JUSTIFY, spaceAfter=7),
    'small': ParagraphStyle('Small', fontName='TimesRU', fontSize=9.3, leading=11.7,
                            alignment=TA_LEFT, spaceAfter=5),
    'title': ParagraphStyle('Title', fontName='TimesRUBold', fontSize=21, leading=25,
                            alignment=TA_LEFT, spaceAfter=10),
    'subtitle': ParagraphStyle('Subtitle', fontName='TimesRU', fontSize=10, leading=13,
                               textColor=colors.HexColor('#49616b'), spaceAfter=12),
    'h1': ParagraphStyle('H1', fontName='TimesRUBold', fontSize=14.4, leading=18,
                         textColor=colors.HexColor('#174b5b'), spaceAfter=10),
    'h2': ParagraphStyle('H2', fontName='TimesRUBold', fontSize=11.6, leading=15,
                         spaceBefore=5, spaceAfter=5),
    'cell': ParagraphStyle('Cell', fontName='TimesRU', fontSize=10.2, leading=12.6,
                           spaceAfter=0),
    'caption': ParagraphStyle('Caption', fontName='TimesRU', fontSize=9.0, leading=11.2,
                              spaceAfter=7),
    'ref': ParagraphStyle('Ref', fontName='TimesRU', fontSize=8.8, leading=10.7,
                          spaceAfter=5),
}
plt.rcParams.update({'font.family':'DejaVu Sans', 'mathtext.fontset':'stix',
                     'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False})

eq_counter = 0
def formula(tex, size=16, max_width=WIDTH-22):
    global eq_counter
    eq_counter += 1
    path = TMP / ('report-eq-' + str(eq_counter) + '.png')
    figure = plt.figure(figsize=(10, 0.55), dpi=220)
    figure.text(0.5, 0.5, '$' + tex + '$', ha='center', va='center', fontsize=size)
    figure.savefig(path, dpi=220, bbox_inches='tight', pad_inches=.07, transparent=True)
    plt.close(figure)
    with PILImage.open(path) as im:
        w, h = im.size
    # The rendered fontsize is measured in points; 220 image pixels equal one inch.
    dw, dh = w*72/220, h*72/220
    if dw > max_width:
        dh *= max_width/dw
        dw = max_width
    result = Image(str(path), width=dw, height=dh)
    result.hAlign = 'CENTER'
    return result

class Formula(Flowable):
    def __init__(self, tex, number=None, size=16):
        super().__init__()
        self.img = formula(tex, size=size, max_width=WIDTH-45)
        self.number = number
        self.width = WIDTH
        self.height = self.img.drawHeight + 11
    def draw(self):
        self.img.drawOn(self.canv, (WIDTH-self.img.drawWidth)/2, 6)
        if self.number:
            self.canv.setFont('TimesRU', 10)
            self.canv.drawRightString(WIDTH, self.height/2-3, '('+str(self.number)+')')

pages = []
def page(title):
    p = {'title':title, 'blocks':[]}
    pages.append(p)
    return p['blocks']
def p(blocks, text, style='body'):
    blocks.append({'kind':'text', 'text':text, 'style':style})
def h(blocks, text):
    p(blocks, text, 'h2')
def eq(blocks, tex, number=None, size=16):
    blocks.append({'kind':'eq','tex':tex,'number':number,'size':size})

b = page('Когда сложные системы следуют закону Гомперца')
p(b, 'Short Technical Report · рабочая версия · 25 ноября 2026 года', 'subtitle')
p(b, '<b>Аннотация.</b> Разные механизмы старения могут создавать одинаковый '
     'экспоненциальный рост интенсивности отказа: усиление повреждений, истощение '
     'резервов и увеличение вероятности редкого опасного события. Сопоставлены три '
     'приложенные статьи и близкие модели. Для редкого независимого маркирования '
     'дана общая предельная теорема и точный критерий Гомперца внутри класса с '
     'самоусредняющейся экспозицией. Сложность системы и сам факт первого достижения '
     'порога не обеспечивают этот закон: нужны условия на динамику и отбор выживших.')
h(b, '1. Общий математический язык')
p(b, 'Пусть <i>T</i> — время первого отказа. Выживаемость — вероятность работать '
     'после возраста <i>t</i>; плотность описывает отказы среди исходной популяции, '
     'а интенсивность — среди ещё работающих систем:')
eq(b, r'S(t)=\mathbb{P}(T>t),\qquad f(t)=-S^{\prime}(t),\qquad h(t)=\frac{f(t)}{S(t)}.',1)
p(b, 'При абсолютно непрерывном распределении и <i>S</i>(0)=1 отсюда следует:')
eq(b, r'S(t)=\exp\!\left[-\int_0^t h(u)\,du\right].',2)
p(b, 'Гомперц означает постоянную положительную относительную скорость роста '
     '<i>интенсивности</i>, а не плотности времени жизни:')
eq(b, r'h(t)=Ae^{bt}\quad\Longrightarrow\quad S(t)=\exp\!\left[-\frac{A}{b}(e^{bt}-1)\right],'
      r'\qquad A,b>0.',3,15)
h(b, 'Две возможности получить экспоненциальный риск')
p(b, 'Если потенциальные испытания образуют пуассоновский процесс с '
     'детерминированной интенсивностью <i>ν</i>(<i>t</i>), а каждое независимо '
     'опасно с вероятностью <i>p</i>(<i>t</i>), прореживание даёт точное равенство '
     '<i>h</i>(<i>t</i>)=<i>ν</i>(<i>t</i>)<i>p</i>(<i>t</i>). Поэтому риск '
     'может расти из-за увеличения числа возможностей отказа или вероятности '
     'провала защиты при каждой возможности. Для непуассоновских испытаний одной '
     'средней частоты недостаточно [6].')
p(b, '<b>Объединяющий тезис.</b> Требуется вывести экспоненциальный рост '
     'эффективного потока опасных событий из правил модели. Его предварительное '
     'задание лишь воспроизводит формулу Гомперца. Универсальность относится к '
     'классу механизмов и режиму параметров, в фиксированной физической шкале времени.')

b = page('2. Что показывают три приложенные статьи')
h(b, 'Nielsen и соавторы, 2024: взаимозависимые отказы [1]')
p(b, 'Пусть <i>x</i>(<i>t</i>) — доля отказавших подсистем. В приближении '
     'среднего поля усиление повреждений даёт логистическую динамику; риск смерти '
     'отдельно предполагается пропорциональным этой доле. При <i>x</i>≪1 '
     'ограниченность числа компонентов ещё несущественна:')
eq(b, r'x^{\prime}=bx(1-x),\qquad h=\kappa x,\qquad '
      r'x(t)\ll1\ \Longrightarrow\ h(t)\approx\kappa x_0e^{bt}.',4,15)
p(b, 'Экспонента возникает из обратной связи «повреждения создают новые повреждения». '
     'При насыщении логистики риск приближается к плато. Начальное '
     '<i>x</i><sub>0</sub> должно быть достаточно мало для нужного интервала возрастов; '
     'связь риска с долей отказов — существенное допущение, а не следствие сложности.')
h(b, 'Ledberg, 2020: очередь повреждений и ремонт [2]')
p(b, 'Повреждения приходят со скоростью <i>λ</i>, ремонтируются со скоростью '
     '<i>μ</i>(<i>t</i>)=<i>μ</i><sub>0</sub>−<i>βt</i>. Для '
     'квазистационарной M/M/1-очереди вероятность опасного превышения '
     '<i>Q</i>≥<i>θ</i> равна (<i>λ</i>/<i>μ</i>)<sup><i>θ</i></sup>; '
     'интенсивность смерти предполагается пропорциональной этой вероятности. '
     'При <i>Δ</i>=<i>μ</i><sub>0</sub>−<i>λ</i> и малом '
     '(<i>Δ</i>−<i>βt</i>)/<i>λ</i>:')
eq(b, r'\log h(t)=\log\kappa-\theta\log\!\left(1+\frac{\Delta-\beta t}{\lambda}\right)'
      r'\approx\log\kappa-\frac{\theta\Delta}{\lambda}+\frac{\theta\beta}{\lambda}t.',5,14)
p(b, 'Нужны устойчивость очереди <i>μ</i>(<i>t</i>)&gt;<i>λ</i>, медленное изменение '
     'ремонта по сравнению с релаксацией и контроль разложения. Расширение на '
     'общие очереди использует приближение тяжёлого трафика. Это интенсивность '
     'убийства при опасном состоянии; она не тождественна поглощению при первом '
     'пересечении порога.')
h(b, 'Vural–Morrison–Mahadevan: зависимая сеть [3]')
p(b, 'Локальные повреждения и ремонты распространяются через зависимости между '
     'компонентами. Конечная сеть медленно теряет работоспособность и затем '
     'коллапсирует. Симуляции и приближённый анализ дают гомперцевский участок '
     'и позднее плато. Приложенный препринт 2013 года связан с публикацией 2014 года; '
     'это одна линия модели, а не два независимых подтверждения.')
p(b, '<b>Что означает фотография автомобилей.</b> Это рис. S.1 на стр. 8 '
     'препринта: Toyota и Chevrolet 1980 года. Красным подогнана <i>сетевая модель</i>, '
     'а не чистая функция <i>Ae</i><sup><i>bt</i></sup>. Изгиб и насыщение кривых '
     'согласуются с обсуждаемым авторами выходом из гомперцевского режима. '
     'Численное сравнение с альтернативными законами на исходных данных здесь не проводилось.', 'small')

b = page('3. Общая предельная теорема')
p(b, 'Пусть <i>K</i><sub>n</sub>(<i>t</i>) — измеримый, неубывающий счётчик '
     'потенциальных событий с правонепрерывными траекториями, конечный на конечных временах, '
     '<i>K</i><sub>n</sub>(0)=0. События могут зависеть друг от друга и иметь память. '
     'Каждое независимо получает опасную метку с вероятностью '
     '<i>ε</i><sub>n</sub>→0; метки независимы от всей траектории счётчика. '
     'Сам счётчик строится без остановки при первой опасной метке.')
eq(b, r'S_n(t)=\mathbb{E}(1-\varepsilon_n)^{K_n(t)}.',6)
p(b, '<b>Теорема.</b> Если при каждом фиксированном <i>t</i> накопленная экспозиция '
     '<i>ε</i><sub>n</sub><i>K</i><sub>n</sub>(<i>t</i>) сходится по вероятности к '
     'конечной случайной величине <i>H</i>(<i>t</i>), то')
eq(b, r'\varepsilon_nK_n(t)\longrightarrow H(t)\ \mathrm{in\ probability}'
      r'\quad\Longrightarrow\quad S_n(t)\longrightarrow\mathbb{E}e^{-H(t)}.',7,15)
p(b, '<b>Доказательство.</b> Для достаточно больших <i>n</i> имеем '
     '0≤<i>ε</i><sub>n</sub>&lt;1, и оценка логарифма даёт')
eq(b, r'-\frac{\varepsilon_nK_n}{1-\varepsilon_n}'
      r'\leq K_n\log(1-\varepsilon_n)\leq-\varepsilon_nK_n.',None,16)
p(b, 'При почти наверное сходимости обе границы сходятся к −<i>H</i>. '
     'Экспоненцирование даёт поточечный предел условной выживаемости; она лежит '
     'в [0,1], поэтому мажорируемая сходимость даёт (7). При сходимости по '
     'вероятности из любой подпоследовательности выделяется почти наверное '
     'сходящаяся подподпоследовательность. Применяем доказанное и '
     'подпоследовательностный критерий сходимости чисел. Моментные условия не нужны.')
h(b, 'Точный критерий внутри класса с самоусреднением')
p(b, 'Если предел <i>H</i>(<i>t</i>) неслучаен, то <i>S</i>=exp(−<i>H</i>). '
     'При <i>c</i>, <i>b</i>&gt;0 инъективность экспоненты даёт точный критерий:')
eq(b, r'S(t)=\exp[-c(e^{bt}-1)]\quad\Longleftrightarrow\quad H(t)=c(e^{bt}-1).',8,15)
p(b, 'Содержательное достаточное условие: <i>H</i>(0)=0, <i>H′</i>=<i>r</i>, '
     '<i>r</i>(0)=<i>A</i>&gt;0 и <i>r′</i>=<i>br</i>, <i>b</i>&gt;0. '
     'Действительно, (exp(−<i>bt</i>)<i>r</i>)′=0, откуда '
     '<i>r</i>=<i>A</i>exp(<i>bt</i>) и '
     '<i>H</i>=(<i>A</i>/<i>b</i>)(exp(<i>bt</i>)−1). Получается (3). '
     'Это условная теорема для класса счётчиков, не классификация всех FPT.')
h(b, 'Пример, в котором экспонента выведена из динамики')
p(b, 'В процессе Юла из <i>n</i> исходных частиц каждая рождает с постоянной '
     'интенсивностью <i>b</i>, а каждое рождение опасно с вероятностью '
     '<i>ε</i><sub>n</sub>=<i>c</i>/(<i>n</i>+<i>c</i>). Для одной линии '
     'обратное уравнение <i>q′</i>=<i>b</i>[(1−<i>ε</i><sub>n</sub>)<i>q</i><sup>2</sup>−<i>q</i>], '
     '<i>q</i>(0)=1 даёт <i>q</i>=[1+<i>ε</i><sub>n</sub>(exp(<i>bt</i>)−1)]<sup>−1</sup>. '
     'Независимость исходных линий даёт точную выживаемость конечной системы:')
eq(b, r'S_n(t)=\left[1+\frac{c}{n+c}(e^{bt}-1)\right]^{-n}'
      r'\longrightarrow\exp[-c(e^{bt}-1)].',None,16)

b = page('4. Как сопоставить разные механизмы')
p(b, 'Общий язык — интенсивность или накопленная экспозиция отказа. '
     'Но каждое сопоставление требует своих гипотез: ниже указано, какая именно '
     'структура создаёт гомперцевский участок. Таблица не утверждает, что все '
     'модели являются уже доказанными частными случаями теоремы (7).')
rows = [
    ['Механизм и источники', 'Откуда возникает экспонента', 'Условия и границы'],
    ['Истощение резервов [4]', 'Случайное начальное число исправных резервных элементов.',
     'Начальные дефекты и архитектура существенны; без них возможно степенное начало риска.'],
    ['Редкое ускользание / стресс [5, 6]', 'Экспоненциально малая вероятность провала защиты при линейном снижении её запаса.',
     'Нужны закон стрессов, частота испытаний и временной диапазон допустимости.'],
    ['Обратная связь повреждений [1, 3, 14]', 'Повреждения повышают частоту последующих отказов.',
     'Смертельный критерий задаётся отдельно; насыщение и ремонт меняют позднюю динамику.'],
    ['Очередь и ремонт [2]', 'Экспоненциальный хвост при линейном изменении баланса ремонта.',
     'Квазистационарность и тяжёлый трафик; при перегрузке стационарная формула неприменима.'],
    ['Пороговый FPT [7, 12, 13]', 'Флуктуации и дрейф повреждения или жизненного запаса.',
     'Порог не выбирает закон: возможны локальный Гомперц, плато и иные распределения.'],
    ['Сетевое среднее поле [8]', 'Нелинейные скорости повреждения и агрегированное предсмертное состояние.',
     'Mean-field и гомогенность — приближения; нужен контроль условного закона среди выживших.'],
    ['Минимум многих FPT [10, 11]', 'Экстремальная статистика при специальных хвостах и нормировке.',
     'Гумбель — один из возможных классов; исходная физическая шкала и граница поддержки важны.'],
]
b.append({'kind':'table','rows':rows})
h(b, 'Представление готового закона и вывод механизма')
p(b, 'Li–Zhou–Zhu [9] объединяют модели надёжности и жизненного запаса. '
     'Если начальный запас <i>V</i><sub>0</sub> имеет закон Exp(1), а запас '
     'расходуется детерминированно со скоростью <i>d</i>(<i>t</i>), то '
     '<i>S</i>(<i>t</i>)=exp[−∫<i>d</i>]. Выбор '
     '<i>d</i>(<i>t</i>)=<i>Ae</i><sup><i>bt</i></sup> воспроизводит Гомперца, '
     'но сам по себе не объясняет происхождение экспоненциальной скорости.')
h(b, 'Место возможного вклада')
p(b, 'Путь через экстремальные времена прямо обсуждался у Finkelstein [6], '
     'а общие сетевые выводы и сравнения механизмов уже имеются [8, 9]. '
     'Поэтому вклад короткого отчёта — точная карта условий, компактное доказательство '
     'для редкого маркирования и явные границы класса. Научный приоритет новой '
     'формулировки этим обзором не установлен.')

b = page('5. Где заканчивается гомперцевский режим')
h(b, 'Сохраняющаяся неоднородность меняет популяционный риск')
p(b, 'Для случайной индивидуальной интенсивности <i>λ</i>(<i>t</i>) в модели '
     'условно независимого убийства, при допустимом дифференцировании под '
     'ожиданием, выживаемость и популяционный риск равны')
eq(b, r'S(t)=\mathbb{E}e^{-\Lambda(t)},\qquad '
      r'h_{\mathrm{pop}}(t)=\frac{\mathbb{E}[\lambda(t)e^{-\Lambda(t)}]}'
      r'{\mathbb{E}e^{-\Lambda(t)}},\qquad \Lambda(t)=\int_0^t\lambda(u)du.',9,14)
p(b, 'Следовательно, нельзя заменять риск среди выживших безусловным средним '
     'индивидуальных рисков. Точный пример из (7): '
     '<i>H</i>(<i>t</i>)=<i>W</i>(exp(<i>bt</i>)−1), <i>W</i>∼Exp(1). Тогда '
     '<i>S</i>(<i>t</i>)=1/[1+exp(<i>bt</i>)−1]=exp(−<i>bt</i>): '
     'условно экспоненциальный рост риска превращается в постоянный популяционный риск.')
b.append({'kind':'figure','file':'gompertz-regimes.png','height':210})
p(b, '<b>Рисунок 1.</b> Иллюстрация заданных функций, не эмпирическая подгонка. '
     'Слева — интенсивность в логарифмической шкале; справа — её относительный '
     'темп роста <i>b</i><sub>eff</sub>=d log(<i>h</i>)/d<i>t</i>. '
     'Сплошной Гомперц имеет постоянный наклон; насыщение и отбор неоднородности '
     'снижают его. Общие параметры: <i>A</i>=0.0008, <i>b</i>=0.08; '
     'плато логистической модели 0.8, дисперсия gamma-frailty 1. '
     'Время и риск заданы в согласованных условных единицах.', 'caption')
h(b, 'Простые контрпримеры универсальности')
p(b, 'Постоянная активность даёт <i>S</i>=exp(−<i>At</i>); степенная '
     'активность — Вейбулла. При полностью коррелированных редких метках '
     'экспозиция может расти, а вероятность отказа — стремиться к нулю. '
     'FPT дрейфующего запаса [12] и неустойчивой генной моды [13] также не обязаны '
     'быть глобально гомперцевскими. Гумбель для минимумов связывается с '
     'Гомперцем условием дожития: <i>S</i><sub>G</sub>(<i>t</i>)=exp[−<i>ce</i><sup><i>bt</i></sup>], '
     '<i>S</i><sub>G</sub>(<i>t</i>)/<i>S</i><sub>G</sub>(0)=exp[−<i>c</i>(exp(<i>bt</i>)−1)].')
p(b, '<b>Итоговый критерий.</b> Для самоусредняющегося редкого маркирования '
     'Гомперц эквивалентен экспоненциальной предельной активности. Для общего '
     'класса сложных систем это достаточная схема, а не универсальное следствие '
     'сложности. В приложениях нужно отдельно проверять механизм отказа, '
     'усреднение и устойчивость темпа роста на рассматриваемом интервале.')

b = page('Источники и объём проверки')
for s in sources:
    authors = s['authors']
    if s['id'] in (8,13):
        authors = authors.split(';')[0] + ' et al.'
    title = s['title']
    if s['id'] == 13:
        year = '2015; ред. 2016'
    else:
        year = str(s['year'])
    link = 'https://doi.org/' + s['doi']
    p(b, f"<b>[{s['id']}]</b> {html.escape(authors)} ({year}). {html.escape(title)}. "
         f"<i>{html.escape(s['journal'])}</i>. "
         f"<link href='{html.escape(link)}' color='#174b5b'>{html.escape(s['doi'])}</link>.", 'ref')
h(b, 'Поиск, интерпретация и воспроизводимость')
p(b, 'Это целевой нарративный обзор 17 источников, включающий все три пользовательских '
     'PDF и сопоставление с первичными статьями по ключевым механизмам; исчерпывающий '
     'охват всей литературы не заявляется. Поиск завершён 25.11.2026. '
     'Запросы, версии, локаторы и ограничения чтения сохранены в сопроводительных '
     'sources.json и search-log.json. Для [7] полное математическое приложение '
     'независимо не проверено. Препринты и журнальные версии одной работы не '
     'считаются отдельными подтверждениями.', 'small')
p(b, 'Аналитическое ядро (7), критерий (8), вывод из роста активности и пример '
     'маркированного ветвления ранее проверены в Lean 4.24.0 / mathlib 4.24.0 '
     'без sorry и пользовательских аксиом. Эта проверка не распространяется на '
     'верность моделей статей, их данные, построение траекторных пространств '
     'и новые пояснения отчёта. Проверенный исходник и журнал включены в архив.', 'small')
p(b, 'Подготовка обзора: навык literature-review из <i>Scientific Agent Skills</i> '
     '(Kassis T., Agarwal V., He Y., Patel D., Brueckner A. M., 2026), '
     "<link href='https://arxiv.org/abs/2609.00065' color='#174b5b'>arXiv:2609.00065</link>. "
     'Это ссылка на инструмент работы, не источник математических утверждений. '
     'Рабочая версия подготовлена с помощью Codex; независимая проверка человеком '
     'и готовность к журнальной подаче не заявляются.', 'small')


# Revision: insert the two missing structural arguments before the article summaries.
old_pages = pages[:]
pages = []
b = page('2. Почему разные сети дают одну экспоненту')
p(b, 'Недостаточно назвать систему сложной: нужно выделить динамическое свойство, '
     'которое переживает изменение деталей. Такое свойство даёт линейная положительная '
     'обратная связь до насыщения. Пусть вектор <i>x</i>(<i>t</i>) описывает '
     'детерминированный предел активности повреждений разных типов, а <i>r</i> — '
     'взвешенную частоту потенциально летальных событий:')
eq(b, r'x^{\prime}=Bx,\qquad r=w^{\mathsf{T}}x,\qquad '
      r'w^{\mathsf{T}}B=bw^{\mathsf{T}},\qquad b>0.', 'N1', 16)
p(b, '<b>Точная теорема для класса сетей.</b> При '
     '<i>A</i>=<i>w</i><sup>T</sup><i>x</i>(0)&gt;0 конечное суммирование даёт')
eq(b, r'r^{\prime}=w^{\mathsf{T}}Bx=br\quad\Longrightarrow\quad '
      r'r(t)=Ae^{bt}.','N2',16)
p(b, 'Размер сети, топология и матрица взаимодействий не фиксированы. Условие '
     'собственной проекции позволяет вывести рост активности, не задавая форму '
     'распределения времени смерти. Если <i>r</i> — обычная сумма координат, '
     'достаточно одинаковой суммы элементов каждого столбца <i>B</i>. Например, '
     '<i>B</i>=<i>bI</i>+<i>L</i>, где <i>L</i> — произвольное консервативное '
     'смешивание типов. Эта точная часть проверена Lean.')
h(b, 'Почему точное совпадение весов можно ослабить')
p(b, 'Для неприводимой матрицы Метцлера — связанной сети с неотрицательными '
     'внедиагональными элементами — теория Перрона–Фробениуса выделяет одну '
     'ведущую действительную моду. После затухания остальных мод любая положительная '
     'линейная наблюдаемая активность имеет вид '
     '<i>r</i>(<i>t</i>)=exp(<i>bt</i>)[<i>C</i>+<i>ρ</i>(<i>t</i>)], '
     '<i>ρ</i>(<i>t</i>)→0 [16]. Различия деталей остаются в темпе, амплитуде и '
     'переходном режиме. Это причина повторения экспоненты в разных моделях; '
     'ведущий темп всё ещё должен быть положительным.')
p(b, 'Спектральная теорема используется как стандартный результат, а не объявляется '
     'проверенной новым Lean-кодом. Для физических весов, не совпадающих с собственной '
     'проекцией, вывод приближённый: переходный режим должен завершиться раньше '
     'насыщения. Большое число компонентов само этого не гарантирует.')
h(b, 'От активности к смертности')
p(b, 'При независимых редких летальных метках и самоусреднении накопленного числа '
     'возможностей теорема раздела 5 даёт <i>S</i>=exp(−∫<i>r</i>). '
     'Поэтому первая экспонента возникает из усиления сетевой активности, '
     'вторая — из отсутствия редкого смертельного события. Сетевой переход '
     'к Гомперцу с явно указанными гипотезами проверен Lean.')
p(b, '<b>Проверяемые условия:</b> растущая доминирующая мода; связь наблюдаемой '
     'активности с летальными событиями; независимое редкое маркирование; '
     'самоусреднение; возрастной интервал до насыщения. Эти свойства нужно '
     'обосновать для системы, а не выводить из слова «сложная».')

b = page('3. Почему этот режим не охватывает все системы')
h(b, 'Общее препятствие для конечных автономных сетей')
p(b, 'Пусть произвольная однородная марковская сеть имеет конечное множество живых '
     'состояний. В состоянии <i>i</i> суммарная скорость перехода в смерть равна '
     'конечному числу <i>d</i><sub>i</sub>. Сложные зависимости, каскады и ремонты '
     'могут быть включены во все остальные переходы. Среди выживших вероятность '
     'состояния <i>i</i> равна <i>p</i><sub>i</sub>(<i>t</i>). Тогда')
eq(b, r'h(t)=\sum_i p_i(t)d_i\leq R:=\max_i d_i<\infty,\qquad '
      r'\sum_i p_i(t)=1.', 'F1',16)
p(b, '<b>Доказательство.</b> Условно на состоянии <i>i</i> вероятность смерти '
     'за малый интервал <i>dt</i> равна <i>d</i><sub>i</sub><i>dt</i>+<i>o</i>(<i>dt</i>). '
     'Усредняем по состояниям среди выживших. Получается выпуклая комбинация '
     'конечного набора скоростей, поэтому риск ограничен. А '
     '<i>Ae</i><sup><i>bt</i></sup> при <i>A</i>,<i>b</i>&gt;0 неограничен. '
     'Их равенство для всех возрастов невозможно. Ограниченность и это '
     'несовпадение проверены Lean без отдельно постулированного верхнего предела.')
p(b, 'Аргумент действует и для сети из миллиона взаимодействующих бинарных '
     'компонентов с огромным, но конечным числом состояний. Поэтому точный '
     'глобальный Гомперц не является необходимым следствием сложности. '
     'Различие однородных и неоднородных фазовых моделей обсуждается в [17]. '
     'В межвидовых данных также встречаются постоянные и убывающие '
     'траектории смертности [15].')
h(b, 'Что тогда может быть универсальным')
p(b, 'Промежуточный режим возникает после выделения растущей моды и до насыщения. '
     'Если риск на [0,<i>T</i>] в точности равен <i>Ae</i><sup><i>bt</i></sup>, '
     'то ограниченность требует <i>T</i>≤log(<i>R</i>/<i>A</i>)/<i>b</i> '
     'при <i>R</i>≥<i>A</i>. Эта граница необходима, но сама не обеспечивает '
     'Гомперца внутри окна.')
h(b, 'Устойчивость к отклонению от линейного роста')
p(b, 'При <i>r</i>(0)=<i>A</i>&gt;0 и '
     '(<i>b</i>−<i>δ</i>)<i>r</i>≤<i>r′</i>≤(<i>b</i>+<i>δ</i>)<i>r</i> '
     'интегрирующие множители дают проверенные Lean границы')
eq(b, r'Ae^{(b-\delta)t}\leq r(t)\leq Ae^{(b+\delta)t}.','F2',17)
p(b, 'Если <i>b</i>&gt;<i>δ</i>≥0 и <i>S</i>=exp(−∫<i>r</i>), интегрирование '
     'ограничивает выживаемость двумя гомперцевскими кривыми с темпами '
     '<i>b</i>−<i>δ</i> и <i>b</i>+<i>δ</i>. Это количественный смысл '
     '«приблизительно одного класса». Для конечного числа компонентов '
     'точное предельное распределение и поздний хвост могут быть другими.')

extra_pages = pages[:]
pages = [old_pages[0]] + extra_pages + old_pages[1:]
for pg in old_pages[1:-1]:
    prefix, rest = pg['title'].split('. ',1)
    pg['title'] = str(int(prefix)+2)+'. '+rest

# Correct cross-references after insertion, without touching source citation numbers.
number_map={1:1,2:2,3:3,4:8,5:9,6:10,7:11,8:12,9:13}
for pg in old_pages:
    for block in pg['blocks']:
        if block['kind']=='eq' and block.get('number'):
            block['number']=number_map[block['number']]
        if block['kind']=='text':
            import re
            block['text']=re.sub(r'\(([1-9])\)',lambda m:'('+str(number_map[int(m.group(1))])+')',block['text'])
for pg in extra_pages:
    for block in pg['blocks']:
        if block['kind']=='eq':
            block['number']={'N1':4,'N2':5,'F1':6,'F2':7}[block['number']]

# Explain the revised scope and the new formal results in the opening and closing.
old_pages[0]['blocks'][1]['text'] = (
    '<b>Аннотация.</b> Почему разные системы дают похожее старение, хотя их '
    'компоненты устроены по-разному? В несатурированном режиме положительная '
    'обратная связь и одна растущая доминирующая мода создают экспоненциальную '
    'активность. Редкие независимые летальные события превращают её в закон '
    'Гомперца при самоусреднении. Доказаны точная сетевая версия и оценки '
    'устойчивости. Одновременно доказано, что любая конечная однородная '
    'марковская сеть с конечными скоростями исключает глобальный растущий '
    'Гомперц. Значит, обоснованный общий результат — класс промежуточных '
    'режимов, а не закон для всех сложных систем. Сопоставлены три приложенные '
    'статьи и выбранные источники по механизмам и ограничениям.')
for block in old_pages[-1]['blocks']:
    if block['kind']=='text' and block['text'].startswith('Аналитическое ядро'):
        block['text'] = ('Предыдущее аналитическое ядро проверено Lean 4.24.0 / '
            'mathlib 4.24.0. В этой версии дополнительно проверены сетевая '
            'собственная проекция, вывод Гомперца, невозможность глобального '
            'Гомперца для конечной смеси скоростей и экспоненциальные границы '
            'возмущённого роста. Без sorry и пользовательских аксиом. '
            'Перрон–Фробениус, траекторное построение CTMC, физическая '
            'применимость и эмпирические данные не входят в эту проверку. '
            'Новый код и журналы находятся в архиве.')
    if block['kind']=='text' and block['text'].startswith('Подготовка обзора:'):
        block['text']=block['text'].replace('навык literature-review',
            'навыки literature-review и scientific-critical-thinking')


def make_regime_figure():
    t = np.linspace(0, 110, 600)
    A, beta, plateau, theta = 0.0008, 0.08, 0.8, 1.0
    ex = np.exp(beta*t)
    hg = A*ex
    hl = A*ex/(1+(A/plateau)*(ex-1))
    hf = A*ex/(1+theta*A/beta*(ex-1))
    fig, axes = plt.subplots(1,2,figsize=(8.3,3.4),layout='constrained')
    palette = ['#a62c39','#12635e','#4c63a2']
    labels = ['Гомперц','Логистическое насыщение','Смесь Gamma–Gompertz']
    line_styles = ['-','--',':']
    for values, color, label, line_style in zip([hg,hl,hf],palette,labels,line_styles):
        axes[0].semilogy(t,values,color=color,label=label,lw=2,linestyle=line_style)
    for values, color, line_style in zip([np.full_like(t,beta),beta*(1-hl/plateau),beta-theta*hf],palette,line_styles):
        axes[1].plot(t,values,color=color,lw=2,linestyle=line_style)
    for ax in axes:
        ax.set_xlabel('Возраст t, условные единицы',fontsize=9.5)
        ax.grid(True,alpha=.18,lw=.5)
        ax.set_xlim(0,110)
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel('Интенсивность отказа h(t)',fontsize=9.5)
    axes[1].set_ylabel('Относительный темп роста',fontsize=9.5)
    axes[1].set_ylim(-.003,.09)
    axes[0].legend(fontsize=8.5,loc='upper left',frameon=False)
    fig.savefig(FIG/'gompertz-regimes.png',dpi=240)
    fig.savefig(FIG/'gompertz-regimes.pdf')
    plt.close(fig)
    csv_path = FIG/'gompertz-regimes.csv'
    with csv_path.open('w',newline='',encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(['t','gompertz_h','logistic_h','gamma_gompertz_h','gompertz_b_eff',
                         'logistic_b_eff','gamma_gompertz_b_eff'])
        writer.writerows(zip(t,hg,hl,hf,np.full_like(t,beta),beta*(1-hl/plateau),beta-theta*hf))

make_regime_figure()

story = []
markdown = []
for idx, pg in enumerate(pages):
    if idx:
        story.append(PageBreak())
    title_style = styles['title'] if idx == 0 else styles['h1']
    story.append(Paragraph(pg['title'],title_style))
    markdown.extend(['# '+pg['title'],''])
    for block in pg['blocks']:
        kind = block['kind']
        if kind == 'text':
            story.append(Paragraph(pdf_text(block['text']),styles[block['style']]))
            txt = block['text']
            txt = re.sub(r"<link href='([^']+)'[^>]*>(.*?)</link>",r'[\2](\1)',txt)
            txt = txt.replace('<b>','**').replace('</b>','**').replace('<i>','*').replace('</i>','*')
            txt = re.sub(r'<sub>(.*?)</sub>',r'_{\1}',txt)
            txt = re.sub(r'<sup>(.*?)</sup>',r'^{\1}',txt)
            txt = html.unescape(txt)
            if block['style'] == 'h2':
                txt = '## ' + txt
            markdown.extend([txt,''])
        elif kind == 'eq':
            story.append(Formula(block['tex'],block.get('number'),block['size']))
            markdown.extend(['\\[',block['tex'],'\\]',''])
        elif kind == 'figure':
            file = FIG/block['file']
            with PILImage.open(file) as im:
                iw,ih = im.size
            w = min(WIDTH,block['height']*iw/ih)
            story.append(Image(str(file),width=w,height=w*ih/iw))
            markdown.extend(['![Сравнение режимов](figures/'+block['file']+')',''])
        elif kind == 'table':
            table_data = [[Paragraph(html.escape(cell),styles['cell']) for cell in row]
                          for row in block['rows']]
            table = Table(table_data, colWidths=[114,181,WIDTH-295],hAlign='LEFT')
            table.setStyle(TableStyle([
                ('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e0ebef')),
                ('VALIGN',(0,0),(-1,-1),'TOP'),
                ('LEFTPADDING',(0,0),(-1,-1),7),('RIGHTPADDING',(0,0),(-1,-1),7),
                ('TOPPADDING',(0,0),(-1,-1),6),('BOTTOMPADDING',(0,0),(-1,-1),6),
                ('LINEBELOW',(0,0),(-1,0),.7,colors.HexColor('#70909b')),
                ('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#c6d6dc')),
            ]))
            story.extend([table,Spacer(1,8)])
            for ri, row in enumerate(block['rows']):
                markdown.append('| '+' | '.join(row)+' |')
                if ri == 0:
                    markdown.append('|---|---|---|')
            markdown.append('')

def footer(canvas, doc):
    canvas.saveState()
    canvas.setStrokeColor(colors.HexColor('#bdd0d6'))
    canvas.setLineWidth(.5)
    canvas.line(MARGIN,37,PAGE_W-MARGIN,37)
    canvas.setFillColor(colors.HexColor('#526770'))
    canvas.setFont('TimesRU',8.5)
    canvas.drawString(MARGIN,25,'Гомперц: механизмы, доказательство и границы класса')
    canvas.drawRightString(PAGE_W-MARGIN,25,str(doc.page))
    canvas.restoreState()

pdf_path = OUT/'gompertz-universality-report.ru.pdf'
doc = SimpleDocTemplate(str(pdf_path),pagesize=A4,rightMargin=MARGIN,leftMargin=MARGIN,
                        topMargin=44,bottomMargin=50,title=pages[0]['title'],
                        author='',subject='Targeted mathematical review and rare-marking limit theorem')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
(OUT/'gompertz-universality-report.ru.md').write_text('\n'.join(markdown),encoding='utf-8')
(OUT/'report-content.json').write_text(json.dumps(pages,ensure_ascii=False,indent=2),encoding='utf-8')

# Sidecar extraction table: each source is paired with a precise locus and a limitation.
fields = ['id','authors','year','title','doi','url','locator','summary_ru','qualification_ru','assessment']
with (OUT/'evidence-table.csv').open('w',encoding='utf-8-sig',newline='') as stream:
    writer = csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore')
    writer.writeheader()
    writer.writerows(sources)

# Read back every generated PDF page and retain rendered pages for visual review.
reader = PdfReader(pdf_path)
pdf = pdfium.PdfDocument(str(pdf_path))
render_dir = TMP/'report-render'
render_dir.mkdir(exist_ok=True)
thumbs = []
for idx in range(len(pdf)):
    image = pdf[idx].render(scale=1.35).to_pil().convert('RGB')
    image.save(render_dir/f'page-{idx+1}.png')
    image.thumbnail((414,586))
    panel = PILImage.new('RGB',(438,620),'#dce4e8')
    panel.paste(image,((438-image.width)//2,10))
    ImageDraw.Draw(panel).text((15,601),f'Page {idx+1}',fill='black')
    thumbs.append(panel)
sheet = PILImage.new('RGB',(438*3,620*((len(thumbs)+2)//3)),'white')
for idx,image in enumerate(thumbs):
    sheet.paste(image,((idx%3)*438,(idx//3)*620))
sheet.save(render_dir/'contact-sheet.png')
texts = [p.extract_text() or '' for p in reader.pages]
(render_dir/'readback.txt').write_text('\n\n'.join(texts),encoding='utf-8')
assert all(len(t)>100 for t in texts)
assert all('\ufffd' not in t for t in texts)
assert 'Когда сложные системы' in texts[0]
assert '[17]' in texts[-1]

# Package the existing formally checked analytic core without changing it.
formal = OUT/'formal'
formal.mkdir(exist_ok=True)
for name in ['FirstPassageGompertz.lean','lakefile.toml','lean-toolchain']:
    shutil.copy2(ROOT/'outputs'/'lean-fpt'/name,formal/name)
shutil.copy2(ROOT/'outputs'/'lean-fpt'/'verification.log', formal/'core-verification.log')
source_hash = hashlib.sha256((formal/'FirstPassageGompertz.lean').read_bytes()).hexdigest()
assert source_hash in (formal/'verification.log').read_text(encoding='utf-8')

qa = {'pdf_pages':len(reader.pages),'page_text_characters':[len(t) for t in texts],
      'pdf_sha256':hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
      'lean_source_sha256':source_hash,'references':len(sources),
      'rendered_every_page':True,'visual_review':'pending',
      'report_formula_numbers':list(range(1,14))}
(OUT/'quality-check.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(qa,ensure_ascii=False,indent=2))
print('PDF:',pdf_path)
print('Contact sheet:',render_dir/'contact-sheet.png')
