Повторные наблюдения функционального нарушения и гибели

report.html открывается без сети. В корне архива находятся рассчитанные таблицы,
отчёт, сценарии Python и компактная индивидуальная панель FIA.

Воспроизведение из корня распакованного архива (Python 3, numpy, pandas,
matplotlib, pdfplumber)

  python flies.py inputs/flies.txt .
  python tree_summary.py inputs .
  python dogs.py inputs .
  python worms.py inputs/worm.pdf .
  python report.py

Чтобы перестроить tree_panel.csv.gz из исходной инвентаризации, скачайте четыре ZIP
по адресам и с контрольными суммами из forest_sources.json в каталог fia, затем
выполните python forest.py fia . и повторите python tree_summary.py inputs .
Для повторения опубликованных чисел нужна версия FIA с указанными SHA-256.

fly_age_cells.csv содержит числители, особе-дни и задержки по возрасту, полу,
красителю и популяции. fly_registered_delays.csv содержит частоты для каждой
пары «возраст обнаружения и задержка». В fly_forecasts.csv даны 10-дневные
условные вероятности. В fly_contrasts.csv даны разности вероятностей без
умножения на 100. external использует только обучающие популяции. update
использует частоты переходов, наблюдавшиеся и в проверяемой популяции.
all допускает регистрации в день смерти, prior требует хотя бы суток.
paired сохраняет пары «возраст регистрации и задержка» обучающей особи.
external_all_cause_reference использует общую смертность обучающих особей.
external_prior_with_all_cause_survival использует только смерти после заранее
замеченного признака в числителе и всех переживших начало окна в знаменателе.

В файлах tree_*.csv SPCD 122 обозначает Pinus ponderosa, 202 — Pseudotsuga
menziesii. Возраст измерен на высоте груди при первом визите. first и last
описывают второй и третий визиты. restored означает запись о целой верхушке
при третьем осмотре. Номер tree связывает строки и интервалы. Дата визита
представлена серединой месяца. tree_incidence_strata и tree_after_break содержат
только группы с известным климатом, полный знаменатель воспроизводится из панели.
tree_age_forecast и tree_contrast_uncertainty дают стандартированные сравнения
на общей поддержке. В строках tree_heldout.csv с пустым q_low нет обучающих
деревьев с обломом при сопоставимых условиях.

Первичные материалы
Bitner et al. (2020), doi:10.1371/journal.pone.0230970.
Данные Dryad, doi:10.7280/D1RQ4W. Зеркало Zenodo, запись 4954925.
Данные FIA, USDA Forest Service. Описание переменных по адресу
https://research.fs.usda.gov/understory/forest-inventory-and-analysis-database-user-guide-nfi
NOAA/NCEI nClimDiv, таблица соответствия округов и PDSI по климатическим
районам, выпуск 20261207. Взяты из
https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/
Chu et al. (2017), doi:10.1038/s41598-017-16603-y. Метаданные ENA BioSample
из https://www.ebi.ac.uk/ena/browser/api/xml/ACCESSION (см. dog_sources.csv).
Zhao et al. (2017), Two forms of death in ageing Caenorhabditis elegans,
doi:10.1038/ncomms15458. Векторные линии на рис. 1e. Таблицы извлечены
из издательской версии PDF. Код извлечения использует координаты этой версии.
Дополнительные работы по клиническим и физиологическим исходам приведены в отчёте.
