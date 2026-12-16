Изменение годового риска по остальным причинам. Откройте report.html.

cohorts.csv.gz содержит все строки, необходимые для повторения расчётов. Для каждого возраста дан минимум и максимум трёх индикаторов: определённая причина, прочие причины и гибель от всех причин. В пределах взятого знаменателя значения 0/1 указывают, что отнесение события к исходу неопределённо. Вся информация о разделении на группы присутствует в столбце arm. Ширина окна ровно 365 суток в обоих царствах.

В каталоге с файлами запустите команды:
  python evaluate.py
  python sensitivity.py
  python county_check.py
  python donana.py
  python report.py
Проверено с NumPy 2.5.2, pandas 3.0.5 и SciPy 1.18.1. Регрессия не используется.

Для повторной сборки cohorts.csv.gz из исходных переписей нужен необязательный шаг python cohorts.py. Скрипт ожидает структуру каталога текущего проекта: outputs/remaining-risk и work/g7src с файлами ID_TREE.zip, ID_PLOT.zip, MT_TREE.zip, MT_PLOT.zip; work/onset-cause с county-to-climdivs.txt и climdiv-pdsidv-v1.0.0-20261207. Архивы FIA и климатические файлы объёмны и доступны у владельцев данных. Версии локальных файлов сверяются по source_hashes.txt. Набор mouse hoel.csv приложен; контрольная сумма подсчитана для сохранённого текста с переводами строк данной платформы. Диапазон возраста мышей в таблицах привязан к началу отсчёта набора.

Источники:
  USDA FIA DataMart: https://apps.fs.usda.gov/fia/datamart/CSV/ID_TREE.zip (аналогично названиям остальных трёх таблиц).
  Документация FIA: https://research.fs.usda.gov/understory/forest-inventory-and-analysis-database-user-guide-nfi
  NOAA nClimDiv: https://www.ncei.noaa.gov/pub/data/cirs/climdiv/
  Мыши: https://doi.org/10.2307/2556161 и https://stat.ethz.ch/R-manual/R-devel/library/survival/html/hoel.html
  Выгрузка: https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/survival/hoel.csv
  Ранее наблюдавшиеся дубы: https://doi.org/10.1186/s13595-024-01249-4

Результат supplemental county_check.py использует те же исходные деревья, но делит их по округам. supplemental sensitivity.py оценивает выборочную изменчивость повторной выборкой целых особей или площадок. Эти проверки не заменяют основное правило.
