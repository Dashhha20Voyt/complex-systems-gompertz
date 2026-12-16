bounds.pdf — теоретическое приложение о конечных графах и независимых отказах и ремонте. Отдельно проверяется перенос данных о проводимости деревьев. Источник traits.csv указан в отчёте. Данные USDA FIA обновляются. Сначала сохраните эталон hashes.json и сравните с downloaded.json после получения файлов.
Из корня архива с установленными зависимостями выполните
python reliability-bounds/prepare.py raw
python reliability-bounds/bounds.py
python reliability-bounds/replicate.py raw
python reliability-bounds/transfer.py raw
python reliability-bounds/paired.py raw
python reliability-bounds/verify.py raw
python reliability-bounds/report.py
Для численных расчётов можно задать OPENBLAS_NUM_THREADS=1. PDF получен печатью HTML с фоном. Границы в этом приложении требуют специальных допущений об отказах, ремонте и механизме гибели. Выполнены численные проверки, универсальность биологических предпосылок не установлена.
