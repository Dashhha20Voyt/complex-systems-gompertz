law.pdf содержит самостоятельную записку, которая также включена во вторую часть atlas/report.pdf. calculator.html иллюстрирует условную модель резервирования без видовой калибровки. Взятые там числа учебные.
Из корня архива после установки requirements.txt выполните
python trees-animals/prepare12.py raw
Этот шаг загружает файлы по urls.json и создаёт analysis12.csv. Сравните downloaded.json с hashes.json. Загрузите две таблицы по rodent_sources.json в raw под указанными именами. Продолжите
python trees-animals/rodents.py raw
python trees-animals/cross.py raw
python trees-animals/profiles.py raw
python trees-animals/report.py
Числа собак в uk_counts.csv переписаны из таблицы 2 Teng и соавт. https://doi.org/10.1038/s41598-022-10341-6 по CC BY 4.0 https://creativecommons.org/licenses/by/4.0/ . Изменены формат и имена полей. Данные землекопов — приложения 4 и 6 Ruby и соавт. https://doi.org/10.1007/s11357-024-01201-4 . Исходные данные мышей см. в urls.json, людей — публичные файлы CDC NHANES. Не пытайтесь идентифицировать участников.
profiles.csv содержит описательные оценки по возрастным окнам, observed.csv — сгруппированные исходы. Для мышей события при разных осмотрах могут относиться к одной смерти. scores.csv и bands.csv описывают перенос. plan.txt фиксирует решения анализа. Главная проверка не была независимо зарегистрирована.
