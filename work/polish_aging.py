from pathlib import Path
p=Path('work/aging-interactive-template.html')
s=p.read_text(encoding='utf8')
start=s.index('<p class="lead">');end=s.index('</p>',start)
s=s[:start]+'''<p class="lead">В модели растущей сети знак λ определяет, какой закон смертности возникает в пределе. Мы вывели λ из структуры связей, восстановления и роста. Для распространения результата на все виды нужна биологическая проверка.'''+s[end:]
a=s.index('<div class="calc"><div class="small">Рост');b=s.index('\n',a)
calc=s[a:b].replace('Рост малых повреждений задаёт разность','Критерий для выбранного графа')
s=s[:a]+s[b:]
s=s.replace('aria-label="Расположение связей"></div>','aria-label="Расположение связей"></div>\n'+calc)
s=s.replace("+'</svg>'+name+'</button>'","+'</svg>'+name+'<span class=\"verdict\"></span></button>'")
s=s.replace('</style>', '''.verdict{display:block;font-weight:500;font-size:13px;margin:4px 0 1px}.graphs{margin-bottom:10px}.input .calc{margin-top:8px}.lead{max-width:1070px}.calc .eq{font-size:23px}
@media(max-width:735px){.mast .link{white-space:nowrap}.mast .eyebrow{max-width:165px}.graphs button{font-size:13px}.verdict{font-size:12px}.input .calc{padding:10px 12px}}
</style>''')
s=s.replace("press('g',g);", """all('.verdict').forEach((v,j)=>{let n=Math.sign(graphs[j][1]-D)+1;v.textContent=['Плато','Вейбулл','Гомперц'][n];v.style.color=colors[n]});
 press('g',g);""")
s=s.replace("поэтому интенсивность растёт как exp(kλt). <b>Время удвоения ≈ '+fmt(Math.log(2)/b,2)","поэтому показатель роста смертности kλ ≈ '+fmt(b,4)+'. <b>Время удвоения ≈ '+fmt(Math.log(2)/b,2)")
s=s.replace('при постоянном','при постоянном').replace('Доля повреждений растёт как exp(λt).','В первом приближении доля повреждений растёт как exp(λt).')
s=s.replace("При t* доживает около 37 %.","До возраста t* доживает около 37 %.").replace('За τ принята единица времени, к концу которой доживает около 37 %.','К возрасту τ доживает около 37 %.')
s=s.replace('Опыт с одним изменением.','Как сравнить графы.').replace('Верните D = 2 и переключите цепь, два центра и звезду.', 'При D = 2 поочерёдно выберите цепь, два центра и звезду.')
s=s.replace('Плато смертности','Плато смертности').replace('Для одной модели','Для одной модели')
s=s.replace('Частота испытаний равна 1.', 'Частота испытаний равна 1.')
s=s.replace('Начальное число элементов','Начальное число элементов')
s=s.replace("location.hash=d.go;route(d.go,true)","if(fromHash()===d.go)route(d.go,true);else location.hash=d.go")
s=s.replace("if(d.go){if(fromHash()===d.go)route(d.go,true);else location.hash=d.go}","if(d.go){history.pushState(null,'','#'+d.go);route(d.go,true)}")
p.write_text(s,encoding='utf8')
exec(Path('work/build_aging_interactive.py').read_text(encoding='utf8'))
