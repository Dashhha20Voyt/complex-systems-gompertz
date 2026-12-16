import re,subprocess
def extend(base,d,read,doc):
    run=subprocess.run(['pandoc','-f','markdown-smart','-t','html5','--mathml','--wrap=none'],input=read('identification.md'),capture_output=True,encoding='utf8',check=True)
    if run.stderr:print(run.stderr)
    s=run.stdout
    heads=re.findall('<h2 id="([^"]+)">(.*?)</h2>',s)
    print('Identification sections',len(heads),'formulas',s.count('<math'))
    assert len(heads)==8 and 'class="math' not in s
    title='Когда можно определить закон старения по неполным наблюдениям?'
    top,body=s.split('</h1>',1)
    nav='<nav>'+''.join('<a href="#'+i+'">'+v+'</a>' for i,v in heads)+'</nav>'
    css='<style>'+read('id_panel.css')+'</style>'
    js='<script>'+read('id_panel.js')+'</script>'
    panel=read('id_panel.html')
    shell=doc.split('<body class="lawdoc">')[0].replace('Структурный критерий закона смертности',title)
    (d/'identification.html').write_text(shell+css+'<body class="lawdoc">'+top+'</h1>'+panel+nav+body+js+'</body></html>',encoding='utf8')
    body=body.replace('<a href=','<a target="_blank" rel="noopener" href=')
    body=re.sub(' id="([^"]+)"',r' id="idnote-\1"',body)
    note='<article id="identification" hidden><h2>'+title+'</h2>'+panel+'<details id="idProof"><summary>Открыть все доказательства и условия применения</summary><div class="idtext">'+body+'</div></details></article>'
    base=base.replace('<button data-go="general">Общий критерий</button>','<button data-go="general">Общий критерий</button><button data-go="identification">Неполные данные</button>',1)
    base=base.replace("return ['general','lab'","return ['general','identification','lab'")
    base=base.replace('<article id="general">',note+'<article id="general"><button class="link" data-go="identification">Когда достаточно неполных наблюдений? Новое доказательство →</button>',1)
    base=base.replace('</head>',css+'</head>',1).replace('</body></html>',js+'</body></html>')
    assert 'id="identification"' in base and "['general','identification','lab'" in base
    return base
