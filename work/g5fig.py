from pathlib import Path
w=Path(__file__).parent
exec((w/'g5note.py').read_text(encoding='utf8').split("page('Когда общие")[0])
def h(t,L):
 u=m.exp(-.1*t);v=m.exp(-.1*L*t)
 return (100/L)*.1*(u*(1-v)+L*v*(1-u))/(1-(1-u)*(1-v))
X=lambda t:51+550*t/4
Y=lambda y:280-48*y
s=tx(5,16,'Интенсивность смерти',gray,14,'start')
for v in [0,1,2,3,4,5]:
 s+=line(51,Y(v),604,Y(v))+tx(39,Y(v)+4,fmt(v),gray,13,'end')
for t in range(5):s+=tx(X(t),301,t,gray)
for L,c,d in [(1,black,''),(10,red,'7 3'),(100,blue,'')]:
 s+=path([(X(i/100),Y(h(i/100,L))) for i in range(401)],c,d)
s+=tx(326,326,'Возраст, модельные единицы')
print([h(4,L) for L in [1,10,100]])
(O/'example.html').write_text('<!doctype html><html lang="ru"><meta charset="utf-8"><title>100 смертельных пар</title><style>body{width:680px;margin:0;padding:24px 30px;background:white;color:#193743;font:17px/1.35 Arial,sans-serif}svg{display:block;width:100%;margin:16px 0}strong{font-size:24px}small{color:#405967}div{display:flex;justify-content:space-between;font-size:15px}</style><strong>Сто смертельных пар с разным числом общих каналов</strong><p>Канал отказывает с интенсивностью 0,1. В начале все каналы исправны. Ремонта нет. Система погибает, когда недоступны оба канала любой пары.</p>'+net()+'<div><b style="color:#173849">100 раздельных пар</b><b style="color:#b44922">10 групп по 10 пар</b><b style="color:#076980">1 группа из 100 пар</b></div>'+svg(s,336,'Три точные интенсивности')+'<small>Схема сверху уменьшена до шести пар. Каждая линия связывает каналы одной смертельной пары. Цвет кривой соответствует подписи под схемой. Расчёт точный для конечных сетей. Число задействованных каналов различается.</small><details><summary>Формула</summary>Для группы из L пар с общим центром вероятность дожития равна P(t) = 1 − (1 − exp(−0,1t))(1 − exp(−0,1Lt)). У системы из 100/L независимых групп h = −(100/L)P′/P.</details></html>',encoding='utf8')


