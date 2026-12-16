import urllib.request as u,pathlib,concurrent.futures as c
p=pathlib.Path('work/proposal-data')
links={key:'https://datadryad.org/downloads/file_stream/'+i for key,i in [('anatomy.csv','191098'),('known.txt','5021169'),('size.txt','5021163'),('survive.txt','5021165')]}
links['mice.xlsx']='https://raw.githubusercontent.com/SinclairLab/pub-Schultz-Kane-2020/master/Frailty%20data%20from%20Schultz_Kane_et_al.xlsx'
def get(item):
 k,url=item
 try:
  with u.urlopen(url,timeout=20) as r:
   b=r.read();print(k,r.headers.get('content-type'),len(b),b[:145],len(b.splitlines()),flush=True)
   if b[:4]!=b'<!DO':(p/k).write_bytes(b)
 except Exception as e:print(k,e,flush=True)
with c.ThreadPoolExecutor(4) as pool:list(pool.map(get,links.items()))
