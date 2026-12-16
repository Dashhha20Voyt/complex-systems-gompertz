from g7get import fetch,cf
with cf.ThreadPoolExecutor(4) as p:list(p.map(fetch,{
'plant.RData':'https://compadredb.org/Data/Download/COMPADRE_v.6.26.3.0.RData',
'animal.RData':'https://compadredb.org/Data/Download/COMADRE_v.4.26.4.0.RData',
'cite.html':'https://compadredb.org/Help/HowToCite',
'guide.html':'https://compadredb.org/Data/Comadre'
}.items()))

