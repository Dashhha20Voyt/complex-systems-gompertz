from search_reserve import *
import re,sys,collections
sys.stdout.reconfigure(encoding='utf-8')
M=pathlib.Path('work/reserve-meta');M.mkdir(exist_ok=True)
def fetch(pair):
    name,doi=pair
    try:
        url='https://api.crossref.org/works/'+P.quote(doi,safe='/')
        r=get(url)['message'];(M/(name+'.json')).write_text(json.dumps(r),encoding='utf-8')
        return (name,r.get('title',[''])[0],r.get('author',[{}])[0].get('family'),str(r.get('published',{})),re.sub('<[^>]+>','',r.get('abstract',''))[:350] if name in ['alloc','liu','glaser','zhang','ant','bhat','souk'] else '')
    except Exception as e:return (name,str(e))
refs=dict(sm='10.1126/science.132.3418.14',gav='10.1006/jtbi.2001.2430',gav2='10.1134/S0006297924020123',boon='10.1016/j.exger.2015.09.005',laird='10.1016/j.biosystems.2009.10.008',fink='10.1016/j.mbs.2006.09.007',shim='10.1007/s00285-024-02150-4',led='10.1371/journal.pone.0233384',zhu='10.1016/j.insmatheco.2025.103181',li='10.1080/00324728.2014.992358',vural='10.1103/PhysRevE.89.022811',sun='10.1073/pnas.2006375117',stubb='10.1063/5.0105843',liu='10.1016/j.ress.2024.110128',bhat='10.64898/2026.05.25.727614',souk='10.64898/2026.08.24.746687',far='10.7554/eLife.77632',raz='10.1038/s43587-026-01138-7',niel='10.1038/s41598-024-51669-5',neg='10.1016/j.tpb.2003.12.003',alloc='10.1016/j.jtbi.2014.07.015',bern='10.1111/1365-2435.13486',cas='10.1111/1365-2745.12088',col='10.1890/ES14-00306.1',ant='10.1073/pnas.2612817123',hydra='10.1073/pnas.1521002112',jones='10.1038/nature12789',tree='10.1073/pnas.1525678113',dog='10.3389/fvets.2024.1335463',yash='10.1016/0047-6374(94)90094-9',haz='10.1017/apr.2019.63',tav='10.1017/apr.2018.84',nav='10.1239/jap/1152413730',mos='10.1098/rstb.2025.0335',john='10.1126/science.141.3584.910',karin='10.1038/s41467-019-13192-4',taneja='10.1103/PhysRevE.93.022309',stab='10.1038/srep13589',fish='10.1016/j.tpb.2009.05.004',tissue='10.1038/s41598-017-05098-2',anderson='10.4054/DemRes.2013.28.12',fink2='10.1243/1748006XJRR65',glaser='10.14279/depositonce-2734')
if __name__=='__main__':
    with C.ThreadPoolExecutor(5) as pool:
        for r in pool.map(fetch,refs.items()):print(*r,flush=True)
