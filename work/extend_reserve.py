from search_reserve import *
seeds=[('sm','10.1126/science.132.3418.14'),('neg','10.1016/j.tpb.2003.12.003'),('control','10.1073/pnas.2006375117'),('led','10.1371/journal.pone.0233384'),('taneja','10.1103/PhysRevE.93.022309'),('fink','10.1016/j.mbs.2006.09.007'),('gav2','10.1134/S0006297924020123')]
qs=[('vitality','TITLE_ABS:("vitality model" OR "Strehler-Mildvan") AND TITLE_ABS:mortality'),('agegrowth','TITLE_ABS:("negative senescence" OR "negligible senescence") AND TITLE_ABS:(growth OR model OR maintenance)'),('renew','TITLE_ABS:(redundancy OR regeneration OR "functional reserve") AND TITLE_ABS:(Gompertz OR "mortality model" OR "aging model")'),('repair','TITLE_ABS:("damage and repair" OR "damage accumulation") AND TITLE_ABS:(mortality AND (model OR network))')]
with C.ThreadPoolExecutor(4) as pool:
    jobs=[pool.submit(scan,p) for p in seeds]+[pool.submit(ep,p) for p in qs]
    print([j.result() for j in jobs])
