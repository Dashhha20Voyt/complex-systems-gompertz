"""Exact network calculations for the resource-constrained repair model."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import lcm, exp
from pathlib import Path
import csv
import networkx as nx

ROOT = Path(__file__).resolve().parent

def write_table(name, rows):
    with (ROOT / name).open('w', encoding='utf8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

def subsets(nodes):
    items = sorted(nodes)
    return [frozenset(c) for size in range(len(items)+1)
            for c in combinations(items, size)]

class Supply:
    def __init__(self, arcs, production, stock, limits):
        self.arcs = arcs
        self.production = production
        self.stock = {i: v for i, v in stock.items() if v}
        self.limits = limits
        self.nodes = set(production) | set(stock) | set(limits)
        self.cuts = []
        for region in subsets(self.nodes):
            incoming = sum(c for i,j,c in arcs if i not in region and j in region)
            influx = incoming + sum(production.get(i,0) for i in region)
            delivery = influx + sum(v for i,v in limits.items() if i not in region)
            stores = sum(stock.get(i,0) for i in region)
            self.cuts.append((region, stores, influx, delivery))

    def optimum(self, time):
        return min(stock + time*delivery for _,stock,_,delivery in self.cuts)

    def deadline(self, needs):
        if any(self.limits.get(i,0)<v for i,v in needs.items()):
            return Q(0)
        times = []
        for region,stock,influx,_ in self.cuts:
            gap = sum(needs.get(i,0) for i in region)-influx
            if gap>0:
                times.append(Q(stock,gap))
        return min(times,default='infinity')

    def rank(self, enabled):
        # Maximum static rate when only these stores can inject without a rate cap.
        return min(rate for region,_,_,rate in self.cuts if region.isdisjoint(enabled))

    def plan(self):
        # Weighted progressive filling of the injection vector.
        fixed = frozenset()
        rates = {}
        while len(fixed)<len(self.stock):
            ratios = {}
            for group in subsets(set(self.stock)-fixed)[1:]:
                capacity = self.rank(fixed | group)-self.rank(fixed)
                ratios[group] = Q(capacity,sum(self.stock[i] for i in group))
            level = min(ratios.values())
            tight = frozenset().union(*(g for g,v in ratios.items() if v==level))
            assert ratios[tight]==level
            for i in tight:
                rates[i] = level*self.stock[i]
            fixed |= tight
        return self.rank(set()),rates

    def verify_all_times(self):
        renewable,rates = self.plan()
        scale = lcm(*(v.denominator for v in rates.values()))
        graph = nx.DiGraph()
        def add(i,j,v):
            old = graph.get_edge_data(i,j,default={'capacity':0})['capacity']
            volume = v*scale
            assert volume==int(volume)
            graph.add_edge(i,j,capacity=old+int(volume))
        for i,j,c in self.arcs:
            add(i,j,c)
        add('source','renewable',renewable)
        for i,c in self.production.items():
            add('renewable',i,c)
        for i,c in rates.items():
            add('source',i,c)
        for i,c in self.limits.items():
            add(i,'sink',c)
        total = renewable+sum(rates.values())
        assert nx.maximum_flow_value(graph,'source','sink')==scale*total
        # The feasible plan is affine between exhaustion times. Concavity of
        # the cut envelope alone would not prove equality there. Check a single
        # supporting cut at both endpoints of every segment and the tail slope.
        knots = sorted({Q(0)} | {self.stock[i]/v for i,v in rates.items() if v>0})
        def service(t):
            return renewable*t+sum(min(self.stock[i],v*t) for i,v in rates.items())
        for a,b in zip(knots,knots[1:]):
            assert any(stock+a*r==service(a) and stock+b*r==service(b)
                       for _,stock,_,r in self.cuts)
        t = knots[-1]
        assert any(r==renewable and stock+t*r==service(t) for _,stock,_,r in self.cuts)
        return len(knots)

def example(a,b):
    arcs = [(0,1,2),(0,2,1)]
    arcs.append((0,1,1) if a else (1,0,1))
    arcs.append((0,2,2) if b else (2,0,2))
    return Supply(arcs,{0:6},{1:1,2:4},{1:3,2:3})

def examples():
    details,curves,cuts = [],[],[]
    for a,b in product([0,1],repeat=2):
        label = str(a)+str(b)
        supply = example(a,b)
        supply.verify_all_times()
        renewable,rates = supply.plan()
        details.append(dict(graph=label,renewable=renewable,storeA=rates[1],
                            storeB=rates[2],deadline=supply.deadline({1:2,2:3})))
        for region,stock,influx,rate in supply.cuts:
            cuts.append(dict(graph=label,region=str(sorted(region)),stock=stock,influx=influx,rate=rate))
        cumulative = 0.
        for step in range(181):
            t = Q(step,40)
            repair_a = 3*t if a else 2*t+min(t,1)
            repair_b = 3*t if b else t+min(2*t,4)
            assert repair_a+repair_b==supply.optimum(t)
            x = 1+repair_a-2*t
            y = 6+repair_b-3*t
            assert min(x,y)>0
            hazard = 40*exp(-float(x+y))
            if step:
                slope = -1+int(not a and t>1)+2*int(not b and t>2)
                cumulative += hazard*(1-exp(-slope/40))/slope if slope else hazard/40
            curves.append(dict(graph=label,t=float(t),x=float(x),y=float(y),
                               delivered=float(repair_a+repair_b),hazard=hazard,
                               cumulative=cumulative,survival=exp(-cumulative)))
        print(details[-1],curves[-1])
    write_table('examples.csv',details)
    write_table('curves.csv',curves)
    write_table('cuts.csv',cuts)

def catalogue():
    cases = []
    for caps in product(range(4),repeat=4):
        arcs = [(i,j,c) for (i,j),c in zip([(0,1),(0,2),(1,2),(2,1)],caps)]
        for source in [1,3]:
            for stock in [(1,2,3),(0,1,4),(2,0,0)]:
                supply = Supply(arcs,{0:source},dict(enumerate(stock)),{1:2,2:2})
                pieces = supply.verify_all_times()
                cases.append(dict(arcs=str(caps),source=source,stock=str(stock),pieces=pieces,
                                  deadline=supply.deadline({1:1,2:2})))
    write_table('catalogue.csv',cases)
    print('Exact plans checked:',len(cases))

if __name__=='__main__':
    examples()
    catalogue()

