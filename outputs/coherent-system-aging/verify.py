"""Verify the reliability examples and generate two illustrative curves for the report."""
from fractions import Fraction
from itertools import combinations
from math import comb, log, sqrt
from pathlib import Path
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'pine-reliability-mpl'))
import numpy as np
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

OUT = Path(__file__).resolve().parent

def polynomial_by_paths(paths,n):
    a = [0]*(n+1)
    for k in range(1,len(paths)+1):
        for group in combinations(paths,k):
            union = frozenset().union(*group)
            a[len(union)]+=(-1)**(k+1)
    return a

def polynomial_by_states(paths,n):
    a=[0]*(n+1)
    for mask in range(1<<n):
        state={i for i in range(n) if mask & (1<<i)}
        if not any(path<=state for path in paths):
            continue
        k=len(state)
        for j in range(n-k+1):
            a[k+j]+=(-1)**j*comb(n-k,j)
    return a

def test():
    # All nonempty antichains of nonempty paths for up to four components.
    for n in range(1,5):
        paths=[frozenset(i for i in range(n) if mask&(1<<i)) for mask in range(1,1<<n)]
        for k in range(1,comb(n,n//2)+1):
            for group in combinations(paths,k):
                if any(a<=b or b<=a for a,b in combinations(group,2)):
                    continue
                assert polynomial_by_paths(group,n)==polynomial_by_states(group,n)
    assert polynomial_by_paths([{0},{1,2}],3)==[0,1,1,-1]
    for p in (Fraction(1,7),Fraction(3,8),Fraction(6,7)):
        d=1+p-p*p
        m=1+2*p-3*p*p
        assert (2-6*p)*d-m*(1-2*p)==1-4*p-p*p
    for mu in (0.,0.2,1.,4.):
        Q=np.array([[-2.,2.],[mu,-(mu+1)]])
        for start in ([1.,0.],[0.,1.],[.6,.4]):
            for t in (0.,.3,1.,5.):
                w=start@expm(Q*t)
                h=w[1]/w.sum()
                dw=w@Q
                derivative=(dw[1]*w.sum()-w[1]*dw.sum())/w.sum()**2
                assert np.isclose(derivative,h*h-(3+mu)*h+2)
    print('Exact structure polynomials and the mixed-system derivative checked. Repair equation checked against the absorbing chain.')

def plot():
    x=np.linspace(0,5,301)
    p=np.exp(-x)
    fig,ax=plt.subplots(1,2,figsize=(10,3.8),layout='constrained',sharey=True)
    def line(a,y,label,color,linestyle='-'):
        a.plot(x,y,label=label,color=color,linewidth=2,linestyle=linestyle)
    line(ax[0],np.ones_like(x),'Одна обязательная часть','#737471',':')
    line(ax[0],2*(1-p)/(2-p),'Две взаимозаменяемые','#087c72')
    line(ax[0],(1+2*p-3*p*p)/(1+p-p*p),'A или обе B и C','#a64a1a')
    t=log(sqrt(5)+2)
    ax[0].plot(t,np.interp(t,x,(1+2*p-3*p*p)/(1+p-p*p)),'o',color='#a64a1a',markersize=4)
    Q=np.array([[-2.,2.],[1.,-2.]])
    for old,label,color in [(0,'Вначале исправны обе','#087c72'),(1,'Вначале исправна одна','#a64a1a')]:
        w=np.array([expm(Q*t)[old] for t in x])
        line(ax[1],w[:,1]/w.sum(axis=1),label,color)
    line(ax[1],np.full_like(x,2-sqrt(2)),'Предельный уровень','#737471',':')
    for a,title in zip(ax,['Без ремонта','Две взаимозаменяемые части с ремонтом']):
        a.set(title=title,xlabel='Время в единицах 1/λ',xlim=(0,5),ylim=(0,1.2))
        a.set_axisbelow(True)
        a.spines[['top','right']].set_visible(False)
        a.yaxis.set_major_locator(MaxNLocator(6))
        a.grid(axis='y',alpha=.2)
        a.legend(frameon=False,fontsize=8,loc='lower right')
    ax[0].set_ylabel('Интенсивность отказа системы, h / λ')
    fig.savefig(OUT/'curves.svg',format='svg',metadata={'Date':None})
    plt.close(fig)

if __name__=='__main__':
    test()
    plot()
