from common import np,pd,hazard,save,jack,clustered,student
import causes


def intensity(h,people):
    d=hazard.exposure("human",h,fixed_mid=True)
    X,names,_=hazard.design(d,np.ones(len(d),bool),"human","interaction")
    lag=(d.attained-d.entry).to_numpy()/5
    w=d.wt.to_numpy()/d.wt.mean()
    rows=[]
    for label in ("main","time_since_exam"):
        if label=="time_since_exam":
            X=np.column_stack([X,lag,lag*d.blood])
            names=names+["lag","lag_blood"]
        b,inv,mu=hazard.poisson(X,w,d.event.to_numpy(),d.duration.to_numpy())
        infl,df=clustered(d,(X*(w*(d.event.to_numpy()-mu))[:,None])@inv)
        i=names.index("mod_blood")
        for age in (50,75,"ratio"):
            r=np.zeros(len(b))
            if age=="ratio":
                r[i]=25/39
            else:
                r[i]=(age-59.5)/39
                r[names.index("blood")]=r[names.index("blood2")]=1
                if label=="time_since_exam":r[names.index("lag_blood")]=.2
            est=r@b;rad=student.ppf(.975,df)*np.linalg.norm(infl@r)
            rows.append(dict(months=h,model=label,contrast=age,HR=np.exp(est),lo=np.exp(est-rad),hi=np.exp(est+rad),
                n=d.id.nunique(),events=int(d.event.sum()),events_exam40_59=int(d.loc[d.entry<60,"event"].sum()),
                person_years=d.duration.sum(),censored_before_h=int(((people.died==0)&(people.months<h)).sum())))
    return rows


def main():
    d=hazard.people(); hrows=[];crows=[];folds=[]
    for h in (60,120):
        hrows+=intensity(h,d)
        minimum=d[d.died.eq(0)].groupby("cycle").months.min()
        g=d[d.cycle.isin(minimum[minimum>=h].index)]
        stats,s=causes.scores(g,h)
        cycles=sorted(g.cycle.unique())
        result=stats.rename("estimate").to_frame()
        if len(cycles)>=4:
            result=jack(stats,[causes.scores(g[g.cycle!=year],h)[0] for year in cycles])
        ys=causes.outcomes(g,h)
        result=result.reset_index()
        counts=dict(zip(causes.CAUSES,ys.sum(axis=0)))
        result["events"]=result.cause.map(counts)
        crows.append(result.assign(months=h,n=len(g),cycles=len(cycles)))
        folds.append(s.assign(months=h))
    save("human_intensity",hrows)
    save("human_causes",pd.concat(crows));save("human_cause_folds",pd.concat(folds))


if __name__=="__main__":main()
