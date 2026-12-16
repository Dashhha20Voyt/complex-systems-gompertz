"""Exploratory external projection. Field outcomes did not set any coefficient."""
from pathlib import Path
import hashlib
import requests
import numpy as np
import pandas as pd
from scipy.special import ndtr

OUT=Path(__file__).resolve().parent
SHA="899ac9900234cda32d4341b480a38c75e3abb48aea27e84c8a3d521e379da607"
URL="https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0171718.s001&type=supplementary"

def main():
    file=OUT/"raw/field_S1.xlsx"
    if not file.exists():
        r=requests.get(URL,timeout=30)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==SHA
        file.write_bytes(r.content)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==SHA
    data=pd.read_excel(file)
    data.columns=["time","location","period","F","rh"]
    data["C"]=(data.F-32)*5/9
    coeff=pd.read_csv(OUT/"coefficients.csv")
    results=[]
    for location,frame in data.groupby("location"):
        frame=frame.sort_values("time").set_index("time")
        for date in pd.date_range(frame.index.min().normalize(),frame.index.max().normalize()):
            for h,period in [(8,"Day"),(20,"Night")]:
                start=date+pd.Timedelta(hours=h)
                end=start+pd.Timedelta(hours=12)
                times=frame.index
                i,j=times.searchsorted(start,side="right")-1,times.searchsorted(end)
                if i<0 or j>=len(times):
                    continue
                segment=frame.iloc[i:j+1]
                offset=(segment.index-start).total_seconds().to_numpy()/60
                if np.diff(offset).max()>15:
                    continue
                knots=np.r_[0,offset[(offset>0)&(offset<720)],720]
                C=np.interp(knots,offset,segment.C)
                temp=(C[1:]+C[:-1])/2
                step=np.diff(knots)
                rh=np.interp((knots[1:]+knots[:-1])/2,offset,segment.rh)
                assert np.isclose(step.sum(),720)
                for v in coeff.itertuples():
                    base=dict(location=location,period=period,start=start,sex=v.sex,
                        temperature=np.average(temp,weights=step),humidity=np.average(rh,weights=step),
                        fraction_below34=step[temp<34].sum()/720,fraction_above38=step[temp>38].sum()/720)
                    for model in ["extrapolated","bounded_rates"]:
                        # Same rank of thermal vulnerability through a period. No repair.
                        effective=temp if model=="extrapolated" else np.minimum(temp,38)
                        rate=np.exp(-v.a-v.b*(effective-36))
                        if model=="bounded_rates":
                            rate[temp<34]=0
                        dose=step@rate
                        predicted=ndtr(np.log(dose)/v.sigma) if dose>0 else 0
                        results.append(dict(**base,model=model,dose=dose,p=predicted))
    out=pd.DataFrame(results)
    out.to_csv(OUT/"field_exposures.csv",index=False)
    summary=out.groupby(["period","sex","model"],as_index=False).agg(
        windows=("p","size"),failure=("p","mean"),T_C=("temperature","mean"),
        RH=("humidity","mean"),below34=("fraction_below34","mean"),above38=("fraction_above38","mean"))
    summary["functional_survival"]=1-summary.failure
    summary.to_csv(OUT/"field_summary.csv",index=False)
    print(summary.round(4).to_string(index=False))

if __name__=="__main__":
    main()
