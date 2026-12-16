"""Include uncertainty of both the frozen mouse coefficient and the human validation."""
from common import np,pd,save,student
from forecast import frame,early_fit,test


if __name__=="__main__":
    m=frame("mouse",150);m=m[~m.old]
    h=frame("human",60)
    b=early_fit(m)[-1]
    def locked(data,coef):
        return test(data,.5,coef)[0].loc["mouse_RDW_locked"]
    point=locked(h,b)
    mouse=pd.concat([locked(h,early_fit(m[m.fold!=k])[-1]) for k in m.fold.unique()],axis=1)
    human=pd.concat([locked(h[h.fold!=k],b) for k in h.fold.unique()],axis=1)
    v=mouse.var(axis=1)*25/6;u=human.var(axis=1)*9/4
    dof=(u+v)**2/(u*u/3+v*v/5)
    radius=student.ppf(.975,dof)*np.sqrt(u+v)
    save("transfer_joint_intervals",pd.DataFrame(dict(estimate=point,lo=point-radius,hi=point+radius,df=dof)).reset_index())
