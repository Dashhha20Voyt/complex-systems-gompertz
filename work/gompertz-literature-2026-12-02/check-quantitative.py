"""Exact identity audit and reproducible, explicitly synthetic numerical checks."""
import json, math, pathlib, sys
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'work/gompertz-docx-deps'))
import sympy as sp
OUT=ROOT/'outputs/gompertz-quantitative-2026-12-02'
OUT.mkdir(parents=True,exist_ok=True)
s,beta,k,c,mu,x,R,J0,q,eps,Delta=sp.symbols('s beta k c mu x R J0 q eps Delta',positive=True)
E=sp.symbols('E',real=True)
f=s+beta*x-k*R*x
g=J0+q*x+eps-mu*R-c*k*R*x
b=beta-q/c
identities={}
def check(name,lhs,rhs):
    value=sp.factor(sp.cancel(lhs-rhs))
    assert value==0,(name,value)
    identities[name]=True
check('bounded_nonlinear_budget',f-g/c,b*(x-R/c)+s-J0/c+(b+mu)*R/c-eps/c)
gc=(c*s+mu*beta/k+Delta+c*beta*x-mu*R-c*k*R*x)
check('critical_shift',gc.subs(R,E+beta/k),c*s+Delta-(mu+c*k*x)*E)
fc=s-k*x*E
ge=c*s+Delta-(mu+c*k*x)*E
check('critical_budget',fc-ge/c,(-Delta+mu*E)/c)
check('stationary_curvature',(-k*x*ge).subs(E,s/(k*x)),mu*s-k*x*Delta)
check('original_dulac',sp.diff(f/(x*R),x)+sp.diff(g.subs(eps,0)/(x*R),R),
      -s/(x*x*R)-J0/(x*R*R)-q/(R*R))
a=sp.symbols('a',real=True)
check('critical_shifted_dulac',sp.diff(fc/(x*E),x)+sp.diff((a-(mu+c*k*x)*E)/(x*E),E),
      -s/(x*x*E)-a/(x*E*E))
K=mu/(c*k)
reff=J0/c-(q/c)*K
check('equilibrium_saturating_repair',f.subs(R,(J0+q*x)/(mu+c*k*x)),s+b*x-reff*x/(K+x))
xe=mu*s/(k*Delta); Ee=Delta/mu
Jac=sp.Matrix([fc,ge]).jacobian([x,E]).subs({x:xe,E:Ee})
check('critical_equilibrium_determinant',Jac.det(),k*Delta)
check('critical_equilibrium_trace',sp.trace(Jac),-k*Delta/mu-mu-c*mu*s/Delta)
for m in range(1,9):
    u=sp.symbols('u',nonnegative=True)
    poly=sum(u**j/sp.factorial(j) for j in range(m))
    Q=sp.exp(-u)*poly
    check(f'poisson_survival_derivative_m{m}',sp.diff(Q,u),-sp.exp(-u)*u**(m-1)/sp.factorial(m-1))
    check(f'finite_hazard_ratio_m{m}',-sp.diff(Q,u)/Q,u**(m-1)/(sp.factorial(m-1)*poly))

# A concrete parameter-only sufficient window, not data or biological calibration.
par=dict(s=1,beta=1,k=1,c=1,mu=1,J0=.1,q=.2,x0=10,R0=.1,kappa=1e-5,n=10000,m=2)
bnum=.8; M=.2; G=1.26; L=1.775; Cminus=8.325; Cplus=11.475
T1,T2=6.,12.
etaU=(1+bnum*L*T1/Cminus)*math.exp(-bnum*T1)
etax=L/Cminus*math.exp(-bnum*T1)
Umax=par['kappa']*(Cplus/bnum*math.expm1(bnum*T2)+L*T2)
umax=par['n']**(-1/par['m'])*Umax
lo=(1-etaU)**(par['m']-1)*(1-etax)*math.exp(-umax)
hi=(1+etaU)**(par['m']-1)*(1+etax)
survival_lower=math.exp(-Umax**par['m']/math.factorial(par['m']))
assert lo>.95 and hi<1.05 and survival_lower>.1
example=dict(parameters=par,T1=T1,T2=T2,M=M,G=G,L=L,Cminus=Cminus,Cplus=Cplus,
             etaU=etaU,etax=etax,Umax=Umax,umax=umax,ratio_lower=lo,ratio_upper=hi,
             survival_lower=survival_lower,
             continuous_interval_reason='Both eta functions decrease here since L/Cminus<1; Umax increases.')

def critical_run(delta,step_factor,stop=1000.):
    xx,rr,tt=1.,2.,0.
    def rhs(v,w):return 1+v-v*w,2+delta+v-w-v*w
    while tt<stop:
        dt=min(.05,step_factor/(3+xx+rr),stop-tt)
        ka=rhs(xx,rr)
        kb=rhs(xx+dt*ka[0]/2,rr+dt*ka[1]/2)
        kc=rhs(xx+dt*kb[0]/2,rr+dt*kb[1]/2)
        kd=rhs(xx+dt*kc[0],rr+dt*kc[1])
        xx+=dt*(ka[0]+2*kb[0]+2*kc[0]+kd[0])/6
        rr+=dt*(ka[1]+2*kb[1]+2*kc[1]+kd[1])/6
        tt+=dt
    return dict(delta=delta,t=stop,x=xx,R=rr,
                diagnostic=xx/(-delta*stop) if delta<0 else xx/math.sqrt(2*stop) if delta==0 else xx/(1/delta))
numerics=[]
for delta in (-.5,0.,.5):
    coarse=critical_run(delta,.4)
    fine=critical_run(delta,.2)
    relative_step_change=abs(coarse['x']-fine['x'])/fine['x']
    assert relative_step_change<1e-6
    numerics.append(dict(coarse=coarse,fine=fine,relative_step_change=relative_step_change))
result=dict(sympy_version=sp.__version__,exact_identities=identities,count=len(identities),
            window_example=example,synthetic_critical_ODE_RK4=numerics,
            status='Symbolic identities and numerical consistency checks; numerical agreement is not a proof of asymptotics.')
(OUT/'mathematical-checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
