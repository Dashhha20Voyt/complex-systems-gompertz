"""Independent exact algebra checks; these supplement, rather than replace, proofs."""
import json,pathlib,sys
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'work'/'gompertz-docx-deps'))
import sympy as S
sys.stdout.reconfigure(encoding='utf-8')
out=ROOT/'outputs'/'gompertz-checked-report'
out.mkdir(parents=True,exist_ok=True)
s,beta,k,R,x,J0,q,mu,c=S.symbols('s beta k R x J0 q mu c',positive=True)
checks=[]
def check(name,expr):
    result=S.simplify(S.expand(expr))
    assert result==0,(name,result)
    checks.append({'name':name,'result':'exact zero'})
f=s+beta*x-k*R*x;g=J0+q*x-mu*R-c*k*R*x
b=beta-q/c;y=x-R/c
check('adaptive resource cancellation',f-g/c-(b*y+s-J0/c+(b+mu)*R/c))
r=(beta+s/x)/k
Phi=S.simplify(g.subs(R,r))
check('stationary resource curve',Phi-(J0-c*s-mu*beta/k+(q-c*beta)*x-mu*s/(k*x)))
Mx=S.Matrix([f,g]).jacobian([x,R]).subs(R,r)
check('nullcline determinant',Mx.det()-k*x*S.diff(Phi,x))
check('stationary trace',S.trace(Mx)-(-s/x-mu-c*k*x))
check('stationary determinant',Mx.det()-(mu*s/x+k*(q-c*beta)*x))
a,B,D=S.symbols('a B D',real=True)
check('discriminant identity',((D**2-4*a*B)*x**2-(a*x**2-B)**2).subs(D,(a*x**2+B)/x))
apos=S.symbols('apos',positive=True)
xcrit=S.sqrt(mu*s/(k*apos))
Jcrit=c*s+mu*beta/k+2*S.sqrt(apos*mu*s/k)
check('fold threshold for c beta minus q positive',
      Phi.subs(q,c*beta-apos).subs({x:xcrit,J0:Jcrit}))
Jx,JR,L=S.symbols('Jx JR L',real=True)
M=S.Matrix([[-s/x,-k*x],[Jx-c*k*R,-L]])
check('general J local determinant',M.det()-k*x*(Jx-c*k*R+L*s/(k*x*x)))
t,A,gamma,K,U0,kappa,alpha=S.symbols('t A gamma K U0 kappa alpha',positive=True)
Z=U0**alpha+A/(K*gamma)*(S.exp(gamma*t)-1)
xinv=S.diff(Z**(1/alpha),t)/kappa
check('inverse clock differentiation',xinv-(A/(K*alpha*kappa))*S.exp(gamma*t)*Z**(1/alpha-1))
U=S.Function('U')(t)
for m in range(1,7):
    surv=S.exp(-K*U**m)
    check('threshold hazard m='+str(m),-S.diff(surv,t)/surv-K*m*U**(m-1)*S.diff(U,t))
    u=S.symbols('u',positive=True)
    Q=S.exp(-u)*sum(u**j/S.factorial(j) for j in range(m))
    check('Erlang first passage density m='+str(m),-S.diff(Q,u)-S.exp(-u)*u**(m-1)/S.factorial(m-1))
    lead=S.limit((1-Q)/u**m,u,0,dir='+')
    assert lead==1/S.factorial(m)
    checks.append({'name':'Erlang small clock m='+str(m),'result':str(lead)})
    C0=S.symbols('C0',positive=True)
    Hg=C0*(S.exp(b*t)-1)**m
    check('multihit Gompertz correction m='+str(m),S.diff(Hg,t)-m*b*C0*S.exp(m*b*t)*(1-S.exp(-b*t))**(m-1))
# Critical adaptive feedback admits an exact invariant line and linear damage.
check('critical invariant reserve',g.subs({q:c*beta,J0:mu*beta/k,R:beta/k}))
check('critical linear damage',f.subs(R,beta/k)-s)
# An exponentially distributed common frailty changes survival and its hazard.
v=S.symbols('v',positive=True)
mixed=1/(1+v*(S.exp(gamma*t)-1))
check('frailty mixture hazard',-S.diff(mixed,t)/mixed-v*gamma*S.exp(gamma*t)/(1+v*(S.exp(gamma*t)-1)))
record={'tool':'SymPy','version':S.__version__,'checks':checks,
 'scope':'Exact symbolic identities and six Erlang examples; not a proof of global ODE behavior or all m.'}
(out/'symbolic-checks.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print('EXACT SYMBOLIC CHECKS PASSED:',len(checks))
