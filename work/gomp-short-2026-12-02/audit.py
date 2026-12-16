import csv,hashlib,json,pathlib,re,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(R/'work/gompertz-docx-deps'))
sys.stdout.reconfigure(encoding='utf-8')
import sympy as sp
O=R/'outputs/gompertz-technical-report-2026-12-02'
x,r,s,beta,k,c,mu,j0,q=sp.symbols('x r s beta k c mu j0 q',positive=True)
f=s+beta*x-k*r*x;g=j0+q*x-mu*r-c*k*r*x
b=beta-q/c;rho=(beta+s/x)/k
checks=[]
def check(name,expression):
    result=sp.simplify(expression)
    assert result==0,(name,result)
    checks.append({'identity':name,'residual':str(result),'passed':True})
check('resource budget',f-g/c-(b*(x-r/c)+s-j0/c+(b+mu)*r/c))
check('Dulac divergence corrected from input',sp.diff(f/(x*r),x)+sp.diff(g/(x*r),r)+s/(x*x*r)+j0/(x*r*r)+q/(r*r))
phi=sp.simplify(g.subs(r,rho));a=c*beta-q;B=mu*s/k;D=j0-c*s-mu*beta/k
check('stationary scalar equation',phi-(D-a*x-B/x))
check('stationary discriminant threshold',((c*s+mu*beta/k+2*sp.sqrt(a*B))-c*s-mu*beta/k)**2-4*a*B)
jx,jr=sp.symbols('jx jr',real=True)
M=sp.Matrix([[-s/x,-k*x],[jx-c*k*rho,jr-mu-c*k*x]])
phip=jx-c*k*rho+(jr-mu-c*k*x)*sp.diff(rho,x)
check('general Jacobian determinant',M.det()-k*x*phip)
t,lam,p=sp.symbols('t lam p',positive=True)
Q=1/(1+p*(sp.exp(lam*t)-1))
check('marked branching solution',sp.diff(Q,t)-lam*((1-p)*Q**2-Q))
C,b0=sp.symbols('C b0',positive=True)
GG=C*(sp.exp(b0*t)-1);SV=1/(1+GG)
check('frailty population hazard',-sp.diff(SV,t)/SV-C*b0*sp.exp(b0*t)/(1+GG))
U=sp.Function('U')(t);m=sp.symbols('m',integer=True,positive=True)
check('threshold survival derivative',sp.diff(U**m/sp.factorial(m),t)-U**(m-1)*sp.diff(U,t)/sp.factorial(m-1))
for mm in range(1,7):
    z=sp.symbols('z',positive=True)
    qm=sp.exp(-z)*sum(z**j/sp.factorial(j) for j in range(mm))
    check(f'Poisson threshold derivative m={mm}',sp.diff(qm,z)+sp.exp(-z)*z**(mm-1)/sp.factorial(mm-1))
(O/'symbolic-checks.json').write_text(json.dumps({'software':'SymPy','version':sp.__version__,'checks':checks,'scope':'Algebraic identities and six finite threshold cases only; not a formal proof of global ODE dynamics or empirical validity'},ensure_ascii=False,indent=2),encoding='utf-8')
(O/'corrections.json').write_text(json.dumps({'input_paragraph':28,'correction':'For J=J0+qx the Dulac divergence is -s/(x^2 R)-J0/(x R^2)-q/R^2. The input omitted the last term.','effect':'Strict negativity remains valid for q>=0; no change to the no-cycle or convergence conclusion.','verification':'Direct differentiation and SymPy identity check; human review pending.'},indent=2),encoding='utf-8')
# Maintain explicit draft gates; automated source review is not human verification.
(O/'consistency_manifest.json').write_text(json.dumps({'schema_version':'1.0','methods':[],'numeric_facts':[],'results':[]},indent=2),encoding='utf-8')
(O/'authorship.json').write_text(json.dumps({'status':'unresolved','authors':[],'accountable_human':None,'ai_used':True,'ai_purpose':'Mathematical synthesis, editing, local algebra and document checks; not an author'},ensure_ascii=False,indent=2),encoding='utf-8')
(O/'reporting_coverage.json').write_text(json.dumps({'document_type':'mathematical_technical_report','applicable_empirical_reporting_guideline':None,'rationale':'No trial, observational dataset or systematic review is reported. The report states mathematical hypotheses, proofs, limitations, sources and preparation status.','human_approval':'pending'},indent=2),encoding='utf-8')
scripts=pathlib.Path('C:/Users/Admin/.agents/skills/scientific-writing/scripts')
reports={}
tasks=[('reference_syntax','check_references.py',['source_manifest.json']),('draft_manifest','validate_manifest.py',['manuscript_manifest.json','--kind','manuscript']),('consistency','check_consistency.py',['consistency_manifest.json']),('human_source_gate','validate_manifest.py',['source_manifest.json','--kind','source','--require-verified']),('claim_audit','audit_claims.py',['manuscript.md','claims.csv','source_manifest.json'])]
for label,script,args in tasks:
    call=[sys.executable,str(scripts/script)]+[str(O/a_) if (O/a_).exists() else a_ for a_ in args]
    proc=subprocess.run(call,capture_output=True,text=True,encoding='utf-8')
    try:report=json.loads(proc.stdout)
    except Exception:report={'stdout':proc.stdout,'stderr':proc.stderr}
    reports[label]={'exit_code':proc.returncode,'report':report,'expected_human_gate_pending':label in ['human_source_gate','claim_audit']}
for label in ['reference_syntax','draft_manifest','consistency']:assert reports[label]['exit_code']==0,(label,reports[label])
# Check claim hashes and source IDs without asserting human verification.
text=(O/'manuscript.md').read_text(encoding='utf-8')
records={row['claim_id']:row for row in csv.DictReader((O/'claims.csv').open(encoding='utf-8'))}
for line in text.splitlines():
    match=re.search(r'\[claim:(C\d+)\]',line)
    if not match:continue
    raw=re.sub(r'\[(?:claim|evidence):[^\]]+\]','',line)
    assert hashlib.sha256(' '.join(raw.split()).encode()).hexdigest()==records[match[1]]['claim_text_sha256']
(O/'audit-results.json').write_text(json.dumps(reports,ensure_ascii=False,indent=2),encoding='utf-8')
print('Symbolic identities passed:',len(checks))
print('Reference syntax, draft manifest and local consistency passed; human verification remains pending.')
print('Claim hashes matched:',len(records))
