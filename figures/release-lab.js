(()=>{
const el=id=>document.getElementById(id),num=id=>+el(id).value;
const model=JSON.parse(el('modelData').textContent),red='#a32c40',green='#235555',pink='#bd8390',ink='#30272b';
const txt=(x,y,v,size=13,align='start',color=ink,bold=false)=>'<text x="'+x+'" y="'+y+'" text-anchor="'+align+'" fill="'+color+'" font-family="Arial,sans-serif" font-size="'+size+'" '+(bold?'font-weight="700"':'')+'>'+v+'</text>';
const ln=(a,b,c,d,col,style='')=>'<line x1="'+a+'" y1="'+b+'" x2="'+c+'" y2="'+d+'" stroke="'+col+'" '+style+'/>';
const short=v=>Math.abs(v)<.00001?'0':Number(v.toPrecision(3)).toString();
function graph(id,title,xlab,series,{cap,percent=false,mark=null,points=false}={}){
 const box=el(id),W=Math.max(300,Math.min(700,Math.round(box.clientWidth))),H=W<420?213:250,L=49,R=15,T=41,B=48;
 const xmax=Math.max(...series.flatMap(a=>a.val.map(q=>q[0]))),raw=Math.max(.001,...series.flatMap(a=>a.val.map(q=>q[1]))),p10=10**Math.floor(Math.log10(raw)),max=cap??Math.ceil(raw/p10*2)*p10/2;
 const X=x=>L+(W-L-R)*x/xmax,Y=y=>T+(H-T-B)*(1-y/max);
 let svg=txt(4,17,title,W<360?13:15,'start',ink,true);
 for(let i=0;i<=4;i++){const y=i*max/4;svg+=ln(L,Y(y),W-R,Y(y),'#e3d3cc')+txt(L-5,Y(y)+4,percent?Math.round(y*100)+'%':short(y),11,'end');}
 for(let i=0;i<=4;i++){const x=i*xmax/4;svg+=txt(X(x),H-B+17,short(x),11,'middle');}
 svg+=txt(W/2,H-5,xlab,12,'middle','#665458');
 if(mark!==null)svg+=ln(X(mark),T,X(mark),H-B,'#99858a','stroke-dasharray="3 3"');
 for(const a of series){let path=a.val.map(([x,y],j)=>(j?'L':'M')+X(x).toFixed(2)+' '+Y(y).toFixed(2)).join(' ');
 svg+='<path d="'+path+'" fill="none" stroke="'+a.c+'" stroke-width="2.8" '+(a.dash?'stroke-dasharray="6 4"':'')+'/>';
 if(points||mark!==null)for(const [x,y] of a.val){if(!points&&Math.abs(x-mark)>1e-5)continue;svg+='<circle cx="'+X(x)+'" cy="'+Y(y)+'" r="3.6" fill="'+a.c+'"><title>'+short(x)+', '+short(y)+'</title></circle>';}}
 box.innerHTML='<svg viewBox="0 0 '+W+' '+H+'" aria-hidden="true">'+svg+'</svg>';
}
const setV=ids=>ids.forEach(id=>el(id+'V').value=short(num(id)));
let failed=new Set(),last='';
function base(){
 const B=num('blocks'),m=num('copies'),lam=num('lam'),v=num('viable');setV(['blocks','copies','lam','viable']);
 if(last!==B+'x'+m){last=B+'x'+m;failed.clear();}
 const r0=1-(1-v)**m,s=[],h=[];
 for(let j=0;j<=128;j++){const t=j/8,p=v*Math.exp(-lam*t),q=1-p,r=1-q**m;s.push([t,(r/r0)**B]);h.push([t,B*m*lam*p*q**(m-1)/r]);}
 graph('baseS','Cohort survival','Age (model time units)',[{val:s,c:green}],{cap:1,percent:true});
 graph('baseH','Mortality rate per time unit','Age (model time units)',[{val:h,c:red}]);
 const states=Array.from({length:B},(_,i)=>Array.from({length:m},(_,j)=>!failed.has(i+'-'+j)));
 const live=states.every(block=>block.some(Boolean));el('wires').innerHTML=reliabilityCircuit(states,{interactive:true});el('alive').textContent=live?'All essential functions operate.':'An essential function has lost every copy.';el('alive').classList.toggle('lost',!live);
}
el('wires').addEventListener('click',e=>{const b=e.target.closest('[data-copy]');if(!b)return;const id=b.dataset.copy;failed.has(id)?failed.delete(id):failed.add(id);base();el('wires').querySelector('[data-copy="'+id+'"]').focus()});
el('wires').addEventListener('keydown',e=>{if(e.target.hasAttribute('data-copy')&&(e.key===' '||e.key==='Enter')){e.preventDefault();e.target.dispatchEvent(new MouseEvent('click',{bubbles:true}));}});function repair(){setV(['time']);const t=num('time'),cols=[pink,green,red],names=['No repair','Equal shares','Weakest first'];graph('repairPlot','Survival of the nine-unit system','Age (model time units)',model.network.map((a,i)=>({c:cols[i],val:a.map(([x,y])=>[x,y])})),{cap:1,percent:true,mark:t});
el('rNums').innerHTML=model.network.map((a,i)=>'<div class="num"><span>'+names[i]+'</span><b style="color:'+cols[i]+'">'+(100*a[Math.round(t*4)][1]).toFixed(1)+'%</b></div>').join('');}
function phase(){
 const ids=['beta','delta','gamma','initial','kcut'];setV(ids);
 const beta=num('beta'),d=num('delta')+num('gamma'),x0=num('initial'),k=num('kcut'),g=beta-d,s=.012;
 const W=540,H=338,L=48,R=17,T=29,B=53,X=b=>L+b/.4*(W-L-R),Y=r=>T+(1-r/.6)*(H-T-B),bmax=.4;
 const region=(pp,c)=>'<polygon points="'+pp.map(([b,r])=>X(b)+','+Y(r)).join(' ')+'" fill="'+c+'"/>';
 let svg='<defs><clipPath id="frame"><rect x="'+L+'" y="'+T+'" width="'+(W-L-R)+'" height="'+(H-T-B)+'"/></clipPath></defs><g clip-path="url(#frame)">'+region([[0,0],[.4,0],[.4,.6],[0,.6]],'#f5e1cf')+region([[0,0],[.4,0],[.4,.4]],'#ebbac0');
 if(x0>0){const a=s/x0;svg+=region([[0,a],[.4,.4+a],[.4,Math.max(.61,.45+a)],[0,Math.max(.61,.45+a)]],'#c1d9d4')+ln(X(0),Y(a),X(.4),Y(.4+a),green,'stroke-dasharray="6 4" stroke-width="2"');}
 svg+=ln(X(0),Y(0),X(.4),Y(.4),red,'stroke-width="2"')+'</g>';
 for(let i=0;i<5;i++)svg+=txt(X(i/10),H-B+18,short(i/10),12,'middle');for(let i=0;i<4;i++)svg+=txt(L-7,Y(i*.2)+4,short(i*.2),12,'end');
 svg+=txt(L,17,'Repair + growth dilution, δ + γ',14,'start',ink,true)+txt(W/2,H-7,'Damage propagation, β (per time unit)',14,'middle')+txt(X(.275),Y(.09),'Amplification',13,'middle','#82293c',true);
 if(x0>0 && s/x0<.29)svg+=txt(X(.087),Y(.53),'Decline',13,'middle',green,true);
 svg+='<circle cx="'+X(beta)+'" cy="'+Y(d)+'" r="7" stroke="white" stroke-width="3" fill="#28232a"/>';
 el('phaseMap').innerHTML='<svg viewBox="0 0 540 338" aria-hidden="true">'+svg+'</svg>';
 el('phaseMap').onclick=e=>{const s=el('phaseMap').firstElementChild,pt=s.createSVGPoint();pt.x=e.clientX;pt.y=e.clientY;const p=pt.matrixTransform(s.getScreenCTM().inverse());
 let b=Math.min(.4,Math.max(0,(p.x-L)/(W-L-R)*.4)),v=Math.min(.6,Math.max(0,(H-B-p.y)/(H-T-B)*.6));el('beta').value=b.toFixed(2);let gam=Math.min(num('gamma'),v);if(v-gam>.5)gam=v-.5;el('gamma').value=gam.toFixed(2);el('delta').value=(v-gam).toFixed(2);phase();};
 let total=0,prev=0;const hs=[],ss=[];for(let j=0;j<=180;j++){const t=j/18,x=Math.abs(g)<1e-10?x0+s*t:x0*Math.exp(g*t)+s*Math.expm1(g*t)/g,h=.8*x**k;if(j)total+=(h+prev)/36;prev=h;hs.push([t,h]);ss.push([t,Math.exp(-total)]);}
 const verdict=Math.abs(g)<1e-9?(x0===0?'Balanced rates · exact Weibull survival':'Balanced rates · shifted Weibull survival'):g>0?'Propagation dominates · a Gompertz-like interval can emerge':Math.abs(s+g*x0)<1e-8?'At equilibrium · a mortality plateau':s+g*x0>0?'Starting below equilibrium · risk rises toward a plateau':'Starting above equilibrium · risk declines toward a plateau';
 el('phaseVerdict').textContent=verdict;graph('phaseH','Mortality rate per time unit','Age (model time units)',[{val:hs,c:red}]);graph('phaseS','Cohort survival','Age (model time units)',[{val:ss,c:green}],{cap:1,percent:true});
}
const presets={amp:[.35,.04,.01,.08,1],bal:[.2,.15,.05,0,1],rise:[.2,.24,.02,.08,1],drop:[.1,.33,.06,.22,1]};
document.querySelectorAll('[data-p]').forEach(b=>b.onclick=()=>{['beta','delta','gamma','initial','kcut'].forEach((id,j)=>el(id).value=presets[b.dataset.p][j]);phase()});
function transfer(){graph('transferPlot','D. conformis seedlings · Sabah, plot 11','Years since the second census',[['#30272b',1], [red,2],[green,3]].map(([c,i])=>({c,val:[[0,1],...model.tree.map(r=>[r[0],r[i]])],dash:i===2})),{cap:1,percent:true,points:true});}
let patterns=[['System A',[[0,0,0],[1,1,0],[1,0,1],[0,1,1]],0],['System B',[[1,0,0],[0,1,0],[0,0,1],[1,1,1]],25]];
el('parity').innerHTML=patterns.map(([n,arr,p])=>'<div><strong>'+n+'</strong><div class="circuit-pats">'+arr.map(row=>reliabilityCircuit([row.map(v=>!v)],{labels:false})).join('')+'</div><b>'+p+'% die.</b> Any unit fails in 50% of cases. Any specified pair fails in 25%.</div>').join('');
for(const [ids,fn] of [[['blocks','copies','lam','viable'],base],[['time'],repair],[['beta','delta','gamma','initial','kcut'],phase]])ids.forEach(id=>el(id).oninput=fn);
el('export').onclick=()=>{const a=document.createElement('a'),e=JSON.parse(el('evidence-data').textContent),u=URL.createObjectURL(new Blob([JSON.stringify({networkAndTransfer:model,studyAtlas:e.cases,comparison:JSON.parse(el('comparison-data').textContent)},null,2)],{type:'application/json'}));a.href=u;a.download='gompertz-figure-data.json';a.click();setTimeout(()=>URL.revokeObjectURL(u),500);};
let activeShape='g';const shapes={g:[x=>.08*Math.exp(.23*x),x=>.08*Math.expm1(.23*x)/.23,'Gompertz · mortality increases by the same proportion per unit of age.'],w:[x=>.08*(1+x*.25),x=>.08*(x+.125*x*x),'Weibull · this adult window starts at positive risk. A shape-two Weibull model gives a linear increase in hazard.'],c:[x=>.08,x=>.08*x,'Constant hazard · a mortality plateau produces exponential survival.'],d:[x=>.08/(1+.24*x),x=>.08*Math.log1p(.24*x)/.24,'Declining hazard · the starting cohort continues to shrink, even as the risk among survivors falls.']};
function shape(){let [h,H,n]=shapes[activeShape];const a=Array.from({length:101},(_,i)=>i*.08);graph('shapeH','Mortality rate per time unit','Age since entry (model time units)',[{val:a.map(t=>[t,h(t)]),c:red}],{cap:.6});graph('shapeS','Survival from entry','Age since entry (model time units)',[{val:a.map(t=>[t,Math.exp(-H(t))]),c:green}],{cap:1,percent:true});el('shapeNote').textContent=n+' Illustrative model.';document.querySelectorAll('[data-shape]').forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.shape===activeShape)));}
document.querySelectorAll('[data-shape]').forEach(b=>b.onclick=()=>{activeShape=b.dataset.shape;shape()});
let timer;function draw(){shape();base();repair();phase();transfer()}window.addEventListener('resize',()=>{clearTimeout(timer);timer=setTimeout(draw,120)});draw();
})();
