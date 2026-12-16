// A two-terminal reliability network. Blocks are in series and copies in parallel.
// Each Boolean denotes a working (closed) switch. Node and browser use identical geometry.
function reliabilityCircuit(blocks, options={}) {
  const {interactive=false,labels=true}=options;
  const n=blocks.length, m=Math.max(...blocks.map(b=>b.length));
  const step=100, gap=33, top=labels?31:16, left=19;
  const yMid=top+(m-1)*gap/2, W=left*2+step*n, H=top+(m-1)*gap+17;
  const green='#265a55', red='#a02b42', wire='#625c64', paper='#fffcf9';
  const wireLine=(x,y,u,v,c=wire,w=2.15)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+c+'" stroke-width="'+w+'" stroke-linecap="round"/>';
  const contact=(x,y,c)=>'<circle cx="'+x+'" cy="'+y+'" r="2.65" fill="'+paper+'" stroke="'+c+'" stroke-width="1.7"/>';
  let svg=wireLine(3,yMid,left+10,yMid);
  blocks.forEach((b,i)=>{
    const x=left+i*step, a=x+10, z=x+90, offset=yMid-(b.length-1)*gap/2;
    svg+='<g class="circuit-block">'+wireLine(a,offset,a,offset+(b.length-1)*gap)+wireLine(z,offset,z,offset+(b.length-1)*gap);
    if(labels)svg+='<text x="'+(x+50)+'" y="13" text-anchor="middle" fill="#574b52" font-family="Arial" font-size="12" font-weight="bold">'+String.fromCharCode(65+i)+'</text>';
    b.forEach((on,j)=>{
      const y=offset+j*gap,L=x+37,R=x+64,col=on?green:red;
      const attrs=interactive?' role="button" tabindex="0" aria-label="Toggle copy '+(j+1)+' in function '+String.fromCharCode(65+i)+'" aria-pressed="'+(!on)+'" data-copy="'+i+'-'+j+'"':'';
      svg+='<g'+attrs+'><title>'+String.fromCharCode(65+i)+(j+1)+(on?' · closed':' · open')+'</title><rect x="'+(a+2)+'" y="'+(y-14)+'" width="76" height="28" fill="transparent"/>'+wireLine(a,y,L,y)+wireLine(R,y,z,y)+wireLine(L,y,on?R:R-3,on?y:y-12,col,3)+contact(L,y,col)+contact(R,y,col)+'</g>';
    });
    if(i<n-1)svg+=wireLine(z,yMid,x+step+10,yMid);
    svg+='</g>';
  });
  svg+=wireLine(left+(n-1)*step+90,yMid,W-3,yMid);
  const live=blocks.every(row=>row.some(Boolean));
  return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+W+' '+H+'" width="'+W+'" height="'+H+'" role="'+(interactive?'group':'img')+'" aria-label="'+(live?'Continuous current path':'Interrupted current path')+'">'+svg+'</svg>';
}
