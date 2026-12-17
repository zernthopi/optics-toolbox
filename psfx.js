// Shared helper: x and y cross-sections drawn below and to the right of a PSF image.
// Click or drag on the image to move the cut; the "Centre" button puts it back on the default point.
window.PSFX=(()=>{
 const NS='http://www.w3.org/2000/svg';
 function wrap(c){const fig=c.closest('.fig')||c;if(fig.parentElement&&fig.parentElement.classList.contains('psfx'))return fig.parentElement;
  const g=document.createElement('div');g.className='psfx';fig.parentNode.insertBefore(g,fig);g.appendChild(fig);
  const sy=document.createElementNS(NS,'svg'),sx=document.createElementNS(NS,'svg'),cn=document.createElement('div'),ov=document.createElement('canvas');
  sy.setAttribute('class','psfx-y');sx.setAttribute('class','psfx-x');cn.className='psfx-c';sy.setAttribute('aria-hidden','true');sx.setAttribute('aria-hidden','true');
  ov.className='psfx-o';ov.title='Click or drag to move the cross-section cuts';fig.appendChild(ov);
  cn.innerHTML='<span class="psfx-t"></span><button type="button" class="psfx-r" title="Put the cuts back on the default point">Centre</button>';
  g.append(sy,sx,cn);
  const mh=parseFloat(getComputedStyle(fig).maxHeight);if(isFinite(mh)&&getComputedStyle(fig).aspectRatio.startsWith('1'))g.style.maxWidth=(mh+86)+'px';
  const at=e=>{const m=g._m;if(!m)return null;const b=ov.getBoundingClientRect(),px=(e.clientX-b.left)*m.dpr,py=(e.clientY-b.top)*m.dpr;
   const u=-m.hx+(px-m.x0)/m.wi*2*m.hx,v=m.hy-(py-m.y0)/m.hi*2*m.hy;return{u:Math.max(-m.hx,Math.min(m.hx,u)),v:Math.max(-m.hy,Math.min(m.hy,v))}};
  let drag=false;
  ov.addEventListener('pointerdown',e=>{if(!g._o||g._o.off)return;drag=true;ov.setPointerCapture(e.pointerId);const p=at(e);if(p){g._cut=p;render(g)}e.preventDefault()});
  ov.addEventListener('pointermove',e=>{if(!drag)return;const p=at(e);if(p){g._cut=p;render(g)}});
  const end=()=>{drag=false};ov.addEventListener('pointerup',end);ov.addEventListener('pointercancel',end);
  cn.querySelector('.psfx-r').addEventListener('click',()=>{g._cut=null;render(g)});
  return g}
 const nice=s=>{const r=s/4,p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p};
 const fmt=v=>{const a=Math.abs(v);return a<1e-12?'0':a>=100?v.toFixed(0):a>=10?(+v.toFixed(1)).toString():(+v.toPrecision(2)).toString()};
 function render(g){const o=g._o,sy=g.querySelector('.psfx-y'),sx=g.querySelector('.psfx-x'),cn=g.querySelector('.psfx-c'),ov=g.querySelector('.psfx-o'),t=cn.querySelector('.psfx-t'),rb=cn.querySelector('.psfx-r');
  const dpr=o.dpr||1;ov.width=Math.max(1,Math.round(ov.clientWidth*dpr));ov.height=Math.max(1,Math.round(ov.clientHeight*dpr));const x=ov.getContext('2d');x.clearRect(0,0,ov.width,ov.height);
  if(o.off){sy.innerHTML='';sx.innerHTML='';t.textContent=o.note||'';rb.hidden=true;return}
  const[x0,y0,wi,hi]=o.rect,hx=o.half,hy=o.halfY||o.half,dec=o.dec||4,N=260,moved=!!g._cut,cx=moved?g._cut.u:(o.cx||0),cy=moved?g._cut.v:(o.cy||0);
  g._m={x0,y0,wi,hi,hx,hy,dpr};rb.hidden=!moved;
  const tv=v=>{v=Math.max(0,v);return o.log?Math.max(0,(Math.log10(Math.max(v,10**-dec))+dec)/dec):Math.min(1,v)};
  const U=u=>(x0+(u+hx)/(2*hx)*wi)/dpr,V=v=>(y0+(hy-v)/(2*hy)*hi)/dpr;
  x.lineWidth=(moved?1.5:1)*dpr;x.setLineDash([3*dpr,4*dpr]);x.strokeStyle=moved?'rgba(255,210,31,.9)':'rgba(255,210,31,.55)';x.beginPath();x.moveTo(x0,V(cy)*dpr);x.lineTo(x0+wi,V(cy)*dpr);x.stroke();
  x.strokeStyle=moved?'rgba(176,108,255,1)':'rgba(176,108,255,.75)';x.beginPath();x.moveTo(U(cx)*dpr,y0);x.lineTo(U(cx)*dpr,y0+hi);x.stroke();x.setLineDash([]);
  if(moved){x.strokeStyle='#fff';x.lineWidth=1.5*dpr;x.beginPath();x.arc(U(cx)*dpr,V(cy)*dpr,6*dpr,0,7);x.stroke()}
  {const W=sx.clientWidth,H=sx.clientHeight;if(W&&H){const b=H-16,tp=4,Y=v=>b-tv(v)*(b-tp);let p='',h='';
   for(let i=0;i<=N;i++){const u=-hx+2*hx*i/N;p+=(i?'L':'M')+U(u).toFixed(1)+','+Y(o.f(u,cy)).toFixed(1)}
   h+=`<line x1="0" x2="${W}" y1="${b}" y2="${b}" stroke="var(--line)"/><line x1="0" x2="${W}" y1="${(b+tp)/2}" y2="${(b+tp)/2}" stroke="var(--line)" stroke-dasharray="2 4"/>`;
   const st=nice(2*hx);for(let u=-Math.floor(hx/st)*st;u<=hx+1e-9;u+=st){const X=U(u);if(X<8||X>W-8)continue;h+=`<line x1="${X}" x2="${X}" y1="${b}" y2="${b+3}" stroke="var(--mut)"/><text x="${X}" y="${H-3}" text-anchor="middle">${fmt(u)}</text>`}
   h+=`<line x1="${U(cx)}" x2="${U(cx)}" y1="${tp}" y2="${b}" stroke="var(--blue)" stroke-dasharray="2 3" opacity=".7"/><path d="${p}" fill="none" stroke="var(--acc)" stroke-width="1.8"/>`;sx.innerHTML=h}}
  {const W=sy.clientWidth,H=sy.clientHeight;if(W&&H){const l=4,r=W-4,X=v=>l+tv(v)*(r-l);let p='',h='';
   for(let i=0;i<=N;i++){const v=-hy+2*hy*i/N;p+=(i?'L':'M')+X(o.f(cx,v)).toFixed(1)+','+V(v).toFixed(1)}
   h+=`<line x1="${l}" x2="${l}" y1="0" y2="${H}" stroke="var(--line)"/><line x1="${(l+r)/2}" x2="${(l+r)/2}" y1="0" y2="${H}" stroke="var(--line)" stroke-dasharray="2 4"/>`;
   h+=`<line x1="${l}" x2="${r}" y1="${V(cy)}" y2="${V(cy)}" stroke="var(--acc)" stroke-dasharray="2 3" opacity=".7"/><path d="${p}" fill="none" stroke="var(--blue)" stroke-width="1.8"/>`;sy.innerHTML=h}}
  t.innerHTML=`<span><b style="color:var(--acc);font-weight:400">x</b> · <b style="color:var(--blue);font-weight:400">y</b> cuts</span><span>${o.unit}</span><span>${moved?`(${+cx.toPrecision(2)}, ${+cy.toPrecision(2)})`:(o.log?`log ${dec} dec.`:'linear')}</span>`;
  cn.title=moved?'Cuts moved by hand':(o.through||'')+(o.note?' · '+o.note:'')}
 // o: {f:(u,v)=>value 0..1 as displayed, half, halfY, unit, log, dec, cx, cy (default cut), rect:[x0,y0,w,h] image rectangle in canvas device px, dpr, through, note, off}
 function draw(c,o){const g=wrap(c);g._o=o;if(g._cut&&!o.off){const hx=o.half,hy=o.halfY||o.half;g._cut={u:Math.max(-hx,Math.min(hx,g._cut.u)),v:Math.max(-hy,Math.min(hy,g._cut.v))}}render(g)}
 return{wrap,draw}})();
