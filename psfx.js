// Shared helper: x and y cross-sections below and to the right of a PSF image.
// Click or drag on the image to move the cuts ("Centre" puts them back).
// Drag the thin handles between the image and the cuts to enlarge the cut plots (double-click to reset).
// Hover a cut plot to read position and value.
window.PSFX=(()=>{
 const NS='http://www.w3.org/2000/svg',KEY='psfxSz1';
 let SZ={};try{SZ=JSON.parse(localStorage.getItem(KEY)||'{}')||{}}catch(e){}
 const saveSz=()=>{try{localStorage.setItem(KEY,JSON.stringify(SZ))}catch(e){}};
 const DEF={cw:90,ch:84};
 function applySz(g){const s=SZ[g._id]||DEF;g.style.setProperty('--cw',s.cw+'px');g.style.setProperty('--ch',s.ch+'px');if(g._mh)g.style.maxWidth=(g._mh+10+s.cw)+'px'}
 function wrap(c){const fig=c.closest('.fig')||c;if(fig.parentElement&&fig.parentElement.classList.contains('psfx'))return fig.parentElement;
  const g=document.createElement('div');g.className='psfx';g._id=c.id||'psf';g._c=c;fig.parentNode.insertBefore(g,fig);g.appendChild(fig);
  const mk=(t,cl)=>{const e=t==='svg'?document.createElementNS(NS,'svg'):document.createElement(t);e.setAttribute('class',cl);return e};
  const sy=mk('svg','psfx-y'),sx=mk('svg','psfx-x'),cn=mk('div','psfx-c'),ov=mk('canvas','psfx-o'),hv=mk('div','psfx-h psfx-hv'),hh=mk('div','psfx-h psfx-hh'),hd=mk('div','psfx-h psfx-hd');
  sy.setAttribute('role','img');sy.setAttribute('aria-label','Cross-section along y');sx.setAttribute('role','img');sx.setAttribute('aria-label','Cross-section along x');
  ov.title='Click or drag to move the cross-section cuts';hv.title=hh.title=hd.title='Drag to resize the cut plots, double-click to reset';
  fig.appendChild(ov);cn.innerHTML='<span class="psfx-t"></span><button type="button" class="psfx-r" title="Put the cuts back on the default point">Centre</button>';
  g.append(hv,sy,hh,hd,sx,cn);
  const mh=parseFloat(getComputedStyle(fig).maxHeight);if(isFinite(mh)&&getComputedStyle(fig).aspectRatio.startsWith('1'))g._mh=mh;applySz(g);
  // move the cuts
  const at=e=>{const m=g._m;if(!m)return null;const b=ov.getBoundingClientRect(),px=e.clientX-b.left,py=e.clientY-b.top;
   const u=-m.hx+(px-m.X0)/m.Wi*2*m.hx,v=m.hy-(py-m.Y0)/m.Hi*2*m.hy;return{u:Math.max(-m.hx,Math.min(m.hx,u)),v:Math.max(-m.hy,Math.min(m.hy,v))}};
  let drag=false;
  ov.addEventListener('pointerdown',e=>{if(!g._o||g._o.off)return;drag=true;ov.setPointerCapture(e.pointerId);const p=at(e);if(p){g._cut=p;render(g)}e.preventDefault()});
  ov.addEventListener('pointermove',e=>{if(!drag)return;const p=at(e);if(p){g._cut=p;render(g)}});
  const end=()=>{drag=false};ov.addEventListener('pointerup',end);ov.addEventListener('pointercancel',end);
  cn.querySelector('.psfx-r').addEventListener('click',()=>{g._cut=null;render(g)});
  // resize handles
  for(const[h,dx,dy]of[[hv,1,0],[hh,0,1],[hd,1,1]]){let st=null;
   h.addEventListener('pointerdown',e=>{const s=SZ[g._id]||DEF;st={x:e.clientX,y:e.clientY,cw:s.cw,ch:s.ch};h.setPointerCapture(e.pointerId);h.classList.add('on');e.preventDefault()});
   h.addEventListener('pointermove',e=>{if(!st)return;const W=g.clientWidth,s={cw:st.cw,ch:st.ch};if(dx)s.cw=Math.round(Math.max(60,Math.min(W*0.6,st.cw-(e.clientX-st.x))));if(dy)s.ch=Math.round(Math.max(56,Math.min(420,st.ch-(e.clientY-st.y))));SZ[g._id]=s;applySz(g)});
   const up=()=>{if(!st)return;st=null;h.classList.remove('on');saveSz()};h.addEventListener('pointerup',up);h.addEventListener('pointercancel',up);
   h.addEventListener('dblclick',()=>{delete SZ[g._id];saveSz();applySz(g)})}
  // hover read-out
  const hov=(svg,ax)=>{svg.addEventListener('pointermove',e=>{const m=g._m;if(!m)return;const b=svg.getBoundingClientRect();
    if(ax==='x'){const px=e.clientX-b.left;g._hv={ax,p:-m.hx+(px-m.X0)/m.Wi*2*m.hx}}else{const py=e.clientY-b.top;g._hv={ax,p:m.hy-(py-m.Y0)/m.Hi*2*m.hy}}render(g)});
   svg.addEventListener('pointerleave',()=>{g._hv=null;render(g)})};
  hov(sx,'x');hov(sy,'y');
  new ResizeObserver(()=>{if(g._o)render(g)}).observe(sx);
  return g}
 const nice=(span,n)=>{const r=span/Math.max(1,n),p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p};
 const minorOf=st=>{const p=10**Math.floor(Math.log10(st)+1e-9),m=Math.round(st/p);return st/(m===2?4:5)};
 const fmt=v=>{const a=Math.abs(v);return a<1e-12?'0':a>=100?v.toFixed(0):a>=10?(+v.toFixed(1)).toString():(+v.toPrecision(2)).toString()};
 const fv=v=>v>=0.01?(+v.toPrecision(3)).toString():v.toExponential(2);
 const sup=k=>'10'+String(k).replace('-','⁻').replace(/\d/g,d=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
 function render(g){const o=g._o,c=g._c,sy=g.querySelector('.psfx-y'),sx=g.querySelector('.psfx-x'),cn=g.querySelector('.psfx-c'),ov=g.querySelector('.psfx-o'),t=cn.querySelector('.psfx-t'),rb=cn.querySelector('.psfx-r');
  const dpr=Math.min(2,window.devicePixelRatio||1);ov.width=Math.max(1,Math.round(ov.clientWidth*dpr));ov.height=Math.max(1,Math.round(ov.clientHeight*dpr));const x=ov.getContext('2d');x.clearRect(0,0,ov.width,ov.height);
  if(o.off){sy.innerHTML='';sx.innerHTML='';t.textContent=o.note||'';rb.hidden=true;g._m=null;return}
  // image rectangle in CSS px (the canvas bitmap may be stretched if the tab has not redrawn yet)
  const kx=c.clientWidth/(c.width||1),ky=c.clientHeight/(c.height||1),[x0,y0,wi,hi]=o.rect,X0=x0*kx,Y0=y0*ky,Wi=wi*kx,Hi=hi*ky;
  const hx=o.half,hy=o.halfY||o.half,dec=o.dec||4,N=320,moved=!!g._cut,cx=moved?g._cut.u:(o.cx||0),cy=moved?g._cut.v:(o.cy||0);
  g._m={X0,Y0,Wi,Hi,hx,hy};rb.hidden=!moved;
  const tv=v=>{v=Math.max(0,v);return o.log?Math.max(0,(Math.log10(Math.max(v,10**-dec))+dec)/dec):Math.min(1,v)};
  const U=u=>X0+(u+hx)/(2*hx)*Wi,V=v=>Y0+(hy-v)/(2*hy)*Hi;
  // cut lines on the overlay
  x.lineWidth=(moved?1.5:1)*dpr;x.setLineDash([3*dpr,4*dpr]);x.strokeStyle=moved?'rgba(255,210,31,.9)':'rgba(255,210,31,.55)';x.beginPath();x.moveTo(X0*dpr,V(cy)*dpr);x.lineTo((X0+Wi)*dpr,V(cy)*dpr);x.stroke();
  x.strokeStyle=moved?'rgba(176,108,255,1)':'rgba(176,108,255,.75)';x.beginPath();x.moveTo(U(cx)*dpr,Y0*dpr);x.lineTo(U(cx)*dpr,(Y0+Hi)*dpr);x.stroke();x.setLineDash([]);
  if(moved){x.strokeStyle='#fff';x.lineWidth=1.5*dpr;x.beginPath();x.arc(U(cx)*dpr,V(cy)*dpr,6*dpr,0,7);x.stroke()}
  if(g._hv){x.strokeStyle='rgba(255,255,255,.8)';x.lineWidth=1*dpr;x.beginPath();if(g._hv.ax==='x'){x.moveTo(U(g._hv.p)*dpr,Y0*dpr);x.lineTo(U(g._hv.p)*dpr,(Y0+Hi)*dpr)}else{x.moveTo(X0*dpr,V(g._hv.p)*dpr);x.lineTo((X0+Wi)*dpr,V(g._hv.p)*dpr)}x.stroke()}
  // intensity levels shared by both plots
  const lev=o.log?Array.from({length:dec+1},(_,k)=>({t:(dec-k)/dec,lab:k===0?'1':sup(-k),maj:true})):[0,0.25,0.5,0.75,1].map(v=>({t:v,lab:v===0?'0':v===1?'1':v===0.5?'0.5':'',maj:v===0.5||v===1}));
  // ---- x cut (below) ----
  {const W=sx.clientWidth,H=sx.clientHeight;if(W&&H){const b=H-17,tp=8,Y=v=>b-tv(v)*(b-tp);let h='',p='';
   for(const L of lev){const y=b-L.t*(b-tp);h+=`<line x1="0" x2="${W}" y1="${y}" y2="${y}" stroke="${L.t===0?'var(--mut)':'var(--line)'}" stroke-dasharray="${L.t===0?'0':L.maj?'3 3':'1 4'}" opacity="${L.maj||L.t===0?1:.6}"/>`;
    if(L.lab&&L.t>0&&(H>70||L.t===1||!o.log))h+=`<text class="hl" x="3" y="${y-2}" style="font-size:9.5px">${L.lab}</text>`}
   const st=nice(2*hx,Math.max(3,Math.floor(Wi/64))),mn=minorOf(st);
   for(let u=-Math.floor(hx/mn)*mn;u<=hx+1e-9;u+=mn){const X=U(u),maj=Math.abs(u/st-Math.round(u/st))<1e-6;if(X<1||X>W-1)continue;
    h+=`<line x1="${X}" x2="${X}" y1="${b}" y2="${b+(maj?5:2.5)}" stroke="var(--mut)"/>`;if(maj){h+=`<line x1="${X}" x2="${X}" y1="${tp}" y2="${b}" stroke="var(--line)" stroke-dasharray="1 4" opacity=".7"/>`;if(X>10&&X<W-10)h+=`<text x="${X}" y="${H-3}" text-anchor="middle">${fmt(u)}</text>`}}
   for(let i=0;i<=N;i++){const u=-hx+2*hx*i/N;p+=(i?'L':'M')+U(u).toFixed(1)+','+Y(o.f(u,cy)).toFixed(1)}
   h+=`<line x1="${U(cx)}" x2="${U(cx)}" y1="${tp}" y2="${b}" stroke="var(--blue)" stroke-dasharray="2 3" opacity=".7"/><path d="${p}" fill="none" stroke="var(--acc)" stroke-width="1.8"/>`;
   if(g._hv&&g._hv.ax==='x'){const u=g._hv.p,v=o.f(u,cy),X=U(u),Yv=Y(v),r=X>W-110;h+=`<line x1="${X}" x2="${X}" y1="${tp}" y2="${b}" stroke="#fff" opacity=".7"/><circle cx="${X}" cy="${Yv}" r="3.5" fill="#fff"/><text class="hl" x="${r?X-6:X+6}" y="${Math.max(18,Yv-6)}" text-anchor="${r?'end':'start'}">${fmt(u)} ${o.unit}: ${fv(v)}</text>`}
   sx.innerHTML=h}}
  // ---- y cut (right) ----
  {const W=sy.clientWidth,H=sy.clientHeight;if(W&&H){const lb=W>=70,l=6,r=lb?W-30:W-4,X=v=>l+tv(v)*(r-l);let h='',p='';
   for(const L of lev){const xx=l+L.t*(r-l);h+=`<line x1="${xx}" x2="${xx}" y1="0" y2="${H}" stroke="${L.t===0?'var(--mut)':'var(--line)'}" stroke-dasharray="${L.t===0?'0':L.maj?'3 3':'1 4'}" opacity="${L.maj||L.t===0?1:.6}"/>`;
    if(L.lab&&L.t>0&&(W>110||L.t===1))h+=`<text class="hl" x="${xx}" y="10" text-anchor="${L.t===1?'end':'middle'}" style="font-size:9.5px">${L.lab}</text>`}
   const st=nice(2*hy,Math.max(3,Math.floor(Hi/64))),mn=minorOf(st);
   h+=`<line x1="${r}" x2="${r}" y1="0" y2="${H}" stroke="var(--mut)"/>`;
   for(let v=-Math.floor(hy/mn)*mn;v<=hy+1e-9;v+=mn){const Yp=V(v),maj=Math.abs(v/st-Math.round(v/st))<1e-6;if(Yp<1||Yp>H-1)continue;
    h+=`<line x1="${r}" x2="${r+(maj?5:2.5)}" y1="${Yp}" y2="${Yp}" stroke="var(--mut)"/>`;if(maj){h+=`<line x1="${l}" x2="${r}" y1="${Yp}" y2="${Yp}" stroke="var(--line)" stroke-dasharray="1 4" opacity=".7"/>`;if(lb&&Yp>16&&Yp<H-6)h+=`<text x="${W-2}" y="${Yp+3.5}" text-anchor="end">${fmt(v)}</text>`}}
   for(let i=0;i<=N;i++){const v=-hy+2*hy*i/N;p+=(i?'L':'M')+X(o.f(cx,v)).toFixed(1)+','+V(v).toFixed(1)}
   h+=`<line x1="${l}" x2="${r}" y1="${V(cy)}" y2="${V(cy)}" stroke="var(--acc)" stroke-dasharray="2 3" opacity=".7"/><path d="${p}" fill="none" stroke="var(--blue)" stroke-width="1.8"/>`;
   if(g._hv&&g._hv.ax==='y'){const v=g._hv.p,val=o.f(cx,v),Yp=V(v),Xv=X(val),top=Yp<40;h+=`<line x1="${l}" x2="${r}" y1="${Yp}" y2="${Yp}" stroke="#fff" opacity=".7"/><circle cx="${Xv}" cy="${Yp}" r="3.5" fill="#fff"/><text class="hl" x="${l+2}" y="${top?Yp+16:Yp-8}">${fmt(v)}</text><text class="hl" x="${l+2}" y="${top?Yp+30:Yp-22}">${fv(val)}</text>`}
   sy.innerHTML=h}}
  t.innerHTML=`<span><b style="color:var(--acc);font-weight:400">x</b> · <b style="color:var(--blue);font-weight:400">y</b> cuts</span><span>${o.unit}</span><span>${moved?`(${+cx.toPrecision(2)}, ${+cy.toPrecision(2)})`:(o.log?`log ${dec} dec.`:'linear')}</span>`;
  cn.title=moved?'Cuts moved by hand':(o.through||'')+(o.note?' · '+o.note:'')}
 // o: {f:(u,v)=>value 0..1 as displayed, half, halfY, unit, log, dec, cx, cy (default cut), rect:[x0,y0,w,h] image rectangle in canvas device px, through, note, off}
 function draw(c,o){const g=wrap(c);g._c=c;g._o=o;if(g._cut&&!o.off){const hx=o.half,hy=o.halfY||o.half;g._cut={u:Math.max(-hx,Math.min(hx,g._cut.u)),v:Math.max(-hy,Math.min(hy,g._cut.v))}}render(g)}
 return{wrap,draw}})();
