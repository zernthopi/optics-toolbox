// Shared drawing tools for the pixel grids.
// Row 1: brush, rectangle, ellipse, triangle, pen (polygon by clicks).
// Row 2: Subtract toggle (every tool then removes instead of adding), filled / outline toggle.
// Hover overlay: brush footprint ("scope") and the polygon being built.
window.DK=(()=>{
 const NS='http://www.w3.org/2000/svg';
 const I={
  brush:'<path d="M20.7 3.3a1.6 1.6 0 0 0-2.3 0l-8.6 8.6 2.3 2.3 8.6-8.6a1.6 1.6 0 0 0 0-2.3z"/><path d="M9.1 12.6c-1.9 0-3.4 1.5-3.4 3.4 0 1.3-.9 2.3-2.2 2.6.9 1.3 2.5 2 4.1 2 2.8 0 4.9-2.1 4.9-4.6"/>',
  eraser:'<path d="M15.4 4.6l4 4a1.8 1.8 0 0 1 0 2.5L11 19.5H6.8l-2.4-2.4a1.8 1.8 0 0 1 0-2.5L12.9 4.6a1.8 1.8 0 0 1 2.5 0z"/><path d="M8.2 10.9l5.9 5.9M11 19.5h9"/>',
  rect:'<rect x="4" y="6" width="16" height="12" rx="1"/>',
  ellipse:'<circle cx="12" cy="12" r="8"/>',
  tri:'<path d="M12 4.5l8.5 15h-17z"/>',
  pen:'<path d="M5 18.5L8 6l8.5 3.5L19.5 18z"/><rect x="3.3" y="16.8" width="3.4" height="3.4" fill="currentColor" fill-opacity="1"/><rect x="6.3" y="4.3" width="3.4" height="3.4" fill="currentColor" fill-opacity="1"/><rect x="14.8" y="7.8" width="3.4" height="3.4" fill="currentColor" fill-opacity="1"/><rect x="17.8" y="16.3" width="3.4" height="3.4" fill="currentColor" fill-opacity="1"/>',
  fill:'<rect x="4" y="4" width="16" height="16" rx="2"/><path d="M4 20L20 4M4 12l8-8M12 20l8-8"/>'};
 const TOOLS={brush:'Brush (freehand)',rect:'Rectangle (Shift: square)',ellipse:'Ellipse (Shift: circle)',tri:'Triangle (Shift: equilateral)',
  pen:'Pen: click to place nodes. Close with a click on the first node, a double-click, a right-click or Enter. Backspace removes the last node, Esc cancels, Shift snaps segments to 45°'};
 const SH={rect:1,ellipse:1,tri:1};
 const svg=(k,fill)=>`<svg viewBox="0 0 24 24" width="18" height="18" aria-hidden="true" fill="${fill?'currentColor':'none'}" fill-opacity="${fill?0.35:0}" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">${I[k]}</svg>`;

 // ---------- tool bar ----------
 // st: tool state saved by the caller; o.ek = name of the subtract flag in st (default 'erase')
 function toolbar(host,st,onChange,o={}){const ek=o.ek||'erase';
  if(st.tool==='eraser'){st.tool='brush';st[ek]=true}
  if(!(st.tool in TOOLS))st.tool='brush';st[ek]=!!st[ek];st.fill=true;
  host.classList.add('dkw');
  host.innerHTML=`<div class="dk" role="toolbar" aria-label="Drawing tools">${Object.keys(TOOLS).map(k=>`<button type="button" class="dkb" data-t="${k}" title="${TOOLS[k]}" aria-label="${TOOLS[k].split(':')[0].split(' (')[0]}" aria-pressed="false">${svg(k,k in SH)}</button>`).join('')}</div>`+
   `<div class="dk dk2" role="group" aria-label="Drawing modes"><button type="button" class="dkb dkt dke" title="Subtract: every tool removes instead of adding (right-click also subtracts)" aria-pressed="false">${svg('eraser')}<span>Subtract</span></button>`+
   `<button type="button" class="dkb dkt dkf" aria-pressed="false"></button></div>`;
  const sync=()=>{for(const b of host.querySelectorAll('[data-t]'))b.setAttribute('aria-pressed',String(b.dataset.t===st.tool));
   host.querySelector('.dke').setAttribute('aria-pressed',String(!!st[ek]));
   const f=host.querySelector('.dkf'),on=st.fill!==false;f.setAttribute('aria-pressed',String(on));
   f.innerHTML=svg(on?'fill':'rect',on)+`<span>${on?'Filled':'Outline'}</span>`;
   f.title=on?'Shapes are filled (click for outlines, line width = brush size)':'Shapes are outlined, line width = brush size (click for filled)';f.classList.toggle('dkoff',st.tool==='brush')};
  host.addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;
   if(b.dataset.t)st.tool=b.dataset.t;else if(b.classList.contains('dke'))st[ek]=!st[ek];else if(b.classList.contains('dkf'))st.fill=st.fill===false;
   sync();onChange&&onChange()});
  sync();return{sync}}

 // ---------- rasterisers (grid units, pixel centres at i+0.5) ----------
 function shape(arr,n,tool,x0,y0,x1,y1,val,fill,thick,shift){let ax=Math.min(x0,x1),bx=Math.max(x0,x1),ay=Math.min(y0,y1),by=Math.max(y0,y1);
  if(shift){if(tool==='tri'){const w=bx-ax,h=w*Math.sqrt(3)/2;if(y1>=y0){ay=y0;by=y0+h}else{by=y0;ay=y0-h}}else{const s=Math.max(bx-ax,by-ay);if(x1<x0)ax=x0-s;bx=ax+s;if(y1<y0)ay=y0-s;by=ay+s}}
  const t=Math.max(0.75,thick||1),cx=(ax+bx)/2,cy=(ay+by)/2,rx=Math.max(0.5,(bx-ax)/2),ry=Math.max(0.5,(by-ay)/2);
  const tp=[cx,ay],tl=[ax,by],tr=[bx,by],edge=(p,q,x,y)=>{const vx=q[0]-p[0],vy=q[1]-p[1],L=Math.hypot(vx,vy)||1;return((x-p[0])*vy-(y-p[1])*vx)/L};
  const sgn=edge(tp,tr,tl[0],tl[1])>0?1:-1;
  const inside=(x,y,sh)=>{if(tool==='rect')return x>=ax+sh&&x<=bx-sh&&y>=ay+sh&&y<=by-sh;
   if(tool==='ellipse'){const a=rx-sh,b=ry-sh;if(a<=0||b<=0)return false;return((x-cx)/a)**2+((y-cy)/b)**2<=1}
   return sgn*edge(tp,tr,x,y)>=sh&&sgn*edge(tr,tl,x,y)>=sh&&sgn*edge(tl,tp,x,y)>=sh};
  const i0=Math.max(0,Math.floor(ax)-1),i1=Math.min(n-1,Math.ceil(bx)+1),j0=Math.max(0,Math.floor(ay)-1),j1=Math.min(n-1,Math.ceil(by)+1);
  for(let j=j0;j<=j1;j++)for(let i=i0;i<=i1;i++){const x=i+0.5,y=j+0.5;if(!inside(x,y,0))continue;if(fill!==false||!inside(x,y,t))arr[j*n+i]=val}}
 function segD(x,y,a,b){const vx=b[0]-a[0],vy=b[1]-a[1],L2=vx*vx+vy*vy;let u=L2?((x-a[0])*vx+(y-a[1])*vy)/L2:0;u=Math.max(0,Math.min(1,u));return Math.hypot(x-a[0]-u*vx,y-a[1]-u*vy)}
 function polygon(arr,n,P,val,fill,thick){if(P.length<2)return;const t=Math.max(0.75,thick||1),m=fill!==false?0.5:t/2;
  let ax=1e9,bx=-1e9,ay=1e9,by=-1e9;for(const p of P){ax=Math.min(ax,p[0]);bx=Math.max(bx,p[0]);ay=Math.min(ay,p[1]);by=Math.max(by,p[1])}
  const i0=Math.max(0,Math.floor(ax-m)-1),i1=Math.min(n-1,Math.ceil(bx+m)+1),j0=Math.max(0,Math.floor(ay-m)-1),j1=Math.min(n-1,Math.ceil(by+m)+1),K=P.length;
  for(let j=j0;j<=j1;j++)for(let i=i0;i<=i1;i++){const x=i+0.5,y=j+0.5;let d=1e9,inn=false;
   for(let k=0,l=K-1;k<K;l=k++){const a=P[l],b=P[k];d=Math.min(d,segD(x,y,a,b));if((a[1]>y)!==(b[1]>y)&&x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0])inn=!inn}
   if(fill!==false?(inn||d<=0.5):d<=t/2)arr[j*n+i]=val}}

 // ---------- overlay shared by all canvases ----------
 let OV=null,ACT=null,PEN=null;
 const ov=()=>{if(!OV){OV=document.createElementNS(NS,'svg');OV.setAttribute('class','dk-ov');document.body.appendChild(OV)}return OV};
 addEventListener('scroll',()=>{if(ACT)ACT.render()},true);addEventListener('resize',()=>{if(ACT)ACT.render()});
 document.addEventListener('keydown',e=>{if(!PEN||!PEN.active())return;const tg=e.target;if(tg&&(tg.tagName==='INPUT'||tg.tagName==='TEXTAREA'||tg.tagName==='SELECT'))return;
  if(e.key==='Enter'){e.preventDefault();PEN.commit()}else if(e.key==='Escape'){e.preventDefault();PEN.cancel()}else if(e.key==='Backspace'||e.key==='Delete'){e.preventDefault();PEN.pop()}});

 // ---------- canvas binding: shapes, pen and hover preview (brush strokes stay with the caller) ----------
 // o = {n, arr, st, pos(e), done(final), val?, thick?, brush?, ek?}
 function bindShapes(c,o){const ek=o.ek||'erase',val=()=>o.val?o.val():1,thick=()=>o.thick?o.thick():1,brush=()=>o.brush?o.brush():thick();
  let s=null,poly=null,hov=null;
  const fake=(x,y)=>({clientX:x,clientY:y,target:c,button:0});
  const snap=(x,y,sh)=>{if(!sh||!poly||!poly.length)return[x,y];const b=c.getBoundingClientRect(),l=poly[poly.length-1],lx=b.left+l.fx*b.width,ly=b.top+l.fy*b.height,
   dx=x-lx,dy=y-ly,r=Math.hypot(dx,dy),a=Math.round(Math.atan2(dy,dx)/(Math.PI/4))*Math.PI/4;return[lx+r*Math.cos(a),ly+r*Math.sin(a)]};
  const inst={active:()=>!!poly,
   render(){const v=ov();if(!hov&&!poly){if(ACT===inst){v.innerHTML='';v.style.display='none';ACT=null}return}
    ACT=inst;const b=c.getBoundingClientRect(),W=b.width,H=b.height;v.style.cssText=`left:${b.left}px;top:${b.top}px;width:${W}px;height:${H}px;display:block`;v.setAttribute('viewBox',`0 0 ${W} ${H}`);
    const sc=W/o.n(),er=!!o.st[ek],col=er?'#b06cff':'#ffd21f',dash=er?' stroke-dasharray="4 3"':'';let h='';
    if(poly){const pts=poly.map(p=>[p.fx*W,p.fy*H]);let cur=null,near=false;
     if(hov){const q=snap(hov.x,hov.y,hov.sh);cur=[q[0]-b.left,q[1]-b.top];near=pts.length>=3&&Math.hypot(cur[0]-pts[0][0],cur[1]-pts[0][1])<9;if(near)cur=pts[0]}
     const all=cur?pts.concat([cur]):pts,ps=all.map(p=>p[0].toFixed(1)+','+p[1].toFixed(1)).join(' ');
     if(o.st.fill!==false&&all.length>=3)h+=`<polygon points="${ps}" fill="${col}" fill-opacity="0.18" stroke="none"/>`;
     h+=`<polyline points="${pts.map(p=>p[0].toFixed(1)+','+p[1].toFixed(1)).join(' ')}" fill="none" stroke="#000" stroke-opacity=".6" stroke-width="3.5"/><polyline points="${pts.map(p=>p[0].toFixed(1)+','+p[1].toFixed(1)).join(' ')}" fill="none" stroke="${col}" stroke-width="1.5"${dash}/>`;
     if(cur){const l=pts[pts.length-1];h+=`<line x1="${l[0]}" y1="${l[1]}" x2="${cur[0]}" y2="${cur[1]}" stroke="${col}" stroke-width="1.2" stroke-dasharray="5 4"/>`;
      if(pts.length>=2)h+=`<line x1="${cur[0]}" y1="${cur[1]}" x2="${pts[0][0]}" y2="${pts[0][1]}" stroke="${col}" stroke-opacity=".35" stroke-width="1" stroke-dasharray="2 4"/>`}
     pts.forEach((p,k)=>{h+=k===0?`<circle cx="${p[0]}" cy="${p[1]}" r="${near?7:5}" fill="${near?col:'#000'}" stroke="${col}" stroke-width="1.5"/>`:`<rect x="${p[0]-3.5}" y="${p[1]-3.5}" width="7" height="7" fill="#000" stroke="${col}" stroke-width="1.4"/>`});
     h+=`<text x="6" y="${H-7}" fill="${col}" font-size="11" font-family="system-ui,sans-serif" paint-order="stroke" stroke="#000" stroke-width="3">${poly.length} node${poly.length>1?'s':''}${pts.length>=3?' · Enter or click the first node to close':''} · Esc cancels</text>`}
    if(hov&&o.st.tool==='brush'&&hov.x>=b.left&&hov.x<=b.right&&hov.y>=b.top&&hov.y<=b.bottom){const x=hov.x-b.left,y=hov.y-b.top,r=Math.max(0.5,brush()/2)*sc;
     h+=`<circle cx="${x}" cy="${y}" r="${r}" fill="${col}" fill-opacity="${er?0.08:0.12}" stroke="#000" stroke-opacity=".65" stroke-width="3"/><circle cx="${x}" cy="${y}" r="${r}" fill="none" stroke="${col}" stroke-width="1.3"${dash}/>`}
    v.innerHTML=h},
   commit(){if(!poly)return;const P=poly.map(p=>[p.gx,p.gy]);const er=poly.er;poly=null;if(PEN===inst)PEN=null;
    if(P.length>=3||(P.length===2&&o.st.fill===false))polygon(o.arr(),o.n(),P,er?0:val(),P.length>=3?o.st.fill:false,thick());inst.render();o.done(true)},
   cancel(){poly=null;if(PEN===inst)PEN=null;inst.render()},
   pop(){if(!poly)return;poly.pop();if(!poly.length)inst.cancel();else inst.render()},
   cur(){c.style.cursor='crosshair';if(o.st.tool!=='pen'&&poly)inst.cancel();else inst.render()}};
  c.addEventListener('pointerdown',e=>{const t=o.st.tool;
   if(t==='pen'){e.stopImmediatePropagation();e.preventDefault();
    if(e.button===2){if(poly&&poly.length>=3)inst.commit();else inst.cancel();return}
    if(PEN&&PEN!==inst)PEN.cancel();
    const q=snap(e.clientX,e.clientY,e.shiftKey),b=c.getBoundingClientRect();
    if(poly&&poly.length>=3){const f=poly[0];if(e.detail>=2||Math.hypot(q[0]-(b.left+f.fx*b.width),q[1]-(b.top+f.fy*b.height))<9){inst.commit();return}}
    if(!poly){poly=[];poly.er=!!o.st[ek];PEN=inst}
    poly.er=!!o.st[ek];
    const l=poly[poly.length-1];if(l&&Math.hypot(q[0]-(b.left+l.fx*b.width),q[1]-(b.top+l.fy*b.height))<3)return;
    const g=o.pos(fake(q[0],q[1]));poly.push({gx:g[0],gy:g[1],fx:(q[0]-b.left)/b.width,fy:(q[1]-b.top)/b.height});inst.render();return}
   if(!(t in SH))return;e.stopImmediatePropagation();e.preventDefault();c.setPointerCapture(e.pointerId);
   s={p:o.pos(e),snap:o.arr().slice(),er:e.button===2||!!o.st[ek]}},true);
  c.addEventListener('pointermove',e=>{hov={x:e.clientX,y:e.clientY,sh:e.shiftKey};
   if(s){e.stopImmediatePropagation();const a=o.arr(),p=o.pos(e);a.set(s.snap);shape(a,o.n(),o.st.tool,s.p[0],s.p[1],p[0],p[1],s.er?0:val(),o.st.fill,thick(),e.shiftKey);o.done(false)}
   inst.render()},true);
  c.addEventListener('pointerleave',()=>{if(s)return;hov=null;inst.render()});
  const up=e=>{if(!s)return;e.stopImmediatePropagation();s=null;o.done(true)};c.addEventListener('pointerup',up,true);c.addEventListener('pointercancel',up,true);
  c.addEventListener('dblclick',e=>e.preventDefault());
  inst.cur();return inst}
 return{toolbar,bindShapes,shape,polygon}})();
