// Glass map: Abbe and partial-dispersion diagrams, glass data, equivalents, index and transmission.
{
const $=id=>document.getElementById(id);
const DB=window.GLASSDB;if(!DB)throw new Error('glass data missing');
const COL=['#ffd21f','#b06cff','#7fe0ff','#ff8a3d','#7ee07f','#ff6fa8'];
const num=v=>parseFloat(String(v).replace(',','.'));
const f=(v,d)=>v==null||!isFinite(v)?'–':v.toFixed(d);
const LINES=[['i',0.365015],['h',0.404656],['g',0.435835],["F'",0.479991],['F',0.486133],['e',0.546074],['d',0.587562],['D',0.589294],["C'",0.643847],['C',0.656273],['r',0.706519],['s',0.852101],['t',1.01398],['',1.064],['',1.31],['',1.55],['',2.0]];
// glass objects
const G=DB.g.map((a,i)=>{const[m,name,ft,rng,co,nd,Vd,code,st,dens,cte,dP,th,k,note]=a;return{i,m,name,ft,rng,co,nd,Vd,code,st:st||'',dens,cte,dP,th,k,note,key:name.toUpperCase().replace(/[\s_-]/g,'')}});
function nIdx(g,l){const c=g.co,l2=l*l;let n2;if(g.ft===2){n2=1+c[0];for(let i=1;i+1<c.length;i+=2)n2+=c[i]*l2/(l2-c[i+1])}else{n2=c[0];for(let i=1;i+1<c.length;i+=2)n2+=c[i]*Math.pow(l,c[i+1])}return Math.sqrt(n2)}
for(const g of G){const n=l=>nIdx(g,l);g.ne=n(0.546074);const nF=n(0.486133),nC=n(0.656273),nFp=n(0.479991),nCp=n(0.643847),ng=n(0.435835);g.Ve=(g.ne-1)/(nFp-nCp);g.PgF=(ng-nF)/(nF-nC);if(g.Vd==null)g.Vd=(n(0.587562)-1)/(nF-nC);g.dPc=g.PgF-(0.6438-0.001682*g.Vd);if(g.dP==null)g.dP=+g.dPc.toFixed(4)}
const kAt=(g,l)=>{const k=g.k;if(!k||k.length<4)return null;const n=k.length/2;if(l<k[0]||l>k[2*(n-1)])return null;for(let i=0;i<n-1;i++){const a=k[2*i],b=k[2*i+2];if(l>=a&&l<=b){const u=(l-a)/(b-a);const la=Math.log(Math.max(1e-30,k[2*i+1])),lb=Math.log(Math.max(1e-30,k[2*i+3]));return Math.exp(la+u*(lb-la))}}return null};
const dndT=(g,l)=>{if(!g.th||g.th.length<6)return null;const[D0,,,E0,,ltk]=g.th,n=nIdx(g,l);return(n*n-1)/(2*n)*(D0+E0/(l*l-ltk*ltk))};

const DEF={mk:[1,1,1,1,1,1],st:'all',ax:'d',lab:true,l:1.55,t:10,sel:[],act:null};
let S={...DEF};try{const s=JSON.parse(localStorage.getItem('optGL1')||'null');if(s)S={...S,...s}}catch(e){}
S.sel=(S.sel||[]).filter(i=>G[i]);if(S.act!=null&&!G[S.act])S.act=null;
const save=()=>{try{localStorage.setItem('optGL1',JSON.stringify(S))}catch(e){}};
const AX={d:{x:g=>g.Vd,y:g=>g.nd,xl:'Abbe number V_d',yl:'n_d',yd:3},e:{x:g=>g.Ve,y:g=>g.ne,xl:'Abbe number V_e',yl:'n_e',yd:3},p:{x:g=>g.Vd,y:g=>g.PgF,xl:'Abbe number V_d',yl:'P_g,F',yd:3},dp:{x:g=>g.Vd,y:g=>g.dP,xl:'Abbe number V_d',yl:'ΔP_g,F',yd:4}};
let VIEW=null,Q='';
const visible=g=>S.mk[g.m]&&(S.st==='all'||g.st==='preferred');
function extent(){const a=AX[S.ax];let x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;for(const g of G){if(!visible(g))continue;const x=a.x(g),y=a.y(g);if(!isFinite(x)||!isFinite(y))continue;x0=Math.min(x0,x);x1=Math.max(x1,x);y0=Math.min(y0,y);y1=Math.max(y1,y)}const px=(x1-x0)*0.04,py=(y1-y0)*0.06;return{x0:x1+px,x1:x0-px,y0:y0-py,y1:y1+py}}// x reversed: high V on the left
const sel=()=>S.sel.map(i=>G[i]);
const selCol=k=>['#ffd21f','#7fe0ff','#ff6fa8','#7ee07f','#ff8a3d','#ffffff'][k%6];

// ---------- map ----------
let M=null;
function drawMap(){const c=$('gl-map');if(!c.clientWidth)return;const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.round(c.clientWidth*dpr);c.height=Math.round(c.clientHeight*dpr);const x=c.getContext('2d'),w=c.width,h=c.height;
 if(!VIEW)VIEW=extent();const v=VIEW,m={l:58*dpr,r:14*dpr,t:14*dpr,b:40*dpr},W=w-m.l-m.r,H=h-m.t-m.b,a=AX[S.ax];
 const X=t=>m.l+(t-v.x0)/(v.x1-v.x0)*W,Y=t=>m.t+(1-(t-v.y0)/(v.y1-v.y0))*H;
 x.fillStyle='#000';x.fillRect(0,0,w,h);x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;
 const nice=(s,n)=>{const r=Math.abs(s)/n,p=10**Math.floor(Math.log10(r)),q=r/p;return(q<1.5?1:q<3.5?2:q<7.5?5:10)*p};
 const sx=nice(v.x0-v.x1,8),sy=nice(v.y1-v.y0,7);x.strokeStyle='#232321';x.lineWidth=dpr;x.fillStyle='#8a8a86';x.textAlign='center';
 for(let t=Math.ceil(Math.min(v.x0,v.x1)/sx)*sx;t<=Math.max(v.x0,v.x1);t+=sx){const xx=X(t);x.beginPath();x.moveTo(xx,m.t);x.lineTo(xx,m.t+H);x.stroke();x.fillText(+t.toFixed(6),xx,h-m.b+16*dpr)}
 x.textAlign='right';for(let t=Math.ceil(v.y0/sy)*sy;t<=v.y1;t+=sy){const yy=Y(t);x.beginPath();x.moveTo(m.l,yy);x.lineTo(m.l+W,yy);x.stroke();x.fillText(t.toFixed(a.yd),m.l-6*dpr,yy+4*dpr)}
 x.textAlign='center';x.fillStyle='#c8c8c3';x.fillText(a.xl.replace('_d','d').replace('_e','e'),m.l+W/2,h-6*dpr);x.save();x.translate(14*dpr,m.t+H/2);x.rotate(-Math.PI/2);x.fillText(a.yl.replace('_d','d').replace('_e','e').replace('_g,F','g,F'),0,0);x.restore();
 if(S.ax==='p'){x.strokeStyle='rgba(255,255,255,.45)';x.setLineDash([6*dpr,5*dpr]);x.beginPath();x.moveTo(X(v.x0),Y(0.6438-0.001682*v.x0));x.lineTo(X(v.x1),Y(0.6438-0.001682*v.x1));x.stroke();x.setLineDash([]);x.fillStyle='rgba(255,255,255,.6)';x.textAlign='left';x.fillText('normal line',X(v.x0)+8*dpr,Y(0.6438-0.001682*v.x0)+14*dpr)}
 if(S.ax==='dp'){x.strokeStyle='rgba(255,255,255,.45)';x.setLineDash([6*dpr,5*dpr]);x.beginPath();x.moveTo(m.l,Y(0));x.lineTo(m.l+W,Y(0));x.stroke();x.setLineDash([])}
 const qk=Q.toUpperCase().replace(/[\s_-]/g,''),pts=[];let nv=0;
 x.save();x.beginPath();x.rect(m.l,m.t,W,H);x.clip();
 for(const g of G){if(!visible(g))continue;const gx=a.x(g),gy=a.y(g);if(!isFinite(gx)||!isFinite(gy))continue;const px=X(gx),py=Y(gy);if(px<m.l-4||px>m.l+W+4||py<m.t-4||py>m.t+H+4)continue;nv++;
  const hit=qk&&(g.key.includes(qk)||g.code.startsWith(Q.trim()));pts.push([px,py,g.i]);x.globalAlpha=qk&&!hit?0.18:0.9;x.fillStyle=COL[g.m];x.beginPath();x.arc(px,py,(hit?4:2.6)*dpr,0,7);x.fill()}
 x.globalAlpha=1;
 if(S.lab&&nv<180){x.font=`${11*dpr}px system-ui,sans-serif`;x.textAlign='left';for(const[px,py,i]of pts){x.fillStyle='rgba(232,232,226,.75)';x.fillText(G[i].name,px+5*dpr,py-4*dpr)}}
 sel().forEach((g,k)=>{const gx=a.x(g),gy=a.y(g);if(!isFinite(gx)||!isFinite(gy))return;const px=X(gx),py=Y(gy);x.strokeStyle=selCol(k);x.lineWidth=2.2*dpr;x.beginPath();x.arc(px,py,7*dpr,0,7);x.stroke();x.font=`bold ${12*dpr}px system-ui,sans-serif`;x.textAlign='left';x.fillStyle='rgba(0,0,0,.7)';const tw=x.measureText(g.name).width;x.fillRect(px+9*dpr,py-20*dpr,tw+8*dpr,16*dpr);x.fillStyle=selCol(k);x.fillText(g.name,px+13*dpr,py-8*dpr)});
 const PR=window.GLD&&window.GLD.pair;if(PR){const pp=PR.map(i=>G[i]).map(g=>[X(a.x(g)),Y(a.y(g)),g]);if(pp.every(p=>isFinite(p[0])&&isFinite(p[1]))){x.strokeStyle='rgba(255,255,255,.85)';x.lineWidth=1.6*dpr;x.setLineDash([5*dpr,4*dpr]);x.beginPath();x.moveTo(pp[0][0],pp[0][1]);x.lineTo(pp[1][0],pp[1][1]);x.stroke();x.setLineDash([]);
  pp.forEach(([px,py,g],k)=>{x.fillStyle='#fff';x.beginPath();x.arc(px,py,3.6*dpr,0,7);x.fill();x.font=`bold ${12*dpr}px system-ui,sans-serif`;x.fillStyle='rgba(0,0,0,.7)';const t=`${PR.sg[k]} ${g.name}`,tw=x.measureText(t).width,lf=px-tw-14*dpr<m.l;x.textAlign=lf?'left':'right';x.fillRect(lf?px+6*dpr:px-tw-14*dpr,py+5*dpr,tw+8*dpr,16*dpr);x.fillStyle='#fff';x.fillText(t,lf?px+10*dpr:px-10*dpr,py+17*dpr)})}}
 x.restore();M={pts,dpr,m,W,H,X,Y};
 $('gl-cap').textContent=`${nv} glasses in view of ${G.filter(visible).length} shown (${G.length} in the catalogues). Colours: catalogues; rings: the selected glasses.`}
function nearest(e){if(!M)return null;const c=$('gl-map'),b=c.getBoundingClientRect(),px=(e.clientX-b.left)*M.dpr,py=(e.clientY-b.top)*M.dpr;let best=null,bd=(9*M.dpr)**2;for(const[x,y,i]of M.pts){const d=(x-px)**2+(y-py)**2;if(d<bd){bd=d;best=i}}return best}

// ---------- details ----------
function eqv(g){const out=[];for(const o of G){if(o.m===g.m||o.i===g.i)continue;const d=Math.hypot((o.nd-g.nd)/0.002,(o.Vd-g.Vd)/0.5);out.push([d,o])}out.sort((a,b)=>a[0]-b[0]);const best={};const res=[];for(const[d,o]of out){if(res.length>=10)break;res.push([d,o])}return res}
function details(){const el=$('gl-det'),g=S.act!=null?G[S.act]:null;if(!g){el.innerHTML='<h2>No glass selected</h2><p class="hint">Click a glass on the map, or type its name.</p>';return}
 const l=S.l,inR=l>=g.rng[0]&&l<=g.rng[1],n=nIdx(g,l),dt=dndT(g,l),kk=kAt(g,l),Ti=kk!=null?Math.exp(-4*Math.PI*kk*S.t*1000/l):null;
 const row=(a,b)=>`<tr><td>${a}</td><td class="r num">${b}</td></tr>`;
 el.innerHTML=`<h2 style="color:${COL[g.m]}">${g.name}</h2><p class="sub">${DB.makers[g.m]} · code ${g.code||'–'} · ${g.st||'status not given'}${g.note&&!/^step/i.test(g.note)?' · '+g.note:''}</p>
 <div class="scroll"><table><tbody>${row('n<sub>d</sub> · V<sub>d</sub>',`${f(g.nd,5)} · ${f(g.Vd,2)}`)}${row('n<sub>e</sub> · V<sub>e</sub>',`${f(g.ne,5)} · ${f(g.Ve,2)}`)}${row('P<sub>g,F</sub> · ΔP<sub>g,F</sub>',`${f(g.PgF,4)} · ${g.dP>=0?'+':''}${f(g.dP,4)}`)}
 ${row(`n at λ = ${l} µm`,`${f(n,5)}${inR?'':' (outside the range)'}`)}${row(`dn/dT at ${l} µm, 20 °C`,dt==null?'–':`${f(dt*1e6,2)} × 10⁻⁶ /K`)}${row(`Internal transmittance, ${S.t} mm`,Ti==null?'–':`${(100*Ti).toFixed(Ti>0.995?2:1)} %`)}
 ${row('Density',g.dens?`${g.dens} g/cm³`:'–')}${row('Expansion α',g.cte?`${g.cte} × 10⁻⁶ /K`:'–')}${row('Formula range',`${g.rng[0]}–${g.rng[1]} µm`)}</tbody></table></div>
 <h3 style="margin:14px 0 4px">Nearest glasses from the other catalogues</h3><div class="scroll"><table class="geq"><thead><tr><th>Glass</th><th class="r">Δn<sub>d</sub></th><th class="r">ΔV<sub>d</sub></th><th class="r">ΔP<sub>g,F</sub></th></tr></thead><tbody>${eqv(g).map(([d,o])=>`<tr data-i="${o.i}" title="Add ${o.name} to the comparison"><td style="white-space:nowrap"><span style="color:${COL[o.m]}">●</span> ${o.name}<br><small style="color:var(--mut)">${DB.makers[o.m]} · ${f(o.nd,4)} / ${f(o.Vd,2)}</small></td><td class="r num">${(o.nd-g.nd>=0?'+':'')+f(o.nd-g.nd,4)}</td><td class="r num">${(o.Vd-g.Vd>=0?'+':'')+f(o.Vd-g.Vd,2)}</td><td class="r num">${(o.PgF-g.PgF>=0?'+':'')+f(o.PgF-g.PgF,4)}</td></tr>`).join('')}</tbody></table></div>`;
 for(const tr of el.querySelectorAll('.geq tr[data-i]'))tr.addEventListener('click',()=>add(+tr.dataset.i))}

// ---------- comparison ----------
function selBar(){$('gl-sel').innerHTML=sel().map((g,k)=>`<button type="button" data-i="${g.i}" class="${g.i===S.act?'on':''}"><i style="background:${selCol(k)}"></i>${g.name}<span aria-hidden="true" data-x="1" style="margin-left:4px;color:var(--mut)">×</span></button>`).join('')+(S.sel.length?'':'<span class="hint">No glass selected yet.</span>')}
$('gl-sel').addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;const i=+b.dataset.i;if(e.target.dataset.x){S.sel=S.sel.filter(j=>j!==i);if(S.act===i)S.act=S.sel.length?S.sel[S.sel.length-1]:null}else S.act=i;upd()});
function add(i){if(!S.sel.includes(i)){S.sel.push(i);if(S.sel.length>6)S.sel.shift()}S.act=i;upd()}
function toggle(i){if(S.sel.includes(i)&&S.act===i){S.sel=S.sel.filter(j=>j!==i);S.act=S.sel.length?S.sel[S.sel.length-1]:null}else add(i);upd()}
function plots(){const gs=sel();for(const[id,kind]of[['gl-n','n'],['gl-tr','t']]){const s=$(id),W=s.clientWidth,H=s.clientHeight;if(!W)continue;const m={l:56,r:12,t:12,b:30};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
  if(!gs.length){s.innerHTML=`<text x="${W/2}" y="${H/2}" text-anchor="middle">Select glasses on the map</text>`;continue}
  const L0=0.3,L1=2.5,X=l=>m.l+(l-L0)/(L1-L0)*(W-m.l-m.r);let y0=1e9,y1=-1e9;const ser=gs.map(g=>{const a=[];for(let l=L0;l<=L1+1e-9;l+=0.005){let v;if(kind==='n')v=nIdx(g,l);else{const k=kAt(g,l);v=k==null?null:Math.exp(-4*Math.PI*k*S.t*1000/l)}const inR=l>=g.rng[0]&&l<=g.rng[1];if(v!=null&&isFinite(v)){if(kind==='n'&&!inR&&(l<g.rng[0]-0.05||l>g.rng[1]+0.3))continue;a.push([l,v,inR]);if(inR||kind==='t'){y0=Math.min(y0,v);y1=Math.max(y1,v)}}}return a});
  if(kind==='t'){y0=0;y1=1}else{const p=(y1-y0)*0.08||0.01;y0-=p;y1+=p}const Y=v=>m.t+(1-(v-y0)/(y1-y0))*(H-m.t-m.b);
  let h='';const nice=(s,n)=>{const r=s/n,p=10**Math.floor(Math.log10(r)),q=r/p;return(q<1.5?1:q<3.5?2:q<7.5?5:10)*p},sy=nice(y1-y0,5);
  for(let l=0.4;l<=2.5;l+=0.2){h+=`<line x1="${X(l)}" x2="${X(l)}" y1="${m.t}" y2="${H-m.b}" stroke="#2e2e2c"/><text x="${X(l)}" y="${H-m.b+16}" text-anchor="middle">${+l.toFixed(1)}</text>`}
  for(let v=Math.ceil(y0/sy)*sy;v<=y1+1e-12;v+=sy)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="#2e2e2c"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${kind==='t'?Math.round(v*100)+' %':v.toFixed(3)}</text>`;
  h+=`<text x="${W-m.r}" y="${H-3}" text-anchor="end">λ (µm)</text>`;
  ser.forEach((a,k)=>{let d1='',d2='';let prevIn=null;for(const[l,v,inR]of a){const p=`${X(l).toFixed(1)},${Y(v).toFixed(1)}`;if(inR){d1+=(prevIn===true?'L':'M')+p}else{d2+=(prevIn===false?'L':'M')+p}prevIn=inR}h+=`<path d="${d2}" fill="none" stroke="${selCol(k)}" stroke-width="1.3" stroke-dasharray="3 3" opacity=".7"/><path d="${d1}" fill="none" stroke="${selCol(k)}" stroke-width="2"/>`});
  const lx=X(S.l);if(S.l>=L0&&S.l<=L1)h+=`<line x1="${lx}" x2="${lx}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-opacity=".35" stroke-dasharray="2 4"/>`;
  s.innerHTML=h}
 $('gl-th').textContent=`Internal transmittance, ${S.t} mm thick`;
 const t=$('gl-tab');if(!gs.length){t.innerHTML='';return}
 t.innerHTML=`<thead><tr><th>Line</th><th class="r">λ (µm)</th>${gs.map((g,k)=>`<th class="r" style="color:${selCol(k)}">${g.name}</th>`).join('')}</tr></thead><tbody>${LINES.map(([nm,l])=>`<tr><td>${nm}</td><td class="r num">${l}</td>${gs.map(g=>{const inR=l>=g.rng[0]&&l<=g.rng[1];return`<td class="r num${inR?'':' x'}">${f(nIdx(g,l),5)}</td>`}).join('')}</tr>`).join('')}
 <tr><td>V<sub>d</sub></td><td></td>${gs.map(g=>`<td class="r num">${f(g.Vd,2)}</td>`).join('')}</tr><tr><td>P<sub>g,F</sub></td><td></td>${gs.map(g=>`<td class="r num">${f(g.PgF,4)}</td>`).join('')}</tr></tbody>`}
function upd(){save();drawMap();details();selBar();plots();clearTimeout(upd.t);upd.t=setTimeout(()=>document.dispatchEvent(new Event('gl-filter')),60)}

// ---------- controls ----------
$('gl-mk').innerHTML=DB.makers.map((n,i)=>`<label><input type="checkbox" data-m="${i}"${S.mk[i]?' checked':''}><i style="background:${COL[i]}"></i>${n}<small>${G.filter(g=>g.m===i).length}</small></label>`).join('');
$('gl-mk').addEventListener('change',e=>{const i=+e.target.dataset.m;S.mk[i]=e.target.checked?1:0;upd()});
$('gl-list').innerHTML=G.map(g=>`<option value="${g.name}">${DB.makers[g.m]} ${g.code}</option>`).join('');
$('gl-q').addEventListener('input',e=>{Q=e.target.value;const k=Q.toUpperCase().replace(/[\s_-]/g,''),ex=G.find(g=>g.key===k&&visible(g));if(ex){Q='';add(ex.i)}else drawMap()});
$('gl-q').addEventListener('keydown',e=>{if(e.key!=='Enter')return;const k=Q.toUpperCase().replace(/[\s_-]/g,'');const hit=G.find(g=>visible(g)&&(g.key===k))||G.find(g=>visible(g)&&(g.key.includes(k)||g.code.startsWith(Q.trim())));if(hit)add(hit.i)});
$('gl-st').value=S.st;$('gl-st').addEventListener('change',e=>{S.st=e.target.value;upd()});
$('gl-ax').value=S.ax;$('gl-ax').addEventListener('change',e=>{S.ax=e.target.value;VIEW=null;upd()});
$('gl-lab').checked=S.lab;$('gl-lab').addEventListener('change',e=>{S.lab=e.target.checked;upd()});
$('gl-rz').addEventListener('click',()=>{VIEW=null;drawMap()});
$('gl-l').value=S.l;$('gl-t').value=S.t;
$('gl-l').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S.l=v;save();details();plots()}});
$('gl-t').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S.t=v;save();details();plots()}});
{const c=$('gl-map'),tip=$('gl-tip');let drag=null,moved=false;
 c.addEventListener('wheel',e=>{e.preventDefault();if(!M||!VIEW)return;const b=c.getBoundingClientRect(),fx=((e.clientX-b.left)*M.dpr-M.m.l)/M.W,fy=1-((e.clientY-b.top)*M.dpr-M.m.t)/M.H,z=e.deltaY>0?1.18:1/1.18,v=VIEW,cx=v.x0+fx*(v.x1-v.x0),cy=v.y0+fy*(v.y1-v.y0);VIEW={x0:cx+(v.x0-cx)*z,x1:cx+(v.x1-cx)*z,y0:cy+(v.y0-cy)*z,y1:cy+(v.y1-cy)*z};drawMap()},{passive:false});
 c.addEventListener('pointerdown',e=>{drag={x:e.clientX,y:e.clientY,v:{...VIEW}};moved=false;c.setPointerCapture(e.pointerId)});
 c.addEventListener('pointermove',e=>{if(drag&&M){const dx=(e.clientX-drag.x)*M.dpr/M.W,dy=(e.clientY-drag.y)*M.dpr/M.H;if(Math.abs(e.clientX-drag.x)+Math.abs(e.clientY-drag.y)>3)moved=true;if(moved){const v=drag.v,sx=(v.x1-v.x0)*dx,sy=(v.y1-v.y0)*dy;VIEW={x0:v.x0-sx,x1:v.x1-sx,y0:v.y0+sy,y1:v.y1+sy};drawMap();tip.style.display='none';return}}
  const i=nearest(e);if(i==null){tip.style.display='none';c.style.cursor=drag?'grabbing':'crosshair';return}const g=G[i],b=$('gl-wrap').getBoundingClientRect();c.style.cursor='pointer';
  tip.innerHTML=`<b style="color:${COL[g.m]}">${g.name}</b> <span style="color:var(--mut)">${DB.makers[g.m]}</span><br>n<sub>d</sub> ${f(g.nd,4)} · V<sub>d</sub> ${f(g.Vd,2)} · P<sub>g,F</sub> ${f(g.PgF,4)}`;tip.style.display='block';const tx=e.clientX-b.left+14,ty=e.clientY-b.top+14;tip.style.left=Math.min(tx,b.width-tip.offsetWidth-6)+'px';tip.style.top=Math.min(ty,b.height-tip.offsetHeight-6)+'px'});
 c.addEventListener('pointerup',e=>{if(drag&&!moved){const i=nearest(e);if(i!=null)toggle(i)}drag=null});
 c.addEventListener('pointerleave',()=>{tip.style.display='none'});
 c.addEventListener('dblclick',()=>{VIEW=null;drawMap()})}
$('gl-intro').textContent=`${G.length} optical glasses from ${DB.makers.join(', ')} on the Abbe and partial-dispersion diagrams. Click glasses to compare their index, dispersion and transmission, and find the nearest equivalents from the other manufacturers. Data from the manufacturers' catalogues via the refractiveindex.info database (public domain).`;
if(!S.sel.length){const b=G.find(g=>g.name==='N-BK7'),s=G.find(g=>g.name==='N-SF11');if(b&&s){S.sel=[b.i,s.i];S.act=b.i}}
let started=false;const start=()=>{if(started||$('v-glass').hidden)return;started=true;upd()};
addEventListener('hashchange',()=>setTimeout(start,0));setTimeout(start,0);
new ResizeObserver(()=>{if(started){drawMap();plots()}}).observe($('gl-wrap'));
window.GLM={G,nIdx,DB,COL,visible,drawMap:()=>{if(started)drawMap()},sel:()=>S.sel.slice()};
}
