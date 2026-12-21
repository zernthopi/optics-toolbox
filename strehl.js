{
const $=id=>document.getElementById(id);
const AS=Math.PI/648000;
const BANDS=[['V',0.55],['R',0.64],['I',0.8],['Y',1.02],['J',1.25],['H',1.65],['K',2.2],['L',3.5],['M',4.8]];
const DJ=[1.0299,0.582,0.134,0.111,0.0880,0.0648,0.0587,0.0525,0.0463,0.0401,0.0377,0.0352,0.0328,0.0304,0.0279,0.0267,0.0255,0.0243,0.0232,0.0220,0.0208];
const dJ=J=>J<=1?DJ[0]:J<=21?DJ[Math.round(J)-1]:0.2944*Math.pow(J,-Math.sqrt(3)/2);
const num=s=>{const v=parseFloat(String(s).replace(',','.'));return isFinite(v)?v:NaN};
let P={lock:'lam',lr:1.65,sig:100,lt:2.2,r0:0.98*0.5e-6/(0.8*AS),z:30,D:38.5,v:10,h:5,J:1000};
try{const s=JSON.parse(localStorage.getItem('optStr1')||'null');if(s)P={...P,...s};if(P.D===39.3)P.D=38.5}catch(e){}
const save=()=>{try{localStorage.setItem('optStr1',JSON.stringify(P))}catch(e){}};
const Sg=l=>Math.exp(-((2*Math.PI*P.sig/(l*1000))**2));
const cz=()=>Math.cos(Math.min(P.z,89)*Math.PI/180);
const r0=l=>P.r0*Math.pow(l/0.5,1.2)*Math.pow(cz(),0.6);
const fw=l=>0.98*l*1e-6/r0(l)/AS;
const tau=l=>0.314*r0(l)/P.v*1e3;
const th0=l=>0.314*cz()*r0(l)/(P.h*1e3)/AS;
const sAO=l=>dJ(P.J)*Math.pow(P.D/r0(l),5/3);
const SAO=l=>Math.exp(-sAO(l));
const pS=v=>{const p=100*v;return p>=99.95?'100 %':p>=10?p.toFixed(1)+' %':p>=0.1?p.toFixed(2)+' %':p>0?'< 0.1 %':'0 %'};
const p3=v=>v>=100?v.toFixed(0):v>=10?v.toFixed(1):v>=1?v.toFixed(2):v.toPrecision(3);
const fields={lr:'s-lr',lt:'s-lt',z:'s-z',D:'s-D',v:'s-v',h:'s-h',J:'s-J'};
function fill(skip){$('s-lrR').value=Math.log10(P.lr);$('s-ltR').value=Math.log10(P.lt);$('s-SR').value=100*Sg(P.lr);$('s-sigR').max=Math.max(1000,Math.ceil(P.sig/500)*500);$('s-sigR').value=P.sig;$('s-lock').value=P.lock;for(const k in fields)if(fields[k]!==skip)$(fields[k]).value=P[k];if(skip!=='s-sig')$('s-sig').value=+P.sig.toPrecision(5);if(skip!=='s-S')$('s-S').value=+(100*Sg(P.lr)).toPrecision(5);if(skip!=='s-r0')$('s-r0').value=+(P.r0*100).toPrecision(5);if(skip!=='s-see')$('s-see').value=+(0.98*0.5e-6/P.r0/AS).toPrecision(5)}
for(const k in fields)$(fields[k]).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0)&&!(k==='z'&&v===0))return;P[k]=k==='J'?Math.max(1,Math.round(v)):v;fill(fields[k]);upd()});
$('s-sig').addEventListener('input',e=>{const v=num(e.target.value);if(v>=0){P.sig=v;fill('s-sig');upd()}});
$('s-S').addEventListener('input',e=>{const v=num(e.target.value)/100;if(v>0&&v<=1){P.sig=P.lr*1000/(2*Math.PI)*Math.sqrt(-Math.log(v));fill('s-S');upd()}});
$('s-r0').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){P.r0=v/100;fill('s-r0');upd()}});
$('s-see').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){P.r0=0.98*0.5e-6/(v*AS);fill('s-see');upd()}});
for(const id of['s-sig','s-S','s-r0','s-see',...Object.values(fields)])$(id).addEventListener('blur',()=>fill());
$('s-ctl').addEventListener('submit',e=>e.preventDefault());
$('s-lrR').addEventListener('input',e=>{P.lr=+(10**+e.target.value).toPrecision(4);fill();upd()});
$('s-ltR').addEventListener('input',e=>{P.lt=+(10**+e.target.value).toPrecision(4);fill();upd()});
$('s-SR').addEventListener('input',e=>{const v=Math.min(0.9999,Math.max(1e-3,+e.target.value/100));P.sig=P.lr*1000/(2*Math.PI)*Math.sqrt(-Math.log(v));fill();upd()});
$('s-sigR').addEventListener('input',e=>{P.sig=+e.target.value;fill();upd()});
$('s-lock').addEventListener('change',e=>{P.lock=e.target.value;save()});
function tabOnly(){upd(true)}
document.addEventListener('bud-update',()=>{if(!$('v-strehl').hidden||true)upd(true)});
function upd(lite){
 save();const l=P.lt;
 $('s-St').textContent=pS(Sg(l));
 $('s-St2').textContent=`σ = ${p3(P.sig)} nm = ${p3(P.sig/(l*1000))} λ = ${p3(2*Math.PI*P.sig/(l*1000))} rad at ${l} µm`;
 {const l80=14*P.sig/1000,s50=l*1000/(2*Math.PI)*Math.sqrt(Math.log(2));$('s-Sx').innerHTML=[['Strehl at reference λ',pS(Sg(P.lr)),`λ = ${P.lr} µm`],['Diffraction limited (S ≥ 80 %)',`λ ≥ ${p3(l80)} µm`,`Maréchal criterion σ = λ/14`],['σ allowed at target λ',`${p3(l*1000/14)} nm`,`for S = 80 %; ${p3(s50)} nm for S = 50 %`]].map(x=>`<div><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('')}
 const k=[['r₀ at target λ',`${p3(r0(l)*100)} cm`,`z = ${P.z}°`],['Seeing at target λ',`${p3(fw(l))}″`,'FWHM, Kolmogorov'],['τ₀',`${p3(tau(l))} ms`,`v̄ = ${P.v} m/s`],['θ₀',`${p3(th0(l))}″`,`h̄ = ${P.h} km`],['Strehl AO',pS(SAO(l)),`J = ${P.J}, σ² = ${p3(sAO(l))} rad²`],['D/r₀ at target λ',p3(P.D/r0(l)),`D = ${P.D} m, λ = ${l} µm`]];
 $('s-kf').innerHTML=k.map(x=>`<div><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('');
 let bi=0;BANDS.forEach((b,i)=>{if(Math.abs(Math.log(b[1]/l))<Math.abs(Math.log(BANDS[bi][1]/l)))bi=i});
 {const TB=[['U',0.36],['B',0.44],['V',0.55],['R',0.64],['I',0.79],['Y',1.02],['J',1.26],['H',1.60],['K',2.22],['L',3.5],['M',4.8]];let hi=0;TB.forEach((b,i)=>{if(Math.abs(Math.log(b[1]/l))<Math.abs(Math.log(TB[hi][1]/l)))hi=i});
  const R=window.PHB&&window.PHB.R,P2=window.PHB&&window.PHB.P,nz=window.BUD&&window.BUD.noise,bs=window.BUD&&window.BUD.strehl,f=v=>v===0?'0':v>=1e6?v.toExponential(2).replace(/e\+?(-?\d+)/,(m,e)=>'×10'+[...e].map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('')):v>=100?Math.round(v).toLocaleString('en-US').replace(/,/g,' '):p3(v);
  $('s-tab').tBodies[0].innerHTML=TB.map((b,i)=>{const x=b[1],q=R&&R.bands.find(r=>r.b===b[0]),rf=P2&&P2.b0===b[0]?' ref':'',d='–';
   return `<tr class="${i===hi?'hl':''}"><td>${b[0]}</td><td class="num">${x}</td><td class="num sep">${p3(r0(x)*100)}</td><td class="num">${p3(fw(x))}</td><td class="num">${p3(tau(x))}</td><td class="num">${p3(th0(x))}</td><td class="num">${p3(P.D/r0(x))}</td><td class="num">${p3(x*1e-6/P.D/AS*1e3)}</td><td class="num sep">${pS(Sg(x))}</td><td class="num">${pS(SAO(x))}</td><td class="num">${bs?pS(bs(x)):d}</td><td class="num sep${rf}">${q?q.mv.toFixed(2):d}</td><td class="num${rf}">${q?q.ma.toFixed(2):d}</td><td class="num">${q?f(q.top):d}</td><td class="num sep">${q?f(q.N):d}</td><td class="num">${q?(q.snr>0?p3(q.snr):'0'):d}</td><td class="num">${q&&q.N>0&&nz?p3(nz(q.snr,q.le)):d}</td></tr>`}).join('')}
 if(lite)return;draw1();draw2();
}
const LX=[0.4,5],xs=(W,m)=>l=>m.l+(Math.log(l/LX[0])/Math.log(LX[1]/LX[0]))*(W-m.l-m.r);
const TX=[0.4,0.5,0.7,1,1.5,2,3,4,5];
function axes(W,H,m,X,ytk,Y,yl,yr){let h='';const sm=W<520;
 for(const b of BANDS)h+=`<line x1="${X(b[1])}" y1="${m.t}" x2="${X(b[1])}" y2="${H-m.b}" stroke="var(--line)" stroke-width="1"/><text x="${X(b[1])}" y="${m.t-6}" text-anchor="middle">${b[0]}</text>`;
 for(const t of ytk)h+=`<line x1="${m.l}" y1="${Y(t)}" x2="${W-m.r}" y2="${Y(t)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(t)+4}" text-anchor="end">${yl(t)}</text>`;
 if(yr)h+=yr;
 TX.filter((t,i)=>!sm||i%2===0).forEach(t=>{h+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}</text>`});
 h+=`<line x1="${m.l}" y1="${H-m.b}" x2="${W-m.r}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-6}" text-anchor="end">λ (µm)</text>`;return h}
const path=(X,Y,f)=>{let d='';for(let i=0;i<=200;i++){const l=LX[0]*Math.pow(LX[1]/LX[0],i/200),y=f(l);if(isFinite(y))d+=(d?'L':'M')+X(l).toFixed(1)+','+Y(y).toFixed(1)}return d};
const SL=Math.exp(-((Math.PI/2)**2)),SM=Math.exp(-((2*Math.PI/14)**2));
const CB=[['V',0.55,'#7aa2ff'],['R',0.64,'#ff7a7a'],['I',0.8,'#ff9e57'],['J',1.25,'#7fe0c4'],['H',1.65,'#c7e86b'],['K',2.2,'#f0a3ff']];
let G1=null;
function draw1(){const s=$('s-ch1'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:52,r:18,t:16,b:42};
 const xm=G1&&G1.hold?G1.xm:Math.max(1.6*P.sig,280*Math.min(5,Math.max(P.lr,P.lt,1.65)),100),X=v=>m.l+v/xm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 G1={...(G1||{}),xm,m,W,H,X,Y};
 const st=xm>1500?500:xm>600?100:xm>250?50:20;let h='';
 for(let t=0;t<=xm+1e-9;t+=st)h+=`<line x1="${X(t)}" x2="${X(t)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}</text>`;
 for(const v of[0,0.2,0.4,0.6,0.8,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${v*100} %</text>`;
 h+=`<text x="${(m.l+W-m.r)/2}" y="${H-6}" text-anchor="middle">WFE σ (nm RMS)</text>`;

 h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(SM)}" y2="${Y(SM)}" stroke="var(--mut)" stroke-width="1"/><text class="lb" x="${W-m.r-4}" y="${Y(SM)-6}" text-anchor="end" style="fill:var(--mut)">Maréchal criterion σ = λ/14, S = 80 %</text>`;
 const curve=(l,col,wd,op=1)=>{let a='';for(let i=0;i<=240;i++){const v=i/240*xm,S=Math.exp(-((2*Math.PI*v/(l*1000))**2));a+=(i?'L':'M')+X(v).toFixed(1)+','+Y(S).toFixed(1)}return`<path d="${a}" fill="none" stroke="${col}" stroke-width="${wd}" opacity="${op}"/>`};
 for(const[n,l,c]of CB){h+=curve(l,c,1.3,0.4);const v=Math.min(xm*0.97,l*1000/(2*Math.PI)*Math.sqrt(-Math.log(0.3))),lf=n==='V';h+=`<text class="lb" x="${X(v)+(lf?-6:5)}" y="${Y(Math.exp(-((2*Math.PI*v/(l*1000))**2)))-4}" text-anchor="${lf?'end':'start'}" style="fill:${c};opacity:.75">${n} ${l}</text>`}
 h+=curve(P.lr,'var(--acc)',2.8)+curve(P.lt,'var(--blue)',2.8);
 const Sr=Sg(P.lr),St=Sg(P.lt);
 h+=`<line x1="${X(P.sig)}" x2="${X(P.sig)}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-width="1" stroke-dasharray="3 3" opacity=".6"/>`;
 h+=`<circle class="hdl" data-p="t" cx="${X(P.sig)}" cy="${Y(St)}" r="8" fill="var(--blue)" stroke="#000" stroke-width="2"/><circle class="hdl" data-p="r" cx="${X(P.sig)}" cy="${Y(Sr)}" r="8" fill="var(--acc)" stroke="#000" stroke-width="2"/>`;
 const lx=X(P.sig)+12>W-360?'end':'start',dx=lx==='end'?-12:12;
 const ls=`font-size:14.5px;paint-order:stroke;stroke:#000;stroke-width:4px`;h+=`<text class="lb" x="${X(P.sig)+dx}" y="${Sr>=St?Y(Sr)-12:Y(Sr)+24}" text-anchor="${lx}" style="fill:var(--acc);${ls}">λ = ${P.lr} µm ; Strehl = ${pS(Sr)} ; σ = ${p3(P.sig)} nm RMS</text><text class="lb" x="${X(P.sig)+dx}" y="${St>Sr?Y(St)-12:Y(St)+24}" text-anchor="${lx}" style="fill:var(--blue);${ls}">λ = ${P.lt} µm ; Strehl = ${pS(St)} ; σ = ${p3(P.sig)} nm RMS</text><text class="lb" x="${X(P.sig)+4}" y="${H-m.b-6}">${p3(P.sig)} nm</text>`;
 s.innerHTML=h}
{const s=$('s-ch1');const pt=e=>{const b=s.getBoundingClientRect();return[e.clientX-b.left,e.clientY-b.top]};
 s.addEventListener('pointerdown',e=>{const t=e.target.closest('.hdl');if(!t||!G1)return;e.preventDefault();s.setPointerCapture(e.pointerId);s.classList.add('drag');G1.drag=t.dataset.p;G1.hold=true;G1.s0=P.sig;G1.l0=G1.drag==='r'?P.lr:P.lt});
 s.addEventListener('pointermove',e=>{if(!G1||!G1.drag)return;const[x,y]=pt(e),{m,W,H,xm}=G1,sig=Math.max(0.5,(x-m.l)/(W-m.l-m.r)*xm),S=Math.min(0.999,Math.max(0.002,1-(y-m.t)/(H-m.t-m.b))),k=G1.drag==='r'?'lr':'lt';
  const L=G1.drag==='r'?P.lr:P.lt,{X,Y}=G1;
  if(P.lock==='lam'){let best=1e18,bs=P.sig;for(let i=0;i<=400;i++){const v=i/400*xm,q=(X(v)-x)**2+(Y(Math.exp(-((2*Math.PI*v/(L*1000))**2)))-y)**2;if(q<best){best=q;bs=v}}P.sig=Math.max(0.5,bs)}
  else if(P.lock==='sig'){P[k]=+Math.min(5,Math.max(0.3,2*Math.PI*P.sig/1000/Math.sqrt(-Math.log(S)))).toPrecision(4)}
  else{P.sig=sig;P[k]=+Math.min(5,Math.max(0.3,G1.l0*sig/G1.s0)).toPrecision(4)}
  P.sig=+P.sig.toPrecision(4);fill();upd()});
 const end=e=>{if(!G1||!G1.drag)return;G1.drag=null;G1.hold=false;s.classList.remove('drag');draw1()};s.addEventListener('pointerup',end);s.addEventListener('pointercancel',end)}
function draw2(){const s=$('s-ch2'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:58,r:44,t:26,b:40},X=xs(W,m);
 const rmax=r0(LX[1])*100*1.08,step=rmax>200?50:rmax>80?20:rmax>40?10:5,Yr=v=>m.t+(1-v/rmax)*(H-m.t-m.b);
 const fmax=fw(LX[0])*1.08,Yf=v=>m.t+(1-v/fmax)*(H-m.t-m.b),tk=[];for(let t=0;t<rmax;t+=step)tk.push(t);
 let yr='';const fs=fmax>2?0.5:fmax>1?0.25:0.1;for(let t=0;t<fmax;t+=fs)yr+=`<text x="${W-m.r+6}" y="${Yf(t)+4}">${+t.toFixed(2)}″</text>`;
 let h=axes(W,H,m,X,tk,Yr,t=>t+' cm',yr);
 {const PB=window.PHB,R=PB&&PB.R;if(R&&R.Tatm){const Yt=v=>m.t+(1-v)*(H-m.t-m.b),L0=0.30,DL=0.001,x0=X(LX[0]),pts=[];for(let i=0;i<R.Tatm.length;i+=2){const l=L0+i*DL;if(l<LX[0]||l>LX[1])continue;pts.push([X(l),Yt(R.Tatm[i])])}
  if(pts.length){const xa=X(Math.max(LX[0],R.l1)),xb=X(Math.min(LX[1],R.l2));h+=`<rect x="${xa}" y="${m.t}" width="${Math.max(0,xb-xa)}" height="${H-m.t-m.b}" fill="rgba(255,210,31,.09)"/>`;
   const d='M'+pts.map(p=>p[0].toFixed(1)+','+p[1].toFixed(1)).join('L');h+=`<path d="${d}L${pts[pts.length-1][0]},${Yt(0)}L${pts[0][0]},${Yt(0)}Z" fill="rgba(176,108,255,.16)"/><path d="${d}" fill="none" stroke="#b06cff" stroke-width="1.6"/>`;
   if(R.T1){const q=[];for(let i=0;i<R.T1.length;i+=2){const l=L0+i*DL;if(l<LX[0]||l>LX[1])continue;q.push(X(l).toFixed(1)+','+Yt(R.T1[i]).toFixed(1))}h+=`<path d="M${q.join('L')}" fill="none" stroke="rgba(176,108,255,.55)" stroke-width="1.2" stroke-dasharray="2 3"/>`}
   h+=`<line x1="${m.l}" x2="${pts[pts.length-1][0]}" y1="${Yt(1)}" y2="${Yt(1)}" stroke="#b06cff" stroke-opacity=".5" stroke-dasharray="2 4"/><text x="${pts[pts.length-1][0]+4}" y="${Yt(1)+4}" style="fill:#b06cff;font-size:12px">100 %</text><text x="${pts[pts.length-1][0]+4}" y="${Yt(0.5)+4}" style="fill:#b06cff;font-size:12px">50 %</text>`}}}
 h+=`<path d="${path(X,Yr,l=>r0(l)*100)}" fill="none" stroke="var(--acc)" stroke-width="2.5"/><path d="${path(X,Yf,fw)}" fill="none" stroke="var(--ink)" stroke-width="2" stroke-dasharray="7 5"/>`;
 for(const b of BANDS)h+=`<circle cx="${X(b[1])}" cy="${Yr(r0(b[1])*100)}" r="3.5" fill="var(--acc)"/>`;
 s.innerHTML=h}
document.addEventListener('phb-update',()=>draw2());
const ro=new ResizeObserver(()=>{draw1();draw2()});ro.observe($('s-ch1'));ro.observe($('s-ch2'));
fill();upd();
}
