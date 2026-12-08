{
const $=id=>document.getElementById(id);
const AS=Math.PI/648000;
const BANDS=[['V',0.55],['R',0.64],['I',0.8],['Y',1.02],['J',1.25],['H',1.65],['K',2.2],['L',3.5],['M',4.8]];
const DJ=[1.0299,0.582,0.134,0.111,0.0880,0.0648,0.0587,0.0525,0.0463,0.0401,0.0377,0.0352,0.0328,0.0304,0.0279,0.0267,0.0255,0.0243,0.0232,0.0220,0.0208];
const dJ=J=>J<=1?DJ[0]:J<=21?DJ[Math.round(J)-1]:0.2944*Math.pow(J,-Math.sqrt(3)/2);
const num=s=>{const v=parseFloat(String(s).replace(',','.'));return isFinite(v)?v:NaN};
let P={lr:1.65,sig:100,lt:2.2,r0:0.98*0.5e-6/(0.8*AS),z:30,D:39.3,v:10,h:5,J:1000};
try{const s=JSON.parse(localStorage.getItem('optStr1')||'null');if(s)P={...P,...s}}catch(e){}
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
function fill(skip){for(const k in fields)if(fields[k]!==skip)$(fields[k]).value=P[k];if(skip!=='s-sig')$('s-sig').value=+P.sig.toPrecision(5);if(skip!=='s-S')$('s-S').value=+(100*Sg(P.lr)).toPrecision(5);if(skip!=='s-r0')$('s-r0').value=+(P.r0*100).toPrecision(5);if(skip!=='s-see')$('s-see').value=+(0.98*0.5e-6/P.r0/AS).toPrecision(5)}
for(const k in fields)$(fields[k]).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0)&&!(k==='z'&&v===0))return;P[k]=k==='J'?Math.max(1,Math.round(v)):v;fill(fields[k]);upd()});
$('s-sig').addEventListener('input',e=>{const v=num(e.target.value);if(v>=0){P.sig=v;fill('s-sig');upd()}});
$('s-S').addEventListener('input',e=>{const v=num(e.target.value)/100;if(v>0&&v<=1){P.sig=P.lr*1000/(2*Math.PI)*Math.sqrt(-Math.log(v));fill('s-S');upd()}});
$('s-r0').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){P.r0=v/100;fill('s-r0');upd()}});
$('s-see').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){P.r0=0.98*0.5e-6/(v*AS);fill('s-see');upd()}});
for(const id of['s-sig','s-S','s-r0','s-see',...Object.values(fields)])$(id).addEventListener('blur',()=>fill());
$('s-ctl').addEventListener('submit',e=>e.preventDefault());
function upd(){
 save();const l=P.lt;
 $('s-St').textContent=pS(Sg(l));
 $('s-St2').textContent=`σ = ${p3(P.sig)} nm = ${p3(P.sig/(l*1000))} λ = ${p3(2*Math.PI*P.sig/(l*1000))} rad at ${l} µm`;
 const k=[['r₀ at target λ',`${p3(r0(l)*100)} cm`,`z = ${P.z}°`],['Seeing at target λ',`${p3(fw(l))}″`,'FWHM, Kolmogorov'],['τ₀',`${p3(tau(l))} ms`,`v̄ = ${P.v} m/s`],['θ₀',`${p3(th0(l))}″`,`h̄ = ${P.h} km`],['Strehl AO',pS(SAO(l)),`J = ${P.J}, σ² = ${p3(sAO(l))} rad²`]];
 $('s-kf').innerHTML=k.map(x=>`<div><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('');
 let bi=0;BANDS.forEach((b,i)=>{if(Math.abs(Math.log(b[1]/l))<Math.abs(Math.log(BANDS[bi][1]/l)))bi=i});
 $('s-tab').tBodies[0].innerHTML=BANDS.map((b,i)=>{const x=b[1];return `<tr class="${i===bi?'hl':''}"><td>${b[0]}</td><td class="num">${x}</td><td class="num">${p3(r0(x)*100)}</td><td class="num">${p3(fw(x))}</td><td class="num">${p3(tau(x))}</td><td class="num">${p3(th0(x))}</td><td class="num">${p3(P.D/r0(x))}</td><td class="num">${p3(x*1e-6/P.D/AS*1e3)}</td><td class="num">${pS(Sg(x))}</td><td class="num">${pS(SAO(x))}</td></tr>`}).join('');
 draw1();draw2();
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
function draw1(){const s=$('s-ch1'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:50,r:18,t:26,b:40},X=xs(W,m),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 let h=axes(W,H,m,X,[0,0.2,0.4,0.6,0.8,1],Y,t=>Math.round(t*100)+' %');
 h+=`<path d="${path(X,Y,SAO)}" fill="none" stroke="var(--ink)" stroke-width="2" stroke-dasharray="7 5"/>`;
 h+=`<path d="${path(X,Y,Sg)}" fill="none" stroke="var(--acc)" stroke-width="2.5"/>`;
 const l=Math.min(Math.max(P.lt,LX[0]),LX[1]);h+=`<line x1="${X(l)}" y1="${m.t}" x2="${X(l)}" y2="${H-m.b}" stroke="var(--acc)" stroke-width="1"/><circle cx="${X(l)}" cy="${Y(Sg(l))}" r="5" fill="var(--acc)"/><circle cx="${X(l)}" cy="${Y(SAO(l))}" r="4.5" fill="var(--pan)" stroke="var(--ink)" stroke-width="2"/>`;
 h+=`<text class="lb" x="${X(4.2)}" y="${Math.min(H-m.b-6,Y(Sg(4.2))+20)}" text-anchor="end">σ = ${p3(P.sig)} nm</text><text class="lb" x="${X(3.9)}" y="${Math.min(H-m.b-6,Y(SAO(3.9))+22)}" text-anchor="start">AO, J = ${P.J}</text>`;
 s.innerHTML=h}
function draw2(){const s=$('s-ch2'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:58,r:44,t:26,b:40},X=xs(W,m);
 const rmax=r0(LX[1])*100*1.08,step=rmax>200?50:rmax>80?20:rmax>40?10:5,Yr=v=>m.t+(1-v/rmax)*(H-m.t-m.b);
 const fmax=fw(LX[0])*1.08,Yf=v=>m.t+(1-v/fmax)*(H-m.t-m.b),tk=[];for(let t=0;t<rmax;t+=step)tk.push(t);
 let yr='';const fs=fmax>2?0.5:fmax>1?0.25:0.1;for(let t=0;t<fmax;t+=fs)yr+=`<text x="${W-m.r+6}" y="${Yf(t)+4}">${+t.toFixed(2)}″</text>`;
 let h=axes(W,H,m,X,tk,Yr,t=>t+' cm',yr);
 h+=`<path d="${path(X,Yr,l=>r0(l)*100)}" fill="none" stroke="var(--acc)" stroke-width="2.5"/><path d="${path(X,Yf,fw)}" fill="none" stroke="var(--ink)" stroke-width="2" stroke-dasharray="7 5"/>`;
 for(const b of BANDS)h+=`<circle cx="${X(b[1])}" cy="${Yr(r0(b[1])*100)}" r="3.5" fill="var(--acc)"/>`;
 h+=`<text class="lb" x="${X(3)}" y="${Yr(r0(3)*100)-10}" text-anchor="end">r₀</text><text class="lb" x="${X(0.6)}" y="${Yf(fw(0.6))-10}">seeing</text>`;
 s.innerHTML=h}
const ro=new ResizeObserver(()=>{draw1();draw2()});ro.observe($('s-ch1'));ro.observe($('s-ch2'));
fill();upd();
}
