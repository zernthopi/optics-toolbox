{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI,AS=PI/648000,DEG=180/PI;
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const FONT='UIsym,KaTeX_Main,serif';
const num=s=>{const v=parseFloat(String(s).replace(',','.'));return isFinite(v)?v:NaN};
const pc=v=>{const p=100*v;return p>=99.95?'100 %':p>=10?p.toFixed(1)+' %':p>=0.1?p.toFixed(2)+' %':p>0?'< 0.1 %':'0 %'};
const p3=v=>!isFinite(v)?'—':Math.abs(v)>=100?v.toFixed(0):Math.abs(v)>=10?v.toFixed(1):Math.abs(v)>=1?v.toFixed(2):v.toPrecision(3);
const J0=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return(57568490574.0+y*(-13362590354.0+y*(651619640.7+y*(-11214424.18+y*(77392.33017+y*(-184.9052456))))))/(57568490411.0+y*(1029532985.0+y*(9494680.718+y*(59272.64853+y*(267.8532712+y)))))}
 const z=8/ax,y=z*z,xx=ax-0.785398164,a1=1+y*(-0.1098628627e-2+y*(0.2734510407e-4+y*(-0.2073370639e-5+y*0.2093887211e-6))),a2=-0.1562499995e-1+y*(0.1430488765e-3+y*(-0.6911147651e-5+y*(0.7621095161e-6-y*0.934935152e-7)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)};
const J1=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return x*(72362614232.0+y*(-7895059235.0+y*(242396853.1+y*(-2972611.439+y*(15704.48260+y*(-30.16036606))))))/(144725228442.0+y*(2300535178.0+y*(18583304.74+y*(99447.43394+y*(376.9991397+y)))))}
 const z=8/ax,y=z*z,xx=ax-2.356194491,a1=1+y*(0.183105e-2+y*(-0.3516396496e-4+y*(0.2457520174e-5+y*(-0.240337019e-6)))),a2=0.04687499995+y*(-0.2002690873e-3+y*(0.8449199096e-5+y*(-0.88228987e-6+y*0.105787412e-6)));const r=Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2);return x<0?-r:r};
// I0(x)·exp(-x), Abramowitz & Stegun 9.8.1-9.8.2
const I0e=x=>{const ax=Math.abs(x);if(ax<=3.75){const t=(ax/3.75)**2;return(1+t*(3.5156229+t*(3.0899424+t*(1.2067492+t*(0.2659732+t*(0.0360768+t*0.0045813))))))*Math.exp(-ax)}const t=3.75/ax;return(0.39894228+t*(0.01328592+t*(0.00225319+t*(-0.00157565+t*(0.00916281+t*(-0.02057706+t*(0.02635537+t*(-0.01647633+t*0.00392377))))))))/Math.sqrt(ax)};
const th=F=>(P.conv==='tan'?Math.atan(1/(2*F)):Math.asin(Math.min(1,1/(2*F))))*DEG, Ff=t=>P.conv==='tan'?1/(2*Math.tan(t/DEG)):1/(2*Math.sin(t/DEG));
// 1D FRD engine: uniform cone of half-angle tin (deg), Gaussian angular blur FWHM (deg)
// Rice CDF in sigma units: P(r <= b) for a ring of radius nu blurred by a unit 2D Gaussian
function rcdf(nu,b){if(b<=0)return 0;const lo=Math.max(0,nu-9),hi=Math.min(b,nu+9);if(b>=nu+9&&lo===0&&nu<1e-9)return 1-Math.exp(-b*b/2);if(hi<=lo)return b>=nu?1:0;
 const n=Math.max(8,Math.ceil((hi-lo)/0.08));const h=(hi-lo)/(n%2?n+1:n),m=Math.round((hi-lo)/h);let s=0;for(let k=0;k<=m;k++){const x=lo+k*h,v=x*Math.exp(-((x-nu)**2)/2)*I0e(x*nu);s+=v*(k===0||k===m?1:k%2?4:2)}let c=s*h/3;if(b>=nu+9)c=Math.min(1,c+0);return Math.min(1,Math.max(0,c))}
// uniform (annular) input cone of half-angle tin, Gaussian angular blur of given FWHM: density f per solid angle and EE
const erf=x=>{const s=x<0?-1:1,t=1/(1+0.3275911*Math.abs(x)),y=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-0.284496736)*t+0.254829592)*t*Math.exp(-x*x);return s*y};
const Phi=u=>0.5*(1+erf(u/Math.SQRT2)),phi=u=>Math.exp(-u*u/2)/Math.sqrt(TAU);
// radial Gaussian kernel (ring-test profile), closed form including the fold through the axis: power per dθ
function gRad(t,tin,a,s){const u1=(a-t)/s,u2=(tin-t)/s,v1=(a+t)/s,v2=(tin+t)/s;return 2/(tin*tin-a*a)*(t*(Phi(u2)-Phi(u1))-s*(phi(u2)-phi(u1))-s*(phi(v2)-phi(v1))-t*(Phi(v2)-Phi(v1)))}
function eeCurve(tin,fwhm,eps){eps=eps||0;const s=fwhm/2.3548,a=eps*tin,tmax=tin+5*s+0.3,h=s>1e-4?Math.min(s/4,tmax/700):tin/600,N=Math.ceil(tmax/h),rad=P.kern!=='2d';
 const T=new Float64Array(N+1),E=new Float64Array(N+1),D=new Float64Array(N+1),A=PI*(tin*tin-a*a);
 for(let i=0;i<=N;i++){const t=i*h;T[i]=t;D[i]=s<1e-4?((t<=tin&&t>=a)?1/A:0):rad?gRad(t,tin,a,s)/(TAU*Math.max(t,h/2)):(rcdf(t/s,tin/s)-rcdf(t/s,a/s))/A}
 let cum=0;E[0]=0;for(let i=1;i<=N;i++){cum+=0.5*(D[i-1]*T[i-1]+D[i]*T[i])*TAU*h;E[i]=cum}
 if(s<1e-4){for(let i=0;i<=N;i++){const t=T[i];E[i]=t<=a?0:t>=tin?1:(t*t-a*a)/(tin*tin-a*a)}}else{const tot=E[N]||1;for(let i=0;i<=N;i++)E[i]/=tot}
 return{T,E,D}}
const atEE=(c,e)=>{const{T,E}=c;for(let i=1;i<E.length;i++)if(E[i]>=e){const u=(e-E[i-1])/((E[i]-E[i-1])||1);return T[i-1]+u*(T[i]-T[i-1])}return T[T.length-1]};
const eeAt=(c,t)=>{const{T,E}=c;if(t>=T[T.length-1])return 1;if(t<=0)return 0;const h=T[1]-T[0],i=Math.min(T.length-1,Math.max(1,Math.ceil(t/h)));const u=(t-T[i-1])/h;return E[i-1]+u*(E[i]-E[i-1])};
// ---------- state ----------
let P={kern:'2d',conv:'sin',qF:3,qe:0,qw:1.48,D:38.5,Ft:17.75,lam:1,see:0.6,d:200,NA:0.22,F:3,frd:2,L:50,fc:300,eeT:95,ni:'spot',np:'elt',tilt:0,rs:0,br:4,er:false,iee:95,iF:3};
try{let s=JSON.parse(localStorage.getItem('optFib2')||'null');if(!s){s=JSON.parse(localStorage.getItem('optFib1')||'null');if(s)delete s.kern}if(s)P={...P,...s};if(P.D===39.3)P.D=38.5}catch(e){}
const save=()=>{try{localStorage.setItem('optFib2',JSON.stringify(P))}catch(e){}};
const IN=[['fb-D','D'],['fb-Ft','Ft'],['fb-lam','lam'],['fb-see','see'],['fb-d','d'],['fb-NA','NA'],['fb-F','F'],['fb-frd','frd'],['fb-L','L'],['fb-fc','fc'],['fb-eeT','eeT']];
for(const[id,k]of IN){$(id).value=P[k];$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>=0)||(k!=='frd'&&k!=='rs'&&v===0))return;if(k==='eeT'||k==='iee'){if(v>=100||v<=0)return}if(k==='NA'&&v>=1)return;P[k]=v;if(['F','NA','see','d','D'].includes(k)){regen()}if(k==='frd'){$('fb-frd2').value=Math.min(6,P.frd);$('fb-frd2v').textContent=`${P.frd}°`}upd();save()})}
$('fb-ctl').addEventListener('submit',e=>e.preventDefault());
// ---------- dimensioning ----------
let C=null,C0=null;
function upd(){const tin=th(P.F),tna=Math.asin(Math.min(0.999,P.NA))*DEG;C=eeCurve(tin,P.frd,0);C0=eeCurve(tin,0,0);
 const e=P.eeT/100,tout=atEE(C,e),Fout=Ff(tout),eeIn=eeAt(C,tin),sky=P.d*1e-6/(P.D*P.F)/AS,x=PI*P.d/(2*P.lam*P.F),eA=1-J0(x)**2-J1(x)**2,eG=1-Math.pow(2,-((sky/P.see)**2)),G=a=>PI*(P.d/2000)**2*PI*Math.sin(a/DEG)**2;
 const k=[['Aperture on the sky',`${p3(sky)}″`,`core ${P.d} µm at F/${P.F} on D = ${P.D} m`],['Input cone',`${p3(tin)}°`,`NA ${Math.sin(tin/DEG).toFixed(3)} · fibre NA ${P.NA} (${p3(tna)}°)`],[`Output F/# at EE${P.eeT}`,`F/${p3(Fout)}`,`θ = ${p3(tout)}° with ${P.frd}° FWHM FRD`],['EE inside F/#ᵢₙ at output',pc(eeIn),`light a collimator at F/${P.F} keeps`],
  ['Beam at the screen',`⌀ ${p3(2*P.L*Math.tan(tout/DEG))} mm`,`EE${P.eeT} at ${P.L} mm · ⌀ ${p3(2*P.L*Math.tan(tin/DEG))} mm without FRD`],['Collimated pupil',`⌀ ${p3(P.fc/Fout)} mm`,`f = ${P.fc} mm at F/${p3(Fout)} · ⌀ ${p3(P.fc/P.F)} mm at F/${P.F}`],['Coupling, diffraction',pc(eA),`Airy at λ = ${P.lam} µm into the core`],['Coupling, seeing',pc(eG),`Gaussian ${P.see}″ FWHM into ${p3(sky)}″`],
  ['Étendue growth',`× ${p3(G(tout)/G(tin))}`,`${G(tin).toExponential(2)} → ${G(tout).toExponential(2)} mm²·sr`],['Fore-optics magnification',`× ${p3(P.F/P.Ft)}`,`F/${P.Ft} → F/${P.F} · core spans ${p3(P.d*P.Ft/P.F)} µm on the telescope focal plane`]];
 $('fb-kf').innerHTML=k.map((x,i)=>`<div class="${i===3?'hot':''}"><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('');
 $('fb-warn').textContent=Math.sin(tin/DEG)>P.NA?`The injection cone (NA ${Math.sin(tin/DEG).toFixed(3)}) overfills the fibre NA ${P.NA}: light outside the acceptance is lost.`:Math.sin(tout/DEG)>P.NA?`FRD pushes part of the light beyond the fibre NA: it leaks out of the core.`:'';
 drawSch(tin,tout);drawEq();ffAll()}
function drawSch(tin,tout){const s=$('fb-sch'),W=s.clientWidth,H=s.clientHeight;if(!W||!C)return;const cy=H/2,fx0=W*0.3,fx1=W*0.5,Lin=W*0.26,Lout=W*0.36,X2=fx1+Lout,tmax=Math.min(atEE(C,0.9995),C.T[C.T.length-1]),sc=Math.min(1,(H/2-20)/(Lout*Math.tan(tmax/DEG))),Yt=(L,t)=>cy-L*Math.tan(t/DEG)*sc;
 let h=`<defs><linearGradient id="fbin" x1="0" x2="1"><stop offset="0" stop-color="#f98c0a" stop-opacity=".25"/><stop offset="1" stop-color="#fcffa4" stop-opacity=".9"/></linearGradient></defs>`;
 h+=`<path d="M${fx0-Lin},${cy-Lin*Math.tan(tin/DEG)*sc} L${fx0},${cy} L${fx0-Lin},${cy+Lin*Math.tan(tin/DEG)*sc} Z" fill="url(#fbin)" stroke="#fff" stroke-width="1.2"/>`;
 h+=`<rect x="${fx0}" y="${cy-4}" width="${fx1-fx0}" height="8" rx="3" fill="#4ea8ff"/>`;
 let dm=1e-12;for(let i=0;i<C.D.length;i++)if(C.T[i]<=tmax&&C.T[i]>0.15*tin&&C.D[i]>dm)dm=C.D[i];
 const K=140;for(let k=0;k<K;k++){const t0=tmax*k/K,t1=tmax*(k+1)/K,tm=(t0+t1)/2,d=Math.min(1,C.D[Math.min(C.D.length-1,Math.round(tm/(C.T[1]-C.T[0])))]/dm),cl=inf(0.12+0.88*Math.pow(d,0.6)),op=Math.min(1,0.15+d);
  for(const sg of[-1,1])h+=`<path d="M${fx1},${cy} L${X2},${cy+sg*(cy-Yt(Lout,t0))} L${X2},${cy+sg*(cy-Yt(Lout,t1))} Z" fill="rgb(${cl[0]|0},${cl[1]|0},${cl[2]|0})" fill-opacity="${op.toFixed(2)}" stroke="none"/>`}
 for(const sg of[-1,1])h+=`<line x1="${fx1}" y1="${cy}" x2="${X2}" y2="${cy+sg*(cy-Yt(Lout,tin))}" stroke="#fff" stroke-width="1.3" stroke-dasharray="5 4"/><line x1="${fx1}" y1="${cy}" x2="${X2}" y2="${cy+sg*(cy-Yt(Lout,tout))}" stroke="var(--acc)" stroke-width="1.8"/>`;
 h+=`<line x1="${X2}" x2="${X2}" y1="${Yt(Lout,tmax)-6}" y2="${2*cy-Yt(Lout,tmax)+6}" stroke="var(--blue)" stroke-width="2"/>`;
 const PW=W-X2-30;let pd=`M${X2+6},${Yt(Lout,0)}`;for(let k=0;k<=160;k++){const t=tmax*k/160,d=Math.min(1,C.D[Math.min(C.D.length-1,Math.round(t/(C.T[1]-C.T[0])))]/dm);pd+=` L${X2+6+PW*d},${Yt(Lout,t)}`}pd+=` L${X2+6},${Yt(Lout,tmax)}`;
 let pd2=pd.replace(/(-?\d+\.?\d*),(-?\d+\.?\d*)/g,(m0,a,b)=>`${a},${2*cy-b}`);h+=`<path d="${pd} Z" fill="rgba(255,210,31,.25)" stroke="var(--acc)" stroke-width="1.4"/><path d="${pd2} Z" fill="rgba(255,210,31,.25)" stroke="var(--acc)" stroke-width="1.4"/>`;
 h+=`<text class="lb" x="${fx0-Lin}" y="${Math.max(14,Yt(Lin,tin)-8)}">F/${P.F} · ${p3(tin)}° · NA ${Math.sin(tin/DEG).toFixed(3)} (uniform)</text><text class="lb" x="${(fx0+fx1)/2}" y="${cy+24}" text-anchor="middle">fibre ⌀ ${P.d} µm</text>`;
 h+=`<text class="lb" x="${X2-4}" y="${Math.max(14,Yt(Lout,tmax)-28)}" text-anchor="end">dashed: F/${P.F} · ${p3(tin)}° · NA ${Math.sin(tin/DEG).toFixed(3)}</text><text class="lb" x="${X2-4}" y="${Math.max(30,Yt(Lout,tmax)-10)}" text-anchor="end" style="fill:var(--acc)">EE${P.eeT}: F/${p3(Ff(tout))} · ${p3(tout)}° · NA ${Math.sin(tout/DEG).toFixed(3)}</text><text class="lb" x="${W-6}" y="${H-8}" text-anchor="end">intensity I(θ) at the screen</text>`;
 s.innerHTML=h}
// ---------- equivalences ----------
// ---------- converter (FWHM <-> L <-> EE <-> ring FRD <-> box) ----------
const Lx=(tin,fw,e)=>1-eeAt(eeCurve(tin,fw,e),tin);
// robust inverse: bracket, then Illinois regula falsi (L grows monotonically with FWHM)
function solveL(tin,L,e){if(L<=0)return 0;const g=x=>Lx(tin,x,e)-L;let lo=0,glo=-L,hi=Math.max(0.05,3*L*tin),ghi=g(hi);
 for(let k=0;k<20&&ghi<0;k++){lo=hi;glo=ghi;hi*=2;ghi=g(hi)}if(ghi<0)return NaN;let side=0,x=hi;
 for(let k=0;k<60;k++){x=(lo*ghi-hi*glo)/(ghi-glo);const gx=g(x);if(Math.abs(gx)<2e-6||hi-lo<1e-6)break;if(gx*ghi>0){hi=x;ghi=gx;if(side===-1)glo/=2;side=-1}else{lo=x;glo=gx;if(side===1)ghi/=2;side=1}}return x}
const ringF=(tin,fw)=>fw/DEG*Math.sqrt(2/Math.LN2)/Math.sin(2*tin/DEG);
const QF=[['fb-qw','w'],['fb-qL','L'],['fb-qEE','EE'],['fb-qR','R'],['fb-qd','d']];
function qFill(skip){const tin=th(P.qF),e=Math.min(0.95,P.qe),fw=P.qw,c=eeCurve(tin,fw,e),L=1-eeAt(c,tin),v={w:fw,L:100*L,EE:100*(1-L),R:100*ringF(tin,fw),d:1.355*fw};
 for(const[id,k]of QF){if(id!==skip)$(id).value=+v[k].toPrecision(4);$(id).classList.toggle('on',id===skip)}
 const x=fw/tin,La=(0.339*x-0.0902*x*x)/(1-e*e);
 $('fb-qkf').innerHTML=[['Injection half-angle',`${p3(tin)}°`,`F/${P.qF} · NA ${Math.sin(tin/DEG).toFixed(3)}`],['FWHM / θᵢₙ',x.toFixed(3),`rule of thumb 3Lθᵢₙ = ${p3(3*L*tin)}°`],['Output F/# at EE95',`F/${p3(Ff(atEE(c,0.95)))}`,`${p3(atEE(c,0.95))}°`],['Output F/# at EE98',`F/${p3(Ff(atEE(c,0.98)))}`,`${p3(atEE(c,0.98))}°`],['L, exact',pc(L),`2nd-order formula (radial) ${pc(La)}`],['Equivalent box kernel',`δ = ${p3(1.355*fw)}°`,'same ⟨|Δθ|⟩ as the Gaussian']]
  .map((k,i)=>`<div class="${i===4?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 const rows=[0.01,0.02,0.03,0.05,0.07,0.1];$('fb-eqt').tBodies[0].innerHTML=rows.map(Lr=>{const w=solveL(tin,Lr,e),cc=eeCurve(tin,w,e);return `<tr class="${Math.abs(Lr-L)<0.006?'hl':''}"><td class="num">${(100*Lr).toFixed(0)} %</td><td class="num">${(100-100*Lr).toFixed(0)} %</td><td class="num">${(w/tin).toFixed(3)}</td><td class="num">${w.toFixed(2)}</td><td class="num">${(1.355*w).toFixed(2)}</td><td class="num">${(100*ringF(tin,w)).toFixed(1)} %</td><td class="num">F/${p3(Ff(atEE(cc,0.95)))}</td><td class="num">F/${p3(Ff(atEE(cc,0.98)))}</td></tr>`}).join('');
 QC={c,tin,e,L,fw};pmDraw();drawEq();
 const x2=fw/tin,tna=Math.asin(Math.min(0.999,P.NA))*DEG,t99=atEE(c,0.99),w=[];
 if(L>0.3)w.push(`L = ${pc(L)} is far beyond any usable fibre (typical specs are a few %). Check which "FRD %" is meant: an energy fraction or a ring-test width ratio, which is about 2.5 times larger.`);
 if(x2>0.5)w.push(`FWHM/θᵢₙ = ${x2.toFixed(2)} is outside the small-blur regime (≤ 0.5): the 2nd-order formula and the rule of thumb no longer hold; the exact model is still used.`);
 if(t99>tna)w.push(`At this FWHM 1 % of the light leaves beyond the fibre NA (${p3(tna)}°): in a real fibre it would be lost in the cladding, which this converter does not model.`);
 if(t99>45)w.push('Angles this large break the flat-angle approximation used here.');
 if(fw>90)w.unshift(`Not physical: this needs a ${p3(fw)}° FWHM kernel. The value entered is too low to describe a real fibre.`);
 qWarn(w.join(' '));
 lwPlot();save()}
function qWarn(t){$('fb-qwarn').textContent=t||''}
let QC=null;
function pmDraw(){if(!QC)return;const{c,tin,e,L,fw}=QC;
 {const s=$('fb-pm'),W=s.clientWidth,H=s.clientHeight;if(W){const cy=H*0.46,dm=(()=>{let m=1e-12;for(let i=0;i<c.D.length;i++)if(c.T[i]>0.15*tin&&c.T[i]<=atEE(c,0.999)&&c.D[i]>m)m=c.D[i];return m})();
  const sx=W/1000,sc=v=>v*sx,ang=Math.min(1,(H*0.36)/(sc(230)*Math.tan(Math.max(tin,atEE(c,0.999))/DEG)));
  const src=sc(30),ir1=sc(130),fib0=sc(250),fib1=sc(470),ir2=fib1+sc(200),pm=ir2+sc(60),yi=t=>Math.tan(t/DEG)*ang;
  let h=`<defs><linearGradient id="pmin" x1="0" x2="1"><stop offset="0" stop-color="#fcffa4" stop-opacity=".85"/><stop offset="1" stop-color="#f98c0a" stop-opacity=".55"/></linearGradient></defs>`;
  h+=`<rect x="${src}" y="${cy-sc(46)}" width="${sc(50)}" height="${sc(92)}" rx="6" fill="#ffd21f"/><text class="lb" x="${src}" y="${cy+sc(70)}">source + diffuser</text>`;
  const rin=yi(tin)*(fib0-ir1);h+=`<path d="M${ir1},${cy-rin} L${fib0},${cy} L${ir1},${cy+rin} Z" fill="url(#pmin)"/><path d="M${src+sc(50)},${cy-rin*1.25} L${ir1},${cy-rin} M${src+sc(50)},${cy+rin*1.25} L${ir1},${cy+rin}" stroke="rgba(255,255,255,.3)"/>`;
  h+=`<rect x="${ir1-3}" y="${cy-rin-sc(70)}" width="6" height="${sc(70)}" fill="#c8c8c2"/><rect x="${ir1-3}" y="${cy+rin}" width="6" height="${sc(70)}" fill="#c8c8c2"/><text class="lb" x="${ir1}" y="${cy-rin-sc(78)}" text-anchor="middle">input iris F/${P.qF}</text>`;
  h+=`<path d="M${fib0},${cy} C${fib0+sc(70)},${cy-sc(120)} ${fib1-sc(70)},${cy+sc(120)} ${fib1},${cy}" fill="none" stroke="#4ea8ff" stroke-width="${Math.max(3,sc(7))}"/><text class="lb" x="${(fib0+fib1)/2}" y="${cy+sc(110)}" text-anchor="middle">fibre (FRD ${p3(fw)}° FWHM)</text>`;
  const K=90,tm=atEE(c,0.999),Lo=ir2-fib1;for(let k=0;k<K;k++){const t0=tm*k/K,t1=tm*(k+1)/K,d=Math.min(1,c.D[Math.min(c.D.length-1,Math.round((t0+t1)/2/(c.T[1]-c.T[0])))]/dm),out=(t0+t1)/2>tin,col=out?'255,70,70':'255,210,31';
   for(const sg of[-1,1])h+=`<path d="M${fib1},${cy} L${ir2},${cy+sg*yi(t0)*Lo} L${ir2},${cy+sg*yi(t1)*Lo} Z" fill="rgba(${col},${(0.12+0.75*d).toFixed(2)})"/>`}
  const r2=yi(tin)*Lo;h+=`<rect x="${ir2-3}" y="${cy-r2-sc(70)}" width="6" height="${sc(70)}" fill="#c8c8c2"/><rect x="${ir2-3}" y="${cy+r2}" width="6" height="${sc(70)}" fill="#c8c8c2"/><text class="lb" x="${ir2}" y="${cy-r2-sc(78)}" text-anchor="middle">output gate F/${P.qF}</text>`;
  h+=`<path d="M${ir2},${cy-r2} L${pm},${cy-r2*0.6} M${ir2},${cy+r2} L${pm},${cy+r2*0.6}" stroke="rgba(255,210,31,.6)"/>`;
  const bw=W-pm-sc(20),bh=sc(150);h+=`<rect x="${pm}" y="${cy-bh/2}" width="${bw}" height="${bh}" rx="8" fill="#111" stroke="#ffd21f" stroke-width="2"/><text x="${pm+bw/2}" y="${cy-bh/2+sc(30)}" text-anchor="middle" class="lb">power meter</text><text x="${pm+bw/2}" y="${cy+sc(18)}" text-anchor="middle" style="fill:#ffd21f;font-size:${Math.max(18,sc(46))}px">${(100*(1-L)).toFixed(1)} %</text><text x="${pm+bw/2}" y="${cy+bh/2-sc(16)}" text-anchor="middle" class="lb">of the open-gate reading</text>`;
  h+=`<text class="lb" x="${ir2}" y="${H-10}" text-anchor="middle"><tspan style="fill:#ff6b6b">red: blocked by the gate, ${pc(L)}</tspan> · <tspan style="fill:var(--acc)">yellow: transmitted</tspan></text>`;s.innerHTML=h}}
 {const cv=$('fb-pmc');if(cv.clientWidth){const{w,h,dpr}=fit(cv),x=cv.getContext('2d'),N=200,o=document.createElement('canvas');o.width=o.height=N;const ox=o.getContext('2d'),im=ox.createImageData(N,N),tm=Math.max(atEE(c,0.999),tin)*1.15,hs=c.T[1]-c.T[0];let dm=1e-12;for(let i=0;i<c.D.length;i++)if(c.T[i]>0.15*tin&&c.D[i]>dm)dm=c.D[i];
  for(let j=0;j<N;j++)for(let i=0;i<N;i++){const t=Math.hypot(i+0.5-N/2,j+0.5-N/2)/(N/2)*tm,d=Math.min(1,(c.D[Math.min(c.D.length-1,Math.round(t/hs))]||0)/dm),q=4*(j*N+i);let cl=inf(Math.pow(d,0.7));if(t>tin)cl=[cl[0]*0.55+0.45*255*d,cl[1]*0.45,cl[2]*0.45];im.data[q]=cl[0];im.data[q+1]=cl[1];im.data[q+2]=cl[2];im.data[q+3]=255}
  ox.putImageData(im,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,0,0,w,h);const r=tin/tm*w/2;x.strokeStyle='#fff';x.lineWidth=2*dpr;x.setLineDash([6*dpr,4*dpr]);x.beginPath();x.arc(w/2,h/2,r,0,7);x.stroke();x.setLineDash([]);
  x.font=`${12*dpr}px ${FONT}`;x.fillStyle='#fff';x.fillText(`gate F/${P.qF} · ${p3(tin)}°`,8*dpr,16*dpr);x.fillStyle='#ffd21f';x.fillText(`inside ${pc(1-L)}`,8*dpr,h-26*dpr);x.fillStyle='#ff6b6b';x.fillText(`outside ${pc(L)}`,8*dpr,h-10*dpr)}}
 {const s=$('fb-pmx'),W=s.clientWidth,H=s.clientHeight;if(W){const a=e*tin,tm=Math.max(atEE(c,0.999),tin)*1.12,hs=c.T[1]-c.T[0],m={l:44,r:14,t:34,b:36},X=t=>m.l+(t+tm)/(2*tm)*(W-m.l-m.r);
  const din=1/(PI*(tin*tin-a*a)),gO=t=>{const u=Math.abs(t),k=Math.min(c.D.length-1,Math.round(u/hs));return (c.D[k]||0)/din},gI=t=>{const u=Math.abs(t);return u>=a&&u<=tin?1:0};
  let dm=0;for(let k=0;k<c.D.length;k++)if(c.T[k]>(P.kern==='2d'?0:0.15*tin)&&c.D[k]>dm)dm=c.D[k];const top=Math.max(1,dm/din)*1.1,Y=v=>m.t+(1-Math.min(v,top)/top)*(H-m.t-m.b);
  let h='';const tk=top>3?1:top>1.6?0.5:0.25;for(let v=0;v<=top+1e-9;v+=tk)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${+v.toFixed(2)}</text>`;
  const st=tm>20?5:tm>8?2:1;for(let t=-Math.floor(tm/st)*st;t<=tm;t+=st)h+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}°</text>`;
  const n=600,pts=[];for(let k=0;k<=n;k++){const t=-tm+2*tm*k/n;pts.push([t,gO(t)])}
  const fillOut=sg=>{let d=`M${X(sg*tin)},${Y(0)} L${X(sg*tin)},${Y(gO(tin))}`;for(const[t,v]of(sg>0?pts:[...pts].reverse()))if(sg*t>tin)d+=` L${X(t)},${Y(v)}`;d+=` L${X(sg*tm)},${Y(0)} Z`;return d};
  h+=`<path d="${fillOut(1)}" fill="rgba(255,70,70,.45)"/><path d="${fillOut(-1)}" fill="rgba(255,70,70,.45)"/>`;
  let ip='';for(const[t,v]of(a>0?[[-tm,0],[-tin,0],[-tin,1],[-a,1],[-a,0],[a,0],[a,1],[tin,1],[tin,0],[tm,0]]:[[-tm,0],[-tin,0],[-tin,1],[tin,1],[tin,0],[tm,0]]))ip+=(ip?'L':'M')+X(t).toFixed(1)+','+Y(v).toFixed(1);
  h+=`<path d="${ip}" fill="rgba(190,190,190,.10)" stroke="var(--mut)" stroke-width="1.8"/>`;
  h+=`<path d="${pts.map(([t,v],k)=>(k?'L':'M')+X(t).toFixed(1)+','+Y(v).toFixed(1)).join('')}" fill="none" stroke="var(--acc)" stroke-width="2.4"/>`;
  for(const sg of[-1,1])h+=`<line x1="${X(sg*tin)}" x2="${X(sg*tin)}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-dasharray="5 4"/>`;
  h+=`<text class="lb" x="${W-m.r}" y="18" text-anchor="end" style="fill:#ff6b6b">blocked ${pc(L)}</text><text class="lb" x="${m.l+4}" y="18" style="fill:#ff6b6b">loss cone</text><text class="lb" x="${X(0)}" y="18" text-anchor="middle">energy per solid angle (input level = 1)</text><text class="lb" x="${X(0)}" y="${H-m.b-8}" text-anchor="middle"><tspan style="fill:var(--mut)">grey: input</tspan> · <tspan style="fill:var(--acc)">yellow: output</tspan> · gate ±${p3(tin)}°</text>`;
  s.innerHTML=h}}}
for(const[id,k]of QF)$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>=0))return;const tin=th(P.qF),ee=Math.min(0.95,P.qe);let fw;
 if(k==='w')fw=v;else if(k==='d')fw=v/1.355;else if(k==='R')fw=v/100*Math.sin(2*tin/DEG)/Math.sqrt(2/Math.LN2)*DEG;else{const L=k==='L'?v/100:1-v/100;if(!(L>=0&&L<0.995)){qWarn(`${k==='L'?'L':'EE'} must stay between 0 and 99.5 %.`);return}fw=L===0?0:solveL(tin,L,ee)}
 if(!isFinite(fw)){qWarn('No Gaussian FWHM gives this value.');return}P.qw=fw;qFill(id)});
for(const[id,k]of[['fb-qF','qF'],['fb-qe','qe']]){$(id).value=P[k];$(id).addEventListener('input',e=>{const v=num(e.target.value);if(k==='qF'&&!(v>=0.6))return;if(k==='qe'&&!(v>=0&&v<0.95))return;P[k]=v;lwCache=null;qFill()})}
let lwCache=null;
function lwPlot(){const s=$('fb-lw'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const e=Math.min(0.95,P.qe),Fs=[3,3.25,3.5,3.75,4],xs=[];for(let k=0;k<=24;k++)xs.push(3.2*k/24);
 if(!lwCache||lwCache.e!==e||lwCache.conv!==P.conv||lwCache.k!==P.kern){lwCache={e,k:P.kern,conv:P.conv,c:Fs.map(F=>xs.map(x=>Lx(th(F),x,e)))}}
 const cur=xs.map(x=>Lx(th(P.qF),x,e)),m={l:46,r:70,t:104,b:40},X=x=>m.l+x/3.2*(W-m.l-m.r),Y=v=>m.t+(1-v/0.1)*(H-m.t-m.b);
 let h='';for(let v=0;v<=10;v+=2)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v/100)}" y2="${Y(v/100)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v/100)+4}" text-anchor="end">${v}%</text>`;
 for(let x=0;x<=3;x+=0.5)h+=`<text x="${X(x)}" y="${H-m.b+18}" text-anchor="middle">${x}°</text>`;
 h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">FRD FWHM</text><defs><clipPath id="lwc"><rect x="${m.l}" y="${m.t}" width="${W-m.l-m.r}" height="${H-m.t-m.b}"/></clipPath></defs>`;
 const pth=a=>a.map((v,k)=>(k?'L':'M')+X(xs[k]).toFixed(1)+','+Y(v).toFixed(1)).join('');
 Fs.forEach((F,k)=>{const cl=inf(0.38+0.57*(Fs.length-1-k)/(Fs.length-1)),col=`rgb(${cl[0]|0},${cl[1]|0},${cl[2]|0})`,a=lwCache.c[k];
  let xc=xs[xs.length-1];for(let q=1;q<a.length;q++)if(a[q]>=0.1){xc=xs[q-1]+(0.1-a[q-1])/(a[q]-a[q-1])*(xs[q]-xs[q-1]);break}const lx=X(xc),ly=a[a.length-1]>=0.1?m.t:Y(a[a.length-1]);
  h+=`<path d="${pth(a)}" fill="none" stroke="${col}" stroke-width="2.2" clip-path="url(#lwc)"/><line x1="${lx}" x2="${lx}" y1="${ly-6}" y2="${ly}" stroke="${col}" stroke-width="3"/><text transform="translate(${lx+3},${ly-9}) rotate(-45)" style="fill:${col}">F/${F} · NA ${Math.sin(th(F)/DEG).toFixed(3)}</text>`});
 h+=`<path d="${pth(cur)}" fill="none" stroke="var(--acc)" stroke-width="3" stroke-dasharray="7 4" clip-path="url(#lwc)"/>${P.qw<=3.2&&Lx(th(P.qF),P.qw,e)<=0.1?`<circle cx="${X(P.qw)}" cy="${Y(Lx(th(P.qF),P.qw,e))}" r="5" fill="var(--acc)"/>`:''}<text x="${m.l+8}" y="${m.t+14}" style="fill:var(--acc)">dashed: F/${P.qF}${e?` · ε = ${e}`:''} · dot: current value</text>`;
 s.innerHTML=h}
function drawEq(){const s=$('fb-eqc'),W=s.clientWidth,H=s.clientHeight;if(!W||!QC)return;const tin=QC.tin,C=QC.c,C0=eeCurve(tin,0,QC.e);const tm=Math.max(tin*1.8,atEE(C,0.995)*1.08),m={l:44,r:14,t:30,b:38},X=t=>m.l+t/tm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 let h='';for(const v of[0,0.25,0.5,0.75,0.9,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${Math.round(v*100)}%</text>`;
 const st=tm>20?5:tm>10?2:1;for(let t=0;t<=tm;t+=st)h+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}°</text>`;
 for(const F of[2,2.5,3,4,5,6,8]){const t=th(F);if(t<tm*0.98&&t>tm*0.06)h+=`<line x1="${X(t)}" x2="${X(t)}" y1="${m.t-4}" y2="${m.t}" stroke="var(--mut)"/><text x="${X(t)}" y="${m.t-8}" text-anchor="middle">F/${F}</text>`}
 h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">output half-angle θ</text>`;
 const pth=c=>{let d='';for(let i=0;i<c.T.length;i+=2){if(c.T[i]>tm)break;d+=(d?'L':'M')+X(c.T[i]).toFixed(1)+','+Y(c.E[i]).toFixed(1)}return d};
 h+=`<path d="${pth(C0)}" fill="none" stroke="var(--ink)" stroke-width="1.6" stroke-dasharray="6 4"/><path d="${pth(C)}" fill="none" stroke="var(--acc)" stroke-width="2.6"/>`;
 h+=`<line x1="${X(tin)}" x2="${X(tin)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--blue)" stroke-width="1.5"/><text class="lb" x="${X(tin)+5}" y="${Y(0.08)}">F/#ᵢₙ</text><text class="lb" x="${W-m.r-4}" y="${Y(0.18)}" text-anchor="end"><tspan style="fill:var(--acc)">yellow: ${p3(QC.fw)}° FWHM, F/${P.qF}</tspan> · dashed: no FRD</text>`;s.innerHTML=h}
// ---------- far-field drawing engine ----------
const G=128;let NItot=null,NI=new Float32Array(G*G),NPp=new Float32Array(G*G),NO=null,FO=null,FIN=null,ffInfo={};
const nfR=()=>G/2/1.2,ffScale=()=>{const tna=Math.asin(Math.min(0.999,P.NA))*DEG;return 1.3*Math.max(tna,th(P.F)+0.5)/(G/2)};
function preset(name,R,isP){const a=new Float32Array(G*G),c=G/2,set=f=>{for(let j=0;j<G;j++)for(let i=0;i<G;i++){const x=i+0.5-c,y=c-(j+0.5);a[j*G+i]=f(x,y)}};
 const hexIn=(x,y,r)=>{const ax=Math.abs(x),ay=Math.abs(y);return ax<=r*Math.sqrt(3)/2&&ay<=r-ax/Math.sqrt(3)};
 if(name==='hex')set((x,y)=>hexIn(x,y,R*1.05)?1:0);
 else if(name==='circ')set((x,y)=>Math.hypot(x,y)<=R?1:0);
 else if(name==='elt')set((x,y)=>{const r=Math.hypot(x,y);if(r>R||r<0.28*R)return 0;for(let k=0;k<6;k++){const p=k*PI/3,d=Math.abs(-Math.sin(p)*x+Math.cos(p)*y),al=Math.cos(p)*x+Math.sin(p)*y;if(d<0.7&&al>0)return 0}return 1});
 else if(name==='ring')set((x,y)=>{const r=Math.hypot(x,y);return r<=R&&r>=0.6*R?1:0});
 else if(name==='sq')set((x,y)=>Math.abs(x)<=0.8*R&&Math.abs(y)<=0.8*R?1:0);
 else if(name==='spot'){const s=2*R*P.see/Math.max(1e-6,(P.d*1e-6/(P.D*P.F)/AS))/2.3548;set((x,y)=>Math.exp(-(x*x+y*y)/(2*s*s)))}
 else if(name==='offspot'){const s=2*R*P.see/Math.max(1e-6,(P.d*1e-6/(P.D*P.F)/AS))/2.3548;set((x,y)=>Math.exp(-((x-0.45*R)**2+(y-0.2*R)**2)/(2*s*s)))}
 return a}
function regen(){if(P.ni!=='custom'){NI=preset(P.ni,nfR(),false);if(P.ni==='spot'||P.ni==='offspot'){const s=2*nfR()*P.see/Math.max(1e-6,(P.d*1e-6/(P.D*P.F)/AS))/2.3548;NItot=TAU*s*s}else NItot=null}if(P.np!=='custom')NPp=preset(P.np,th(P.F)/ffScale(),true)}
function azAvg(src,cx,cy,mask){const nb=Math.ceil(G*0.75),sum=new Float64Array(nb),cnt=new Float64Array(nb);for(let j=0;j<G;j++)for(let i=0;i<G;i++){const r=Math.hypot(i+0.5-cx,j+0.5-cy),b=Math.min(nb-1,Math.floor(r));if(mask&&!mask(r))continue;sum[b]+=src[j*G+i];cnt[b]++}
 const prof=new Float64Array(nb);let lastv=0;for(let b=0;b<nb;b++){if(cnt[b]){prof[b]=sum[b]/cnt[b];lastv=prof[b]}else prof[b]=lastv}
 const out=new Float32Array(G*G);for(let j=0;j<G;j++)for(let i=0;i<G;i++){const r=Math.hypot(i+0.5-cx,j+0.5-cy);if(mask&&!mask(r))continue;const x=r-0.5,b0=Math.max(0,Math.min(nb-1,Math.floor(x))),b1=Math.min(nb-1,b0+1),u=Math.max(0,Math.min(1,x-b0));out[j*G+i]=prof[b0]*(1-u)+prof[b1]*u}return{out,prof}}
function blur(src,s){if(s<0.3)return src.slice();const R=Math.ceil(3*s),k=[];let ks=0;for(let i=-R;i<=R;i++){const v=Math.exp(-i*i/(2*s*s));k.push(v);ks+=v}for(let i=0;i<k.length;i++)k[i]/=ks;
 const t=new Float32Array(G*G),o=new Float32Array(G*G);for(let j=0;j<G;j++)for(let i=0;i<G;i++){let a=0;for(let q=-R;q<=R;q++){const ii=i+q;if(ii>=0&&ii<G)a+=src[j*G+ii]*k[q+R]}t[j*G+i]=a}
 for(let j=0;j<G;j++)for(let i=0;i<G;i++){let a=0;for(let q=-R;q<=R;q++){const jj=j+q;if(jj>=0&&jj<G)a+=t[jj*G+i]*k[q+R]}o[j*G+i]=a}return o}
function ffAll(){const c=G/2,Rn=nfR(),sc=ffScale(),tna=Math.asin(Math.min(0.999,P.NA))*DEG,rna=tna/sc;
 // near field
 let tot=0,inC=0;for(let j=0;j<G;j++)for(let i=0;i<G;i++){const v=NI[j*G+i];tot+=v;if(Math.hypot(i+0.5-c,j+0.5-c)<=Rn)inC+=v}if(NItot&&P.ni!=='custom')tot=Math.max(tot,NItot);
 const az=azAvg(NI,c,c,r=>r<=Rn).out,np=PI*Rn*Rn;NO=new Float32Array(G*G);for(let q=0;q<G*G;q++){const j=Math.floor(q/G),i=q%G,inside=Math.hypot(i+0.5-c,j+0.5-c)<=Rn;NO[q]=inside?(1-P.rs)*az[q]+P.rs*inC/np:0}
 // far field: shift by tilt, NA loss, blur, NA loss, azimuthal average
 const sh=P.tilt/sc,A=new Float32Array(G*G);for(let j=0;j<G;j++)for(let i=0;i<G;i++){const x=i-sh,x0=Math.floor(x),u=x-x0,a0=(x0>=0&&x0<G)?NPp[j*G+x0]:0,a1=(x0+1>=0&&x0+1<G)?NPp[j*G+x0+1]:0;A[j*G+i]=(1-u)*a0+u*a1}
 let t0=0,t1=0;for(let j=0;j<G;j++)for(let i=0;i<G;i++){const q=j*G+i,v=A[q];t0+=v;if(Math.hypot(i+0.5-c,j+0.5-c)>rna)A[q]=0;else t1+=v}FIN=A;
 let B;if(P.kern==='2d')B=blur(azAvg(A,c,c,null).out,(P.frd/2.3548)/sc);else{const pr=azAvg(A,c,c,null).prof,nb=pr.length,sp=(P.frd/2.3548)/sc,ring=Array.from(pr,(v,b)=>v*TAU*(b+0.5)),ro=new Float64Array(nb);
  if(sp<0.05)for(let b=0;b<nb;b++)ro[b]=ring[b];else for(let b=0;b<nb;b++){let acc=0;const r=b+0.5;for(let k=0;k<nb;k++){const r0=k+0.5;acc+=ring[k]*(Math.exp(-((r-r0)**2)/(2*sp*sp))+Math.exp(-((r+r0)**2)/(2*sp*sp)))}ro[b]=acc/(Math.sqrt(TAU)*sp)}
  const po=Array.from(ro,(v,b)=>v/(TAU*(b+0.5)));B=new Float32Array(G*G);for(let j=0;j<G;j++)for(let i=0;i<G;i++){const x=Math.hypot(i+0.5-c,j+0.5-c)-0.5,b0=Math.max(0,Math.min(nb-1,Math.floor(x))),b1=Math.min(nb-1,b0+1),u=Math.max(0,Math.min(1,x-b0));B[j*G+i]=po[b0]*(1-u)+po[b1]*u}}let t2=0,t3=0;for(let j=0;j<G;j++)for(let i=0;i<G;i++){const q=j*G+i;t2+=B[q];if(Math.hypot(i+0.5-c,j+0.5-c)>rna)B[q]=0;else t3+=B[q]}
 const ao=azAvg(B,c,c,null);FO=ao.out;const ai=azAvg(A,c,c,null);
 ffInfo={inj:tot?inC/tot:0,naIn:t0?1-t1/t0:0,naOut:t2?1-t3/t2:0,pin:ai.prof,pout:ao.prof,sc,rna};drawFF();profile()}
function img(id,arr,mk){const c=$(id);if(!c.clientWidth||!arr)return null;const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=G;const ox=o.getContext('2d'),im=ox.createImageData(G,G);let mx=1e-12;for(const v of arr)if(v>mx)mx=v;
 for(let q=0;q<G*G;q++){const cl=inf(arr[q]/mx);im.data[4*q]=cl[0];im.data[4*q+1]=cl[1];im.data[4*q+2]=cl[2];im.data[4*q+3]=255}ox.putImageData(im,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);return{x,w,h,dpr,s:w/G}}
const tag=(g,r,col,t,ang)=>{if(!g)return;const{x,w,h,dpr,s}=g,a=ang*PI/180,px=w/2+r*s*Math.cos(a)+6*dpr,py=h/2-r*s*Math.sin(a)-4*dpr;x.font=`${12*dpr}px ${FONT}`;const tw=x.measureText(t).width,X0=Math.min(px,w-tw-6*dpr);x.fillStyle='rgba(0,0,0,.65)';x.fillRect(X0-3*dpr,py-12*dpr,tw+6*dpr,16*dpr);x.fillStyle=col;x.fillText(t,X0,py)};
const circ=(g,r,col,dash)=>{if(!g)return;const{x,w,h,dpr,s}=g;x.setLineDash(dash?[6*dpr,5*dpr]:[]);x.strokeStyle=col;x.lineWidth=1.6*dpr;x.beginPath();x.arc(w/2,h/2,r*s,0,7);x.stroke();x.setLineDash([])};
const lab=(g,t)=>{if(!g)return;g.x.fillStyle='#fff';g.x.font=`${13*g.dpr}px ${FONT}`;g.x.fillText(t,10*g.dpr,g.h-12*g.dpr)};
let eeOut=null;
function drawFF(){const Rn=nfR(),i=ffInfo,tin=th(P.F);
 let g=img('fb-ni',NI);circ(g,Rn,'#4ea8ff');lab(g,`in core: ${pc(i.inj)}`);
 g=img('fb-no',NO);circ(g,Rn,'#4ea8ff');lab(g,P.rs>0?`radial scrambling ${Math.round(P.rs*100)} %`:'azimuthal scrambling');
 g=img('fb-np',P.tilt?FIN:NPp);circ(g,tin/i.sc,'#fff',true);circ(g,i.rna,'#b06cff');tag(g,tin/i.sc,'#fff',`F/${P.F} · ${p3(tin)}°`,38);tag(g,i.rna,'#c99bff',`NA ${P.NA} · ${p3(i.rna*i.sc)}°`,62);lab(g,P.tilt?`tilt ${P.tilt}° applied before injection`:'angle space');
 g=img('fb-fo',FO);circ(g,tin/i.sc,'#fff',true);circ(g,i.rna,'#b06cff');tag(g,i.rna,'#c99bff',`NA ${P.NA} · ${p3(i.rna*i.sc)}°`,62);
 const ee=cumEE(i.pout),t=atR(ee,P.eeT/100)*i.sc;eeOut={ee,t};circ(g,t/i.sc,'#ffd21f');tag(g,tin/i.sc,'#fff',`F/${P.F} · ${p3(tin)}°`,-35);tag(g,t/i.sc,'#ffd21f',`EE${P.eeT} F/${p3(Ff(t))} · ${p3(t)}°`,30);
 const eeI=cumEE(i.pin),tI=atR(eeI,P.eeT/100)*i.sc;
 $('fb-fkf').innerHTML=[['Light in the core',pc(i.inj),'near field, from the input image'],['Lost outside NA',pc(i.naIn+(1-i.naIn)*i.naOut),`input ${pc(i.naIn)} · after FRD ${pc(i.naOut)}`],[`Input F/# at EE${P.eeT}`,`F/${p3(Ff(tI))}`,`${p3(tI)}° · tilt ${P.tilt}°`],[`Output F/# at EE${P.eeT}`,`F/${p3(Ff(t))}`,`${p3(t)}° after scrambling and FRD`],['EE inside F/#ᵢₙ',pc(eeR(ee,tin/i.sc)),`output, F/${P.F} cone`]]
  .map((x,k)=>`<div class="${k===3?'hot':''}"><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('')}
const cumEE=prof=>{const n=prof.length,e=new Float64Array(n+1);let s=0;for(let b=0;b<n;b++){const r=b+0.5;s+=prof[b]*TAU*r;e[b+1]=s}for(let b=0;b<=n;b++)e[b]/=s||1;return e};
const atR=(e,v)=>{for(let b=1;b<e.length;b++)if(e[b]>=v){const u=(v-e[b-1])/((e[b]-e[b-1])||1);return b-1+u}return e.length-1};
const eeR=(e,r)=>{const b=Math.min(e.length-1,Math.max(0,r)),b0=Math.floor(b),u=b-b0;return b0+1<e.length?e[b0]*(1-u)+e[b0+1]*u:e[e.length-1]};
function axesP(W,H,m,X,Y,tm,ylab){let h='';for(const v of[0,0.25,0.5,0.75,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${ylab(v)}</text>`;
 const st=tm>20?5:tm>10?2:1;for(let t=0;t<=tm;t+=st)h+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}°</text>`;
 for(const F of[2,2.5,3,4,5,6,8]){const t=th(F);if(t<tm*0.97&&t>tm*0.05)h+=`<line x1="${X(t)}" x2="${X(t)}" y1="${m.t-4}" y2="${m.t}" stroke="var(--mut)"/><text x="${X(t)}" y="${m.t-8}" text-anchor="middle">F/${F}</text>`}
 return h+`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">far-field angle θ</text>`}
function profile(){const i=ffInfo;if(!i.pin)return;const tm=i.sc*G/2,tin=th(P.F),tna=Math.asin(Math.min(0.999,P.NA))*DEG,mk=(X,H,m)=>`<line x1="${X(tin)}" x2="${X(tin)}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-width="1.2" stroke-dasharray="4 3"/><line x1="${X(tna)}" x2="${X(tna)}" y1="${m.t}" y2="${H-m.b}" stroke="#b06cff" stroke-width="1.4"/>`;
 const ring=p=>{const a=Array.from(p,(v,b)=>v*TAU*(b+0.5));let mx=1e-12;for(const v of a)if(v>mx)mx=v;return a.map(v=>v/mx)};
 {const s=$('fb-pr'),W=s.clientWidth,H=s.clientHeight;if(W){const m={l:44,r:14,t:30,b:38},X=t=>m.l+t/tm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b),path=a=>a.map((v,b)=>{const t=(b+0.5)*i.sc;return t>tm?'':(b?'L':'M')+X(t).toFixed(1)+','+Y(v).toFixed(1)}).join('');
  let h=axesP(W,H,m,X,Y,tm,v=>v)+mk(X,H,m);h+=`<path d="${path(ring(i.pin))}" fill="none" stroke="var(--mut)" stroke-width="1.8"/><path d="${path(ring(i.pout))}" fill="none" stroke="var(--acc)" stroke-width="2.6"/>`;
  h+=`<text class="lb" x="${W-m.r-4}" y="${m.t+16}" text-anchor="end"><tspan style="fill:var(--mut)">grey: input</tspan> · <tspan style="fill:var(--acc)">yellow: output</tspan></text><text class="lb" x="${W-m.r-4}" y="${m.t+34}" text-anchor="end">normalised to peak</text>`;s.innerHTML=h}}
 {const s=$('fb-ee'),W=s.clientWidth,H=s.clientHeight;if(W){const m={l:44,r:14,t:30,b:38},X=t=>m.l+t/tm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b),eI=cumEE(i.pin),eO=cumEE(i.pout),path=a=>Array.from(a).map((v,b)=>{const t=b*i.sc;return t>tm?'':(b?'L':'M')+X(t).toFixed(1)+','+Y(v).toFixed(1)}).join('');
  let h=axesP(W,H,m,X,Y,tm,v=>Math.round(v*100)+'%')+mk(X,H,m);h+=`<path d="${path(eI)}" fill="none" stroke="var(--mut)" stroke-width="1.8"/><path d="${path(eO)}" fill="none" stroke="var(--acc)" stroke-width="2.6"/>`;
  const e=P.eeT/100,tO=atR(eO,e)*i.sc;h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(e)}" y2="${Y(e)}" stroke="var(--acc)" stroke-dasharray="3 3"/><circle cx="${X(tO)}" cy="${Y(e)}" r="4.5" fill="var(--acc)"/><text class="lb" x="${X(tO)+8}" y="${Y(e)+20}" style="fill:var(--acc)">EE${P.eeT}: ${p3(tO)}° · F/${p3(Ff(tO))}</text>`;s.innerHTML=h}}}
// ---------- drawing ----------
const SHB=[];
function bind(c,arr,key,R){SHB.push(DK.bindShapes(c,{n:()=>G,arr,st:P,ek:'er',thick:()=>P.br,brush:()=>P.br,pos:e=>{const b=c.getBoundingClientRect();return[(e.clientX-b.left)/b.width*G-(key==='np'?P.tilt/ffScale():0),(e.clientY-b.top)/b.height*G]},done:()=>{if(key==='ni')NItot=null;P[key]='custom';q()}}));let last=null,er=false;const pos=e=>{const b=c.getBoundingClientRect();return[(e.clientX-b.left)/b.width*G-(key==='np'?P.tilt/ffScale():0),(e.clientY-b.top)/b.height*G]};
 const paint=(x,y,e)=>{const a=arr(),r=P.br/2;for(let j=Math.floor(y-r-1);j<=y+r+1;j++)for(let i=Math.floor(x-r-1);i<=x+r+1;i++){if(i<0||j<0||i>=G||j>=G)continue;if(Math.hypot(i+0.5-x,j+0.5-y)<=Math.max(0.5,r))a[j*G+i]=e?0:1}};
 c.addEventListener('contextmenu',e=>e.preventDefault());
 c.addEventListener('pointerdown',e=>{if(key==='ni')NItot=null;er=e.button===2||P.er;c.setPointerCapture(e.pointerId);last=pos(e);paint(last[0],last[1],er);P[key]='custom';q()});
 c.addEventListener('pointermove',e=>{if(!last)return;const p=pos(e),d=Math.hypot(p[0]-last[0],p[1]-last[1]),n=Math.max(1,Math.ceil(d/0.5));for(let s=1;s<=n;s++)paint(last[0]+(p[0]-last[0])*s/n,last[1]+(p[1]-last[1])*s/n,er);last=p;q()});
 const up=()=>{last=null};c.addEventListener('pointerup',up);c.addEventListener('pointercancel',up)}
let qq=0;const q=()=>{if(qq)return;qq=requestAnimationFrame(()=>{qq=0;ffAll()})};
bind($('fb-ni'),()=>NI,'ni');bind($('fb-np'),()=>NPp,'np');
$('fb-ni-p').value=P.ni==='custom'?'spot':P.ni;$('fb-np-p').value=P.np==='custom'?'elt':P.np;if(P.ni==='custom')P.ni='spot';if(P.np==='custom')P.np='elt';
$('fb-ni-p').addEventListener('change',e=>{P.ni=e.target.value;regen();ffAll();save()});
$('fb-np-p').addEventListener('change',e=>{P.np=e.target.value;regen();ffAll();save()});
const sl=[['fb-frd2','frd',v=>`${v}°`],['fb-tilt','tilt',v=>`${v}°`],['fb-rs','rs',v=>`${Math.round(v*100)} %`],['fb-br','br',v=>`${v} px`]];
for(const[id,k,f]of sl){$(id).value=P[k];$(id+'v').textContent=f(P[k]);$(id).addEventListener('input',e=>{P[k]=+e.target.value;$(id+'v').textContent=f(P[k]);if(k==='frd'){$('fb-frd').value=P.frd;upd()}else if(k!=='br')q();save()})}
DK.toolbar($('fb-tools'),P,()=>{save();for(const h of SHB)h.cur()},{ek:'er'});
$('fb-kern').value=P.kern;$('fb-kern').addEventListener('change',e=>{P.kern=e.target.value;lwCache=null;upd();qFill();save()});
$('fb-conv').value=P.conv;$('fb-conv').addEventListener('change',e=>{P.conv=e.target.value;lwCache=null;regen();upd();qFill();save()});
regen();upd();qFill();
const ro=new ResizeObserver(()=>{drawSch(th(P.F),atEE(C,P.eeT/100));drawEq();drawFF();profile();lwPlot();pmDraw()});for(const id of['fb-sch','fb-eqc','fb-lw','fb-pm','fb-pmc','fb-pmx','fb-ni','fb-no','fb-np','fb-fo','fb-pr','fb-ee'])ro.observe($(id));
}
