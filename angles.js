{
const $=id=>document.getElementById(id);
const PI=Math.PI,AS=PI/648000;
let A=AS,last='as',T={D:38.5,F:17.75,L:1.65,P:15},Om=(PI/10800)**2,lastS='am2',G={pos:'c',log:false};
try{const s=JSON.parse(localStorage.getItem('optAng1')||'null');if(s){if(isFinite(s.A))A=s.A;if(s.T)T={...T,...s.T};if(T.D===39.3)T.D=38.5;if(isFinite(s.Om))Om=s.Om;if(s.G)G={...G,...s.G}}}catch(e){}
const save=()=>{try{localStorage.setItem('optAng1',JSON.stringify({A,T,Om,G}))}catch(e){}};
const fl=()=>T.F*T.D;
const num=s=>{const v=parseFloat(String(s).replace(',','.').replace(/\s/g,''));return isFinite(v)?v:NaN};
const fmt=v=>{if(!isFinite(v))return '—';if(v===0)return '0';const a=Math.abs(v);if(a>=1e-4&&a<1e9)return String(+v.toPrecision(9));const[m,e]=v.toExponential(6).split('e');return (+m)+'e'+(+e)};
const p4=v=>String(+v.toPrecision(4));
const lin=f=>[a=>a/f(),x=>x*f()];
const foc=sc=>[a=>Math.abs(a)>=PI/2?NaN:fl()*Math.tan(a)/sc(),x=>Math.atan(x*sc()/fl())];
const U=[
 ['dms','Degrees, minutes, seconds','d° m′ s″','dms'],
 ['hms','Hours, minutes, seconds','h m s','hms'],
 ['rad','Radian','rad',lin(()=>1),true],
 ['mrad','Milliradian','mrad',lin(()=>1e-3)],
 ['urad','Microradian','µrad',lin(()=>1e-6)],
 ['nrad','Nanoradian','nrad',lin(()=>1e-9)],
 ['deg','Degree','°',lin(()=>PI/180),true],
 ['am','Arcminute','′',lin(()=>PI/10800)],
 ['as','Arcsecond','″',lin(()=>AS)],
 ['mas','Milliarcsecond','mas',lin(()=>AS*1e-3)],
 ['uas','Microarcsecond','µas',lin(()=>AS*1e-6)],
 ['h','Hour angle','h (15°)',lin(()=>PI/12),true],
 ['ts','Second of time','s (15″)',lin(()=>PI/43200)],
 ['gon','Gradian','gon',lin(()=>PI/200)],
 ['tr','Turn','rev',lin(()=>2*PI)],
 ['ld','Diffraction unit','λ/D at the chosen λ',lin(()=>T.L*1e-6/T.D),true],
 ['fum','Focal plane','µm, x = f·tan α',foc(()=>1e-6)],
 ['fmm','Focal plane','mm',foc(()=>1e-3)],
 ['px','Detector','pixels',foc(()=>T.P*1e-6)]
];
const sexa=(v,u1,u2,u3,dec)=>{const s=v<0?'−':'',a=Math.abs(v);let d=Math.floor(a),m=Math.floor((a-d)*60),x=((a-d)*60-m)*60;x=+x.toFixed(dec);if(x>=60){x=0;m++}if(m>=60){m=0;d++}return `${s}${d}${u1} ${String(m).padStart(2,'0')}${u2} ${x.toFixed(dec).padStart(dec+3,'0')}${u3}`};
const parseSexa=s=>{const neg=/^\s*[-−]/.test(s),n=(s.match(/\d+(?:[.,]\d+)?/g)||[]).map(x=>parseFloat(x.replace(',','.')));if(!n.length)return NaN;const v=(n[0]||0)+(n[1]||0)/60+(n[2]||0)/3600;return neg?-v:v};
$('a-rows').innerHTML=U.map(u=>`<div class="ur${u[4]?' sep':''}" id="a-r-${u[0]}"><label for="a-u-${u[0]}">${u[1]}<small>${u[2]}</small></label><input type="text" inputmode="${u[3]==='dms'||u[3]==='hms'?'text':'decimal'}" id="a-u-${u[0]}" autocomplete="off" spellcheck="false"></div>`).join('');
const toVal=(u,a)=>u[3]==='dms'?sexa(a*180/PI,'°','′','″',3):u[3]==='hms'?sexa(a*12/PI,'h','m','s',4):fmt(u[3][0](a));
function rows(skip){for(const u of U){if(u[0]===skip)continue;$('a-u-'+u[0]).value=toVal(u,A)}for(const u of U)$('a-r-'+u[0]).classList.toggle('on',u[0]===last)}
for(const u of U)$('a-u-'+u[0]).addEventListener('input',e=>{const s=e.target.value;let a;if(u[3]==='dms')a=parseSexa(s)*PI/180;else if(u[3]==='hms')a=parseSexa(s)*PI/12;else a=u[3][1](num(s));if(!isFinite(a))return;A=a;last=u[0];rows(u[0]);big();save()});
for(const u of U)$('a-u-'+u[0]).addEventListener('blur',()=>rows());
function big(){$('a-big').textContent=sexa(A*180/PI,'°','′','″',3);$('a-big2').textContent=`${fmt(A)} rad · ${fmt(A/AS)}″ · ${fmt(T.F*T.D*Math.tan(A)*1e3)} mm in the focal plane`}
const TP=[['D','a-D'],['F','a-F'],['L','a-L'],['P','a-P']];
for(const[k,id]of TP){$(id).value=T[k];$(id).addEventListener('input',e=>{const v=num(e.target.value);if(v>0){T[k]=v;tel();rows();big();stale();save()}});$(id).addEventListener('keydown',e=>{if(e.key==='Enter')runS()})}
const sci2=v=>{if(!isFinite(v)||v===0)return String(v);const e=Math.floor(Math.log10(Math.abs(v))),m=v/10**e;return `${m.toFixed(1)}×10${String(e).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('')}`};
function tel(){const f=fl(),ps=1/(f*1e3)/AS,ld=T.L*1e-6/T.D/AS*1e3,Q=T.L*T.F/T.P;
 const k=[['Focal length f = F/# · D',f,'m',''],['Plate scale',1/ps,'mm/″',`${p4(ps)} ″/mm`],['Pixel scale',ps*T.P,'mas/px',`${T.P} µm pixel`],['λ/D',ld,'mas',`at λ = ${T.L} µm`],['Diffraction FWHM',1.029*ld,'mas',`1.029 λ/D · ${p4(1.029*T.L*T.F)} µm`],['Sampling',Q,'px per λ/D',`Nyquist: p ≤ λF/2 = ${p4(T.L*T.F/2)} µm`]];
 const box=$('a-kf');box.innerHTML=k.map(x=>`<div><span>${x[0]}</span><b class="num">${p4(x[1])} <small class="u">${x[2]}</small></b><span>${x[3]}</span></div>`).join('');
 // values that no longer fit their box switch to scientific notation with 2 significant digits
 [...box.querySelectorAll('b')].forEach((b,i)=>{const x=k[i],a=Math.abs(x[1]);if(b.scrollWidth>b.clientWidth+1||a>=1e4||(a>0&&a<1e-3))b.innerHTML=`${a>=0.1&&a<100?String(+x[1].toPrecision(2)):sci2(x[1])} <small class="u">${x[2]}</small>`;let fs=1;while(b.scrollWidth>b.clientWidth+1&&fs>0.55){fs-=0.08;b.style.fontSize=`calc(${fs} * clamp(22px,2.3vw,30px))`}})}
const SU=[['sr','Steradian','sr',1],['deg2','Square degree','deg²',(PI/180)**2],['am2','Square arcminute','arcmin²',(PI/10800)**2],['as2','Square arcsecond','arcsec²',AS*AS],['sky','Fraction of the sky','4π sr = 1',4*PI],['cone','Cone of equal solid angle','apparent diameter in ″',null]];
$('a-sol').innerHTML=SU.map(u=>`<div class="ur" id="a-s-${u[0]}"><label for="a-v-${u[0]}">${u[1]}<small>${u[2]}</small></label><input type="text" inputmode="decimal" id="a-v-${u[0]}" autocomplete="off"></div>`).join('');
const sv=(u,o)=>u[3]?o/u[3]:2*Math.acos(Math.max(-1,1-o/(2*PI)))/AS;
function sol(skip){for(const u of SU){if(u[0]!==skip)$('a-v-'+u[0]).value=fmt(sv(u,Om));$('a-s-'+u[0]).classList.toggle('on',u[0]===lastS)}}
for(const u of SU)$('a-v-'+u[0]).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>=0))return;Om=u[3]?v*u[3]:2*PI*(1-Math.cos(v*AS/2));lastS=u[0];sol(u[0]);save()});
for(const u of SU)$('a-v-'+u[0]).addEventListener('blur',()=>sol());
$('a-ref').innerHTML=[['1 rad','57.29578° = 206 264.806″'],['1°','17.45329 mrad = 3 600″'],['1″','4.848137 µrad'],['1 mas','4.848137 nrad'],['1 µrad','0.2062648″ = 206.26 mas'],['1 s of time','15″'],['Whole sky','4π sr = 41 252.96 deg²'],['1 deg²','3.046174 × 10⁻⁴ sr']].map(r=>`<tr><td>${r[0]}</td><td class="r num">${r[1]}</td></tr>`).join('');
// Bessel functions (Numerical Recipes rational approximations)
const J0=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return(57568490574.0+y*(-13362590354.0+y*(651619640.7+y*(-11214424.18+y*(77392.33017+y*(-184.9052456))))))/(57568490411.0+y*(1029532985.0+y*(9494680.718+y*(59272.64853+y*(267.8532712+y)))))}
 const z=8/ax,y=z*z,xx=ax-0.785398164,a1=1+y*(-0.1098628627e-2+y*(0.2734510407e-4+y*(-0.2073370639e-5+y*0.2093887211e-6))),a2=-0.1562499995e-1+y*(0.1430488765e-3+y*(-0.6911147651e-5+y*(0.7621095161e-6-y*0.934935152e-7)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)};
const J1=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return x*(72362614232.0+y*(-7895059235.0+y*(242396853.1+y*(-2972611.439+y*(15704.48260+y*(-30.16036606))))))/(144725228442.0+y*(2300535178.0+y*(18583304.74+y*(99447.43394+y*(376.9991397+y)))))}
 const z=8/ax,y=z*z,xx=ax-2.356194491,a1=1+y*(0.183105e-2+y*(-0.3516396496e-4+y*(0.2457520174e-5+y*(-0.240337019e-6)))),a2=0.04687499995+y*(-0.2002690873e-3+y*(0.8449199096e-5+y*(-0.88228987e-6+y*0.105787412e-6)));const r=Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2);return x<0?-r:r};
const airy=x=>x<1e-6?1:(2*J1(x)/x)**2;
const EE=x=>1-J0(x)**2-J1(x)**2;
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const hot=inf;
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
$('a-pos').value=G.pos;$('a-log').checked=G.log;
$('a-pos').addEventListener('change',e=>{G.pos=e.target.value;samp();save()});
$('a-log').addEventListener('change',e=>{G.log=e.target.checked;samp();save()});
const stretch=I=>G.log?(Math.log10(Math.max(I,1e-4))+3)/3:Math.sqrt(I);
function geom(){const lf=T.L*T.F,p=T.P,k=Math.min(60,Math.max(2,Math.ceil(Math.max(2.8*lf,3*p)/p))),Hd=(k+0.5)*p,ox=G.pos==='c'?0:p/2,oy=G.pos==='k'?p/2:0;return{lf,p,k,Hd,ox,oy}}
let TS={...T};
function stale(){const d=TS.D!==T.D||TS.F!==T.F||TS.L!==T.L||TS.P!==T.P,b=$('a-run');b.classList.toggle('go',d);b.textContent=d?'Recompute sampling':'Sampling up to date';$('a-stale').hidden=!d}
function runS(){TS={...T};samp();stale()}
function samp(){const keep=T;T=TS;try{drawPsf();drawDet();drawProf();drawMtf()}finally{T=keep}}
function drawPsf(){const c=$('a-psf');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),{lf,p,k,Hd,ox,oy}=geom(),R=300,o=document.createElement('canvas');o.width=o.height=R;const ox2=o.getContext('2d'),img=ox2.createImageData(R,R);
 for(let j=0;j<R;j++){const v=Hd-(j+0.5)/R*2*Hd;for(let i=0;i<R;i++){const u=-Hd+(i+0.5)/R*2*Hd,I=airy(PI*Math.hypot(u-ox,v-oy)/lf),cl=hot(stretch(I)),q=4*(j*R+i);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2];img.data[q+3]=255}}
 ox2.putImageData(img,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,0,0,w,h);
 const sx=w/(2*Hd),X=u=>(u+Hd)*sx,Y=v=>(Hd-v)*sx;x.strokeStyle='rgba(255,255,255,.38)';x.lineWidth=1*dpr;x.beginPath();
 for(let i=-k;i<=k+1;i++){const e=(i-0.5)*p;x.moveTo(X(e),0);x.lineTo(X(e),h);x.moveTo(0,Y(e));x.lineTo(w,Y(e))}x.stroke();
 x.setLineDash([6*dpr,5*dpr]);x.lineWidth=2*dpr;x.strokeStyle='#ffd21f';x.beginPath();x.arc(X(ox),Y(oy),0.5145*lf*sx,0,7);x.stroke();
 x.strokeStyle='#ffffff';x.beginPath();x.arc(X(ox),Y(oy),1.2197*lf*sx,0,7);x.stroke();x.setLineDash([]);
 PSFX.draw(c,{f:(u,v)=>airy(PI*Math.hypot(u*lf-ox,v*lf-oy)/lf),half:Hd/lf,unit:'λ/D',through:'through the PSF centre',log:G.log,dec:3,cx:ox/lf,cy:oy/lf,rect:[0,0,w,h],dpr,ctx:x,note:'1 = peak'});
 const lds=T.L*1e-6/T.D/AS;x.fillStyle='#fff';x.font=`${13*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`pixel ${p4(p)} µm = ${p4(p/lf)} λ/D = ${p4(lds*p/lf)}″`,10*dpr,h-30*dpr);x.fillText(`λ/D = ${p4(lds)}″ = ${p4(lf)} µm`,10*dpr,h-12*dpr);
 x.fillStyle='#ffd21f';x.fillText(`FWHM ${p4(1.029*lds)}″`,10*dpr,20*dpr);x.fillStyle='#fff';x.fillText(`1st dark ring ${p4(1.2197*lds)}″`,10*dpr,38*dpr)}
let DET=null;
function drawDet(){const{lf,p,k,Hd,ox,oy}=geom(),n=2*k+1,S=Math.max(2,Math.min(12,Math.floor(Math.sqrt(3e5)/n))),vals=new Float64Array(n*n);let mx=0,mi=0;
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){const cx=(i-k)*p,cy=(k-j)*p;let s=0;for(let b=0;b<S;b++)for(let a=0;a<S;a++){const u=cx+((a+0.5)/S-0.5)*p,v=cy+((b+0.5)/S-0.5)*p;s+=airy(PI*Math.hypot(u-ox,v-oy)/lf)}s*=(p/S)**2;vals[j*n+i]=s;if(s>mx){mx=s;mi=j*n+i}}
 const tot=4*lf*lf/PI,centre=vals[k*n+k];DET={peak:mx/tot,ctr:centre/tot};
 const c=$('a-det');if(c.clientWidth){const{w,h,dpr}=fit(c),x=c.getContext('2d'),sx=w/(2*Hd);x.fillStyle='#000';x.fillRect(0,0,w,h);
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){const cl=hot(stretch(vals[j*n+i]/mx));x.fillStyle=`rgb(${cl[0]|0},${cl[1]|0},${cl[2]|0})`;const x0=((i-k-0.5)*p+Hd)*sx,y0=(Hd-(k-j+0.5)*p)*sx;x.fillRect(x0,y0,p*sx+0.5,p*sx+0.5)}
  x.strokeStyle='rgba(0,0,0,.9)';x.lineWidth=1*dpr;x.beginPath();for(let i=-k;i<=k+1;i++){const e=((i-0.5)*p+Hd)*sx;x.moveTo(e,0);x.lineTo(e,h);x.moveTo(0,e);x.lineTo(w,e)}x.stroke();
  const bi=mi%n,bj=Math.floor(mi/n),pv=(u,v)=>{const i=Math.round(u*lf/p)+k,j=k-Math.round(v*lf/p);return i<0||j<0||i>=n||j>=n?0:vals[j*n+i]/mx};
  PSFX.draw(c,{f:pv,half:Hd/lf,unit:'λ/D',through:'through the brightest pixel',log:G.log,dec:3,cx:(bi-k)*p/lf,cy:(k-bj)*p/lf,rect:[0,0,w,h],dpr,ctx:x,note:'1 = brightest pixel'});
  x.fillStyle='#fff';x.font=`${13*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`brightest pixel: ${(100*DET.peak).toFixed(1)} % of the energy`,10*dpr,h-12*dpr)}
 const Q=lf/p;$('a-scap').textContent=`λ = ${T.L} µm, F/${T.F}, p = ${T.P} µm, taken from the telescope card. λF = ${p4(lf)} µm.`;
 const ok=Q>=2-1e-9;
 const lds=T.L*1e-6/T.D/AS;$('a-skf').innerHTML=[['Sampling Q = λF/p',p4(Q),'2 = Nyquist'],['Pixel on the sky',`${p4(lds/Q)}″`,`${p4(1/Q)} λ/D · ${p4(p)} µm`],['λ/D on the sky',`${p4(lds)}″`,`${p4(Q)} px · ${p4(lf)} µm`],['FWHM',`${p4(1.029*lds)}″`,`1.029 λ/D · ${p4(1.029*Q)} px · ${p4(1.029*lf)} µm`],['First dark ring radius',`${p4(1.2197*lds)}″`,`1.22 λ/D · ${p4(1.2197*Q)} px · ${p4(1.2197*lf)} µm`],['Field shown',`± ${p4(lds*Hd/lf)}″`,`± ${p4(Hd/lf)} λ/D · ± ${k+0.5} px`],['Energy in brightest pixel',`${(100*DET.peak).toFixed(1)} %`,G.pos==='c'?'PSF centred':'PSF off-centre'],['Verdict',ok?'Nyquist':`Under ×${p4(2/Q)}`,ok?`sampled, p ≤ λF/2 = ${p4(lf/2)} µm`:`under-sampled, needs p ≤ ${p4(lf/2)} µm`]]
  .map((x,i)=>`<div class="${i===4&&!ok?'hot':''}"><span>${x[0]}</span><b class="num"${i===4?' style="font-size:clamp(18px,1.8vw,24px);white-space:normal"':''}>${x[1]}</b><span>${x[2]}</span></div>`).join('')}
function axesSvg(W,H,m,X,Y,xt,xl,yt,xlab){let s='';for(const t of yt)s+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(t)+4}" text-anchor="end">${t}</text>`;
 xt.forEach((t,i)=>{if(W<520&&i%2)return;s+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${xl(t)}</text>`});
 return s+`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">${xlab}</text>`}
const nice=(mx,n)=>{const r=mx/n,p=10**Math.floor(Math.log10(r)),s=[1,2,2.5,5,10].find(v=>v*p>=r)*p,t=[];for(let v=0;v<=mx+1e-9;v+=s)t.push(+v.toPrecision(6));return t};
function drawProf(){const s=$('a-prof'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const{lf,p}=geom(),Rm=Math.max(2.6*lf,1.6*p),m={l:40,r:16,t:16,b:38},X=r=>m.l+r/Rm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 let h=axesSvg(W,H,m,X,Y,nice(Rm,6),t=>t,[0,0.25,0.5,0.75,1],'r (µm)');
 const mk=(r,lab,col,dy)=>`<line x1="${X(r)}" x2="${X(r)}" y1="${m.t}" y2="${H-m.b}" stroke="${col}" stroke-width="1.5" stroke-dasharray="4 3"/><text x="${X(r)+5}" y="${m.t+12+dy}" class="lb">${lab}</text>`;
 if(p/2<Rm)h+=mk(p/2,'pixel edge, p/2','var(--blue)',0);h+=mk(0.5145*lf,'HWHM 0.51 λF','var(--acc)',18)+mk(1.2197*lf,'1st zero 1.22 λF','var(--ink)',36);
 let a='',b='';for(let i=0;i<=240;i++){const r=Rm*i/240,xx=PI*r/lf;a+=(i?'L':'M')+X(r).toFixed(1)+','+Y(airy(xx)).toFixed(1);b+=(i?'L':'M')+X(r).toFixed(1)+','+Y(xx<1e-6?0:EE(xx)).toFixed(1)}
 h+=`<path d="${b}" fill="none" stroke="var(--ink)" stroke-width="1.8" stroke-dasharray="7 5"/><path d="${a}" fill="none" stroke="var(--acc)" stroke-width="2.5"/>`;
 h+=`<text class="lb" x="${W-m.r-4}" y="${Y(0.6)}" text-anchor="end">EE ${(100*EE(PI*1.2197)).toFixed(1)} % at 1st zero</text>`;s.innerHTML=h}
function drawMtf(){const s=$('a-mtf'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const{lf,p}=geom(),nc=1000/lf,nn=500/p,nm=1.12*Math.max(nc,1000/p),m={l:40,r:16,t:16,b:38},X=v=>m.l+v/nm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 const Mo=v=>{const q=v/nc;return q>=1?0:2/PI*(Math.acos(q)-q*Math.sqrt(1-q*q))},Mp=v=>{const a=PI*p*v/1000;return a<1e-9?1:Math.abs(Math.sin(a)/a)};
 let h=axesSvg(W,H,m,X,Y,nice(nm,6),t=>t,[0,0.25,0.5,0.75,1],'ν (cycles/mm)');
 const mk=(v,lab,col,dy)=>`<line x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H-m.b}" stroke="${col}" stroke-width="1.5" stroke-dasharray="4 3"/><text x="${X(v)+5}" y="${m.t+12+dy}" class="lb">${lab}</text>`;
 h+=mk(nn,`Nyquist 1/2p = ${p4(nn)}`,'var(--blue)',0)+mk(nc,`cut-off 1/λF = ${p4(nc)}`,'var(--ink)',18);
 let a='',b='',c='';for(let i=0;i<=300;i++){const v=nm*i/300;a+=(i?'L':'M')+X(v).toFixed(1)+','+Y(Mo(v)).toFixed(1);b+=(i?'L':'M')+X(v).toFixed(1)+','+Y(Mp(v)).toFixed(1);c+=(i?'L':'M')+X(v).toFixed(1)+','+Y(Mo(v)*Mp(v)).toFixed(1)}
 h+=`<path d="${b}" fill="none" stroke="var(--blue)" stroke-width="1.8" stroke-dasharray="7 5"/><path d="${a}" fill="none" stroke="var(--ink)" stroke-width="1.8"/><path d="${c}" fill="none" stroke="var(--acc)" stroke-width="2.6"/>`;
 const ms=Mo(nn)*Mp(nn);h+=`<circle cx="${X(nn)}" cy="${Y(ms)}" r="5" fill="var(--acc)"/><text class="lb" x="${X(nn)+8}" y="${Y(ms)-8}">system ${ms.toFixed(2)} at Nyquist</text>`;s.innerHTML=h}
tel();rows();big();sol();samp();stale();$('a-run').addEventListener('click',runS);
const ro=new ResizeObserver(()=>samp());for(const id of['a-psf','a-det','a-prof','a-mtf'])ro.observe($(id));
{let w=0;new ResizeObserver(e=>{const n=Math.round(e[0].contentRect.width);if(n!==w){w=n;tel()}}).observe($('a-kf'))}
}
