{
const $=id=>document.getElementById(id);
const f3=v=>{const a=Math.abs(v);return!isFinite(v)?'–':a===0?'0':a>=1e5?v.toExponential(2):a>=1000?v.toFixed(0):a>=100?v.toFixed(1):a>=10?v.toFixed(2):a>=0.01?v.toFixed(3):v.toExponential(2)};
const pc=v=>{const p=100*v;return!isFinite(p)?'–':p<0.01?'< 0.01 %':(p>=10?p.toFixed(1):p>=1?p.toFixed(2):p.toFixed(3))+' %'};
const big=v=>{if(!isFinite(v))return'–';const a=Math.abs(v);if(a>=1e6)return v.toExponential(2).replace('e+','×10^');if(a>=100)return Math.round(v).toLocaleString('en-US').replace(/,/g,' ');return f3(v)};
const sup=s=>s.replace(/×10\^(-?\d+)/,(m,e)=>'×10'+[...e].map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join(''));
const nice=(span,n)=>{const r=span/Math.max(1,n),p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p};
const num=v=>parseFloat(String(v).replace(',','.'));

// ---------- photometric bands: centre (µm), Δλ/λ, Vega zero point (Jy) ----------
const BANDS=[['U',0.36,0.15,1810],['B',0.44,0.22,4260],['V',0.55,0.16,3640],['R',0.64,0.23,3080],['I',0.79,0.19,2550],['J',1.26,0.16,1600],['H',1.60,0.23,1080],['K',2.22,0.23,670]];
const BI=Object.fromEntries(BANDS.map((b,i)=>[b[0],i]));
const vegaF=l=>{const L=Math.log(l);let i=0;while(i<BANDS.length-2&&l>BANDS[i+1][1])i++;const a=BANDS[i],b=BANDS[i+1],u=(L-Math.log(a[1]))/(Math.log(b[1])-Math.log(a[1]));return Math.exp(Math.log(a[3])+u*(Math.log(b[3])-Math.log(a[3])))};
const WB=[['R','R'],['I','I'],['RI','R + I, 0.60–0.90 µm',0.60,0.90],['VIS','Visible, 0.45–0.90 µm',0.45,0.90],['J','J'],['H','H'],['K','K'],['custom','Custom']];
const bandEdges=k=>{const w=WB.find(b=>b[0]===k);if(!w)return null;if(w.length>2)return[w[2],w[3]];const b=BANDS[BI[k]];if(!b)return null;const d=b[1]*b[2];return[+(b[1]-d/2).toFixed(3),+(b[1]+d/2).toFixed(3)]};

// ---------- wavelength grid ----------
const L0=0.30,L1=2.55,DL=0.001,NG=Math.round((L1-L0)/DL)+1,LAM=Float64Array.from({length:NG},(_,i)=>L0+i*DL);

// ---------- atmosphere model ----------
const SITES={arm:{n:'Cerro Armazones',h:3046},par:{n:'Cerro Paranal',h:2635},cha:{n:'Llano de Chajnantor',h:5050}};
// [centre µm, sigma µm, tau at X = 1 and PWV 2.5 mm, species]
const MOL=[[0.6867,0.002,0.4,'o2'],[0.7605,0.0025,1.5,'o2'],[1.268,0.004,0.3,'o2'],
 [0.694,0.004,0.06,'w'],[0.72,0.008,0.15,'w'],[0.815,0.010,0.2,'w'],[0.935,0.02,0.9,'w'],[1.135,0.03,1.3,'w'],[1.40,0.05,8,'w'],[1.87,0.06,8,'w'],[2.7,0.15,10,'w'],
 [1.575,0.006,0.05,'co2'],[1.605,0.006,0.05,'co2'],[2.01,0.01,0.6,'co2'],[2.06,0.01,0.6,'co2'],[2.32,0.03,0.08,'co2']];
const gD=()=>{const v=num($('s-D')?.value);return v>0?v:38.5},gZ=()=>{const v=num($('s-z')?.value);return v>=0&&v<90?v:0};
const airmass=z=>1/(Math.cos(z*Math.PI/180)+0.50572*(96.07995-z)**-1.6364);
function atmModel(Xo){const pp=Math.exp(-SITES[P.site].h/8000),X=Xo||airmass(gZ()),sw=Math.sqrt(Math.max(0,P.pwv)*X/2.5),sx=Math.sqrt(X),T=new Float64Array(NG);
 for(let i=0;i<NG;i++){const l=LAM[i],tR=0.0088*l**-4.05*pp,tA=P.aer*(l/0.55)**-1.3,tO=0.035*Math.exp(-(((l-0.6)/0.09)**2))+3*Math.exp(-(l-0.30)/0.0095);
  let tm=0;for(const[c,s,t,sp]of MOL){const d=(l-c)/s;if(d*d<30)tm+=t*Math.exp(-d*d)*(sp==='w'?sw:sx)}
  T[i]=Math.exp(-X*(tR+tA+tO)-tm)}return T}

// ---------- optics and detectors ----------
const MAT={al:['Al mirror',[[0.3,.92],[0.4,.92],[0.5,.915],[0.6,.905],[0.7,.89],[0.8,.865],[0.85,.87],[0.9,.89],[1.0,.94],[1.2,.96],[2.0,.97],[2.6,.975]]],
 ag:['Ag mirror',[[0.3,.30],[0.35,.6],[0.4,.85],[0.45,.93],[0.5,.96],[0.7,.975],[1.0,.98],[2.6,.985]]],
 au:['Au mirror',[[0.3,.35],[0.45,.38],[0.5,.48],[0.55,.75],[0.6,.9],[0.7,.96],[1.0,.98],[2.6,.985]]],
 ar:['AR surface',[[0.3,.99],[2.6,.99]]],gl:['Bare glass',[[0.3,.96],[2.6,.96]]],
 const:['Constant',null]};
const QE={ccd:['Back-illuminated CCD',[[0.3,.4],[0.35,.6],[0.4,.8],[0.5,.92],[0.6,.93],[0.7,.9],[0.8,.8],[0.9,.55],[1.0,.2],[1.1,0]]],
 emccd:['Back-illuminated EMCCD',[[0.3,.3],[0.35,.5],[0.4,.75],[0.5,.93],[0.6,.95],[0.7,.9],[0.8,.75],[0.9,.5],[1.0,.18],[1.1,0]]],
 cmos:['sCMOS',[[0.3,.3],[0.4,.6],[0.5,.8],[0.6,.82],[0.7,.75],[0.8,.55],[0.9,.35],[1.0,.12],[1.1,0]]],
 hgcdte:['HgCdTe e-APD',[[0.75,0],[0.8,.6],[1.0,.7],[1.5,.75],[2.0,.75],[2.4,.7],[2.5,.3],[2.6,0]]],
 ingaas:['InGaAs',[[0.85,0],[0.9,.5],[1.0,.75],[1.3,.85],[1.6,.8],[1.7,.3],[1.75,0]]]};
const interp=(t,l,out)=>{if(l<=t[0][0])return out===undefined?t[0][1]:out;if(l>=t[t.length-1][0])return out===undefined?t[t.length-1][1]:out;let a=0,b=t.length-1;while(b-a>1){const m=(a+b)>>1;if(t[m][0]<=l)a=m;else b=m}const u=(l-t[a][0])/(t[b][0]-t[a][0]);return t[a][1]+u*(t[b][1]-t[a][1])};
const onGrid=(t,out)=>Float64Array.from(LAM,l=>Math.max(0,interp(t,l,out)));

// ---------- state ----------
const DEF={m:12,b0:'V',sys:'vega',sp:'vega',T:5800,site:'arm',pwv:2.5,aer:0.01,dm:2400,
 opt:[{t:'ag',n:5,v:100},{t:'ag',n:6,v:100},{t:'ar',n:8,v:100},{t:'const',n:1,v:90}],qe:'emccd',qc:80,ron:0.2,F:1.4142,band:'RI',l1:0.6,l2:0.9,eps:0.28,ns:80,np:4,vt:50,f:1000,tg:50,
 atmC:null,optC:null,qeC:null,atmN:'',optN:'',qeN:''};
let P=JSON.parse(JSON.stringify(DEF));try{const s=JSON.parse(localStorage.getItem('optPh1')||'null');if(s)P={...P,...s};delete P.D;delete P.X}catch(e){}
const save=()=>{try{localStorage.setItem('optPh1',JSON.stringify(P))}catch(e){try{const q={...P,atmC:null,optC:null,qeC:null};localStorage.setItem('optPh1',JSON.stringify(q))}catch(e2){}}};

// ---------- computation ----------
let R=null;
function compute(){
 const Tatm=P.atmC?onGrid(P.atmC,0):atmModel();
 const Topt=new Float64Array(NG).fill(1);for(const o of P.opt){if(o.t==='const'){const v=Math.max(0,Math.min(1,o.v/100))**Math.max(0,o.n);for(let i=0;i<NG;i++)Topt[i]*=v}else{const tb=MAT[o.t][1];for(let i=0;i<NG;i++)Topt[i]*=interp(tb,LAM[i])**Math.max(0,o.n)}}
 if(P.optC){const c=onGrid(P.optC);for(let i=0;i<NG;i++)Topt[i]*=Math.min(1,c[i])}
 const Q=P.qeC?onGrid(P.qeC,0):P.qe==='const'?new Float64Array(NG).fill(Math.min(1,P.qc/100)):onGrid(QE[P.qe][1],0);
 // source
 const b0=BANDS[BI[P.b0]],Fref=(P.sys==='vega'?b0[3]:3631)*10**(-0.4*P.m);
 const shp=P.sp==='vega'?vegaF:P.sp==='flat'?(()=>1):(l=>1/(l**3*(Math.exp(14387.77/(l*Math.max(100,P.T)))-1)));
 const s0=shp(b0[1]),Fnu=l=>Fref*shp(l)/s0;
 const nL=Float64Array.from(LAM,l=>1.509e7*Fnu(l)/l); // ph s-1 m-2 µm-1
 const D=gD(),As=(D/Math.max(1,P.ns))**2,t=1/Math.max(1e-6,P.f),Ap=Math.PI/4*D**2*(1-P.eps**2);
 const l1=Math.max(L0,Math.min(P.l1,P.l2)),l2=Math.min(L1,Math.max(P.l1,P.l2)),i1=Math.round((l1-L0)/DL),i2=Math.round((l2-L0)/DL);
 const integ=(j1,j2)=>{let n0=0,n1=0,n2=0,n3=0,lw=0;for(let i=j1;i<=j2;i++){const w=(i===j1||i===j2)?0.5:1,a=nL[i]*w*DL,b=a*Tatm[i],c=b*Topt[i],d=c*Q[i];n0+=a;n1+=b;n2+=c;n3+=d;lw+=d*LAM[i]}return[n0,n1,n2,n3,lw]};
 const[n0,n1,n2,n3,lw]=integ(i1,i2);
 const k=As*t;R={D,X:airmass(gZ()),z:gZ(),integ,Tatm,Topt,Q,nL,k,As,t,Ap,l1,l2,i1,i2,N0:n0*k,N1:n1*k,N2:n2*k,N3:n3*k,leff:n3>0?lw/n3:NaN,Fnu,ratePupil:n3*Ap};
 R.snr=R.N3/Math.sqrt(P.F*P.F*R.N3+P.np*P.ron*P.ron);
 const mean=a=>{let s=0,c=0;for(let i=i1;i<=i2;i++){s+=a[i];c++}return c?s/c:NaN};R.mA=mean(Tatm);R.mO=mean(Topt);R.mQ=mean(Q);
 R.mlim=R.N3>0?P.m+2.5*Math.log10(R.N3/Math.max(1e-9,P.tg)):NaN;
 R.bands=BANDS.map(b=>{const d=b[1]*b[2],j1=Math.max(0,Math.round((b[1]-d/2-L0)/DL)),j2=Math.min(NG-1,Math.round((b[1]+d/2-L0)/DL)),q=integ(j1,j2),N=q[3]*k,snr=N/Math.sqrt(P.F*P.F*N+P.np*P.ron*P.ron),F=Fnu(b[1]);return{b:b[0],lc:b[1],mv:-2.5*Math.log10(F/b[3]),ma:-2.5*Math.log10(F/3631),top:1.509e7*F*b[2],N,snr,le:q[3]>0?q[4]/q[3]:b[1]}});
 // band-mean value of each optical element
 R.elm=P.opt.map(o=>{if(o.t==='const')return o.v;const tb=MAT[o.t][1];let s=0,c=0;for(let i=i1;i<=i2;i++){s+=interp(tb,LAM[i]);c++}return 100*s/c});
}

// ---------- drawing ----------
const XS=(x,m,W)=>m.l+(x-L0)/(L1-L0)*(W-m.l-m.r);
function axes(W,H,m,yr,ylab,ylog){let h='';const ys=v=>ylog?m.t+(1-(Math.log10(v)-yr[0])/(yr[1]-yr[0]))*(H-m.t-m.b):m.t+(1-(v-yr[0])/(yr[1]-yr[0]))*(H-m.t-m.b);
 for(const b of BANDS){const d=b[1]*b[2],x1=XS(b[1]-d/2,m,W),x2=XS(b[1]+d/2,m,W);h+=`<rect x="${x1+1}" y="${m.t-10}" width="${Math.max(1,x2-x1-2)}" height="4" fill="#3a3a38"/><text x="${(x1+x2)/2}" y="${m.t-14}" text-anchor="middle" style="font-size:12px">${b[0]}</text>`}
 for(let x=0.4;x<=2.5001;x+=0.2){const X=XS(x,m,W);h+=`<line x1="${X}" x2="${X}" y1="${m.t}" y2="${H-m.b}" stroke="#2e2e2c"/><text x="${X}" y="${H-m.b+16}" text-anchor="middle">${+x.toFixed(1)}</text>`}
 h+=`<text x="${W-m.r}" y="${H-4}" text-anchor="end">λ (µm)</text>`;
 if(ylog){for(let e=Math.ceil(yr[0]);e<=yr[1];e++){const Y=ys(10**e);h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y}" y2="${Y}" stroke="#2e2e2c"/><text x="${m.l-6}" y="${Y+4}" text-anchor="end">${sup(e===0?'1':'10^'+e).replace('10^','×10^').replace('×10','10')}</text>`}}
 else{const st=nice(yr[1]-yr[0],5);for(let v=Math.ceil(yr[0]/st)*st;v<=yr[1]+1e-12;v+=st){const Y=ys(v);h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y}" y2="${Y}" stroke="#2e2e2c"/><text x="${m.l-6}" y="${Y+4}" text-anchor="end">${+v.toPrecision(3)}</text>`}}
 h+=`<text x="4" y="13" style="font-size:12px">${ylab}</text>`;return{h,ys}}
const path=(arr,m,W,ys,i0=0,i1=NG-1,step=2)=>{let d='';for(let i=i0;i<=i1;i+=step){const v=arr[i];d+=(d?'L':'M')+XS(LAM[i],m,W).toFixed(1)+','+ys(v).toFixed(1)}if((i1-i0)%step){d+='L'+XS(LAM[i1],m,W).toFixed(1)+','+ys(arr[i1]).toFixed(1)}return d};
function drawTr(){const s=$('ph-tr'),W=s.clientWidth,H=s.clientHeight;if(!W||!R)return;const m={l:44,r:12,t:48,b:26};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const{h:ax,ys}=axes(W,H,m,[0,1],'transmission');let h=ax;const xa=XS(R.l1,m,W),xb=XS(R.l2,m,W);h=`<rect x="${xa}" y="${m.t}" width="${xb-xa}" height="${H-m.t-m.b}" fill="rgba(255,210,31,.10)"/>`+h;
 const tot=Float64Array.from(LAM,(l,i)=>R.Tatm[i]*R.Topt[i]*R.Q[i]);
 h+=`<path d="${path(tot,m,W,ys)}L${XS(L1,m,W)},${ys(0)}L${XS(L0,m,W)},${ys(0)}Z" fill="rgba(255,210,31,.16)" stroke="none"/>`;
 h+=`<path d="${path(R.Tatm,m,W,ys,0,NG-1,1)}" fill="none" stroke="#b06cff" stroke-width="1.4"/><path d="${path(R.Topt,m,W,ys)}" fill="none" stroke="#e8e8e2" stroke-width="1.6"/><path d="${path(R.Q,m,W,ys)}" fill="none" stroke="#7fe0ff" stroke-width="1.6"/><path d="${path(tot,m,W,ys,0,NG-1,1)}" fill="none" stroke="#ffd21f" stroke-width="2.2"/>`;
 s.innerHTML=h;
 $('ph-tc').textContent=`Mean over ${f3(R.l1)}–${f3(R.l2)} µm: atmosphere ${pc(R.mA)}${P.atmC?' (loaded curve)':` (${SITES[P.site].n}, z = ${R.z}°, X = ${R.X.toFixed(3)}, PWV ${P.pwv} mm)`}, optics ${pc(R.mO)}, detector ${pc(R.mQ)}.`}
function drawAtm(){if(R&&!P.atmC)R.T1=atmModel(1);else if(R)R.T1=null;const s=$('ph-atm');if(!s){atmCap();return}const W=s.clientWidth,H=s.clientHeight;if(!W||!R)return;const m={l:44,r:12,t:48,b:26};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const{h:ax,ys}=axes(W,H,m,[0,1],'transmission');let h=ax;const xa=XS(R.l1,m,W),xb=XS(R.l2,m,W);h=`<rect x="${xa}" y="${m.t}" width="${xb-xa}" height="${H-m.t-m.b}" fill="rgba(255,210,31,.10)"/>`+h;
 if(!P.atmC){const T1=atmModel(1);h+=`<path d="${path(T1,m,W,ys,0,NG-1,1)}" fill="none" stroke="#e8e8e2" stroke-width="1.2" stroke-dasharray="4 4" opacity=".8"/>`}
 h+=`<path d="${path(R.Tatm,m,W,ys,0,NG-1,1)}L${XS(L1,m,W)},${ys(0)}L${XS(L0,m,W)},${ys(0)}Z" fill="rgba(176,108,255,.16)" stroke="none"/><path d="${path(R.Tatm,m,W,ys,0,NG-1,1)}" fill="none" stroke="#b06cff" stroke-width="2"/>`;
 s.innerHTML=h;atmCap()}
function atmCap(){if(!R||!$('ph-ac'))return;const iv=Math.round((0.55-L0)/DL),kV=-2.5*Math.log10(Math.max(1e-9,R.Tatm[iv]))/R.X;
 $('ph-ac').textContent=P.atmC?`Loaded curve: ${P.atmN}.`:`${SITES[P.site].n} (${SITES[P.site].h} m), z = ${R.z}° (X = ${R.X.toFixed(2)}), PWV ${P.pwv} mm, aerosols ${P.aer} at 550 nm. Extinction in V ≈ ${kV.toFixed(3)} mag per airmass; mean over the WFS band ${pc(R.mA)}. Low-resolution model: load a SkyCalc curve for real data.`}
function drawSp(){const s=$('ph-sp2'),W=s.clientWidth,H=s.clientHeight;if(!W||!R)return;const m={l:58,r:12,t:48,b:26};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const sc=R.k*1e-3,top=Float64Array.from(R.nL,v=>v*sc),det=Float64Array.from(LAM,(l,i)=>top[i]*R.Tatm[i]*R.Topt[i]*R.Q[i]);
 let mx=0;for(let i=0;i<NG;i++){if(top[i]>mx&&LAM[i]>=0.35)mx=top[i]}const yr=[0,mx*1.08||1];
 const{h:ax,ys}=axes(W,H,m,yr,'photons per subaperture, frame and nm');let h=ax;const xa=XS(R.l1,m,W),xb=XS(R.l2,m,W);h=`<rect x="${xa}" y="${m.t}" width="${xb-xa}" height="${H-m.t-m.b}" fill="rgba(255,210,31,.08)"/>`+h;
 const clip=a=>Float64Array.from(a,v=>Math.min(v,yr[1]));
 h+=`<path d="${path(clip(top),m,W,ys)}" fill="none" stroke="#e8e8e2" stroke-width="1.4" stroke-dasharray="5 4"/>`;
 h+=`<path d="${path(det,m,W,ys,0,NG-1,1)}" fill="none" stroke="#ffd21f" stroke-width="1.3" stroke-dasharray="2 3" opacity=".7"/>`;
 h+=`<path d="M${XS(LAM[R.i1],m,W)},${ys(0)}${path(det,m,W,ys,R.i1,R.i2,1).replace(/^M/,'L')}L${XS(LAM[R.i2],m,W)},${ys(0)}Z" fill="rgba(255,210,31,.35)" stroke="#ffd21f" stroke-width="2"/>`;
 h+=`<text class="lb" x="${(xa+xb)/2}" y="${m.t+16}" text-anchor="middle" style="fill:var(--acc)">${big(R.N3)} photons</text>`;
 s.innerHTML=h;
 $('ph-sc').textContent=`Subaperture ${f3(R.D/P.ns*100)} cm on M1 (${f3(R.As)} m²), frame ${f3(R.t*1e3)} ms. The yellow area is the detected photon count per subaperture and frame.`}
function kf(){if(!R)return;const r=R,ms=P.sys==='vega'?'Vega':'AB';
 const K=[['Photons per subaperture and frame',sup(big(r.N3)),`detected, ${f3(r.l1)}–${f3(r.l2)} µm`],['SNR per subaperture',f3(r.snr),`${P.np} pixels, ${P.ron} e⁻ read noise, F = ${P.F>1.1?'√2':'1'}`],['Photons per pixel and frame',sup(big(r.N3/P.np)),`${P.np} pixels per subaperture`],['Total throughput',pc(r.N0>0?r.N3/r.N0:NaN),'atmosphere × optics × QE'],
  ['Limiting magnitude',f3(r.mlim),`${P.b0} ${ms} for ${P.tg} photons per subaperture and frame`],['Subaperture on M1',`${f3(r.D/P.ns*100)} cm`,`${P.ns} across D = ${R.D} m`],['Frame',`${f3(r.t*1e3)} ms`,`${f3(P.f)} Hz`],['Detected rate, full pupil',sup(big(r.ratePupil))+' s⁻¹',`effective λ ${f3(r.leff)} µm`]];
 $('ph-kf').innerHTML=K.map((k,i)=>`<div class="${i===0?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('')}
function cascade(){if(!R)return;const r=R,mx=r.N0||1,rows=[['Top of the atmosphere',r.N0,'#e8e8e2',''],['After the atmosphere',r.N1,'#b06cff',r.N0?pc(r.N1/r.N0)+' of the above':''],['After the optical train',r.N2,'#e8e8e2',r.N1?pc(r.N2/r.N1)+' of the above':''],['Detected (e⁻)',r.N3,'#ffd21f',r.N2?pc(r.N3/r.N2)+' QE':'']];
 $('ph-cas').innerHTML=rows.map(([a,v,c,s])=>`<div class="cr"><span>${a}<small>${s}</small></span><span class="cb"><i style="width:${Math.max(0.5,100*v/mx)}%;background:${c}"></i></span><span class="cv">${sup(big(v))}</span></div>`).join('');
 const lim=r.N3>0?(P.np*P.ron*P.ron>P.F*P.F*r.N3?'read-noise limited':'photon-noise limited'):'';
 $('ph-snr').textContent=r.N3>0?`SNR = N / √(F²N + n_pix σ²) = ${f3(r.snr)}, ${lim}. Over one second: ${sup(big(r.N3*P.f))} photons per subaperture.`:''}
function mtab(){if(!R||!$('ph-mt'))return;const nz=window.BUD&&window.BUD.noise;$('ph-mt').innerHTML=R.bands.map(r=>`<tr class="${r.b===P.b0?'ref':''}"><td>${r.b}</td><td class="r num">${r.lc.toFixed(2)}</td><td class="r num">${r.mv.toFixed(2)}</td><td class="r num">${r.ma.toFixed(2)}</td><td class="r num">${sup(big(r.top))}</td><td class="r num">${sup(big(r.N))}</td><td class="r num">${f3(r.snr)}</td><td class="r num">${nz&&r.N>0?f3(nz(r.snr,r.le))+' nm':'–'}</td></tr>`).join('')}
function optList(){const box=$('ph-opt');box.innerHTML=P.opt.map((o,i)=>`<div class="oprow" data-i="${i}"><select data-k="t" aria-label="Element type">${Object.entries(MAT).map(([k,v])=>`<option value="${k}"${k===o.t?' selected':''}>${v[0]}</option>`).join('')}</select><input type="number" data-k="n" min="0" step="1" value="${o.n}" aria-label="Count"><input type="number" data-k="v" min="0" max="100" step="0.1" value="${o.t==='const'?o.v:(R?R.elm[i]:100).toFixed(1)}" ${o.t==='const'?'':'disabled title="Mean over the band, from the material curve"'} aria-label="Transmission or reflectance in percent"><button type="button" data-k="x" title="Remove" aria-label="Remove this element">×</button></div>`).join('')}
function optVals(){if(!R)return;for(const row of $('ph-opt').children){const i=+row.dataset.i,o=P.opt[i];if(o&&o.t!=='const')row.querySelector('[data-k=v]').value=R.elm[i].toFixed(1)}}
let GEO=null;
function geomSub(){const n=Math.max(1,Math.round(P.ns)),key=[n,P.eps,P.vt].join('|');if(GEO&&GEO.key===key)return GEO;
 const S=n<=40?12:n<=100?8:5,fr=new Float32Array(n*n),R=n/2,e=P.eps*R;
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){let c=0;for(let b=0;b<S;b++)for(let a=0;a<S;a++){const x=i+(a+0.5)/S-R,y=j+(b+0.5)/S-R,r=Math.hypot(x,y);if(r<=R&&r>=e)c++}fr[j*n+i]=c/(S*S)}
 GEO={key,n,fr};return GEO}
function drawGeo(){const c=$('ph-geo');if(!c.clientWidth||!R)return;const g=geomSub(),n=g.n,th=Math.min(1,Math.max(0.01,(P.vt||50)/100));
 const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.round(c.clientWidth*dpr);c.height=Math.round(c.clientHeight*dpr);const x=c.getContext('2d'),W=c.width,H=c.height,pad=14*dpr,sz=Math.min(W,H)-2*pad,s=sz/n,ox=(W-sz)/2,oy=(H-sz)/2;
 x.fillStyle='#000';x.fillRect(0,0,W,H);
 let nv=0,nf=0,sf=0,hi=-1,hd=1e9;
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){const f=g.fr[j*n+i];if(f<=0)continue;const v=f>=th;if(v){nv++;sf+=f;if(f>=0.999)nf++;const d=Math.hypot(i+0.5-n*0.68,j+0.5-n*0.5);if(f>=0.999&&d<hd){hd=d;hi=j*n+i}}
  x.fillStyle=v?`rgba(255,210,31,${0.25+0.6*f})`:`rgba(120,120,115,${0.25+0.4*f})`;x.fillRect(ox+i*s,oy+j*s,s,s)}
 if(s>=3*dpr){x.strokeStyle='rgba(0,0,0,.75)';x.lineWidth=Math.max(0.5,Math.min(1.2*dpr,s*0.08));x.beginPath();for(let k=0;k<=n;k++){x.moveTo(ox+k*s,oy);x.lineTo(ox+k*s,oy+sz);x.moveTo(ox,oy+k*s);x.lineTo(ox+sz,oy+k*s)}x.stroke()}
 const cx=W/2,cy=H/2;x.strokeStyle='#e8e8e2';x.lineWidth=1.4*dpr;x.beginPath();x.arc(cx,cy,sz/2,0,7);x.stroke();if(P.eps>0){x.beginPath();x.arc(cx,cy,P.eps*sz/2,0,7);x.stroke()}
 {const act=new Uint8Array((n+1)*(n+1));for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(g.fr[j*n+i]>=th){act[j*(n+1)+i]=act[j*(n+1)+i+1]=act[(j+1)*(n+1)+i]=act[(j+1)*(n+1)+i+1]=1}
  let na=0;const rd=Math.max(1*dpr,Math.min(3.2*dpr,s*0.13));x.fillStyle='#b06cff';for(let j=0;j<=n;j++)for(let i=0;i<=n;i++)if(act[j*(n+1)+i]){na++;if(s>=4*dpr){x.beginPath();x.arc(ox+i*s,oy+j*s,rd,0,7);x.fill()}}g.na=na}
 if(hi>=0){const i=hi%n,j=(hi/n)|0,q=Math.round(Math.sqrt(P.np)),X0=ox+i*s,Y0=oy+j*s;x.strokeStyle='#7fe0ff';x.lineWidth=2*dpr;x.strokeRect(X0,Y0,s,s);
  if(q*q===P.np&&s/q>=3*dpr){x.lineWidth=dpr;x.beginPath();for(let k=1;k<q;k++){x.moveTo(X0+k*s/q,Y0);x.lineTo(X0+k*s/q,Y0+s);x.moveTo(X0,Y0+k*s/q);x.lineTo(X0+s,Y0+k*s/q)}x.stroke()}}
 x.fillStyle='#fff';x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`${n} × ${n} subapertures · ${nv} valid · ${g.na} actuators`,8*dpr,14*dpr);x.textAlign='right';x.fillStyle='#ccc';x.fillText(`DM Ø ${f3(P.dm)} mm`,W-8*dpr,H-6*dpr);x.textAlign='left';
 const N3=R.N3,tot=sf*N3;
 $('ph-gc').textContent=`Pupil image on a ${f3(P.dm)} mm DM: pitch ${f3(P.dm/n)} mm on the DM, ${f3(R.D/n*100)} cm on M1 (D = ${R.D} m, magnification ${f3(R.D*1000/P.dm)}). Yellow: valid subapertures (illuminated fraction ≥ ${+(th*100).toFixed(1)} %), brighter when fully lit; grey: rejected. Purple: actuators in Fried geometry, at the corners of the valid subapertures. Turquoise: one subaperture${Math.round(Math.sqrt(P.np))**2===P.np?` and its ${P.np} pixels`:''}.`;
 $('ph-gkf').innerHTML=[['Valid subapertures',String(nv),`${nf} fully lit, ${nv-nf} partial`],['Actuators (Fried)',String(g.na),`pitch ${f3(P.dm/n)} mm on the DM`],['DM to M1 magnification',`× ${f3(R.D*1000/P.dm)}`,`${f3(R.D/n*100)} cm per subaperture on M1`],['Pixels read per frame',big(nv*P.np),`${P.np} per subaperture`],['Photons per frame, all valid',sup(big(tot)),'partial ones weighted by their area'],['Photons per second, all valid',sup(big(tot*P.f)),`at ${f3(P.f)} Hz`]].map(k=>`<div><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('')}
function upd(){compute();if(!P.atmC)R.T1=atmModel(1);save();window.PHB={R,P,airmass};document.dispatchEvent(new Event('phb-update'));kf();drawTr();drawAtm();drawSp();cascade();mtab();optVals();drawGeo();
 $('ph-Trow').hidden=P.sp!=='bb';$('ph-qcrow').hidden=P.qe!=='const'||!!P.qeC;
 $('ph-atmC').hidden=!P.atmC;$('ph-optC').hidden=!P.optC;$('ph-qeC').hidden=!P.qeC;
 for(const id of['ph-wR','ph-wN','ph-aR','ph-aN','ph-site'])$(id).disabled=!!P.atmC;$('ph-Xs').textContent=`Airmass X = ${R.X.toFixed(3)} (Kasten–Young)${P.atmC?', not used with a loaded curve':''}.`;
 $('ph-atmS').textContent=P.atmC?`Loaded: ${P.atmN}, ${P.atmC.length} points, ${f3(P.atmC[0][0])}–${f3(P.atmC[P.atmC.length-1][0])} µm (zero outside). Airmass, PWV and aerosols no longer apply.`:'Two columns, λ and T (µm or nm, fraction or %), for example a curve saved from ESO SkyCalc. It replaces the model.';
 $('ph-optS').textContent=P.optC?`Measured curve: ${P.optN}, ${P.optC.length} points, multiplies the elements above.`:'Per surface: Al, protected Ag and Au mirrors, AR-coated (99 %) or bare glass (96 %) surfaces; Constant for a filter, a dichroic or a beam splitter. The count is a power.';
 $('ph-qeS').textContent=P.qeC?`Loaded: ${P.qeN}, ${P.qeC.length} points (zero outside).`:'Typical curve shapes; check your detector data or load a curve.'}

// ---------- CSV loading ----------
function parseCurve(txt){const pts=[];for(const line of txt.split(/\r?\n/)){if(/^\s*[#%;!]/.test(line))continue;const v=line.trim().split(/[\s,;]+/).map(Number);if(v.length>=2&&isFinite(v[0])&&isFinite(v[1]))pts.push([v[0],v[1]])}
 if(pts.length<2)throw new Error('fewer than two numeric rows');pts.sort((a,b)=>a[0]-b[0]);
 const lm=pts[pts.length>>1][0];const sl=lm>50?1e-3:lm>0.05?1:1e3;let tm=0;for(const p of pts)tm=Math.max(tm,p[1]);const st=tm>1.5?0.01:1;
 let q=pts.map(p=>[p[0]*sl,Math.max(0,p[1]*st)]);if(q.length>3000){const k=Math.ceil(q.length/3000);const r=[];for(let i=0;i<q.length;i+=k){let a=0,b=0,c=0;for(let j=i;j<Math.min(q.length,i+k);j++){a+=q[j][0];b+=q[j][1];c++}r.push([a/c,b/c])}q=r}
 return q.map(p=>[+p[0].toFixed(5),+p[1].toFixed(5)])}
let target=null;
for(const[b,k]of[['ph-atmL','atm'],['ph-optL','opt'],['ph-qeL','qe']])$(b).addEventListener('click',()=>{target=k;$('ph-file').click()});
$('ph-file').addEventListener('change',e=>{const f=e.target.files&&e.target.files[0];e.target.value='';if(!f||!target)return;const rd=new FileReader();rd.onload=()=>{try{const c=parseCurve(String(rd.result));P[target+'C']=c;P[target+'N']=f.name;upd()}catch(err){$(target==='atm'?'ph-atmS':target==='opt'?'ph-optS':'ph-qeS').textContent=`Could not read ${f.name}: ${err.message}.`}};rd.readAsText(f)});
$('ph-atmC').addEventListener('click',()=>{P.atmC=null;P.atmN='';upd()});$('ph-optC').addEventListener('click',()=>{P.optC=null;P.optN='';upd()});$('ph-qeC').addEventListener('click',()=>{P.qeC=null;P.qeN='';upd()});

// ---------- controls ----------
$('ph-b0').innerHTML=BANDS.map(b=>`<option>${b[0]}</option>`).join('');
$('ph-band').innerHTML=WB.map(b=>`<option value="${b[0]}">${b.length>2||b[0]==='custom'?b[1]:`${b[1]}, ${bandEdges(b[0]).map(v=>v.toFixed(2)).join('–')} µm`}</option>`).join('');
const pairs=[['T','ph-TR','ph-TN'],['pwv','ph-wR','ph-wN'],['aer','ph-aR','ph-aN'],['qc','ph-qcR','ph-qcN']];
const simple=[['m','ph-m'],['ron','ph-ron'],['dm','ph-dm'],['eps','ph-eps'],['ns','ph-ns'],['np','ph-np'],['vt','ph-vt'],['tg','ph-tg']];
const sels=[['b0','ph-b0'],['sys','ph-sys'],['sp','ph-sp'],['site','ph-site'],['qe','ph-qe'],['F','ph-F']];
function sync(){for(const[k,r,n]of pairs){$(r).value=P[k];$(n).value=P[k]}for(const[k,id]of simple)$(id).value=P[k];for(const[k,id]of sels)$(id).value=String(P[k]);
 $('ph-band').value=P.band;$('ph-l1').value=P.l1;$('ph-l2').value=P.l2;$('ph-fR').value=Math.log10(P.f);$('ph-fN').value=P.f;optList()}
for(const[k,r,n]of pairs)for(const id of[r,n])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!isFinite(v)||v<0)return;P[k]=v;$(id===r?n:r).value=v;upd()});
for(const[k,id]of simple)$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!isFinite(v))return;if(k!=='m'&&v<0)return;if((k==='dm'||k==='ns'||k==='np'||k==='tg'||k==='vt')&&v<=0)return;if(k==='vt'&&v>100)return;if(k==='eps'&&v>=0.95)return;P[k]=k==='ns'||k==='np'?Math.max(1,Math.round(v)):v;upd()});
for(const[k,id]of sels)$(id).addEventListener('change',e=>{P[k]=k==='F'?+e.target.value:e.target.value;if(k==='qe'&&P.qeC){P.qeC=null;P.qeN=''}upd()});
$('ph-band').addEventListener('change',e=>{P.band=e.target.value;const ed=bandEdges(P.band);if(ed){P.l1=ed[0];P.l2=ed[1];$('ph-l1').value=P.l1;$('ph-l2').value=P.l2}upd()});
for(const id of['ph-l1','ph-l2'])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!isFinite(v)||v<L0||v>L1)return;P[id==='ph-l1'?'l1':'l2']=v;P.band='custom';$('ph-band').value='custom';upd()});
$('ph-fR').addEventListener('input',e=>{P.f=+(10**+e.target.value).toPrecision(3);$('ph-fN').value=P.f;upd()});
$('ph-fN').addEventListener('input',e=>{const v=num(e.target.value);if(!isFinite(v)||v<=0)return;P.f=v;$('ph-fR').value=Math.log10(v);upd()});
$('ph-opt').addEventListener('input',e=>{const row=e.target.closest('.oprow');if(!row)return;const o=P.opt[+row.dataset.i],k=e.target.dataset.k;if(k==='n'){const v=num(e.target.value);if(isFinite(v)&&v>=0){o.n=v;upd()}}else if(k==='v'){const v=num(e.target.value);if(isFinite(v)&&v>=0&&v<=100){o.v=v;upd()}}});
$('ph-opt').addEventListener('change',e=>{const row=e.target.closest('.oprow');if(!row||e.target.dataset.k!=='t')return;const o=P.opt[+row.dataset.i];o.t=e.target.value;if(o.t==='const'&&!(o.v>0))o.v=90;compute();optList();upd()});
$('ph-opt').addEventListener('click',e=>{const b=e.target.closest('button[data-k=x]');if(!b)return;P.opt.splice(+b.closest('.oprow').dataset.i,1);compute();optList();upd()});
$('ph-oadd').addEventListener('click',()=>{P.opt.push({t:'ag',n:1,v:100});compute();optList();upd()});
$('ph-rst').addEventListener('click',()=>{P=JSON.parse(JSON.stringify(DEF));sync();upd()});
const mir=(mine,theirs)=>{$(mine).addEventListener('input',e=>{const t=$(theirs);t.value=e.target.value;t.dispatchEvent(new Event('input'))});$(theirs).addEventListener('input',()=>{if(document.activeElement!==$(mine))$(mine).value=$(theirs).value;GEO=null;upd()})};
for(const id of['s-D','s-z'])$(id).addEventListener('input',()=>{GEO=null;setTimeout(upd,0)});
document.addEventListener('bud-update',mtab);
sync();upd();
{const ro=new ResizeObserver(()=>{drawTr();drawAtm();drawSp();drawGeo()});ro.observe($('ph-tr'));ro.observe($('ph-sp2'));ro.observe($('ph-geo'))}
}
