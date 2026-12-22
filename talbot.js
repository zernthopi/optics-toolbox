{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI;
const f3=v=>{const a=Math.abs(v);return!isFinite(v)?'–':a===0?'0':a>=1000?v.toFixed(0):a>=100?v.toFixed(1):a>=10?v.toFixed(2):a>=0.01?v.toFixed(3):v.toExponential(2)};
const pc=v=>{const p=100*v;return!isFinite(p)?'–':p<0.01?'< 0.01 %':(p>=10?p.toFixed(1):p>=1?p.toFixed(2):p.toFixed(3))+' %'};
const len=m=>{const a=Math.abs(m);return a>=1?f3(m)+' m':a>=1e-3?f3(m*1e3)+' mm':f3(m*1e6)+' µm'};
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const FONT='UIsym,KaTeX_Main,serif',num=v=>parseFloat(String(v).replace(',','.'));
function fft1(re,im,n,inv){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=(inv?2:-2)*PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=s+k,b=a+h,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}
 if(inv)for(let i=0;i<n;i++){re[i]/=n;im[i]/=n}}
const nice=(span,n)=>{const r=span/Math.max(1,n),p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p};
const seeded=s=>()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};

// ================= Talbot carpet =================
const CDEF={p:20,lam:0.633,ty:'amp',d:0.5,f:0.5,zx:2,par:true};
let C={...CDEF};try{const s=JSON.parse(localStorage.getItem('optTC1')||'null');if(s)C={...C,...s}}catch(e){}
const csave=()=>{try{localStorage.setItem('optTC1',JSON.stringify(C))}catch(e){}};
function gprof(){const r=$('tc-drow');if(r)r.hidden=C.ty==='sin';const s=$('tc-prof');if(!s)return;const W=240,H=48,y0=38,y1=8;s.setAttribute('viewBox','0 0 240 48');s.setAttribute('preserveAspectRatio','none');let d='';const n=200;for(let i=0;i<=n;i++){const u=2*i/n,fr=u%1,open=Math.abs(fr-0.5)<C.d/2;let v;if(C.ty==='amp')v=open?1:0;else if(C.ty==='ph')v=open?Math.min(1,C.f/1):0;else v=0.5+0.5*Math.cos(TAU*fr)*Math.min(1,C.f);d+=(i?'L':'M')+(4+u/2*(W-8)).toFixed(1)+','+(y0-(y0-y1)*v).toFixed(1)}
 s.innerHTML=`<path d="${d}" fill="none" stroke="${C.ty==='amp'?'#ffd21f':'#b06cff'}" stroke-width="1.8"/><text x="6" y="46" style="font-size:9px;fill:#a3a39e">${C.ty==='amp'?'transmission, 2 periods':'phase, 2 periods'}</text>`}
function carpet(){gprof();const c=$('tc-car');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),N=128,Nz=Math.min(640,Math.max(200,Math.round(w/dpr))),p=C.p,lam=C.lam,zT=2*p*p/lam,zm=C.zx*zT;
 const r0=new Float64Array(N),i0=new Float64Array(N),ph=C.f*PI;
 for(let i=0;i<N;i++){const u=(i+0.5)/N,open=Math.abs(u-0.5)<C.d/2;if(C.ty==='amp'){r0[i]=open?1:0}else if(C.ty==='ph'){r0[i]=open?Math.cos(ph):1;i0[i]=open?Math.sin(ph):0}else{const a=ph*Math.cos(TAU*u);r0[i]=Math.cos(a);i0[i]=Math.sin(a)}}
 fft1(r0,i0,N,false);
 const img=new Float32Array(Nz*2*N),re=new Float64Array(N),im=new Float64Array(N);let mx=0;
 for(let q=0;q<Nz;q++){const z=(q+0.5)/Nz*zm;for(let m=0;m<N;m++){const k=m<N/2?m:m-N,fx=k/p;let phi,ev=false;if(C.par)phi=-PI*lam*z*fx*fx;else{const s=1/(lam*lam)-fx*fx;if(s<0){ev=true;phi=0}else phi=TAU*z*(Math.sqrt(s)-1/lam)}
   if(ev){re[m]=0;im[m]=0}else{const cs=Math.cos(phi),sn=Math.sin(phi);re[m]=r0[m]*cs-i0[m]*sn;im[m]=r0[m]*sn+i0[m]*cs}}
  fft1(re,im,N,true);for(let i=0;i<N;i++){const v=re[i]*re[i]+im[i]*im[i];img[q*2*N+i]=img[q*2*N+i+N]=v;if(v>mx)mx=v}}
 const m={l:52*dpr,r:12*dpr,t:10*dpr,b:34*dpr},W=w-m.l-m.r,H=h-m.t-m.b,o=document.createElement('canvas');o.width=Nz;o.height=2*N;const ox=o.getContext('2d'),id=ox.createImageData(Nz,2*N);
 for(let q=0;q<Nz;q++)for(let i=0;i<2*N;i++){const cl=inf(Math.sqrt(img[q*2*N+i]/mx)),d=4*(i*Nz+q);id.data[d]=cl[0];id.data[d+1]=cl[1];id.data[d+2]=cl[2];id.data[d+3]=255}
 ox.putImageData(id,0,0);x.fillStyle='#000';x.fillRect(0,0,w,h);x.imageSmoothingEnabled=true;x.drawImage(o,m.l,m.t,W,H);
 const X=z=>m.l+z/zm*W;x.font=`${12*dpr}px ${FONT}`;x.textAlign='center';
 for(let k=1;k<=Math.floor(C.zx*4+1e-9);k++){const z=k*zT/4,full=k%4===0,half=k%2===0;x.strokeStyle=full?'rgba(255,255,255,.85)':half?'rgba(255,210,31,.8)':'rgba(176,108,255,.7)';x.setLineDash(full?[]:[5*dpr,4*dpr]);x.lineWidth=1.3*dpr;x.beginPath();x.moveTo(X(z),m.t);x.lineTo(X(z),m.t+H);x.stroke();x.setLineDash([]);
  if(W/(C.zx*4)>34*dpr){x.fillStyle=x.strokeStyle;x.fillText(full?`${k/4} z_T`:half?`${k/4} z_T`:`${k}/4`,X(z),m.t+14*dpr)}}
 const zu=zT>=1e6?['m',1e-6]:zT>=1e3?['mm',1e-3]:['µm',1],st=nice(zm*zu[1],6);x.fillStyle='#ccc';for(let t=0;t<=zm*zu[1]+1e-9;t+=st)x.fillText(`${+t.toPrecision(4)}`,X(t/zu[1]),h-m.b+16*dpr);x.fillText(`z (${zu[0]})`,m.l+W/2,h-4*dpr);
 x.textAlign='right';for(const f of[0,0.5,1,1.5,2])x.fillText(f===0?'0':`${f}p`,m.l-6*dpr,m.t+H-f/2*H+4*dpr);x.textAlign='left';
 $('tc-cap').textContent=`z_T = 2p²/λ = ${len(zT*1e-6)}. Self-image at z_T; shifted by half a period at z_T/2 (yellow); at z_T/4 (purple) a binary grating shows a doubled pattern and a phase grating its strongest intensity contrast.${C.par?' Fresnel propagation: the revival is exact.':' Exact angular spectrum: high orders slip and the revival is not perfect for p close to λ.'}`}
const cpairs=[['p','tc-pR','tc-pN'],['lam','tc-lR','tc-lN'],['d','tc-dR','tc-dN'],['f','tc-fR','tc-fN'],['zx','tc-zR','tc-zN']];
let cp=0;const cUpd=()=>{csave();if(!cp)cp=requestAnimationFrame(()=>{cp=0;carpet()})};
for(const[k,r,n]of cpairs){$(r).value=C[k];$(n).value=C[k];for(const id of[r,n])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0)&&!(k==='f'&&v===0))return;C[k]=v;$(id===r?n:r).value=v;cUpd()})}
$('tc-ty').value=C.ty;$('tc-ty').addEventListener('change',e=>{C.ty=e.target.value;cUpd()});$('tc-par').checked=C.par;$('tc-par').addEventListener('change',e=>{C.par=e.target.checked;cUpd()});
carpet();new ResizeObserver(()=>carpet()).observe($('tc-car'));

// ================= Defect leaving the pupil =================
const DDEF={sh:'sin',P:2.5,a:10,lam:1.65,c:15,thr:1,zm:null,zs:null,ref:true};
let D={...DDEF};try{const s=JSON.parse(localStorage.getItem('optTD1')||'null');if(s)D={...D,...s}}catch(e){}
const dsave=()=>{try{localStorage.setItem('optTD1',JSON.stringify(D))}catch(e){}};
const NX=2048,NPER=16;
// lengths in mm inside the computation; distances shown in m
const zAuto=()=>D.P*D.P/(D.lam*1e-3)*1e-3;// P²/λ in m
const zMax=()=>D.zm>0?D.zm:zAuto();
function surface(){const L=NPER*D.P,s=new Float64Array(NX),c=Math.min(0.9,Math.max(0.01,D.c/100));
 if(D.sh==='sin'){for(let i=0;i<NX;i++)s[i]=D.a*Math.cos(TAU*(i/NX)*NPER)}
 else if(D.sh==='poke'){for(let i=0;i<NX;i++){let u=(i/NX-0.5)*NPER;s[i]=D.a*(Math.exp(Math.log(c)*u*u)+Math.exp(Math.log(c)*(u-NPER)**2)+Math.exp(Math.log(c)*(u+NPER)**2))}}
 else{const r=seeded(777),cmd=[];for(let k=0;k<NPER;k++)cmd.push(D.a*(2*r()-1));for(let i=0;i<NX;i++){const u=(i/NX)*NPER;let v=0;for(let k=0;k<NPER;k++)for(const sh of[-NPER,0,NPER]){const d=u-(k+0.5)-sh;v+=cmd[k]*Math.exp(Math.log(c)*d*d)}s[i]=v}}
 return{s,L}}
let RES=null;
function dCompute(){const{s,L}=surface(),lmm=D.lam*1e-3,k=(D.ref?2:1)*TAU/(D.lam*1000),r0=new Float64Array(NX),i0=new Float64Array(NX);
 for(let i=0;i<NX;i++){r0[i]=Math.cos(k*s[i]);i0[i]=Math.sin(k*s[i])}fft1(r0,i0,NX,false);
 const zm=zMax(),Nz=360,M=256,xw=3,i1=Math.round(NX/2-xw/NPER*NX),i2=Math.round(NX/2+xw/NPER*NX),car=new Float32Array(Nz*M),con=new Float64Array(Nz),zs=new Float64Array(Nz);
 const re=new Float64Array(NX),im=new Float64Array(NX),prop=z=>{const zmm=z*1000;for(let m=0;m<NX;m++){const kk=m<NX/2?m:m-NX,fx=kk/L,sq=1/(lmm*lmm)-fx*fx;if(sq<0){re[m]=0;im[m]=0;continue}const ph=TAU*zmm*(Math.sqrt(sq)-1/lmm),cs=Math.cos(ph),sn=Math.sin(ph);re[m]=r0[m]*cs-i0[m]*sn;im[m]=r0[m]*sn+i0[m]*cs}fft1(re,im,NX,true);const I=new Float64Array(NX);for(let i=0;i<NX;i++)I[i]=re[i]*re[i]+im[i]*im[i];return I};
 let cmax=0;for(let q=0;q<Nz;q++){const z=q/(Nz-1)*zm;zs[q]=z;const I=prop(z);let lo=Infinity,hi=-Infinity;for(let i=0;i<NX;i++){lo=Math.min(lo,I[i]);hi=Math.max(hi,I[i])}con[q]=(hi-lo)/(hi+lo);cmax=Math.max(cmax,con[q]);for(let t=0;t<M;t++){car[q*M+t]=I[Math.round(i1+(i2-i1)*t/(M-1))]}}
 const thr=D.thr/100;let zth=NaN;for(let q=1;q<Nz;q++)if(con[q]>=thr){const a=con[q-1],b=con[q];zth=zs[q-1]+(zs[q]-zs[q-1])*(thr-a)/(b-a||1);break}
 RES={car,con,zs,Nz,M,zm,cmax,zth,prop,xw,phi0:k*D.a}}
function dCarpet(){const c=$('td-car');if(!c.clientWidth||!RES)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),{car,Nz,M,zm,zth}=RES,m={l:52*dpr,r:12*dpr,t:10*dpr,b:34*dpr},W=w-m.l-m.r,H=h-m.t-m.b;
 let lo=Infinity,hi=-Infinity;for(const v of car){lo=Math.min(lo,v);hi=Math.max(hi,v)}const span=Math.max(1e-9,Math.max(hi-1,1-lo));
 const o=document.createElement('canvas');o.width=Nz;o.height=M;const ox=o.getContext('2d'),id=ox.createImageData(Nz,M);
 for(let q=0;q<Nz;q++)for(let t=0;t<M;t++){const v=(car[q*M+t]-1)/span,cl=inf(0.5+0.5*v),d=4*((M-1-t)*Nz+q);id.data[d]=cl[0];id.data[d+1]=cl[1];id.data[d+2]=cl[2];id.data[d+3]=255}
 ox.putImageData(id,0,0);x.fillStyle='#000';x.fillRect(0,0,w,h);x.imageSmoothingEnabled=true;x.drawImage(o,m.l,m.t,W,H);
 const X=z=>m.l+z/zm*W,zq=zAuto()/2;x.lineWidth=1.6*dpr;
 if(zq<=zm){x.strokeStyle='#ffd21f';x.setLineDash([6*dpr,4*dpr]);x.beginPath();x.moveTo(X(zq),m.t);x.lineTo(X(zq),m.t+H);x.stroke();x.setLineDash([])}
 if(isFinite(zth)){x.strokeStyle='#fff';x.beginPath();x.moveTo(X(zth),m.t);x.lineTo(X(zth),m.t+H);x.stroke()}
 const zsel=selZ();x.strokeStyle='#7fe0ff';x.beginPath();x.moveTo(X(zsel),m.t);x.lineTo(X(zsel),m.t+H);x.stroke();
 const[uu,uf]=zm>=1?['m',1]:zm>=1e-3?['mm',1e3]:['µm',1e6],st=nice(zm*uf,6);x.fillStyle='#ccc';x.font=`${12*dpr}px ${FONT}`;x.textAlign='center';for(let t=0;t<=zm*uf+1e-9;t+=st)x.fillText(`${+t.toPrecision(4)}`,X(t/uf),h-m.b+16*dpr);x.fillText(`distance from the defect (${uu})`,m.l+W/2,h-4*dpr);
 x.textAlign='right';for(let f=-3;f<=3;f++)x.fillText(f===0?'0':`${f}P`,m.l-6*dpr,m.t+H/2-f/(2*RES.xw)*H+4*dpr);x.textAlign='left';
 x.fillStyle='#fff';x.fillText(`colour: intensity, ±${pc(span)} around the mean`,m.l+8*dpr,m.t+16*dpr);DM.map={l:m.l/dpr,W:W/dpr,zm}}
const DM={};
function selZ(){const zm=RES?RES.zm:zMax();let z=D.zs;if(typeof z!=='number'||!(z>=0))z=isFinite(RES&&RES.zth)?RES.zth:zAuto()/2;return Math.max(0,Math.min(zm,z))}
function dCon(){const s=$('td-con'),W=s.clientWidth,H=s.clientHeight;if(!W||!RES)return;const{con,zs,Nz,zm,zth,phi0}=RES,m={l:58,r:14,t:16,b:34},thr=D.thr/100,an=D.sh==='sin';
 const ymax=Math.max(thr*1.4,RES.cmax*1.12,1e-6),X=z=>m.l+z/zm*(W-m.l-m.r),Y=v=>m.t+(1-v/ymax)*(H-m.t-m.b);
 let h='';const sy=nice(ymax,5);for(let v=0;v<=ymax+1e-12;v+=sy)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${+(100*v).toPrecision(3)} %</text>`;
 const[uu,uf]=zm>=1?['m',1]:zm>=1e-3?['mm',1e3]:['µm',1e6],st=nice(zm*uf,6);for(let t=0;t<=zm*uf+1e-9;t+=st)h+=`<text x="${X(t/uf)}" y="${H-m.b+16}" text-anchor="middle">${+t.toPrecision(4)}</text>`;h+=`<text x="${(m.l+W-m.r)/2}" y="${H-3}" text-anchor="middle">distance (${uu})</text>`;
 h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(thr)}" y2="${Y(thr)}" stroke="#ff6b6b" stroke-width="1.6" stroke-dasharray="6 4"/><text class="lb" x="${m.l+6}" y="${Y(thr)-6}" style="fill:#ff6b6b">threshold ${D.thr} %</text>`;
 if(an){let a='';for(let i=0;i<=300;i++){const z=i/300*zm,v=Math.abs(2*phi0*Math.sin(PI*D.lam*1e-3*z*1000/(D.P*D.P)));a+=(i?'L':'M')+X(z).toFixed(1)+','+Y(Math.min(v,ymax*1.2)).toFixed(1)}h+=`<path d="${a}" fill="none" stroke="var(--mut)" stroke-width="1.4" stroke-dasharray="5 4"/>`}
 h+=`<path d="${Array.from(con,(v,q)=>(q?'L':'M')+X(zs[q]).toFixed(1)+','+Y(v).toFixed(1)).join('')}" fill="none" stroke="var(--acc)" stroke-width="2.2"/>`;
 if(isFinite(zth))h+=`<line x1="${X(zth)}" x2="${X(zth)}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-width="1.4"/><circle cx="${X(zth)}" cy="${Y(thr)}" r="5" fill="#fff"/><text class="lb" x="${X(zth)+7}" y="${Y(thr)+18}" style="fill:#fff">${len(zth)}</text>`;
 const zsel=selZ();h+=`<line x1="${X(zsel)}" x2="${X(zsel)}" y1="${m.t}" y2="${H-m.b}" stroke="#7fe0ff" stroke-width="1.4"/>`;
 h+=`<text class="lb" x="${W-m.r}" y="${m.t+12}" text-anchor="end"><tspan style="fill:var(--acc)">computed (Michelson contrast)</tspan>${an?'   <tspan style="fill:var(--mut)">small phase: 2φ₀|sin(πλz/P²)|</tspan>':''}</text>`;s.innerHTML=h}
function dPro(){const s=$('td-pro'),W=s.clientWidth,H=s.clientHeight;if(!W||!RES)return;const z=selZ(),I=RES.prop(z),m={l:58,r:14,t:16,b:34},xw=RES.xw,i1=Math.round(NX/2-xw/NPER*NX),i2=Math.round(NX/2+xw/NPER*NX);
 let lo=Infinity,hi=-Infinity;for(let i=i1;i<=i2;i++){lo=Math.min(lo,I[i]);hi=Math.max(hi,I[i])}const sp=Math.max(D.thr/100*1.3,hi-1,1-lo,1e-6),X=u=>m.l+(u+xw)/(2*xw)*(W-m.l-m.r),Y=v=>m.t+(1-(v-(1-sp))/(2*sp))*(H-m.t-m.b);
 let h='';const sy=nice(2*sp,4);for(let v=-Math.floor(sp/sy)*sy;v<=sp+1e-12;v+=sy)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(1+v)}" y2="${Y(1+v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(1+v)+4}" text-anchor="end">${v>=0?'+':''}${+(100*v).toPrecision(3)} %</text>`;
 for(let f=-xw;f<=xw;f++)h+=`<text x="${X(f)}" y="${H-m.b+16}" text-anchor="middle">${f===0?'0':f+'P'}</text>`;h+=`<text x="${(m.l+W-m.r)/2}" y="${H-3}" text-anchor="middle">position across the beam (P = ${D.P} mm)</text>`;
 const t=D.thr/100;h+=`<rect x="${m.l}" y="${Y(1+t)}" width="${W-m.l-m.r}" height="${Y(1-t)-Y(1+t)}" fill="rgba(255,107,107,.10)"/>`;
 let p='';for(let i=i1;i<=i2;i++){const u=(i/NX-0.5)*NPER;p+=(i>i1?'L':'M')+X(u).toFixed(1)+','+Y(I[i]).toFixed(1)}h+=`<path d="${p}" fill="none" stroke="#7fe0ff" stroke-width="2"/>`;
 const{s:surf}=surface();let sm=0;for(const v of surf)sm=Math.max(sm,Math.abs(v));if(sm>0){let q='';for(let i=i1;i<=i2;i+=2){const u=(i/NX-0.5)*NPER;q+=(i>i1?'L':'M')+X(u).toFixed(1)+','+(m.t+(H-m.t-m.b)*(0.5-0.42*surf[i]/sm)).toFixed(1)}h+=`<path d="${q}" fill="none" stroke="var(--blue)" stroke-width="1.2" opacity=".6" stroke-dasharray="3 3"/>`}
 h+=`<text class="lb" x="${W-m.r}" y="${m.t+12}" text-anchor="end"><tspan style="fill:#7fe0ff">intensity at ${len(z)}</tspan>   <tspan style="fill:var(--blue)">defect shape (scaled)</tspan>   <tspan style="fill:#ff6b6b">±threshold</tspan></text>`;
 s.innerHTML=h;$('td-ph').textContent=`Intensity across the beam at z = ${len(z)}`}
function dKf(){if(!RES)return;const{phi0,zth,cmax,zm}=RES,lam=D.lam*1e-6,P=D.P*1e-3,zT=2*P*P/lam,thr=D.thr/100,z=selZ(),Iz=RES.prop(z);let lo=Infinity,hi=-Infinity;for(const v of Iz){lo=Math.min(lo,v);hi=Math.max(hi,v)}
 const an=D.sh==='sin'?(thr<=2*phi0?P*P/(PI*lam)*Math.asin(thr/(2*phi0)):Infinity):NaN;
 const K=[['Phase amplitude φ₀',`${f3(phi0)} rad`,`${f3(phi0/TAU)} λ ${D.ref?'(2 × surface)':''}`],['Talbot length 2P²/λ',len(zT),`P = ${D.P} mm, λ = ${D.lam} µm`],['P²/2λ (quarter Talbot)',len(zT/4),D.sh==='sin'?`sinusoid peaks here at 2φ₀ = ${pc(2*phi0)}`:'contrast peak of the pitch period'],['Max contrast in view',pc(cmax),`over 0 – ${len(zm)}`],
  ['Threshold first reached',isFinite(zth)?len(zth):'not in view',D.sh==='sin'?(isFinite(an)?`analytic ${len(an)}`:'analytic: never (2φ₀ below threshold)'):'computed'],['In Talbot lengths',isFinite(zth)?f3(zth/zT)+' z_T':'–','zth / (2P²/λ)'],['Contrast at the selected plane',pc((hi-lo)/(hi+lo)),`z = ${len(z)}`],['Fresnel number P²/λz',z>0?(P*P/(lam*z)>=1e4?(P*P/(lam*z)).toExponential(1):f3(P*P/(lam*z))):'∞',z>0&&P*P/(lam*z)<2?'≈ 1 or less: far field of one pitch':'≫ 1: still close to the pupil']];
 $('td-kf').innerHTML=K.map((r,i)=>`<div class="${i===4?'hot':''}"><span>${r[0]}</span><b class="num">${r[1]}</b><span>${r[2]}</span></div>`).join('')}
const dpairs=[['P','td-PR','td-PN'],['a','td-aR','td-aN'],['lam','td-lR','td-lN'],['c','td-cR','td-cN'],['thr','td-tR','td-tN']];
function dSync(){for(const[k,r,n]of dpairs){$(r).value=D[k];if(document.activeElement!==$(n))$(n).value=D[k]}const zm=zMax(),za=zAuto();$('td-zR').max=+(Math.max(4*za,zm)).toPrecision(3);$('td-zR').min=+(za/50).toPrecision(3);$('td-zR').step=+(za/500).toPrecision(3);$('td-zR').value=zm;if(document.activeElement!==$('td-zN'))$('td-zN').value=+zm.toPrecision(4);
 $('td-sh').value=D.sh;$('td-ref').checked=D.ref;$('td-ah').textContent=D.sh==='sin'?'Semi-amplitude of the surface sinusoid.':D.sh==='poke'?'Height of the poked actuator.':'Each actuator gets a random height within ±this value.'}
let dp=0,heavy=false;function dUpd(full){dsave();dSync();if(full)heavy=true;if(!dp)dp=requestAnimationFrame(()=>{dp=0;if(heavy||!RES){dCompute();heavy=false}dCarpet();dCon();dPro();dKf()})}
for(const[k,r,n]of dpairs)for(const id of[r,n])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>=0)||(k!=='a'&&v<=0))return;D[k]=v;if(k==='P'||k==='lam'){D.zm=null;D.zs=null}dUpd(k!=='thr'||true)});
for(const id of['td-zR','td-zN'])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(v>0){D.zm=v;dUpd(true)}});
$('td-sh').addEventListener('change',e=>{D.sh=e.target.value;D.zs=null;dUpd(true)});$('td-ref').addEventListener('change',e=>{D.ref=e.target.checked;dUpd(true)});
{const c=$('td-car');c.style.cursor='ew-resize';c.style.touchAction='none';let dn=false;const set=e=>{if(!DM.map)return;const b=c.getBoundingClientRect(),f=(e.clientX-b.left-DM.map.l)/DM.map.W;D.zs=Math.max(0,Math.min(1,f))*DM.map.zm;dUpd(false)};
 c.addEventListener('pointerdown',e=>{dn=true;c.setPointerCapture(e.pointerId);set(e)});c.addEventListener('pointermove',e=>{if(dn)set(e)});c.addEventListener('pointerup',()=>dn=false);c.addEventListener('pointercancel',()=>dn=false)}
dSync();dUpd(true);
{const ro=new ResizeObserver(()=>dUpd(false));for(const id of['td-car','td-con','td-pro'])ro.observe($(id))}
}
