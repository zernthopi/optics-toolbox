{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI;
const f3=v=>{const a=Math.abs(v);return!isFinite(v)?'–':a===0?'0':a>=1000?v.toFixed(0):a>=100?v.toFixed(1):a>=10?v.toFixed(2):a>=0.01?v.toFixed(3):v.toExponential(2)};
const pc=v=>{const p=100*v;return p<0.1?'< 0.1 %':p>=99.95?'100 %':(p>=10?p.toFixed(1):p.toFixed(2))+' %'};
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
// diverging: purple (negative) - black - yellow (positive)
const div=t=>{t=Math.max(-1,Math.min(1,t));const a=Math.abs(t)**0.8;return t<0?[176*a+8*(1-a),108*a+8*(1-a),255*a+8*(1-a)]:[255*a+8*(1-a),210*a+8*(1-a),31*a+8*(1-a)]};
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const FONT='UIsym,KaTeX_Main,serif';
function fft1(re,im,o,st,n,inv){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){const a=o+i*st,c=o+j*st;let t=re[a];re[a]=re[c];re[c]=t;t=im[a];im[a]=im[c];im[c]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=(inv?2:-2)*PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=o+(s+k)*st,b=o+(s+k+h)*st,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
const J0=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return(57568490574+y*(-13362590354+y*(651619640.7+y*(-11214424.18+y*(77392.33017+y*-184.9052456)))))/(57568490411+y*(1029532985+y*(9494680.718+y*(59272.64853+y*(267.8532712+y)))))}
 const z=8/ax,y=z*z,xx=ax-0.785398164,a1=1+y*(-0.1098628627e-2+y*(0.2734510407e-4+y*(-0.2073370639e-5+y*0.2093887211e-6))),a2=-0.1562499995e-1+y*(0.1430488765e-3+y*(-0.6911147651e-5+y*(0.7621095161e-6-y*0.934935152e-7)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)};
const J1=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return x*(72362614232+y*(-7895059235+y*(242396853.1+y*(-2972611.439+y*(15704.4826+y*-30.16036606)))))/(144725228442+y*(2300535178+y*(18583304.74+y*(99447.43394+y*(376.9991397+y)))))}
 const z=8/ax,y=z*z,xx=ax-2.356194491,a1=1+y*(0.183105e-2+y*(-0.3516396496e-4+y*(0.2457520174e-5-y*0.240337019e-6))),a2=0.04687499995+y*(-0.2002690873e-3+y*(0.8449199096e-5+y*(-0.88228987e-6+y*0.105787412e-6)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)*(x<0?-1:1)};
const seeded=s=>()=>{s|=0;s=s+0x6D2B79F5|0;let t=Math.imul(s^s>>>15,1|s);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};

// =================== Fourier basis ===================
const FDEF={lam:1.65,K:8,D:38.5,log:true,f:'4,0',m:{'4,0':{a:60,p:0}}};
let F=JSON.parse(JSON.stringify(FDEF));
try{const s=JSON.parse(localStorage.getItem('optFB1')||'null');if(s&&s.m)F={...F,...s}}catch(e){}
const fsave=()=>{try{localStorage.setItem('optFB1',JSON.stringify(F))}catch(e){}};
const canon=(kx,ky)=>ky<0||(ky===0&&kx<0)?[-kx,-ky,-1]:[kx,ky,1];
const NP=64,NF=256,MK=new Uint8Array(NP*NP);let NPIX=0;
for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const x=(2*i+1)/NP-1,y=1-(2*j+1)/NP;if(x*x+y*y<=1){MK[j*NP+i]=1;NPIX++}}
function modeMap(kx,ky,ph){const z=new Float64Array(NP*NP);let s=0,s2=0;for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(!MK[q])continue;const x=(2*i+1)/NP-1,y=1-(2*j+1)/NP,v=Math.cos(PI*(kx*(x+1)+ky*(y+1))+ph);z[q]=v;s+=v;s2+=v*v}
 const me=s/NPIX,rms=Math.sqrt(Math.max(1e-12,s2/NPIX-me*me));for(let q=0;q<z.length;q++)if(MK[q])z[q]=(z[q]-me)/rms;return z}
let FW=null,FPS=null;
function fCompute(){const W=new Float64Array(NP*NP);for(const[key,o]of Object.entries(F.m)){if(!o.a)continue;const[kx,ky]=key.split(',').map(Number),z=modeMap(kx,ky,o.p*PI/180);for(let q=0;q<W.length;q++)W[q]+=o.a*z[q]}FW=W;
 const lam=F.lam*1000,re=new Float64Array(NF*NF),im=new Float64Array(NF*NF),o=(NF-NP)/2;for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(!MK[q])continue;const ph=TAU*W[q]/lam,d=(j+o)*NF+i+o;re[d]=Math.cos(ph);im[d]=Math.sin(ph)}
 for(let j=0;j<NF;j++)fft1(re,im,j*NF,1,NF,false);for(let i=0;i<NF;i++)fft1(re,im,i,NF,NF,false);
 const I=new Float64Array(NF*NF);let mx=0;for(let q=0;q<I.length;q++){const v=(re[q]*re[q]+im[q]*im[q])/(NPIX*NPIX);I[q]=v;if(v>mx)mx=v}FPS={I,S:mx}}
function fK(){const c=$('fq-k');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),K=F.K,n=2*K+1,m=26*dpr,cs=Math.min((w-m-6*dpr)/n,(h-m-6*dpr)/n),x0=m,y0=4*dpr;
 x.fillStyle='#000';x.fillRect(0,0,w,h);let amx=0;for(const o of Object.values(F.m))amx=Math.max(amx,Math.abs(o.a));
 for(let ky=K;ky>=-K;ky--)for(let kx=-K;kx<=K;kx++){const[cx,cy]=canon(kx,ky),key=cx+','+cy,o=F.m[key],X=x0+(kx+K)*cs,Y=y0+(K-ky)*cs;
  if(kx===0&&ky===0){x.fillStyle='#333';x.fillRect(X+1,Y+1,cs-2,cs-2);continue}
  if(o&&o.a){const cl=inf(0.25+0.75*Math.abs(o.a)/(amx||1)),mirror=!(kx===cx&&ky===cy);x.fillStyle=`rgba(${cl[0]|0},${cl[1]|0},${cl[2]|0},${mirror?0.55:1})`}else x.fillStyle='#141414';x.fillRect(X+1,Y+1,cs-2,cs-2)}
 if(F.f){const[fx,fy]=F.f.split(',').map(Number);for(const[a,b,al]of[[fx,fy,1],[-fx,-fy,0.5]]){x.strokeStyle=`rgba(255,255,255,${al})`;x.lineWidth=2*dpr;x.strokeRect(x0+(a+K)*cs+1,y0+(K-b)*cs+1,cs-2,cs-2)}}
 x.fillStyle='#aaa';x.font=`${11*dpr}px ${FONT}`;x.textAlign='center';const st=K>10?4:K>5?2:1;for(let k=-K;k<=K;k+=st){x.fillText(k,x0+(k+K+0.5)*cs,y0+n*cs+13*dpr)}x.textAlign='right';for(let k=-K;k<=K;k+=st)x.fillText(k,x0-4*dpr,y0+(K-k+0.5)*cs+4*dpr);
 x.textAlign='left';x.fillText('kx →',x0+n*cs-34*dpr,y0+n*cs+13*dpr);
 F._map={x0,y0,cs,K,dpr};
 const nm=Object.values(F.m).filter(o=>o.a).length;$('fq-kc').textContent=`${nm} mode${nm===1?'':'s'} active. Each mode is drawn at k and, faded, at −k: a real sinusoid holds both frequencies.`}
function fW(){const c=$('fq-w');if(!c.clientWidth||!FW)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=NP;const ox=o.getContext('2d'),img=ox.createImageData(NP,NP);
 let mx=1e-9,s=0,s2=0,lo=Infinity,hi=-Infinity;for(let q=0;q<FW.length;q++)if(MK[q]){mx=Math.max(mx,Math.abs(FW[q]));s+=FW[q];s2+=FW[q]*FW[q];lo=Math.min(lo,FW[q]);hi=Math.max(hi,FW[q])}
 for(let q=0;q<FW.length;q++){const p=4*q;if(!MK[q]){img.data[p+3]=0;continue}const cl=div(FW[q]/mx);img.data[p]=cl[0];img.data[p+1]=cl[1];img.data[p+2]=cl[2];img.data[p+3]=255}
 ox.putImageData(img,0,0);x.fillStyle='#000';x.fillRect(0,0,w,h);const sz=Math.min(w,h);x.imageSmoothingEnabled=true;x.drawImage(o,(w-sz)/2,(h-sz)/2,sz,sz);
 const me=s/NPIX,rms=Math.sqrt(Math.max(0,s2/NPIX-me*me));F._st={rms,pv:hi-lo};x.fillStyle='#fff';x.font=`${12*dpr}px ${FONT}`;x.fillText(`±${f3(mx)} nm`,10*dpr,h-12*dpr);
 $('fq-wc').textContent=`RMS ${f3(rms)} nm, PV ${f3(hi-lo)} nm. Purple negative, yellow positive.`}
function fPsf(){const c=$('fq-psf');if(!c.clientWidth||!FPS)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),{I,S}=FPS,half=Math.min(31,F.K+5),C=Math.round(half*4)*2,hc=C/2,o=document.createElement('canvas');o.width=o.height=C;const ox=o.getContext('2d'),img=ox.createImageData(C,C);
 const at=(a,b)=>I[((b%NF)+NF)%NF*NF+((a%NF)+NF)%NF];
 for(let v=0;v<C;v++)for(let u=0;u<C;u++){const val=at(u-hc,v-hc),t=F.log?(Math.log10(Math.max(val,1e-6))+6)/6:Math.sqrt(Math.min(1,val)),cl=inf(t),p=4*(v*C+u);img.data[p]=cl[0];img.data[p+1]=cl[1];img.data[p+2]=cl[2];img.data[p+3]=255}
 ox.putImageData(img,0,0);x.fillStyle='#000';x.fillRect(0,0,w,h);const sz=Math.min(w,h),X0=(w-sz)/2,Y0=(h-sz)/2;x.imageSmoothingEnabled=true;x.drawImage(o,X0,Y0,sz,sz);
 if(F.f&&F.m[F.f]&&F.m[F.f].a){const[kx,ky]=F.f.split(',').map(Number),sc=sz/(2*half);x.strokeStyle='rgba(255,255,255,.7)';x.lineWidth=1.4*dpr;for(const sg of[1,-1]){x.beginPath();x.arc(X0+sz/2+sg*kx*sc,Y0+sz/2-sg*ky*sc,6*dpr,0,7);x.stroke()}}
 const smp=(u,v)=>{const fx=u*4,fy=-v*4,i0=Math.floor(fx),j0=Math.floor(fy),a=fx-i0,b=fy-j0;return(at(i0,j0)*(1-a)+at(i0+1,j0)*a)*(1-b)+(at(i0,j0+1)*(1-a)+at(i0+1,j0+1)*a)*b};
 let cx=0,cy=0;if(F.f){const[kx,ky]=F.f.split(',').map(Number);if(ky===0)cy=0;if(kx===0)cx=0}
 PSFX.draw(c,{f:smp,half,unit:'λ/D',through:'through the axis',log:F.log,dec:6,cx,cy,rect:[X0,Y0,sz,sz],dpr,note:'1 = unaberrated peak'});
 x.fillStyle='#fff';x.font=`${12*dpr}px ${FONT}`;x.fillText(`±${half} λ/D · Strehl ${pc(S)}`,X0+10*dpr,Y0+sz-12*dpr)}
function fKf(){const st=F._st||{rms:0,pv:0},lam=F.lam*1000,o=F.f&&F.m[F.f],lod=F.lam*1e-6/F.D*206264806.2;let k=[0,0],sat=0,ph=0;
 if(o){k=F.f.split(',').map(Number);ph=Math.SQRT2*TAU*Math.abs(o.a)/lam;const j0=J0(ph),j1=J1(ph);sat=j0?(j1/j0)**2:Infinity}
 const kk=Math.hypot(k[0],k[1]);
 $('fq-kf').innerHTML=[['Strehl (FFT)',pc(FPS?FPS.S:1),`Maréchal ${pc(Math.exp(-((TAU*st.rms/lam)**2)))}`],['RMS wavefront',`${f3(st.rms)} nm`,`PV ${f3(st.pv)} nm`],['Selected mode',o?`(${k[0]}, ${k[1]})`:'none',o?`${f3(o.a)} nm RMS, ${f3(o.p)}°`:'click the k plane'],
  ['Satellite position',o?`${f3(kk)} λ/D`:'–',o?`${f3(kk*lod)} mas at D = ${F.D} m`:''],['Satellite / core',o?(sat<1e-3?sat.toExponential(2):pc(sat)):'–',o?'J₁²(φ)/J₀²(φ), one mode alone':''],['Period on the pupil',o&&kk?`${f3(F.D/kk)} m`:'–',o&&kk?'D / |k|':'']]
  .map((r,i)=>`<div class="${i===0?'hot':''}"><span>${r[0]}</span><b class="num">${r[1]}</b><span>${r[2]}</span></div>`).join('')}
function fSync(){$('fq-LR').value=F.lam;$('fq-LN').value=F.lam;$('fq-KR').value=F.K;$('fq-KN').value=F.K;$('fq-DN').value=F.D;$('fq-log').checked=F.log;
 const o=F.f&&F.m[F.f],amx=Math.max(0.34*F.lam*1000,o?Math.abs(o.a):0);$('fq-AR').max=+amx.toPrecision(3);$('fq-AR').step=amx/400;$('fq-AR').value=o?o.a:0;if(document.activeElement!==$('fq-AN'))$('fq-AN').value=o?+o.a.toPrecision(4):0;$('fq-PR').value=o?((o.p%360)+360)%360:0;if(document.activeElement!==$('fq-PN'))$('fq-PN').value=o?o.p:0;
 $('fq-AL').textContent=o?`Amplitude of (${F.f}) (nm RMS) · up to Strehl 1 %`:'Amplitude (nm RMS)'}
let fpend=0;function fUpd(){fsave();fSync();if(fpend)return;fpend=requestAnimationFrame(()=>{fpend=0;fCompute();fK();fW();fPsf();fKf()})}
$('fq-k').addEventListener('pointerdown',e=>{const m=F._map;if(!m)return;const b=e.target.getBoundingClientRect(),px=(e.clientX-b.left)*m.dpr,py=(e.clientY-b.top)*m.dpr,kx=Math.floor((px-m.x0)/m.cs)-m.K,ky=m.K-Math.floor((py-m.y0)/m.cs);
 if(Math.abs(kx)>m.K||Math.abs(ky)>m.K||(kx===0&&ky===0))return;const[cx,cy]=canon(kx,ky),key=cx+','+cy;if(!F.m[key])F.m[key]={a:+(F.lam*1000/20).toFixed(1),p:0};F.f=key;fUpd()});
const fnum=v=>parseFloat(String(v).replace(',','.'));
for(const[r,n,k]of[['fq-LR','fq-LN','lam'],['fq-KR','fq-KN','K']])for(const id of[r,n])$(id).addEventListener('input',e=>{const v=fnum(e.target.value);if(!(v>0))return;F[k]=k==='K'?Math.max(2,Math.min(16,Math.round(v))):v;if(k==='K')for(const key of Object.keys(F.m)){const[a,b]=key.split(',').map(Number);if(Math.abs(a)>F.K||Math.abs(b)>F.K)delete F.m[key]}fUpd()});
$('fq-DN').addEventListener('input',e=>{const v=fnum(e.target.value);if(v>0){F.D=v;fsave();fKf()}});
for(const id of['fq-AR','fq-AN'])$(id).addEventListener('input',e=>{const v=fnum(e.target.value);if(!isFinite(v)||!F.f)return;if(!F.m[F.f])F.m[F.f]={a:0,p:0};F.m[F.f].a=v;fUpd()});
for(const id of['fq-PR','fq-PN'])$(id).addEventListener('input',e=>{const v=fnum(e.target.value);if(!isFinite(v)||!F.f)return;if(!F.m[F.f])F.m[F.f]={a:0,p:0};F.m[F.f].p=v;fUpd()});
$('fq-log').addEventListener('change',e=>{F.log=e.target.checked;fUpd()});
$('fq-clr').addEventListener('click',()=>{F.m={};F.f='';fUpd()});
$('fq-one').addEventListener('click',()=>{const k=Math.min(4,F.K);F.m={[k+',0']:{a:+(F.lam*1000/15).toFixed(1),p:0}};F.f=k+',0';fUpd()});
$('fq-waf').addEventListener('click',()=>{const k=Math.min(F.K,8),a=+(F.lam*1000/25).toFixed(1);F.m={[k+','+k]:{a,p:0},[(-k)+','+k]:{a,p:0}};F.f=k+','+k;fUpd()});
$('fq-kol').addEventListener('click',()=>{const r=seeded(1234+F.K),m={};let tot=0;for(let ky=0;ky<=F.K;ky++)for(let kx=-F.K;kx<=F.K;kx++){if(ky===0&&kx<=0)continue;const k=Math.hypot(kx,ky);if(k>F.K)continue;const a=Math.pow(k,-11/6)*Math.sqrt(-2*Math.log(r()+1e-12));m[kx+','+ky]={a,p:+(360*r()).toFixed(0)};tot+=a*a}
 const sc=F.lam*1000/10/Math.sqrt(tot);for(const o of Object.values(m))o.a=+(o.a*sc).toFixed(2);F.m=m;F.f='1,0';fUpd()});
fSync();fUpd();
{const ro=new ResizeObserver(()=>{fK();fW();fPsf()});for(const id of['fq-k','fq-w','fq-psf'])ro.observe($(id))}

// =================== DM and KL modes ===================
const KDEF={n:12,c:15,eps:0.1,D:8,r0:15,L0:25};
let K={...KDEF};try{const s=JSON.parse(localStorage.getItem('optKL1')||'null');if(s)K={...K,...s}}catch(e){}
const ksave=()=>{try{localStorage.setItem('optKL1',JSON.stringify(K))}catch(e){}};
function geomDM(){const n=Math.max(3,Math.round(K.n)),R=K.D/2,p=K.D/(n-1),c=Math.min(0.9,Math.max(0.01,K.c/100)),acts=[];
 for(let j=0;j<n;j++)for(let i=0;i<n;i++){const x=(i-(n-1)/2)*p,y=((n-1)/2-j)*p,r=Math.hypot(x,y);acts.push({x,y,ok:r<=R+0.5*p&&r>=K.eps*R-0.5*p})}
 return{n,R,p,c,acts,na:acts.filter(a=>a.ok).length}}
const IF=(dx,dy,g)=>Math.exp(Math.log(g.c)*(dx*dx+dy*dy)/(g.p*g.p));
function drawDM(){const c=$('kl-dm');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),g=geomDM(),sz=Math.min(w,h),sc=sz/(K.D+2*g.p)*0.98,cx=w/2,cy=h/2;
 x.fillStyle='#000';x.fillRect(0,0,w,h);
 // influence function of the actuator nearest the pupil centre-right, as a heat map
 const a0=g.acts.filter(a=>a.ok).sort((a,b)=>Math.hypot(a.x-0.3*g.R,a.y-0.2*g.R)-Math.hypot(b.x-0.3*g.R,b.y-0.2*g.R))[0];
 x.beginPath();x.arc(cx,cy,g.R*sc,0,7);x.fillStyle='#1c1c1c';x.fill();if(K.eps>0){x.beginPath();x.arc(cx,cy,K.eps*g.R*sc,0,7);x.fillStyle='#000';x.fill()}
 if(a0){const rr=g.p*2.2,o=document.createElement('canvas'),N=80;o.width=o.height=N;const ox=o.getContext('2d'),img=ox.createImageData(N,N);for(let j=0;j<N;j++)for(let i=0;i<N;i++){const dx=((i+0.5)/N*2-1)*rr,dy=((j+0.5)/N*2-1)*rr,v=IF(dx,dy,g),cl=inf(v),p=4*(j*N+i);img.data[p]=cl[0];img.data[p+1]=cl[1];img.data[p+2]=cl[2];img.data[p+3]=Math.round(255*Math.min(1,v*1.6))}
  ox.putImageData(img,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,cx+(a0.x-rr)*sc,cy-(a0.y+rr)*sc,2*rr*sc,2*rr*sc)}
 x.strokeStyle='#888';x.lineWidth=1.2*dpr;x.beginPath();x.arc(cx,cy,g.R*sc,0,7);x.stroke();if(K.eps>0){x.beginPath();x.arc(cx,cy,K.eps*g.R*sc,0,7);x.stroke()}
 const rd=Math.max(1.5*dpr,Math.min(5*dpr,g.p*sc*0.18));for(const a of g.acts){x.beginPath();x.arc(cx+a.x*sc,cy-a.y*sc,rd,0,7);x.fillStyle=a.ok?'#ffd21f':'#3a3a3a';x.fill()}
 x.fillStyle='#fff';x.font=`${12*dpr}px ${FONT}`;x.fillText(`${g.n} × ${g.n} grid · ${g.na} actuators used`,10*dpr,18*dpr);
 $('kl-dmc').textContent=`Pitch ${f3(g.p*100)} cm on a ${K.D} m pupil (${f3(g.p/(K.r0/100))} r₀). Yellow: actuators within half a pitch of the pupil, used for the modes. One influence function is shown.`}
function drawIF(){const s=$('kl-if'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const g=geomDM(),m={l:40,r:12,t:12,b:30},xr=3.2,X=u=>m.l+(u+xr)/(2*xr)*(W-m.l-m.r),Y=v=>m.t+(1-v/1.25)*(H-m.t-m.b);
 let h='';for(const v of[0,0.25,0.5,0.75,1,1.25])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${v}</text>`;
 for(let u=-3;u<=3;u++)h+=`<text x="${X(u)}" y="${H-m.b+16}" text-anchor="middle">${u}</text>`;h+=`<text x="${W-m.r}" y="${H-3}" text-anchor="end">distance in pitches</text>`;
 const N=241,us=Array.from({length:N},(_,i)=>-xr+2*xr*i/(N-1));let sum='',one='';
 for(let k=-5;k<=5;k++){let p='';us.forEach((u,i)=>{p+=(i?'L':'M')+X(u).toFixed(1)+','+Y(Math.exp(Math.log(g.c)*(u-k)**2)).toFixed(1)});h+=`<path d="${p}" fill="none" stroke="${k===0?'var(--acc)':'var(--blue)'}" stroke-width="${k===0?2.2:1}" opacity="${k===0?1:0.55}"/>`}
 let mn=9,mx=0;us.forEach((u,i)=>{let v=0;for(let k=-8;k<=8;k++)v+=Math.exp(Math.log(g.c)*(u-k)**2);if(Math.abs(u)<=2){mn=Math.min(mn,v);mx=Math.max(mx,v)}sum+=(i?'L':'M')+X(u).toFixed(1)+','+Y(v).toFixed(1)});
 const sc=1/((mn+mx)/2);sum='';us.forEach((u,i)=>{let v=0;for(let k=-8;k<=8;k++)v+=Math.exp(Math.log(g.c)*(u-k)**2);sum+=(i?'L':'M')+X(u).toFixed(1)+','+Y(v*sc).toFixed(1)});
 h+=`<path d="${sum}" fill="none" stroke="#fff" stroke-width="1.6" stroke-dasharray="5 3"/>`;
 for(const sg of[-1,1])h+=`<circle cx="${X(sg)}" cy="${Y(g.c)}" r="4" fill="var(--acc)"/>`;h+=`<text class="lb" x="${X(1)+8}" y="${Y(g.c)-6}" style="fill:var(--acc)">${K.c} % at one pitch</text>`;
 s.innerHTML=h;const rip=(mx-mn)/((mx+mn)/2);
 $('kl-ifc').textContent=`Gaussian influence function exp[ln(c)·(r/pitch)²]. Purple: the neighbours; dashed white: all actuators pushed by the same amount (normalised), whose ripple is ${pc(rip)} peak to valley.`}
function klKf(){const g=geomDM(),Dr=K.D/(K.r0/100);let a=[['Actuators used',`${g.na}`,`${g.n} across, pitch ${f3(g.p*100)} cm`],['Kolmogorov variance',`${f3(1.03*Math.pow(Dr,5/3))} rad²`,'1.03 (D/r₀)^5/3 at 500 nm, piston removed'],['Fitting error (estimate)',`${f3(0.28*Math.pow(g.p/(K.r0/100),5/3))} rad²`,'0.28 (pitch/r₀)^5/3, continuous facesheet']];
 if(KL){const tot=KL.lam.reduce((s,v)=>s+v,0);a.push(['Variance in the DM space',`${f3(tot)} rad²`,`${KL.k} KL modes, von Kármán L₀ = ${KL.L0} m`])}
 else a.push(['KL modes','not computed','press Compute']);
 $('kl-kf').innerHTML=a.map((r,i)=>`<div class="${i===3&&KL?'hot':''}"><span>${r[0]}</span><b class="num">${r[1]}</b><span>${r[2]}</span></div>`).join('')}
// von Kármán structure function, normalised to 6.88 (r/r0)^5/3 at small r (rad² at 500 nm)
const Knu=(nu,x)=>{let s=0;const h=0.01;for(let t=0;t<30;t+=h){const v=Math.exp(-x*Math.cosh(t))*Math.cosh(nu*t);s+=(t===0?0.5:1)*v;if(v<1e-18&&t>1)break}return s*h};
const G56=1.1287870299081,C0=Math.pow(2,-1/6)*G56,KF=-Math.pow(2,-5/3)*(-6.679584)/G56;
function Dvk(r,r0,L0){if(r<=0)return 0;const x=TAU*r/L0;if(x<1e-4)return 6.88*Math.pow(r/r0,5/3);return 6.88*Math.pow(r/r0,5/3)*(1-Math.pow(x,5/6)*Knu(5/6,x)/C0)/(KF*Math.pow(x,5/3))}
function symEig(A,n){const a=A,d=new Float64Array(n),e=new Float64Array(n);const ix=(i,j)=>i*n+j;
 for(let i=n-1;i>0;i--){const l=i-1;let h=0,scale=0;
  if(l>0){for(let k=0;k<=l;k++)scale+=Math.abs(a[ix(i,k)]);
   if(scale===0)e[i]=a[ix(i,l)];
   else{for(let k=0;k<=l;k++){a[ix(i,k)]/=scale;h+=a[ix(i,k)]*a[ix(i,k)]}
    let f=a[ix(i,l)],g=f>=0?-Math.sqrt(h):Math.sqrt(h);e[i]=scale*g;h-=f*g;a[ix(i,l)]=f-g;f=0;
    for(let j=0;j<=l;j++){a[ix(j,i)]=a[ix(i,j)]/h;g=0;for(let k=0;k<=j;k++)g+=a[ix(j,k)]*a[ix(i,k)];for(let k=j+1;k<=l;k++)g+=a[ix(k,j)]*a[ix(i,k)];e[j]=g/h;f+=e[j]*a[ix(i,j)]}
    const hh=f/(h+h);for(let j=0;j<=l;j++){f=a[ix(i,j)];e[j]=g=e[j]-hh*f;for(let k=0;k<=j;k++)a[ix(j,k)]-=(f*e[k]+g*a[ix(i,k)])}}}
  else e[i]=a[ix(i,l)];
  d[i]=h}
 d[0]=0;e[0]=0;
 for(let i=0;i<n;i++){const l=i-1;if(d[i]){for(let j=0;j<=l;j++){let g=0;for(let k=0;k<=l;k++)g+=a[ix(i,k)]*a[ix(k,j)];for(let k=0;k<=l;k++)a[ix(k,j)]-=g*a[ix(k,i)]}}
  d[i]=a[ix(i,i)];a[ix(i,i)]=1;for(let j=0;j<=l;j++){a[ix(j,i)]=0;a[ix(i,j)]=0}}
 for(let i=1;i<n;i++)e[i-1]=e[i];e[n-1]=0;
 for(let l=0;l<n;l++){let iter=0,m;
  do{for(m=l;m<n-1;m++){const dd=Math.abs(d[m])+Math.abs(d[m+1]);if(Math.abs(e[m])<=Number.EPSILON*dd)break}
   if(m!==l){if(iter++===60)break;let g=(d[l+1]-d[l])/(2*e[l]),r=Math.hypot(g,1);g=d[m]-d[l]+e[l]/(g+(g>=0?Math.abs(r):-Math.abs(r)));let s=1,c=1,p=0,i;
    for(i=m-1;i>=l;i--){let f=s*e[i];const b=c*e[i];e[i+1]=(r=Math.hypot(f,g));if(r===0){d[i+1]-=p;e[m]=0;break}s=f/r;c=g/r;g=d[i+1]-p;r=(d[i]-g)*s+2*c*b;d[i+1]=g+(p=s*r);g=c*r-b;
     for(let k=0;k<n;k++){f=a[ix(k,i+1)];a[ix(k,i+1)]=s*a[ix(k,i)]+c*f;a[ix(k,i)]=c*a[ix(k,i)]-s*f}}
    if(r===0&&i>=l)continue;d[l]-=p;e[l]=g;e[m]=0}}while(m!==l)}
 return d}
let KL=null,KLsel=0,KLpage=0,busy=false;
const tick=()=>new Promise(r=>setTimeout(r,0));
async function klCompute(){if(busy)return;busy=true;const st=$('kl-st'),t0=performance.now(),g=geomDM();$('kl-go').disabled=true;
 try{
 const s=g.n<=8?6:g.n<=12?4:g.n<=18?3:2,Np=Math.round((g.n-1)*s),px=K.D/Np,R=K.D/2,e2=K.eps*R;const P=[],grid=new Int32Array(Np*Np).fill(-1);
 for(let j=0;j<Np;j++)for(let i=0;i<Np;i++){const x=(i+0.5)*px-R,y=R-(j+0.5)*px,r=Math.hypot(x,y);if(r<=R&&r>=e2){grid[j*Np+i]=P.length;P.push([x,y])}}
 const np=P.length,A=g.acts.filter(a=>a.ok),na=A.length;st.textContent=`Influence matrix ${np} × ${na}…`;await tick();
 const M=new Float64Array(np*na);for(let p=0;p<np;p++)for(let a=0;a<na;a++)M[p*na+a]=IF(P[p][0]-A[a].x,P[p][1]-A[a].y,g);
 // geometric covariance and orthonormal basis of the DM space
 const G=new Float64Array(na*na);for(let a=0;a<na;a++)for(let b=a;b<na;b++){let v=0;for(let p=0;p<np;p++)v+=M[p*na+a]*M[p*na+b];G[a*na+b]=G[b*na+a]=v/np}
 st.textContent='Orthonormal DM basis…';await tick();
 const sg=symEig(G,na);let smax=0;for(const v of sg)smax=Math.max(smax,v);const keep=[];for(let i=0;i<na;i++)if(sg[i]>1e-4*smax)keep.push(i);const k=keep.length;
 const B=new Float64Array(np*k);for(let c=0;c<k;c++){const i=keep[c],f=1/Math.sqrt(sg[i]);for(let p=0;p<np;p++){let v=0;for(let a=0;a<na;a++)v+=M[p*na+a]*G[a*na+i];B[p*k+c]=v*f}}
 // piston-removed von Kármán covariance: C = -1/2 J D J
 st.textContent=`Phase covariance ${np} × ${np}…`;await tick();
 const rmax=K.D*1.5,NT=3000,tab=new Float64Array(NT+1);for(let t=0;t<=NT;t++)tab[t]=Dvk(t/NT*rmax,K.r0/100,K.L0);
 const C=new Float64Array(np*np),rm=new Float64Array(np);let tm=0;
 for(let p=0;p<np;p++){for(let q=p;q<np;q++){const f=Math.hypot(P[p][0]-P[q][0],P[p][1]-P[q][1])/rmax*NT,i0=Math.min(NT-1,Math.floor(f)),v=tab[i0]+(tab[i0+1]-tab[i0])*(f-i0);C[p*np+q]=C[q*np+p]=v}}
 for(let p=0;p<np;p++){let s=0;for(let q=0;q<np;q++)s+=C[p*np+q];rm[p]=s/np;tm+=s}tm/=np*np;
 for(let p=0;p<np;p++)for(let q=0;q<np;q++)C[p*np+q]=-0.5*(C[p*np+q]-rm[p]-rm[q]+tm);
 st.textContent='Projecting the covariance on the DM space…';await tick();
 const CB=new Float64Array(np*k);for(let p=0;p<np;p++){const row=p*np;for(let q=0;q<np;q++){const c=C[row+q];if(!c)continue;const bq=q*k,bp=p*k;for(let m=0;m<k;m++)CB[bp+m]+=c*B[bq+m]}if(p%200===199){st.textContent=`Projecting… ${Math.round(100*p/np)} %`;await tick()}}
 const Cb=new Float64Array(k*k);for(let m=0;m<k;m++)for(let n=m;n<k;n++){let v=0;for(let p=0;p<np;p++)v+=B[p*k+m]*CB[p*k+n];Cb[m*k+n]=Cb[n*k+m]=v/(np*np)}
 st.textContent='Diagonalising…';await tick();
 const lam=symEig(Cb,k);let ord=Array.from({length:k},(_,i)=>i).sort((a,b)=>lam[b]-lam[a]);ord=ord.filter(i=>lam[i]>1e-6*lam[ord[0]]);// drops the piston direction, which carries no variance
 const modes=[];for(const i of ord){const z=new Float32Array(np);for(let p=0;p<np;p++){let v=0;for(let m=0;m<k;m++)v+=B[p*k+m]*Cb[m*k+i];z[p]=v}modes.push(z)}
 KL={k:ord.length,np,Np,grid,lam:ord.map(i=>Math.max(0,lam[i])),modes,L0:K.L0,n:g.n,D:K.D,r0:K.r0,eps:K.eps,c:K.c};KLsel=0;KLpage=0;
 st.textContent=`Done in ${((performance.now()-t0)/1000).toFixed(1)} s: ${ord.length} modes (piston removed) from ${np} pupil samples.`}
 catch(err){st.textContent='Error: '+err.message}
 busy=false;$('kl-go').disabled=false;klStale();klKf();drawGal();drawOne();drawSpec()}
function modeImg(z,size){const o=document.createElement('canvas');o.width=o.height=KL.Np;const ox=o.getContext('2d'),img=ox.createImageData(KL.Np,KL.Np);let mx=1e-12;for(const v of z)mx=Math.max(mx,Math.abs(v));
 for(let q=0;q<KL.Np*KL.Np;q++){const p=KL.grid[q],d=4*q;if(p<0){img.data[d+3]=0;continue}const cl=div(z[p]/mx);img.data[d]=cl[0];img.data[d+1]=cl[1];img.data[d+2]=cl[2];img.data[d+3]=255}ox.putImageData(img,0,0);return o}
const GC=6,GR=4;
function drawGal(){const c=$('kl-gal');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,w,h);
 if(!KL){x.fillStyle='#888';x.font=`${14*dpr}px ${FONT}`;x.textAlign='center';x.fillText('Press “Compute KL modes”',w/2,h/2);x.textAlign='left';$('kl-pg').textContent='';return}
 const cw=w/GC,ch=h/GR,sz=Math.min(cw,ch)*0.86,per=GC*GR,pages=Math.ceil(KL.k/per);KLpage=Math.max(0,Math.min(pages-1,KLpage));
 for(let t=0;t<per;t++){const i=KLpage*per+t;if(i>=KL.k)break;const cx=(t%GC)*cw+cw/2,cy=Math.floor(t/GC)*ch+ch/2;x.imageSmoothingEnabled=true;x.drawImage(modeImg(KL.modes[i]),cx-sz/2,cy-sz/2,sz,sz);
  if(i===KLsel){x.strokeStyle='#fff';x.lineWidth=2*dpr;x.strokeRect(cx-sz/2-2*dpr,cy-sz/2-2*dpr,sz+4*dpr,sz+4*dpr)}x.fillStyle='#fff';x.font=`${11*dpr}px ${FONT}`;x.fillText(i+1,cx-sz/2+2*dpr,cy-sz/2+11*dpr)}
 $('kl-pg').textContent=`modes ${KLpage*per+1}–${Math.min(KL.k,(KLpage+1)*per)} of ${KL.k}`;$('kl-gh').textContent=`KL modes (${KL.n} × ${KL.n} DM, ${KL.c} % coupling, r₀ ${KL.r0} cm, L₀ ${KL.L0} m)`}
function drawOne(){const c=$('kl-one');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,w,h);if(!KL){$('kl-mc').textContent='';return}
 const sz=Math.min(w,h);x.imageSmoothingEnabled=true;x.drawImage(modeImg(KL.modes[KLsel]),(w-sz)/2,(h-sz)/2,sz,sz);
 const tot=KL.lam.reduce((s,v)=>s+v,0),v=KL.lam[KLsel],nm=Math.sqrt(v)*500/TAU;$('kl-mh').textContent=`KL mode ${KLsel+1}`;
 $('kl-mc').textContent=`Turbulent variance ${f3(v)} rad² at 500 nm (σ = ${f3(nm)} nm), ${pc(v/tot)} of the variance in the DM space. Unit RMS over the pupil; the sign is arbitrary.`}
function drawSpec(){const s=$('kl-sp'),W=s.clientWidth,H=s.clientHeight;if(!W)return;if(!KL){s.innerHTML='';$('kl-spc').textContent='';return}
 const m={l:52,r:14,t:10,b:34},k=KL.k,res=new Float64Array(k+1);for(let i=k-1;i>=0;i--)res[i]=res[i+1]+KL.lam[i];
 let lo=Infinity,hi=-Infinity;for(const v of KL.lam)if(v>0){lo=Math.min(lo,v);hi=Math.max(hi,v)}hi=Math.max(hi,res[0]);const fit=0.28*Math.pow((KL.D/(KL.n-1))/(KL.r0/100),5/3);lo=Math.min(lo,fit);
 const e0=Math.floor(Math.log10(lo)),e1=Math.ceil(Math.log10(hi)),X=i=>m.l+Math.log10(i)/Math.log10(k)*(W-m.l-m.r),Y=v=>m.t+(1-(Math.log10(Math.max(v,10**e0))-e0)/(e1-e0))*(H-m.t-m.b);
 let h='';for(let e=e0;e<=e1;e++)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(10**e)}" y2="${Y(10**e)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(10**e)+4}" text-anchor="end">10${String(e).replace('-','⁻').replace(/\d/g,d=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[d])}</text>`;
 for(const t of[1,2,5,10,20,50,100,200,500])if(t<=k)h+=`<line x1="${X(t)}" x2="${X(t)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${X(t)}" y="${H-m.b+16}" text-anchor="middle">${t}</text>`;
 h+=`<text x="${(m.l+W-m.r)/2}" y="${H-3}" text-anchor="middle">mode number · rad² at 500 nm</text>`;
 let a='',b='';for(let i=0;i<k;i++){a+=(i?'L':'M')+X(i+1).toFixed(1)+','+Y(KL.lam[i]).toFixed(1);b+=(i?'L':'M')+X(i+1).toFixed(1)+','+Y(res[i+1]+1e-30).toFixed(1)}
 h+=`<path d="${b}" fill="none" stroke="var(--blue)" stroke-width="1.8"/><path d="${a}" fill="none" stroke="var(--acc)" stroke-width="2"/><line x1="${m.l}" x2="${W-m.r}" y1="${Y(fit)}" y2="${Y(fit)}" stroke="#fff" stroke-dasharray="6 4"/>`;
 h+=`<circle cx="${X(KLsel+1)}" cy="${Y(KL.lam[KLsel])}" r="5" fill="#fff"/>`;
 [['var(--acc)','variance of mode i'],['var(--blue)','left after correcting modes 1…i'],['#fff','fitting error (beyond the DM)']].forEach(([c,t],i)=>{h+=`<text class="lb" x="${W-m.r-4}" y="${m.t+14+i*16}" text-anchor="end" style="fill:${c}">${t}</text>`});s.innerHTML=h;
 $('kl-spc').textContent=`The residual curve only counts the variance the DM can see; the fitting error 0.28 (pitch/r₀)^5/3 = ${f3(fit)} rad² adds on top.`}
$('kl-gal').addEventListener('click',e=>{if(!KL)return;const c=e.target,b=c.getBoundingClientRect(),t=Math.floor((e.clientY-b.top)/(b.height/GR))*GC+Math.floor((e.clientX-b.left)/(b.width/GC)),i=KLpage*GC*GR+t;if(i<KL.k){KLsel=i;drawGal();drawOne();drawSpec()}});
$('kl-prev').addEventListener('click',()=>{KLpage--;drawGal()});$('kl-next').addEventListener('click',()=>{KLpage++;drawGal()});
const kpairs=[['n','kl-nR','kl-nN'],['c','kl-cR','kl-cN'],['eps','kl-eR','kl-eN'],['D','kl-DR','kl-DN'],['r0','kl-rR','kl-rN'],['L0','kl-LR','kl-LN']];
function klStale(){const st=!KL||KL.n!==Math.round(K.n)||KL.c!==K.c||KL.eps!==K.eps||KL.D!==K.D||KL.r0!==K.r0||KL.L0!==K.L0;$('kl-go').classList.toggle('go',st);$('kl-go').textContent=KL&&st?'Recompute KL modes':'Compute KL modes'}
for(const[k,r,n]of kpairs){$(r).value=K[k];$(n).value=K[k];for(const id of[r,n])$(id).addEventListener('input',e=>{const v=fnum(e.target.value);if(!isFinite(v)||v<0)return;if((k==='n')&&v<3)return;if(k!=='eps'&&v<=0)return;K[k]=k==='n'?Math.round(v):v;$(id===r?n:r).value=K[k];ksave();drawDM();drawIF();klKf();klStale();
  const g=geomDM();$('kl-st').textContent=g.n>18?'Large DM: the computation can take ten seconds or more.':''})}
$('kl-go').addEventListener('click',klCompute);
drawDM();drawIF();klKf();klStale();drawGal();
{const ro=new ResizeObserver(()=>{drawDM();drawIF();drawGal();drawOne();drawSpec()});for(const id of['kl-dm','kl-if','kl-gal','kl-one','kl-sp'])ro.observe($(id))}
}
