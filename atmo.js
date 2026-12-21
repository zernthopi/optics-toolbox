{
const $=id=>document.getElementById(id);
const TAU=2*Math.PI,AS=Math.PI/648000;
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const DIV=t=>{const P=[176,108,255],Y=[255,210,31],e=t<0?P:Y,q=Math.min(1,Math.abs(t));return[e[0]*q,e[1]*q,e[2]*q]};
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const FONT='UIsym,KaTeX_Main,serif';
const num=s=>{const v=parseFloat(String(s).replace(',','.'));return isFinite(v)?v:NaN};
const pc=v=>{const p=100*v;return p>=99.95?'100 %':p>=10?p.toFixed(1)+' %':p>=0.1?p.toFixed(2)+' %':p>0?'< 0.1 %':'0 %'};
const p3=v=>v>=100?v.toFixed(0):v>=10?v.toFixed(1):v>=1?v.toFixed(2):v.toPrecision(3);
const FC={};
function getFFT(N){if(FC[N])return FC[N];const LG=Math.round(Math.log2(N)),rev=new Uint32Array(N),cs=new Float64Array(N/2),sn=new Float64Array(N/2);
 for(let i=0;i<N;i++){let r=0;for(let b=0;b<LG;b++)r|=((i>>b)&1)<<(LG-1-b);rev[i]=r}for(let i=0;i<N/2;i++){cs[i]=Math.cos(-TAU*i/N);sn[i]=Math.sin(-TAU*i/N)}
 return FC[N]=(re,im,o,st)=>{for(let i=0;i<N;i++){const j=rev[i];if(j>i){const a=o+i*st,b=o+j*st;let t=re[a];re[a]=re[b];re[b]=t;t=im[a];im[a]=im[b];im[b]=t}}
  for(let sz=2;sz<=N;sz<<=1){const h=sz>>1,stp=N/sz;for(let i=0;i<N;i+=sz)for(let k=0;k<h;k++){const a=o+(i+k)*st,b=a+h*st,wr=cs[k*stp],wi=sn[k*stp],xr=re[b]*wr-im[b]*wi,xi=re[b]*wi+im[b]*wr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi}}}}
// ================= Live turbulence =================
const T={l:0.37,r0:15,v:10,L0:25,D:2,ts:3,tt:false};
try{const s=JSON.parse(localStorage.getItem('optTurb1')||'null');if(s)Object.assign(T,s)}catch(e){}
const saveT=()=>{try{localStorage.setItem('optTurb1',JSON.stringify(T))}catch(e){}};
const TS=[1,0.5,0.25,0.1,0.05,0.02];
const lam=()=>0.4*Math.pow(12.5,T.l);
const r0l=()=>T.r0/100*Math.pow(lam()/0.5,1.2);
const NP=64,SN=512,NF=256;
let SCR=null,sx=0,playing=true;
function seeded(s){return()=>(s=s*16807%2147483647)/2147483647}
function gauss(r){let u=0,v=0;while(u===0)u=r();v=r();return Math.sqrt(-2*Math.log(u))*Math.cos(TAU*v)}
function makeScreen(){const dx=T.D/NP,df=1/(SN*dx),re=new Float64Array(SN*SN),im=new Float64Array(SN*SN),r=seeded(424242),f=getFFT(SN);
 for(let l=0;l<SN;l++){const fy=(l<=SN/2?l:l-SN)*df;for(let k=0;k<SN;k++){const fx=(k<=SN/2?k:k-SN)*df,f2=fx*fx+fy*fy,a=(k===0&&l===0)?0:Math.sqrt(0.023*Math.pow(f2+1/(T.L0*T.L0),-11/6))*df;re[l*SN+k]=a*gauss(r);im[l*SN+k]=a*gauss(r)}}
 for(let q=0;q<SN;q++)f(re,im,q*SN,1);for(let c=0;c<SN;c++)f(re,im,c,SN);
 SCR=new Float32Array(SN*NP);for(let j=0;j<NP;j++)for(let i=0;i<SN;i++)SCR[j*SN+i]=re[j*SN+i];resetLE()}
const RE=new Float64Array(NF*NF),IM=new Float64Array(NF*NF),LE=new Float64Array(NF*NF);let leN=0,hist=[],histC=[],seSum=0,scSum=0;
const PH=new Float32Array(NP*NP),MK=new Uint8Array(NP*NP);let npix=0;
for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const x=(2*i+1)/NP-1,y=(2*j+1)/NP-1;if(x*x+y*y<=1){MK[j*NP+i]=1;npix++}}
function resetLE(){YM=0;LE.fill(0);leN=0;hist=[];histC=[];seSum=0;scSum=0}
let SE=0,SL=0,SC=0;
function frame(dt){if(!SCR)return;const dx=T.D/NP;if(playing)sx=(sx+T.v*dt*TS[T.ts]/dx)%SN;
 const amp=Math.pow(T.r0/100,-5/6)*(0.5/lam()),x0=Math.floor(sx),a=sx-x0;let sm=0,sxx=0,syy=0,sxv=0,syv=0;
 for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(!MK[q]){PH[q]=0;continue}const k0=(x0+i)%SN,k1=(k0+1)%SN,v=amp*((1-a)*SCR[j*SN+k0]+a*SCR[j*SN+k1]);PH[q]=v;sm+=v}
 const me=sm/npix;for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(!MK[q])continue;PH[q]-=me;const x=i-NP/2+0.5,y=j-NP/2+0.5;sxx+=x*x;syy+=y*y;sxv+=x*PH[q];syv+=y*PH[q]}
 if(T.tt){const bx=sxv/sxx,by=syv/syy;for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(MK[q])PH[q]-=bx*(i-NP/2+0.5)+by*(j-NP/2+0.5)}}
 RE.fill(0);IM.fill(0);const o=(NF-NP)/2,f=getFFT(NF);for(let j=0;j<NP;j++)for(let i=0;i<NP;i++){const q=j*NP+i;if(!MK[q])continue;const d=(j+o)*NF+i+o;RE[d]=Math.cos(PH[q]);IM[d]=Math.sin(PH[q])}
 for(let r=o;r<o+NP;r++)f(RE,IM,r*NF,1);for(let c=0;c<NF;c++)f(RE,IM,c,NF);
 let mx=0;for(let k=0;k<NF*NF;k++){const v=RE[k]*RE[k]+IM[k]*IM[k];RE[k]=v;if(v>mx)mx=v}SE=mx/(npix*npix);SC=RE[0]/(npix*npix);
 if(playing){for(let k=0;k<NF*NF;k++)LE[k]+=RE[k];leN++;seSum+=SE;scSum+=SC;hist.push(SE);histC.push(SC);if(hist.length>300){hist.shift();histC.shift()}}
 let ml=0;if(leN)for(let k=0;k<NF*NF;k++)if(LE[k]>ml)ml=LE[k];SL=leN?ml/leN/(npix*npix):0}
const RAD={};let YM=0;
function drawPsf(id,arr,norm){const c=$(id);if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),Dr=T.D/r0l(),half=Math.max(24,Math.min(128,Math.round(4*(1.6*Dr+3)))),C=2*half,o=document.createElement('canvas');o.width=o.height=C;const ox=o.getContext('2d'),img=ox.createImageData(C,C);
 for(let v=0;v<C;v++)for(let u=0;u<C;u++){const kx=(u-half+NF)%NF,ky=(v-half+NF)%NF,I=arr[ky*NF+kx]/norm,t=(Math.log10(Math.max(I,1e-7))+5)/5,cl=inf(t),q=4*(v*C+u);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2];img.data[q+3]=255}
  ox.putImageData(img,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,0,0,w,h);
 {const at=(a,b)=>arr[((b%NF)+NF)%NF*NF+((a%NF)+NF)%NF]/norm,smp=(u,v)=>{const fx=u*4,fy=-v*4,i0=Math.floor(fx),j0=Math.floor(fy),a=fx-i0,b=fy-j0;return(at(i0,j0)*(1-a)+at(i0+1,j0)*a)*(1-b)+(at(i0,j0+1)*(1-a)+at(i0+1,j0+1)*a)*b};
  let pk=-1,pu=0,pv=0,st=0,sx=0,sy=0;for(let v=-half;v<half;v++)for(let u=-half;u<half;u++){const t=at(u,v);if(t>pk){pk=t;pu=u/4;pv=-v/4}}const thr=Math.max(0,+(T.cogt??1))/100*pk;for(let v=-half;v<half;v++)for(let u=-half;u<half;u++){const t=at(u,v);if(t<thr)continue;st+=t;sx+=t*u;sy+=t*v}
  {const gu=st>0?sx/st:0,gv=st>0?sy/st:0,nb=half,A=new Float64Array(nb),Nn=new Float64Array(nb);for(let v=-half;v<half;v++)for(let u=-half;u<half;u++){const r=Math.hypot(u-gu,v-gv),b=Math.floor(r);if(b<nb){A[b]+=at(u,v);Nn[b]++}}
   for(let b=0;b<nb;b++)A[b]=Nn[b]?A[b]/Nn[b]:0;RAD[id]=A}
  PSFX.draw(c,{f:smp,half:half/4,unit:'λ/D',through:'through the peak',log:true,dec:5,cx:pu,cy:pv,rect:[0,0,w,h],dpr,ctx:x});
  if(T.cog&&st>0){const gu=sx/st,gv=sy/st,X=u=>(u+half+0.5)/C*w,Y=v=>(v+half+0.5)/C*h,gx=X(gu),gy=Y(gv),r=8*dpr;
   x.strokeStyle='#7fe0ff';x.lineWidth=2*dpr;x.beginPath();x.arc(gx,gy,r,0,7);x.moveTo(gx-1.8*r,gy);x.lineTo(gx+1.8*r,gy);x.moveTo(gx,gy-1.8*r);x.lineTo(gx,gy+1.8*r);x.stroke();
   x.strokeStyle='#ffd21f';x.beginPath();x.rect(X(pu*4)-5*dpr,Y(-pv*4)-5*dpr,10*dpr,10*dpr);x.stroke();
   x.font=`${12*dpr}px ${FONT}`;x.fillStyle='#7fe0ff';x.fillText(`COG (${(gu/4).toFixed(2)}, ${(-gv/4).toFixed(2)}) λ/D · > ${+(T.cogt??1)} % of peak`,10*dpr,20*dpr);x.fillStyle='#ffd21f';x.fillText(`peak (${pu.toFixed(2)}, ${pv.toFixed(2)}) λ/D`,10*dpr,36*dpr)}}
 x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText(`±${half/4} λ/D · log, 5 decades`,10*dpr,h-12*dpr)}
const BONE=t=>{t=Math.max(0,Math.min(1,t));const P=[[0,[6,6,12]],[0.375,[84,84,118]],[0.75,[166,198,198]],[1,[252,252,252]]];for(let i=1;i<P.length;i++)if(t<=P[i][0]){const[a,ca]=P[i-1],[b,cb]=P[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return P[3][1]};
function drawPhase(){const c=$('t-ph');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=NP;const ox=o.getContext('2d'),img=ox.createImageData(NP,NP),Dr=T.D/r0l(),sg=Math.sqrt((T.tt?0.134:1.03)*Math.pow(Dr,5/3))||1;
 for(let q=0;q<NP*NP;q++){if(!MK[q])continue;const cl=BONE(0.5+0.5*PH[q]/(2.5*sg));img.data[4*q]=cl[0];img.data[4*q+1]=cl[1];img.data[4*q+2]=cl[2];img.data[4*q+3]=255}
 ox.putImageData(img,0,0);x.clearRect(0,0,w,h);x.imageSmoothingEnabled=true;x.drawImage(o,0,0,w,h);x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText(`grey scale: black −${(2.5*sg).toFixed(1)} rad → white +${(2.5*sg).toFixed(1)} rad`,10*dpr,h-12*dpr)}
const thLE=()=>{const Dr=T.D/r0l(),s2=(T.tt?0.134:1.03)*Math.pow(Dr,5/3),e=Math.exp(-s2);return e+(1-e)/(1+Dr*Dr)};
function drawHist(){const s=$('t-hist'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:46,r:10,t:44,b:32},th=thLE(),mS=leN?seSum/leN:0;
 let mn=Math.min(th,SL||1,mS||1);for(const v of hist)mn=Math.min(mn,v);for(const v of histC)mn=Math.min(mn,v);const lo=Math.max(-4,Math.min(-1,Math.floor(Math.log10(Math.max(mn,1e-4)))));
 const lg=T.hlog!==false,Y=v=>lg?m.t+(1-(Math.log10(Math.max(v,10**lo))-lo)/(-lo))*(H-m.t-m.b):m.t+(1-Math.max(0,Math.min(1,v)))*(H-m.t-m.b),X=i=>m.l+i/299*(W-m.l-m.r);
 let h='';if(!lg)for(let k=0;k<=5;k++){const v=k/5;h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${k*20} %</text>`}
 if(lg)for(let e=0;e>=lo;e--){h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(10**e)}" y2="${Y(10**e)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(10**e)+4}" text-anchor="end">${['100','10','1','0.1','0.01'][-e]} %</text>`;
  if(e>lo)for(const f of[2,3,5])h+=`<line x1="${m.l-3}" x2="${m.l}" y1="${Y(f*10**(e-1))}" y2="${Y(f*10**(e-1))}" stroke="var(--mut)"/>`}
 h+=`<text x="${(m.l+W-m.r)/2}" y="${H-8}" text-anchor="middle">last ${hist.length} frames · Strehl on a ${lg?'log':'linear'} scale</text>`;
 const path=(a,col,wd,dash,op)=>a.length>1?`<path d="${a.map((v,i)=>(i?'L':'M')+X(i+300-a.length).toFixed(1)+','+Y(v).toFixed(1)).join('')}" fill="none" stroke="${col}" stroke-width="${wd}" ${dash?`stroke-dasharray="${dash}"`:''} opacity="${op||1}"/>`:'';
 h+=path(histC,'#ff9e57',1.2,'',0.75)+path(hist,'var(--acc)',1.6);
 const hl=(v,col,wd,dash)=>v>0?`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="${col}" stroke-width="${wd}" ${dash?`stroke-dasharray="${dash}"`:''}/>`:'';
 h+=hl(mS,'var(--acc)',1.4,'2 3')+hl(SL,'var(--ink)',2)+hl(th,'var(--blue)',1.6,'6 4');
 const L=[['var(--acc)','','short exp., brightest speckle'],['var(--acc)','2 3','its time average'],['#ff9e57','','short exp., on axis'],['var(--ink)','','long exposure'],['var(--blue)','6 4','Kolmogorov']];
 const cw=(W-m.l)/2;L.forEach(([c,d,t],k)=>{const x0=m.l+(k%2)*cw,y0=12+Math.floor(k/2)*14;h+=`<line x1="${x0}" x2="${x0+16}" y1="${y0-4}" y2="${y0-4}" stroke="${c}" stroke-width="2" ${d?`stroke-dasharray="${d}"`:''}/><text x="${x0+21}" y="${y0}" style="font-size:10.5px">${t}</text>`});
 s.innerHTML=h}
function J1(x){const ax=Math.abs(x);if(ax<8){const y=x*x;return x*(72362614232+y*(-7895059235+y*(242396853.1+y*(-2972611.439+y*(15704.4826+y*-30.16036606)))))/(144725228442+y*(2300535178+y*(18583304.74+y*(99447.43394+y*(376.9991397+y)))))}
 const z=8/ax,y=z*z,xx=ax-2.356194491,a1=1+y*(0.183105e-2+y*(-0.3516396496e-4+y*(0.2457520174e-5-y*0.240337019e-6))),a2=0.04687499995+y*(-0.2002690873e-3+y*(0.8449199096e-5+y*(-0.88228987e-6+y*0.105787412e-6)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)*(x<0?-1:1)}
const airy=r=>{if(r<1e-9)return 1;const v=Math.PI*r;return(2*J1(v)/v)**2};
function fwhmOf(A,dr){let p=0,ip=0;for(let b=0;b<A.length;b++)if(A[b]>p){p=A[b];ip=b}if(!(p>0))return NaN;for(let b=ip+1;b<A.length;b++)if(A[b]<p/2){const t=(A[b-1]-p/2)/(A[b-1]-A[b]);return 2*(b-0.5+t)*dr}return NaN}
const amax=A=>{let p=0;for(const v of A)if(v>p)p=v;return p};
function drawRad(){const s=$('t-rad'),W=s.clientWidth,H=s.clientHeight;if(!W||!RAD['t-se'])return;const lg=!!T.rlog,m={l:52,r:14,t:14,b:34},dr=0.25,se=RAD['t-se'],le=RAD['t-le'],nb=se.length,rmax=Math.min(nb*dr,Math.max(4,0.98*T.D/r0l()*2.2)),X=r=>m.l+r/rmax*(W-m.l-m.r),lo=-4,ym=lg?1:(()=>{const need=Math.max(0.02,1.15*Math.max(amax(se),le&&leN?amax(le):0));if(need>YM||need<YM/2.5){const t=Math.min(1.05,need*1.25),p=10**Math.floor(Math.log10(t)),q=t/p;YM=(q<=1.2?1.2:q<=1.5?1.5:q<=2?2:q<=2.5?2.5:q<=3?3:q<=4?4:q<=5?5:q<=6?6:q<=8?8:10)*p}return YM})(),Y=v=>lg?m.t+(1-(Math.log10(Math.max(v,1e-4))-lo)/(-lo))*(H-m.t-m.b):m.t+(1-Math.min(1,Math.max(0,v/ym)))*(H-m.t-m.b);
 let h='';if(lg)for(let e=0;e>=lo;e--)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(10**e)}" y2="${Y(10**e)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(10**e)+4}" text-anchor="end">${e===0?'1':'10'+String(e).replace('-','⁻').replace(/\d/g,d=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[d])}</text>`;
 else for(let k=0;k<=4;k++)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(k/4*ym)}" y2="${Y(k/4*ym)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(k/4*ym)+4}" text-anchor="end">${+(k/4*ym).toPrecision(2)}</text>`;
 const st=rmax>20?5:rmax>8?2:1;for(let r=0;r<=rmax+1e-9;r+=st)h+=`<line x1="${X(r)}" x2="${X(r)}" y1="${H-m.b}" y2="${H-m.b+4}" stroke="var(--mut)"/><text x="${X(r)}" y="${H-m.b+17}" text-anchor="middle">${r}</text>`;
 h+=`<text x="${(m.l+W-m.r)/2}" y="${H-3}" text-anchor="middle">radius from the PSF centroid (λ/D) · intensity in units of the diffraction-limited peak</text>`;
 const curve=(A,col,wd,dash,off=0.5)=>{let p='';for(let b=0;b<A.length&&(b+off)*dr<=rmax;b++)p+=(b?'L':'M')+X((b+off)*dr).toFixed(1)+','+Y(A[b]).toFixed(1);return`<path d="${p}" fill="none" stroke="${col}" stroke-width="${wd}" ${dash?`stroke-dasharray="${dash}"`:''}/>`};
 const AI=Array.from({length:Math.ceil(rmax/dr)+1},(_,b)=>airy(b*dr));h+=curve(AI,'var(--mut)',1.4,'5 4',0);if(le&&leN)h+=curve(le,'var(--ink)',2.2);h+=curve(se,'var(--acc)',1.8);
 const mas=lam()*1e-6/T.D*206264806.2,fw=[['Airy',1.029,'var(--mut)'],['short exp.',fwhmOf(se,dr),'var(--acc)'],['long exp.',leN&&le?fwhmOf(le,dr):NaN,'var(--ink)']];
 let lab=[];fw.forEach(([n,f,c],k)=>{if(!isFinite(f))return;const A=n==='Airy'?AI:n==='short exp.'?se:le,hm=amax(A)/2;if(!lg&&hm>ym)return lab.push(`<tspan style="fill:${c}">${n}: FWHM ${f.toFixed(2)} λ/D = ${(f*mas).toFixed(f*mas<10?2:1)} mas (peak 1, off scale)</tspan>`);h+=`<line x1="${X(0)}" x2="${X(f/2)}" y1="${Y(hm)}" y2="${Y(hm)}" stroke="${c}" stroke-width="1.6"/><line x1="${X(f/2)}" x2="${X(f/2)}" y1="${Y(hm)-6}" y2="${Y(hm)+6}" stroke="${c}" stroke-width="1.6"/>`;lab.push(`<tspan style="fill:${c}">${n}: FWHM ${f.toFixed(2)} λ/D = ${(f*mas).toFixed(f*mas<10?2:1)} mas</tspan>`)});
 const see=0.98*T.D/r0l();lab.push(`<tspan style="fill:var(--blue)">seeing FWHM 0.98 λ/r₀ = ${see.toFixed(2)} λ/D (dotted line at its half-width)</tspan>`);
 if(see<=rmax)h+=`<line x1="${X(see/2)}" x2="${X(see/2)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--blue)" stroke-dasharray="3 4"/>`;
 {const x0=Math.max(X(Math.min(rmax*0.42,6)),m.l+150),y0=m.t+16;h+=`<rect x="${x0-10}" y="${y0-14}" width="${W-m.r-x0+6}" height="${lab.length*17+8}" rx="5" fill="rgba(0,0,0,.55)"/>`;lab.forEach((t,k)=>{h+=`<text class="lb" x="${x0}" y="${y0+k*17}">${t}</text>`})}s.innerHTML=h}
// side view
let ED=null,sideW=0;
function makeEddies(W,H){const r=seeded(97),n=42,rmin=0.018*W,rmax=W*(0.06+0.2*T.L0/100);ED=[];for(let k=0;k<n;k++){const u=r(),rad=rmin*Math.pow(rmax/rmin,Math.pow(u,1.7));ED.push({x:r()*W*1.3-0.15*W,y:H*(0.15+0.6*r()),r:rad,s:(r()<0.5?-1:1)*(0.5+0.5*r())*Math.pow(rad/rmax,1/3),sp:0.6+0.8*r()})}sideW=W}
function drawSide(dt){const c=$('t-side');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d');if(!ED||Math.abs(sideW-w)>2)makeEddies(w,h);
 const pxm=w/20;if(playing)for(const e of ED){e.x+=T.v*e.sp*dt*TS[T.ts]*pxm;if(e.x-e.r>w*1.15)e.x=-0.15*w-e.r}
 x.fillStyle='#0b0b0b';x.fillRect(0,0,w,h);
 for(const e of ED){x.beginPath();x.arc(e.x,e.y,e.r,0,7);x.fillStyle='rgba(176,108,255,.10)';x.fill();x.lineWidth=1.6*dpr;x.strokeStyle='rgba(176,108,255,.85)';x.stroke()}
 const g=0.14*Math.pow(15/T.r0,5/6),K=24,y0=0.035*h,y1=0.95*h,step=Math.max(2,Math.round(3*dpr));
 for(let L=0;L<K;L++){const yl=y0+(y1-y0)*L/(K-1);x.beginPath();for(let px=0;px<=w;px+=step){let opd=0;for(const e of ED){const d=px-e.x;if(Math.abs(d)>=e.r)continue;const hc=Math.sqrt(e.r*e.r-d*d),top=e.y-hc,len=Math.min(Math.max(yl-top,0),2*hc);opd+=e.s*len}const yy=yl+g*opd;if(px===0)x.moveTo(px,yy);else x.lineTo(px,yy)}
  const ends=L===0||L===K-1;x.lineWidth=(ends?2.4:1.1)*dpr;x.strokeStyle=ends?'#ffd21f':'rgba(220,220,214,.55)';x.stroke()}
 x.fillStyle='#ffd21f';x.font=`${13*dpr}px ${FONT}`;x.fillText('incoming plane wave',10*dpr,y0-6*dpr>12*dpr?y0-6*dpr:y0+16*dpr);x.fillText('wavefront at the pupil',10*dpr,h-8*dpr)}
function kf(){const l=lam(),r=r0l(),Dr=T.D/r,see=0.98*l*1e-6/r/AS,t0=T.v>0?0.314*r/T.v*1e3:Infinity;
 $('t-kf').innerHTML=[['r₀ at λ',`${p3(r*100)} cm`,`λ = ${l.toFixed(2)} µm`],['D/r₀',p3(Dr),`≈ ${Math.round(Dr*Dr)} speckles`],['Seeing FWHM',`${p3(see)}″`,`${p3(0.98*Dr)} λ/D`],['τ₀ at λ',isFinite(t0)?`${p3(t0)} ms`:'∞','0.314 r₀ / v'],['Phase variance',`${p3((T.tt?0.134:1.03)*Math.pow(Dr,5/3))} rad²`,T.tt?'0.134 (D/r₀)^5/3, tip-tilt removed':'1.03 (D/r₀)^5/3'],['λ/D',`${p3(l*1e-6/T.D*206264806.2)} mas`,`D = ${T.D} m`],['Short-exposure Strehl',pc(SE),`brightest speckle · mean ${pc(leN?seSum/leN:0)}`],['Long-exposure Strehl',pc(SL),`${leN} frames · Kolmogorov ≈ ${pc(thLE())} · mean on-axis ${pc(leN?scSum/leN:0)}`]]
  .map((k,i)=>`<div class="${i===7?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 $('t-warn').textContent=(NP/Dr<3?`The pupil has ${(NP/Dr).toFixed(1)} pixels per r₀ (fewer than 3): phase under-sampled, results approximate. `:'')+`Screen 8D long, repeats every ${T.v>0?p3(8*T.D/T.v/TS[T.ts]):'∞'} s at this playback speed. The short-exposure Strehl is the brightest speckle of each frame, wherever it lands; the long exposure is the peak of the summed image. The brightest speckle wanders and changes, so the mean of the frame peaks is always above the peak of the mean: short > long, even with tip-tilt corrected. The on-axis short-exposure value (orange) averages to the long-exposure intensity on axis. Dashed purple: Kolmogorov estimate (L₀ = ∞, infinite average). A finite L₀ and the finite screen reduce the image motion, so the measured long-exposure Strehl is higher, especially without tip-tilt correction.`}
let rgT=0;
const lab=()=>{$('t-lv').textContent=`${lam().toFixed(2)} µm`;$('t-r0v').textContent=`${T.r0} cm`;$('t-vv').textContent=`${T.v} m/s`;$('t-L0v').textContent=`${T.L0} m`;$('t-Dv').textContent=`${T.D} m`;$('t-tsv').textContent=TS[T.ts]===1?'real time':`×${TS[T.ts]}`};
for(const[id,k,regen,reset]of[['t-l','l',0,1],['t-r0','r0',0,1],['t-v','v',0,0],['t-L0','L0',1,1],['t-D','D',1,1],['t-ts','ts',0,0]]){$(id).value=T[k];$(id).addEventListener('input',e=>{T[k]=+e.target.value;lab();if(k==='L0'){ED=null}if(regen){clearTimeout(rgT);rgT=setTimeout(makeScreen,150)}else if(reset)resetLE();saveT()})}
$('t-tt').checked=T.tt;$('t-tt').addEventListener('change',e=>{T.tt=e.target.checked;resetLE();saveT()});
$('t-rlog').checked=!!T.rlog;$('t-rlog').addEventListener('change',e=>{T.rlog=e.target.checked;saveT()});
$('t-hlog').checked=T.hlog!==false;$('t-hlog').addEventListener('change',e=>{T.hlog=e.target.checked;saveT()});
$('t-cog').checked=!!T.cog;$('t-cog').addEventListener('change',e=>{T.cog=e.target.checked;saveT()});
$('t-cogt').value=T.cogt??1;$('t-cogt').addEventListener('input',e=>{const v=parseFloat(String(e.target.value).replace(',','.'));if(v>=0&&v<100){T.cogt=v;saveT()}});
$('t-play').addEventListener('click',()=>{playing=!playing;$('t-play').textContent=playing?'Pause':'Play'});
$('t-rst').addEventListener('click',resetLE);
let vis=false,last=0;const io=new IntersectionObserver(es=>{vis=es.some(e=>e.isIntersecting)});io.observe($('t-side'));
function loop(t){requestAnimationFrame(loop);const dt=last?Math.min(0.1,(t-last)/1000):0;last=t;if(!vis||$('v-turb').hidden)return;frame(dt);drawSide(dt);drawPhase();drawPsf('t-se',RE,npix*npix);if(leN)drawPsf('t-le',LE,leN*npix*npix);drawHist();drawRad();kf()}
lab();makeScreen();requestAnimationFrame(loop);
// ================= Error budget =================
const EX=[{n:'Fitting',v:120,e:'fit'},{n:'Aliasing',v:70,e:'alias'},{n:'Servo lag (temporal)',v:50,e:'servo'},{n:'WFS noise',v:60,e:'noise'},{n:'Anisoplanatism',v:30,e:'aniso'},{n:'Differential refraction (WFS vs science)',v:10,e:'dar'},{n:'NCPA',v:40},{n:'Telescope: segment phasing and static',v:50},{n:'Calibration and misregistration',v:20},{n:'Low-wind effect and island effect',v:20},{n:'Scintillation',v:10}];
let BD={rows:EX.map(r=>({...r})),k:0.28,nd:2,g:0.4,ws:'sh',th:1,j:2,l:2.2,link:true};
try{const s=JSON.parse(localStorage.getItem('optBud3')||'null');if(s&&Array.isArray(s.rows))BD={...BD,...s}}catch(e){}
const saveB=()=>{try{localStorage.setItem('optBud3',JSON.stringify(BD))}catch(e){}};
const esc=t=>String(t).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const atm=()=>{const g=id=>num($(id)?.value);const r0=(g('s-r0')||12.6)/100,z=(g('s-z')||0)*Math.PI/180,v=g('s-v')||10,hb=(g('s-h')||5)*1000,D=g('s-D')||38.5,rz=r0*Math.pow(Math.cos(z),0.6);return{rz,t0:0.314*rz/v,th0:0.314*Math.cos(z)*rz/hb,D}};
const toNm=rad2=>Math.sqrt(Math.max(0,rad2))*500/TAU;
const PHR=()=>window.PHB&&window.PHB.R;
const geomB=()=>{const R=PHR(),a=atm(),ns=R?Math.max(1,Math.round(window.PHB.P.ns)):80,f=R?window.PHB.P.f:1000;return{d:a.D/ns,f,tau:BD.nd/f}};
const nref=l=>{const s2=1/(l*l);return 1e-6*(64.328+29498.1/(146-s2)+255.4/(41-s2))};
// WFS noise in nm for a given SNR per subaperture and sensing wavelength (µm)
function noiseNm(snr,lw){const a=atm(),g=geomB(),r0w=a.rz*Math.pow(lw/0.5,1.2),K2=BD.ws==='pyr'?1:1+(g.d/r0w)**2,gn=Math.min(1.99,Math.max(0.01,BD.g)),v=(Math.PI**2/2)*K2/Math.max(1e-9,snr)**2*gn/(2-gn);return Math.sqrt(v)*lw*1000/TAU}
function estimates(){const a=atm(),g=geomB(),fitv=BD.k*Math.pow(g.d/a.rz,5/3),R=PHR();
 const lw=R&&isFinite(R.leff)?R.leff:0.75,snr=R?R.snr:10,hp=R?(window.PHB.P.site==='cha'?5050:window.PHB.P.site==='par'?2635:3046):3046,z=R?R.z:30;
 const dth=Math.abs(nref(lw)-nref(BD.l>0?BD.l:2.2))*Math.exp(-hp/8000)*Math.tan(Math.min(z,85)*Math.PI/180);
 return{fit:toNm(fitv),alias:toNm(fitv/3),servo:toNm(Math.pow(g.tau/a.t0,5/3)),aniso:toNm(Math.pow(BD.th*AS/a.th0,5/3)),noise:noiseNm(snr,lw),dar:toNm(Math.pow(dth/a.th0,5/3)),dth,g,lw,snr}}
function rowsHTML(){const E=estimates();$('b-rows').innerHTML=BD.rows.map((r,i)=>`<tr><td><input class="n" data-i="${i}" value="${esc(r.n)}" aria-label="Term name"></td><td class="r"><input class="v" data-i="${i}" inputmode="decimal" value="${esc(r.v)}" aria-label="Value in nm RMS"></td><td class="r num">${r.e?p3(E[r.e])+' nm':'—'}</td><td class="r num" id="b-s${i}"></td><td><button type="button" class="x" data-i="${i}" aria-label="Remove term">×</button></td></tr>`).join('');calc()}
function calc(){const E=estimates();BD.rows.forEach((r,i)=>{if(BD.link&&r.e&&isFinite(E[r.e]))r.v=+E[r.e].toFixed(1);const row=$('b-rows').rows[i];if(!row)return;const c=row.cells[2];if(c)c.textContent=r.e?p3(E[r.e])+' nm':'—';const inp=row.querySelector('input.v');if(inp){inp.disabled=!!(BD.link&&r.e);if(BD.link&&r.e)inp.value=r.v}});
 $('b-d').value=p3(E.g.d);$('b-pinfo').textContent=`From the photon budget: d = ${p3(E.g.d*100)} cm, frame rate ${p3(E.g.f)} Hz, delay ${p3(E.g.tau*1e3)} ms, SNR ${p3(E.snr)} per subaperture at λ_WFS = ${p3(E.lw)} µm; differential refraction WFS–science ${p3(E.dth/AS*1000)} mas at the zenith angle above.`;
 window.BUD={noise:noiseNm,strehl:null};
 const v2=BD.rows.reduce((s,r)=>s+(num(r.v)>0?num(r.v)**2:0),0),sig=Math.sqrt(v2),a=atm(),l=BD.l>0?BD.l:2.2,ld=l*1e-6/a.D/AS*1e3,jf=1/(1+Math.PI**2/2*(BD.j/ld)**2),sm=Math.exp(-((TAU*sig/(l*1000))**2));
 BD.rows.forEach((r,i)=>{const e=$('b-s'+i);if(e)e.textContent=v2?(100*(num(r.v)>0?num(r.v)**2:0)/v2).toFixed(1)+' %':'—'});
 $('b-sig').textContent=`${p3(sig)} nm RMS`;$('b-sig2').textContent=`${(sig/(l*1000)).toPrecision(3)} λ · ${(TAU*sig/(l*1000)).toPrecision(3)} rad at ${l} µm`;
 $('b-kf').innerHTML=[['Maréchal Strehl',pc(sm),`at λ = ${l} µm`],['Jitter factor',pc(jf),`${BD.j} mas vs λ/D = ${p3(ld)} mas`],['Strehl incl. jitter',pc(sm*jf),'Maréchal × jitter'],['Largest term',BD.rows.length?esc(BD.rows.reduce((b,r)=>(num(r.v)||0)>(num(b.v)||0)?r:b).n):'—',v2?'share shown below':'']].map((k,i)=>`<div class="${i===2?'hot':''}"><span>${k[0]}</span><b class="num" style="${i===3?'font-size:18px;white-space:normal':''}">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 const srt=BD.rows.map(r=>({n:r.n,v:num(r.v)>0?num(r.v)**2:0})).sort((p,q)=>q.v-p.v);
 $('b-sh').innerHTML=srt.map(r=>`<div class="shr"><span>${esc(r.n)}</span><span class="tr"><i style="width:${v2?100*r.v/v2:0}%"></i></span><span class="num" style="text-align:right">${v2?(100*r.v/v2).toFixed(0):0} %</span></div>`).join('');
 const B=[['V',0.55],['R',0.64],['I',0.8],['J',1.25],['H',1.65],['K',2.2],['L',3.5],['M',4.8]];
 if($('b-tab'))$('b-tab').innerHTML=B.map(([b,x])=>{const s=Math.exp(-((TAU*sig/(x*1000))**2)),ldx=x*1e-6/a.D/AS*1e3,j=1/(1+Math.PI**2/2*(BD.j/ldx)**2);return `<tr><td>${b}</td><td class="r num">${x}</td><td class="r num">${pc(s)}</td><td class="r num">${pc(s*j)}</td></tr>`}).join('');
 window.BUD.strehl=x=>{const s=Math.exp(-((TAU*sig/(x*1000))**2)),ldx=x*1e-6/a.D/AS*1e3;return s/(1+Math.PI**2/2*(BD.j/ldx)**2)};window.BUD.sig=sig;saveB();document.dispatchEvent(new Event('bud-update'))}
$('b-rows').addEventListener('input',e=>{const i=+e.target.dataset.i;if(!(i>=0))return;if(e.target.classList.contains('n'))BD.rows[i].n=e.target.value;else BD.rows[i].v=e.target.value;calc()});
$('b-rows').addEventListener('click',e=>{const b=e.target.closest('.x');if(!b)return;BD.rows.splice(+b.dataset.i,1);rowsHTML()});
$('b-add').addEventListener('click',()=>{BD.rows.push({n:'New term',v:0});rowsHTML()});
$('b-est').addEventListener('click',()=>{const E=estimates();for(const r of BD.rows)if(r.e)r.v=+E[r.e].toFixed(1);rowsHTML()});
$('b-rst').addEventListener('click',()=>{BD.rows=EX.map(r=>({...r}));rowsHTML()});
for(const[id,k]of[['b-k','k'],['b-nd','nd'],['b-g','g'],['b-th','th'],['b-j','j'],['b-l','l']]){$(id).value=BD[k];$(id).addEventListener('input',e=>{const v=num(e.target.value);if(v>=0){BD[k]=v;calc()}})}
$('b-ws').value=BD.ws;$('b-ws').addEventListener('change',e=>{BD.ws=e.target.value;calc()});
$('b-link').checked=!!BD.link;$('b-link').addEventListener('change',e=>{BD.link=e.target.checked;rowsHTML()});
document.addEventListener('phb-update',()=>{if($('b-rows').rows.length)calc()});
for(const id of['s-r0','s-see','s-z','s-v','s-h','s-D'])$(id)?.addEventListener('input',()=>setTimeout(calc,0));
rowsHTML();
const ro=new ResizeObserver(()=>{ED=null});ro.observe($('t-side'));
}
