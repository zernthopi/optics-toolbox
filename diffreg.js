// Diffraction regimes: plane-wave (angular spectrum), Fresnel and Fraunhofer propagation behind an aperture.
{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI;
const f3=v=>{const a=Math.abs(v);return!isFinite(v)?'–':a===0?'0':a>=1e4||a<1e-3?v.toExponential(2):a>=100?v.toFixed(1):a>=10?v.toFixed(2):v.toFixed(3)};
const len=um=>{const a=Math.abs(um);return a>=1e6?f3(um*1e-6)+' m':a>=1e3?f3(um*1e-3)+' mm':f3(um)+' µm'};
const num=v=>parseFloat(String(v).replace(',','.'));
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const FONT='UIsym,KaTeX_Main,serif';
const nice=(span,n)=>{const r=span/Math.max(1,n),p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p};
function fft(re,im,n,inv){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=(inv?2:-2)*PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=s+k,b=a+h,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}
 if(inv)for(let i=0;i<n;i++){re[i]/=n;im[i]/=n}}
// Fresnel integrals C, S: power series for |u| <= 3, asymptotic expansion beyond (error < 1e-6)
function fres(u){const sg=u<0?-1:1;u=Math.abs(u);
 if(u<=3){let c=0,s=0,tr=u,ti=0;const a=PI/2*u*u;for(let n=0;n<80;n++){const d=2*n+1;c+=tr/d;s+=ti/d;const nr=-ti*a/(n+1),ni=tr*a/(n+1);tr=nr;ti=ni;if(Math.abs(tr)+Math.abs(ti)<1e-17)break}return[sg*c,sg*s]}
 const x=PI*u*u,x2=1/(x*x),f=(1-3*x2+105*x2*x2-10395*x2*x2*x2)/(PI*u),g=(1-15*x2+945*x2*x2-135135*x2*x2*x2)/(PI*PI*u*u*u),a=x/2,c=Math.cos(a),sn=Math.sin(a);
 return[sg*(0.5+f*sn-g*c),sg*(0.5-f*c-g*sn)]}

const DEF={ap:'slit',a:100,lam:0.633,lz:0,va:4,norm:true};
let P={...DEF};try{const s=JSON.parse(localStorage.getItem('optFR1')||'null');if(s)P={...P,...s}}catch(e){}
const save=()=>{try{localStorage.setItem('optFR1',JSON.stringify(P))}catch(e){}};
// apertures in units of a: list of open intervals
const apert=()=>P.ap==='slit'?[[-0.5,0.5]]:P.ap==='double'?[[-2,-1],[1,2]]:Array.from({length:7},(_,k)=>[(k-3)*2-0.5,(k-3)*2+0.5]);
const half=()=>P.ap==='slit'?0.5:P.ap==='double'?2:6.5;// geometric half width (units of a)
const zF=()=>P.a*P.a/P.lam;// a²/λ in µm
const zNow=()=>zF()*10**P.lz;// distance in µm, lz = log10(z / (a²/λ))
// Fresnel field (relative to the incident plane wave) at x (µm) and z (µm)
function fresnelU(x,z){const k=Math.sqrt(2/(P.lam*z));let dc=0,ds=0;for(const[u1,u2]of apert()){const v1=k*(u1*P.a-x),v2=k*(u2*P.a-x),A=fres(v1),B=fres(v2);dc+=B[0]-A[0];ds+=B[1]-A[1]}return[(dc+ds)/2,(ds-dc)/2]}
// Fraunhofer field (amplitude and phase relative to the incident wave, quadratic phase dropped)
function fraunI(x,z){let re=0,im=0;const s=P.a/Math.sqrt(P.lam*z);for(const[u1,u2]of apert()){const c=(u1+u2)/2*P.a,w=(u2-u1)*P.a,arg=PI*w*x/(P.lam*z),sc=Math.abs(arg)<1e-9?1:Math.sin(arg)/arg,ph=-TAU*c*x/(P.lam*z);re+=s*(w/P.a)*sc*Math.cos(ph);im+=s*(w/P.a)*sc*Math.sin(ph)}return re*re+im*im}
// angular spectrum (exact scalar propagation, plane-wave decomposition) on a window of width L (µm)
function angSpec(z,L,N){const re=new Float64Array(N),im=new Float64Array(N),dx=L/N,ap=apert(),x0=(-N/2+0.5)*dx;
 // exact Fourier transform of the open intervals, sampled at f = k/L (no staircase at the slit edges)
 for(let m=0;m<N;m++){const k=m<N/2?m:m-N,f=k/L;let r=0,i=0;for(const[u1,u2]of ap){const c=(u1+u2)/2*P.a-x0,w=(u2-u1)*P.a,arg=PI*w*f,sc=Math.abs(arg)<1e-12?1:Math.sin(arg)/arg,ph=-TAU*c*f;r+=w*sc*Math.cos(ph);i+=w*sc*Math.sin(ph)}re[m]=r/dx;im[m]=i/dx}for(let m=0;m<N;m++){const k=m<N/2?m:m-N,fx=k/L,s=1/(P.lam*P.lam)-fx*fx;if(s<0){const d=Math.exp(-TAU*z*Math.sqrt(-s));re[m]*=d;im[m]*=d;continue}const ph=TAU*z*(Math.sqrt(s)-1/P.lam),c=Math.cos(ph),sn=Math.sin(ph),r=re[m]*c-im[m]*sn;im[m]=re[m]*sn+im[m]*c;re[m]=r}
 fft(re,im,N,true);const I=new Float64Array(N);for(let i=0;i<N;i++)I[i]=re[i]*re[i]+im[i]*im[i];return{I,dx}}

// ---------- intensity map versus log distance ----------
let MAP=null;
function mapCalc(){const Nz=300,Ny=200,I=new Float32Array(Nz*Ny),H=half();
 for(let q=0;q<Nz;q++){const lz=-2+4*(q+0.5)/Nz,z=zF()*10**lz,W=H*P.a+P.lam*z/P.a;let mx=0;const col=new Float32Array(Ny);
  for(let j=0;j<Ny;j++){const y=2.6*(1-2*(j+0.5)/Ny),[r,i]=fresnelU(y*W,z),v=r*r+i*i;col[j]=v;if(v>mx)mx=v}
  for(let j=0;j<Ny;j++)I[j*Nz+q]=P.norm?col[j]/(mx||1):col[j]}
 if(!P.norm){let mx=0;for(const v of I)if(v>mx)mx=v;for(let k=0;k<I.length;k++)I[k]/=mx||1}MAP={I,Nz,Ny}}
function drawMap(){const c=$('fr-map');if(!c.clientWidth)return;if(!MAP)mapCalc();const{w,h,dpr}=fit(c),x=c.getContext('2d'),m={l:46*dpr,r:10*dpr,t:22*dpr,b:30*dpr},W=w-m.l-m.r,H=h-m.t-m.b;
 const o=document.createElement('canvas');o.width=MAP.Nz;o.height=MAP.Ny;const ox=o.getContext('2d'),id=ox.createImageData(MAP.Nz,MAP.Ny);
 for(let k=0;k<MAP.I.length;k++){const cl=inf(Math.sqrt(MAP.I[k]));id.data[4*k]=cl[0];id.data[4*k+1]=cl[1];id.data[4*k+2]=cl[2];id.data[4*k+3]=255}
 ox.putImageData(id,0,0);x.fillStyle='#000';x.fillRect(0,0,w,h);x.imageSmoothingEnabled=true;x.drawImage(o,m.l,m.t,W,H);
 const X=lz=>m.l+(lz+2)/4*W;x.font=`${12*dpr}px ${FONT}`;x.textAlign='center';
 // regime bands
 const bands=[[-2,-1,'near field'],[-1,0.3,'Fresnel'],[0.3,2,'Fraunhofer']];x.fillStyle='rgba(0,0,0,.55)';x.fillRect(m.l,0,W,m.t);
 for(const[a,b,t]of bands){x.fillStyle=t==='Fresnel'?'#ffd21f':t==='near field'?'#e8e8e2':'#b06cff';x.fillText(t,(X(a)+X(b))/2,14*dpr);x.strokeStyle='rgba(255,255,255,.35)';x.setLineDash([3*dpr,4*dpr]);if(a>-2){x.beginPath();x.moveTo(X(a),m.t);x.lineTo(X(a),m.t+H);x.stroke()}x.setLineDash([])}
 x.fillStyle='#ccc';for(const lz of[-2,-1,0,1,2]){x.fillText(lz===0?'a²/λ':`10${lz<0?'⁻':''}${'⁰¹²'[Math.abs(lz)]} a²/λ`,X(lz),h-m.b+16*dpr)}
 x.textAlign='left';x.fillText('z (log)',m.l,h-3*dpr);x.textAlign='right';x.fillText(`N_F = 1`,X(0)-4*dpr,m.t+H-6*dpr);
 x.textAlign='right';for(const y of[-2,-1,0,1,2])x.fillText(`${y}`,m.l-6*dpr,m.t+(1-(y+2.6)/5.2)*H+4*dpr);
 x.save();x.translate(12*dpr,m.t+H/2);x.rotate(-PI/2);x.textAlign='center';x.fillText('x / (geometric half-width + λz/a)',0,0);x.restore();
 const zx=X(P.lz);x.strokeStyle='#7fe0ff';x.lineWidth=2*dpr;x.beginPath();x.moveTo(zx,m.t);x.lineTo(zx,m.t+H);x.stroke();MAPG={l:m.l/dpr,W:W/dpr}}
let MAPG=null;

// ---------- wave crests (angular spectrum on a visual scale) ----------
let WV=null;
function waveCalc(){const A=Math.max(2,P.va),lam=1/A,N=512,L=12,z2=Math.max(3,2.5*A),z1=-0.16*z2,Nz=Math.max(400,Math.min(1400,Math.ceil((z2-z1)*A*9))),Nx=170,xr=3,dx=L/N;
 const re0=new Float64Array(N),im0=new Float64Array(N),ap=apert(),sc=P.ap==='slit'?1:P.ap==='double'?0.55:0.25;
 for(let i=0;i<N;i++){const x=(i-N/2+0.5)*dx/sc;re0[i]=ap.some(([u1,u2])=>x>=u1&&x<=u2)?1:0}
 fft(re0,im0,N,false);const amp=new Float32Array(Nz*Nx),pha=new Float32Array(Nz*Nx),k=TAU/lam;
 const re=new Float64Array(N),im=new Float64Array(N);
 for(let q=0;q<Nz;q++){const z=z1+(q+0.5)/Nz*(z2-z1);
  if(z<0){for(let j=0;j<Nx;j++){amp[j*Nz+q]=1;pha[j*Nz+q]=k*z}continue}
  for(let m=0;m<N;m++){const kk=m<N/2?m:m-N,fx=kk/L,s=1/(lam*lam)-fx*fx;let r=re0[m],i=im0[m];if(s<0){const d=Math.exp(-TAU*z*Math.sqrt(-s));re[m]=r*d;im[m]=i*d}else{const ph=TAU*z*Math.sqrt(s),c=Math.cos(ph),sn=Math.sin(ph);re[m]=r*c-i*sn;im[m]=r*sn+i*c}}
  fft(re,im,N,true);
  for(let j=0;j<Nx;j++){const xx=xr*(1-2*(j+0.5)/Nx),fi=xx/dx+N/2-0.5,i0=Math.max(0,Math.min(N-2,Math.floor(fi))),t=fi-i0,R=re[i0]*(1-t)+re[i0+1]*t,I=im[i0]*(1-t)+im[i0+1]*t;amp[j*Nz+q]=Math.hypot(R,I);pha[j*Nz+q]=Math.atan2(I,R)}}
 WV={amp,pha,Nz,Nx,z1,z2,xr,A,sc,img:null}}
function drawWave(t){const c=$('fr-wave');if(!c.clientWidth)return;if(!WV)waveCalc();const dpr=Math.min(2,window.devicePixelRatio||1),w=Math.round(c.clientWidth*dpr),h=Math.round(c.clientHeight*dpr);if(c.width!==w||c.height!==h){c.width=w;c.height=h}
 const x=c.getContext('2d'),{amp,pha,Nz,Nx}=WV;if(!WV.img){WV.o=document.createElement('canvas');WV.o.width=Nz;WV.o.height=Nx;WV.img=WV.o.getContext('2d').createImageData(Nz,Nx)}
 const d=WV.img.data,wt=t;for(let k=0;k<Nz*Nx;k++){const a=Math.min(1.6,amp[k]),v=a*Math.cos(pha[k]-wt)/1.6;if(v>=0){d[4*k]=255*v;d[4*k+1]=210*v;d[4*k+2]=31*v}else{d[4*k]=-176*v;d[4*k+1]=-108*v;d[4*k+2]=-255*v}d[4*k+3]=255}
 WV.o.getContext('2d').putImageData(WV.img,0,0);x.imageSmoothingEnabled=true;x.drawImage(WV.o,0,0,w,h);
 // screen with the openings
 const Z=z=>(z-WV.z1)/(WV.z2-WV.z1)*w,Yx=u=>(1-(u*WV.sc+WV.xr)/(2*WV.xr))*h,zs=Z(0);x.fillStyle='#e8e8e2';const ap=apert().map(([a,b])=>[Yx(b),Yx(a)]).sort((p,q)=>p[0]-q[0]);let y0=0;for(const[a,b]of ap){x.fillRect(zs-2*dpr,y0,4*dpr,Math.max(0,a-y0));y0=b}x.fillRect(zs-2*dpr,y0,4*dpr,h-y0);
 x.font=`${12*dpr}px ${FONT}`;const lab=(t,X0,Y0,al)=>{x.textAlign=al;const tw=x.measureText(t).width;x.fillStyle='rgba(0,0,0,.65)';x.fillRect(al==='right'?X0-tw-4*dpr:X0-4*dpr,Y0-12*dpr,tw+8*dpr,16*dpr);x.fillStyle='#fff';x.fillText(t,X0,Y0);x.textAlign='left'};lab('plane wave',zs-8*dpr,18*dpr,'right');lab('aperture',zs+8*dpr,18*dpr,'left');
 const zn=WV.A;// N_F = 1 at z = a²/λ = A (units of a)
 if(zn<WV.z2){const X1=Z(zn);x.strokeStyle='rgba(255,255,255,.6)';x.setLineDash([4*dpr,4*dpr]);x.beginPath();x.moveTo(X1,0);x.lineTo(X1,h);x.stroke();x.setLineDash([]);x.fillText('N_F = 1',X1+5*dpr,h-8*dpr)}}

// ---------- profile at the selected distance: three propagation models ----------
function drawPro(){const s=$('fr-pro'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const z=zNow(),Hh=half()*P.a,Wd=Hh+P.lam*z/P.a,xm=2.6*Wd,m={l:46,r:10,t:16,b:30};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const n=420,xs=Array.from({length:n},(_,i)=>-xm+2*xm*i/(n-1)),Fr=xs.map(v=>{const[r,i]=fresnelU(v,z);return r*r+i*i}),Fh=xs.map(v=>fraunI(v,z));
 const L=Math.max(16*Hh,4*xm,40*P.lam*z/P.a),dx0=Math.min(P.a/8,Math.sqrt(P.lam*z)/16),N=Math.min(65536,Math.max(4096,2**Math.ceil(Math.log2(L/dx0)))),{I:As,dx}=angSpec(z,L,N),Ai=xs.map(v=>{const fi=v/dx+N/2-0.5,i0=Math.max(0,Math.min(N-2,Math.floor(fi))),t=fi-i0;return As[i0]*(1-t)+As[i0+1]*t});
 const ap=apert(),G=xs.map(v=>ap.some(([u1,u2])=>v>=u1*P.a&&v<=u2*P.a)?1:0);
 const ym=Math.max(1.15,...Fr,...Ai)*1.08,X=v=>m.l+(v+xm)/(2*xm)*(W-m.l-m.r),Y=v=>m.t+(1-Math.min(v,ym)/ym)*(H-m.t-m.b);
 let h='';const st=nice(2*xm,6),[u,f]=xm>=1e4?['mm',1e-3]:['µm',1];for(let v=-Math.floor(xm/st)*st;v<=xm+1e-9;v+=st){const xx=X(v);h+=`<line x1="${xx}" x2="${xx}" y1="${m.t}" y2="${H-m.b}" stroke="#2e2e2c"/><text x="${xx}" y="${H-m.b+16}" text-anchor="middle">${+(v*f).toPrecision(3)}</text>`}
 const sy=nice(ym,4);for(let v=0;v<=ym+1e-9;v+=sy)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="#2e2e2c"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${+v.toPrecision(3)}</text>`;
 h+=`<text x="${W-m.r}" y="${H-3}" text-anchor="end">x (${u})</text><text x="${m.l}" y="${m.t-4}">I / I₀</text>`;
 const pth=a=>a.map((v,i)=>(i?'L':'M')+X(xs[i]).toFixed(1)+','+Y(v).toFixed(1)).join('');
 h+=`<path d="${pth(G)}" fill="rgba(232,232,226,.08)" stroke="#6a6a66" stroke-width="1.2"/>`;
 h+=`<path d="${pth(Fh)}" fill="none" stroke="#b06cff" stroke-width="1.8" stroke-dasharray="2 3"/>`;
 h+=`<path d="${pth(Fr)}" fill="none" stroke="#e8e8e2" stroke-width="1.5" stroke-dasharray="6 4"/>`;
 h+=`<path d="${pth(Ai)}" fill="none" stroke="#ffd21f" stroke-width="2.2"/>`;
 s.innerHTML=h;
 const NF=P.a*P.a/(P.lam*z),reg=NF>10?'near field':NF>0.5?'Fresnel':'Fraunhofer';
 $('fr-ph').textContent=`Intensity across the beam at z = ${len(z)} (N_F = ${f3(NF)}, ${reg})`;
 const rms=(a,b)=>{let s2=0,n2=0;for(let i=0;i<a.length;i++){s2+=(a[i]-b[i])**2;n2+=b[i]**2}return Math.sqrt(s2/(n2||1))};
 $('fr-kf').innerHTML=[['Fresnel number',f3(NF),`N_F = a²/(λz) at z = ${len(z)}`],['Regime',reg,NF>10?'shape of the aperture, ripples at the edges':NF>0.5?'fringes change with z':'shape fixed, size grows as λz/a'],['a²/λ',len(zF()),'N_F = 1: middle of the Fresnel zone'],['Diffraction angle',`${f3(P.lam/P.a*1e3)} mrad`,'first zero of a slit, λ/a'],['Fresnel vs exact',`${f3(100*rms(Fr,Ai))} %`,'RMS difference, paraxial error'],['Fraunhofer vs exact',`${f3(100*rms(Fh,Ai))} %`,'small only when N_F ≪ 1']].map((k,i)=>`<div class="${i===1?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('')}

// ---------- controls and animation ----------
function all(full){if(full){MAP=null;WV=null}save();drawMap();drawPro();$('fr-zN').value=+(zNow()*1e-3).toPrecision(4);$('fr-zR').value=P.lz;$('fr-NF').textContent=`N_F = ${f3(10**-P.lz)}`}
const pairs=[['a','fr-aR','fr-aN'],['lam','fr-lR','fr-lN'],['va','fr-vR','fr-vN']];
for(const[k,r,n]of pairs){$(r).value=P[k];$(n).value=P[k];for(const id of[r,n])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0))return;P[k]=v;$(id===r?n:r).value=v;if(k==='va'){WV=null;save()}else all(true)})}
$('fr-ap').value=P.ap;$('fr-ap').addEventListener('change',e=>{P.ap=e.target.value;all(true)});
$('fr-norm').checked=P.norm;$('fr-norm').addEventListener('change',e=>{P.norm=e.target.checked;MAP=null;all(false)});
$('fr-zR').addEventListener('input',e=>{P.lz=+e.target.value;all(false)});
$('fr-zN').addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0))return;P.lz=Math.max(-2,Math.min(2,Math.log10(v*1e3/zF())));drawMap();drawPro();$('fr-zR').value=P.lz;$('fr-NF').textContent=`N_F = ${f3(10**-P.lz)}`;save()});
{const c=$('fr-map');c.style.cursor='ew-resize';let dn=false;const set=e=>{if(!MAPG)return;const b=c.getBoundingClientRect(),f=(e.clientX-b.left-MAPG.l)/MAPG.W;P.lz=Math.max(-2,Math.min(2,-2+4*f));all(false)};
 c.addEventListener('pointerdown',e=>{dn=true;c.setPointerCapture(e.pointerId);set(e)});c.addEventListener('pointermove',e=>{if(dn)set(e)});c.addEventListener('pointerup',()=>dn=false)}
const RM=matchMedia('(prefers-reduced-motion: reduce)').matches;let play=false,wplay=!RM,t0=0,tw=0,lastP=0;
$('fr-play').addEventListener('click',()=>{play=!play;$('fr-play').textContent=play?'Pause the sweep':'Sweep z'});
$('fr-wp').textContent=wplay?'Pause the waves':'Animate the waves';$('fr-wp').addEventListener('click',()=>{wplay=!wplay;$('fr-wp').textContent=wplay?'Pause the waves':'Animate the waves';if(!wplay)drawWave(tw)});
let vis=false;new IntersectionObserver(es=>{vis=es.some(e=>e.isIntersecting)}).observe($('fr-wave'));
function loop(t){requestAnimationFrame(loop);const dt=t0?Math.min(0.1,(t-t0)/1000):0;t0=t;if(!vis||$('v-talbot').hidden)return;
 if(wplay){tw+=dt*5;drawWave(tw)}else if(!WV||!WV.img)drawWave(tw);
 if(play&&t-lastP>60){lastP=t;P.lz+=0.03;if(P.lz>2)P.lz=-2;all(false)}}
all(true);requestAnimationFrame(loop);
new ResizeObserver(()=>{drawMap();drawPro();drawWave(tw)}).observe($('fr-map'));
}
