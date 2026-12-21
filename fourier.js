{
const $=id=>document.getElementById(id);
const TAU=2*Math.PI;
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const DIV=t=>{const P=[176,108,255],Y=[255,210,31],e=t<0?P:Y,q=Math.min(1,Math.abs(t));return[e[0]*q,e[1]*q,e[2]*q]};
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const FONT='UIsym,KaTeX_Main,serif';
// ---------- FFT ----------
const FC={};
function getFFT(N){if(FC[N])return FC[N];const LG=Math.round(Math.log2(N)),rev=new Uint32Array(N),cs=new Float64Array(N/2),sn=new Float64Array(N/2);
 for(let i=0;i<N;i++){let r=0;for(let b=0;b<LG;b++)r|=((i>>b)&1)<<(LG-1-b);rev[i]=r}for(let i=0;i<N/2;i++){cs[i]=Math.cos(-TAU*i/N);sn[i]=Math.sin(-TAU*i/N)}
 return FC[N]=(re,im,o,st)=>{for(let i=0;i<N;i++){const j=rev[i];if(j>i){const a=o+i*st,b=o+j*st;let t=re[a];re[a]=re[b];re[b]=t;t=im[a];im[a]=im[b];im[b]=t}}
  for(let sz=2;sz<=N;sz<<=1){const h=sz>>1,stp=N/sz;for(let i=0;i<N;i+=sz)for(let k=0;k<h;k++){const a=o+(i+k)*st,b=a+h*st,wr=cs[k*stp],wi=sn[k*stp],xr=re[b]*wr-im[b]*wi,xi=re[b]*wi+im[b]*wr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi}}}}
// ---------- Part 1: Fourier transform ----------
const F={N:128,pad:2,view:'log',dyn:4,zoom:2,br:3,erase:false,pre:'hex'};
try{const s=JSON.parse(localStorage.getItem('optFT1')||'null');if(s)Object.assign(F,s)}catch(e){}
const saveF=()=>{try{localStorage.setItem('optFT1',JSON.stringify(F))}catch(e){}};
let A=new Float32Array(F.N*F.N);
function shape(name,N){const a=new Float32Array(N*N),c=N/2,R=0.4*N;let s=12345;const rnd=()=>(s=s*16807%2147483647)/2147483647;
 const set=f=>{for(let j=0;j<N;j++)for(let i=0;i<N;i++){const x=i+0.5-c,y=c-(j+0.5);a[j*N+i]=f(x,y)?1:0}};
 const hexIn=(x,y,r)=>{const ax=Math.abs(x),ay=Math.abs(y);return ax<=r*Math.sqrt(3)/2&&ay<=r-ax/Math.sqrt(3)};
 if(name==='hex')set((x,y)=>hexIn(x,y,R*1.05));
 else if(name==='circ')set((x,y)=>Math.hypot(x,y)<=R);
 else if(name==='elt')set((x,y)=>{const r=Math.hypot(x,y);if(r>R||r<0.28*R)return false;const t=Math.atan2(y,x);for(let k=0;k<6;k++){const p=k*Math.PI/3,d=Math.abs(-Math.sin(p)*x+Math.cos(p)*y),along=Math.cos(p)*x+Math.sin(p)*y;if(d<Math.max(0.6,N/200)&&along>0)return false}return true});
 else if(name==='seg'){const a0=N/22,g=Math.max(0.6,N/160);set((x,y)=>{if(Math.hypot(x,y)>R*1.02)return false;const q=(Math.sqrt(3)/3*x-y/3)/a0,r=(2/3*y)/a0;let cx=q,cz=r,cy=-q-r,rx=Math.round(cx),ry=Math.round(cy),rz=Math.round(cz);const dx=Math.abs(rx-cx),dy=Math.abs(ry-cy),dz=Math.abs(rz-cz);if(dx>dy&&dx>dz)rx=-ry-rz;else if(dy>dz)ry=-rx-rz;else rz=-rx-ry;const hx=a0*(Math.sqrt(3)*rx+Math.sqrt(3)/2*rz),hy=a0*1.5*rz;if(Math.hypot(hx,hy)>R)return false;return hexIn(x-hx,y-hy,a0-g)})}
 else if(name==='sq')set((x,y)=>Math.abs(x)<=0.6*R&&Math.abs(y)<=0.6*R);
 else if(name==='slit')set((x,y)=>Math.abs(x)<=Math.max(1,N/64)&&Math.abs(y)<=R);
 else if(name==='dslit')set((x,y)=>Math.abs(Math.abs(x)-N/12)<=Math.max(1,N/80)&&Math.abs(y)<=R);
 else if(name==='grat'){const p=N/16;set((x,y)=>Math.abs(y)<=R&&Math.abs(x)<=R&&((((x+1e3*p)%p)+p)%p)<p/2)}
 else if(name==='holes'){const P=[];for(let k=0;k<14;k++)P.push([(rnd()-0.5)*1.5*R,(rnd()-0.5)*1.5*R]);const r0=Math.max(1.2,N/48);set((x,y)=>P.some(p=>Math.hypot(x-p[0],y-p[1])<=r0))}
 return a}
const MAXM=2048,B={};const buf=M=>{if(!B[M]){for(const k in B)delete B[k];B[M]={re:new Float32Array(M*M),im:new Float32Array(M*M),I:new Float32Array(M*M),P:null}}return B[M]};
let FTmax=1;
let FTbg=0;
function computeFT(){const N=F.N,M=N*F.pad,o=(M-N)/2,b=buf(M),f=getFFT(M);b.re.fill(0);b.im.fill(0);
 let bs=0;for(let k=0;k<N;k++){bs+=A[k]+A[(N-1)*N+k]+A[k*N]+A[k*N+N-1]}const bg=bs/(4*N);FTbg=bg;
 for(let j=0;j<N;j++)for(let i=0;i<N;i++)b.re[(j+o)*M+i+o]=A[j*N+i]-bg;
 for(let r=o;r<o+N;r++)f(b.re,b.im,r*M,1);for(let c=0;c<M;c++)f(b.re,b.im,c,M);
 let mx=0;for(let k=0;k<M*M;k++){const v=b.re[k]*b.re[k]+b.im[k]*b.im[k];b.I[k]=v;if(v>mx)mx=v}FTmax=mx||1;
 if(FTbg>1e-6){const k0=0;b.I[k0]=Math.max(b.I[k0],mx);}
 if(F.view==='ph'){if(!b.P)b.P=new Float32Array(M*M);for(let l=0;l<M;l++)for(let k=0;k<M;k++){const q=l*M+k,s=(k+l)%2?-1:1;b.P[q]=Math.atan2(s*b.im[q],s*b.re[q])}}}
function drawIn(){const c=$('f-in');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),N=F.N,o=document.createElement('canvas');o.width=o.height=N;const ox=o.getContext('2d'),img=ox.createImageData(N,N);
 for(let k=0;k<N*N;k++){const v=A[k]*235+8;img.data[4*k]=v;img.data[4*k+1]=v;img.data[4*k+2]=v;img.data[4*k+3]=255}
 ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);
 const cs=w/N;if(cs>=5*dpr){x.strokeStyle='rgba(255,255,255,.08)';x.lineWidth=1;x.beginPath();for(let i=1;i<N;i++){const p=Math.round(i*cs)+.5;x.moveTo(p,0);x.lineTo(p,h);x.moveTo(0,p);x.lineTo(w,p)}x.stroke()}}
const hue=(t,l)=>{const h6=((t%1)+1)%1*6,C=l,X=C*(1-Math.abs(h6%2-1));const[r,g,b]=h6<1?[C,X,0]:h6<2?[X,C,0]:h6<3?[0,C,X]:h6<4?[0,X,C]:h6<5?[X,0,C]:[C,0,X];return[r*255,g*255,b*255]};
function drawOut(){const c=$('f-out');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),M=F.N*F.pad,C=Math.max(8,Math.round(M/F.zoom)),b=buf(M),o=document.createElement('canvas');o.width=o.height=C;const ox=o.getContext('2d'),img=ox.createImageData(C,C);
 for(let v=0;v<C;v++)for(let u=0;u<C;u++){const kx=(u-Math.floor(C/2)+M)%M,ky=(v-Math.floor(C/2)+M)%M,q=ky*M+kx,I=b.I[q]/FTmax,p=4*(v*C+u);let cl;
  if(F.view==='log')cl=inf((Math.log10(Math.max(I,1e-12))+F.dyn)/F.dyn);else if(F.view==='lin')cl=inf(I);else if(F.view==='amp')cl=inf(Math.sqrt(I));
  else{const t=Math.max(0,(Math.log10(Math.max(I,1e-12))+F.dyn)/F.dyn);cl=hue((b.P[q]+Math.PI)/TAU,Math.min(1,t*1.2))}
  img.data[p]=cl[0];img.data[p+1]=cl[1];img.data[p+2]=cl[2];img.data[p+3]=255}
 ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);
 if(F.view==='ph')PSFX.draw(c,{off:true,note:'cuts shown for intensity views'});
 else{const hc=Math.floor(C/2),at=(u,v)=>{const k=((Math.round(u*M)%M)+M)%M,l=((Math.round(-v*M)%M)+M)%M,I=b.I[l*M+k]/FTmax;return F.view==='amp'?Math.sqrt(I):I};
  const ofx=((hc+0.5)/C-0.5)*w,ofy=((hc+0.5)/C-0.5)*h;
  PSFX.draw(c,{f:at,half:C/2/M,unit:'cycles/pixel',through:'through 0',log:F.view==='log',dec:F.dyn,rect:[ofx,ofy,w,h],dpr,ctx:x,note:F.view==='amp'?'|F|':'|F|²'})}
 x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText(`±${(0.5/F.zoom).toFixed(3)} cycles/pixel`,10*dpr,h-12*dpr);
 const area=A.reduce((s,v)=>s+v,0);$('f-outt').textContent=F.view==='ph'?'Fourier transform, phase arg F':F.view==='amp'?'Fourier transform, amplitude |F|':`Fourier transform, intensity |F|²${F.view==='log'?' (log)':''}`;
 $('f-info').textContent=`Grid ${F.N} × ${F.N}, padding ×${F.pad} with the background level ${FTbg.toFixed(2)}: FFT on ${M} × ${M}.${FTbg>1e-6?' The uniform background only adds a spike at zero frequency (Babinet): the rest is the transform of the drawing minus the background.':''} Frequency step 1/${M} cycles/pixel. Open area ${area.toFixed(0)} pixels, peak |F|² = ${FTmax.toExponential(3)}${FTbg>1e-6?'':' (= area²)'}. Display ${F.view==='log'?`${F.dyn} decades below the peak`:F.view==='ph'?'phase as hue, brightness from log intensity':'linear, normalised to the peak'}.`}
let ftQ=0;const ftUpd=()=>{if(ftQ)return;ftQ=requestAnimationFrame(()=>{ftQ=0;computeFT();drawIn();drawOut()})};
function padFix(){for(const o of $('f-pad').options)o.disabled=F.N*(+o.value)>MAXM;while(F.N*F.pad>MAXM)F.pad/=2;$('f-pad').value=String(F.pad);$('f-br').max=String(Math.max(16,Math.round(F.N/12)))}
const ctl=[['f-N','N',v=>+v],['f-pad','pad',v=>+v],['f-view','view',v=>v],['f-dyn','dyn',v=>+v],['f-zoom','zoom',v=>+v]];
for(const[id,k,cv]of ctl){$(id).value=String(F[k]);$(id).addEventListener('change',e=>{F[k]=cv(e.target.value);padFix();if(k==='N'){A=F.pre==='up'&&UPF?upArr(F.N):shape(F.pre==='custom'||F.pre==='up'?'blank':F.pre,F.N)}if(k==='N'&&F.pre==='custom'){F.pre='blank';$('f-pre').value='blank'}saveF();ftUpd()})}
let UPF=null;
function upArr(N){const c=document.createElement('canvas');c.width=c.height=N;const x=c.getContext('2d'),s=Math.min(UPF.width,UPF.height);x.fillStyle='#000';x.fillRect(0,0,N,N);x.imageSmoothingQuality='high';x.drawImage(UPF,(UPF.width-s)/2,(UPF.height-s)/2,s,s,0,0,N,N);const d=x.getImageData(0,0,N,N).data,a=new Float32Array(N*N);for(let q=0;q<N*N;q++)a[q]=(0.2126*d[4*q]+0.7152*d[4*q+1]+0.0722*d[4*q+2])/255;return a}
function fLoad(f){if(!f||!/^image\//.test(f.type)){$('f-pre').value=F.pre==='custom'?'blank':F.pre;return}const im=new Image();im.onload=()=>{UPF=im;UPF.fname=f.name;F.pre='up';$('f-pre').value='up';A=upArr(F.N);$('f-iname').textContent=`${f.name} · ${im.width} × ${im.height} px, centre square resampled to the grid, grey levels 0 to 1`;saveF();ftUpd()};im.onerror=()=>{$('f-iname').textContent='This file could not be read as an image.'};im.src=URL.createObjectURL(f)}
if(F.pre==='up')F.pre='hex';
padFix();$('f-pre').value=F.pre==='custom'?'blank':F.pre;A=shape($('f-pre').value,F.N);
$('f-pre').addEventListener('change',e=>{if(e.target.value==='up'){if(UPF){F.pre='up';A=upArr(F.N);saveF();ftUpd()}else{e.target.value=F.pre==='custom'?'blank':F.pre;$('f-up').click()}return}F.pre=e.target.value;$('f-iname').textContent='';A=shape(F.pre,F.N);saveF();ftUpd()});
$('f-load').addEventListener('click',()=>$('f-up').click());
$('f-up').addEventListener('change',e=>{fLoad(e.target.files&&e.target.files[0]);e.target.value=''});
{const d=$('f-drop');for(const ev of['dragenter','dragover'])d.addEventListener(ev,e=>{e.preventDefault();d.classList.add('over')});for(const ev of['dragleave','drop'])d.addEventListener(ev,()=>d.classList.remove('over'));d.addEventListener('drop',e=>{e.preventDefault();fLoad(e.dataTransfer.files&&e.dataTransfer.files[0])})}
$('f-br').value=F.br;$('f-brv').textContent=F.br+' px';$('f-br').addEventListener('input',e=>{F.br=+e.target.value;$('f-brv').textContent=F.br+' px';saveF()});
DK.toolbar($('f-tools'),F,()=>{saveF();shF&&shF.cur()});let shF=null;
$('f-clr').addEventListener('click',()=>{A.fill(0);F.pre='custom';ftUpd()});
$('f-inv').addEventListener('click',()=>{for(let k=0;k<A.length;k++)A[k]=1-A[k];F.pre='custom';ftUpd()});
function paintF(cx,cy,erase){const N=F.N,r=F.br/2;for(let j=Math.floor(cy-r-1);j<=cy+r+1;j++)for(let i=Math.floor(cx-r-1);i<=cx+r+1;i++){if(i<0||j<0||i>=N||j>=N)continue;if(Math.hypot(i+0.5-cx,j+0.5-cy)<=Math.max(0.5,r))A[j*N+i]=erase?0:1}}
function bindDraw(c,N,paint,done){let last=null,er=false;const pos=e=>{const b=c.getBoundingClientRect();return[(e.clientX-b.left)/b.width*N(),(e.clientY-b.top)/b.height*N()]};
 c.addEventListener('contextmenu',e=>e.preventDefault());
 c.addEventListener('pointerdown',e=>{er=e.button===2;c.setPointerCapture(e.pointerId);last=pos(e);paint(last[0],last[1],er);done()});
 c.addEventListener('pointermove',e=>{if(!last)return;const p=pos(e),d=Math.hypot(p[0]-last[0],p[1]-last[1]),n=Math.max(1,Math.ceil(d/0.5));for(let s=1;s<=n;s++)paint(last[0]+(p[0]-last[0])*s/n,last[1]+(p[1]-last[1])*s/n,er);last=p;done()});
 const up=()=>{if(last){last=null;done(true)}};c.addEventListener('pointerup',up);c.addEventListener('pointercancel',up)}
shF=DK.bindShapes($('f-in'),{n:()=>F.N,arr:()=>A,st:F,thick:()=>F.br,brush:()=>F.br,pos:(e,N=()=>F.N)=>{const b=e.target.getBoundingClientRect();return[(e.clientX-b.left)/b.width*N(),(e.clientY-b.top)/b.height*N()]},done:fin=>{F.pre='custom';if(fin||F.N*F.pad<=1024)ftUpd();else drawIn()}});
bindDraw($('f-in'),()=>F.N,(x,y,er)=>paintF(x,y,er||F.erase),fin=>{F.pre='custom';if(fin||F.N*F.pad<=1024)ftUpd();else drawIn()});
// ---------- Part 2: convolution ----------
const CN=32;const CV={k:5,kp:'edge',val:1,flip:true,sp:2,loop:true,erase:false,dig:'3'};
try{const s=(()=>{let s=JSON.parse(localStorage.getItem('optCV3')||'null');if(!s){s=JSON.parse(localStorage.getItem('optCV2')||'null');if(s)delete s.sp}return s})();if(s)Object.assign(CV,s)}catch(e){}
const saveC=()=>{try{localStorage.setItem('optCV3',JSON.stringify(CV))}catch(e){}};
let I=new Float32Array(CN*CN),K=new Float32Array(CV.k*CV.k),O=new Float32Array(CN*CN),Omin=0,Omax=1,pos=0,playing=true,hold=0;
const SPEEDS=[2,5,10,20,30,60,120,240,480,960,Infinity];let acc=0,lastT=0;
function digit(d){const c=document.createElement('canvas');c.width=c.height=CN;const x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,CN,CN);x.fillStyle='#fff';x.font='bold 27px system-ui,"Segoe UI",Arial,sans-serif';x.textAlign='center';x.textBaseline='middle';x.fillText(d,CN/2,CN/2+1.5);const D=x.getImageData(0,0,CN,CN).data;for(let k=0;k<CN*CN;k++)I[k]=D[4*k]/255}
function kernel(name,k){const a=new Float32Array(k*k),h=(k-1)/2,set=f=>{for(let j=0;j<k;j++)for(let i=0;i<k;i++)a[j*k+i]=f(i-h,h-j)};const sg=Math.max(0.8,k/5),G=(x,y)=>Math.exp(-(x*x+y*y)/(2*sg*sg));
 if(name==='id')set((x,y)=>x===0&&y===0?1:0);
 else if(name==='box')set(()=>1/(k*k));
 else if(name==='gauss'){set(G);const s=a.reduce((p,v)=>p+v,0);for(let q=0;q<a.length;q++)a[q]/=s}
 else if(name==='sharp'){set(G);const s=a.reduce((p,v)=>p+v,0);for(let q=0;q<a.length;q++)a[q]=-a[q]/s;a[h*k+h]+=2}
 else if(name==='edge')set((x,y)=>x===0&&y===0?k*k-1:-1);
 else if(name==='sobx')set((x,y)=>k===3?x*(y===0?2:1):x*G(x,y)/(sg*sg)*2);
 else if(name==='soby')set((x,y)=>k===3?y*(x===0?2:1):y*G(x,y)/(sg*sg)*2);
 else if(name==='emb')set((x,y)=>x===0&&y===0?1:Math.sign(x-y)*Math.min(1,(Math.abs(x)+Math.abs(y))/h));
 else if(name==='mot')set((x,y)=>x===-y?1/k:0);
 return a}
function convAll(){const k=CV.k,h=(k-1)/2;Omin=Infinity;Omax=-Infinity;for(let y=0;y<CN;y++)for(let x=0;x<CN;x++){let s=0;for(let j=-h;j<=h;j++)for(let i=-h;i<=h;i++){const yy=CV.flip?y-j:y+j,xx=CV.flip?x-i:x+i;if(yy<0||xx<0||yy>=CN||xx>=CN)continue;s+=I[yy*CN+xx]*K[(j+h)*k+(i+h)]}O[y*CN+x]=s;if(s<Omin)Omin=s;if(s>Omax)Omax=s}if(Omax-Omin<1e-9){Omax=Omin+1}}
const restart=()=>{pos=0;hold=0;convAll()};
function drawGrid(x,w,h,n){const cs=w/n;x.strokeStyle='rgba(255,255,255,.09)';x.lineWidth=1;x.beginPath();for(let i=1;i<n;i++){const p=Math.round(i*cs)+.5;x.moveTo(p,0);x.lineTo(p,h);x.moveTo(0,p);x.lineTo(w,p)}x.stroke()}
function drawC(){const cur=Math.min(pos,CN*CN-1),cx=cur%CN,cy=Math.floor(cur/CN),k=CV.k,h=(k-1)/2,done=pos>=CN*CN;
 const ci=$('c-in');if(ci.clientWidth){const{w,h:H,dpr}=fit(ci),x=ci.getContext('2d'),cs=w/CN;x.fillStyle='#000';x.fillRect(0,0,w,H);
  for(let j=0;j<CN;j++)for(let i=0;i<CN;i++){const v=I[j*CN+i];if(v<=0)continue;const g=Math.round(v*235+8);x.fillStyle=`rgb(${g},${g},${g})`;x.fillRect(i*cs,j*cs,cs+0.5,cs+0.5)}
  drawGrid(x,w,H,CN);if(!done){x.strokeStyle='#ffd21f';x.lineWidth=2.5*dpr;x.strokeRect((cx-h)*cs,(cy-h)*cs,k*cs,k*cs);x.fillStyle='rgba(255,210,31,.18)';x.fillRect((cx-h)*cs,(cy-h)*cs,k*cs,k*cs)}}
 const co=$('c-out');if(co.clientWidth){const{w,h:H,dpr}=fit(co),x=co.getContext('2d'),cs=w/CN;x.fillStyle='#000';x.fillRect(0,0,w,H);
  const lim=done?CN*CN:pos,ma=Math.max(Math.abs(Omin),Math.abs(Omax))||1,sgn=Omin<-1e-6*ma;for(let q=0;q<lim;q++){const c=sgn?DIV(O[q]/ma):inf((O[q]-Omin)/(Omax-Omin));x.fillStyle=`rgb(${c[0]|0},${c[1]|0},${c[2]|0})`;x.fillRect((q%CN)*cs,Math.floor(q/CN)*cs,cs+0.5,cs+0.5)}
  drawGrid(x,w,H,CN);if(!done){x.strokeStyle='#ffd21f';x.lineWidth=2.5*dpr;x.strokeRect(cx*cs,cy*cs,cs,cs)}
  x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText(`min ${Omin.toFixed(2)} · max ${Omax.toFixed(2)}${sgn?' · purple < 0 < yellow':''}`,8*dpr,H-10*dpr)}
 const ck=$('c-k');if(ck.clientWidth){const{w,h:H,dpr}=fit(ck),x=ck.getContext('2d'),cs=w/k,mx=Math.max(1e-9,...K.map(Math.abs));x.fillStyle='#000';x.fillRect(0,0,w,H);
  for(let j=0;j<k;j++)for(let i=0;i<k;i++){const v=K[j*k+i],c=DIV(v/mx);x.fillStyle=`rgb(${c[0]|0},${c[1]|0},${c[2]|0})`;x.fillRect(i*cs,j*cs,cs+0.5,cs+0.5);
   if(k<=9){x.fillStyle=Math.abs(v/mx)>0.55&&v>0?'#000':'#fff';x.font=`${Math.min(16,cs/3.2)*1}px ${FONT}`;x.font=`${Math.round(Math.min(15*dpr,cs/3.4))}px ${FONT}`;x.textAlign='center';x.textBaseline='middle';x.fillText(+v.toFixed(2),i*cs+cs/2,j*cs+cs/2)}}
  drawGrid(x,w,H,k);x.textAlign='left';x.textBaseline='alphabetic'}
 const cp=$('c-pr');if(cp.clientWidth){const{w,h:H,dpr}=fit(cp),x=cp.getContext('2d'),cs=w/k;x.fillStyle='#000';x.fillRect(0,0,w,H);const P=new Float32Array(k*k);let s=0,m=1e-9;
  for(let j=-h;j<=h;j++)for(let i=-h;i<=h;i++){const yy=CV.flip?cy-j:cy+j,xx=CV.flip?cx-i:cx+i,iv=(yy<0||xx<0||yy>=CN||xx>=CN)?0:I[yy*CN+xx],p=iv*K[(j+h)*k+(i+h)];P[(j+h)*k+(i+h)]=p;s+=p;m=Math.max(m,Math.abs(p))}
  for(let q=0;q<k*k;q++){const c=DIV(P[q]/m);x.fillStyle=`rgb(${c[0]|0},${c[1]|0},${c[2]|0})`;x.fillRect((q%k)*cs,Math.floor(q/k)*cs,cs+0.5,cs+0.5)}drawGrid(x,w,H,k);
  $('c-ro').textContent=done?`Done: ${CN*CN} output pixels, values from ${Omin.toFixed(3)} to ${Omax.toFixed(3)}.`:`O(x = ${cx}, y = ${cy}) = Σ I · K = ${s.toFixed(3)}   (${k}×${k} = ${k*k} products${CV.flip?', kernel flipped':', no flip: correlation'})`}
 $('c-pg').style.width=`${Math.min(100,100*pos/(CN*CN))}%`}
function loop(t){requestAnimationFrame(loop);const dt=Math.min(0.1,lastT?(t-lastT)/1000:0);lastT=t;if($('v-fourier').hidden)return;qStep(dt);if(playing){if(pos<CN*CN){const r=SPEEDS[CV.sp];if(!isFinite(r))pos=CN*CN;else{acc+=r*dt;const n=Math.floor(acc);acc-=n;pos=Math.min(CN*CN,pos+n)}}else if(CV.loop){if(++hold>60){pos=0;hold=0}}else{playing=false;$('c-play').textContent='Play'}}drawC()}
// controls
$('c-dig').value=CV.dig;$('c-ks').value=String(CV.k);$('c-kp').value=CV.kp;$('c-kv').value=CV.val;$('c-kvv').textContent=CV.val;$('c-flip').checked=CV.flip;$('c-sp').value=CV.sp;$('c-loop').checked=CV.loop;
const spL=()=>{const r=SPEEDS[CV.sp];$('c-spv').textContent=!isFinite(r)?'instant':r>=60?`${r} px/s (${r/60} px/frame)`:`${r} px/s`};spL();
$('c-dig').addEventListener('change',e=>{CV.dig=e.target.value;digit(CV.dig);restart();saveC()});
$('c-clr').addEventListener('click',()=>{I.fill(0);restart()});
DK.toolbar($('c-tools'),CV,()=>{saveC();for(const h of shC)h.cur()});const shC=[];
$('c-ks').addEventListener('change',e=>{const nk=+e.target.value,old=K,ok=CV.k;CV.k=nk;if(CV.kp==='custom'){K=new Float32Array(nk*nk);const d=(nk-ok)/2;for(let j=0;j<ok;j++)for(let i=0;i<ok;i++){const jj=j+d,ii=i+d;if(jj>=0&&ii>=0&&jj<nk&&ii<nk)K[jj*nk+ii]=old[j*ok+i]}}else K=kernel(CV.kp,nk);restart();saveC()});
$('c-kp').addEventListener('change',e=>{CV.kp=e.target.value;if(CV.kp!=='custom')K=kernel(CV.kp,CV.k);restart();saveC()});
$('c-kv').addEventListener('input',e=>{CV.val=+e.target.value;$('c-kvv').textContent=CV.val;saveC()});
$('c-norm').addEventListener('click',()=>{const s=K.reduce((p,v)=>p+v,0);if(Math.abs(s)>1e-9)for(let q=0;q<K.length;q++)K[q]/=s;CV.kp='custom';$('c-kp').value='custom';restart()});
$('c-flip').addEventListener('change',e=>{CV.flip=e.target.checked;restart();saveC()});
$('c-sp').addEventListener('input',e=>{CV.sp=+e.target.value;spL();saveC()});
$('c-loop').addEventListener('change',e=>{CV.loop=e.target.checked;saveC()});
$('c-play').addEventListener('click',()=>{playing=!playing;if(playing&&pos>=CN*CN){pos=0;hold=0}$('c-play').textContent=playing?'Pause':'Play'});
$('c-step').addEventListener('click',()=>{playing=false;$('c-play').textContent='Play';pos=pos>=CN*CN?0:pos+1});
$('c-rst').addEventListener('click',()=>{pos=0;hold=0});
$('c-all').addEventListener('click',()=>{pos=CN*CN;hold=0;playing=false;$('c-play').textContent='Play'});
shC.push(DK.bindShapes($('c-in'),{n:()=>CN,arr:()=>I,st:CV,thick:()=>2,brush:()=>3,pos:(e)=>{const b=e.target.getBoundingClientRect();return[(e.clientX-b.left)/b.width*CN,(e.clientY-b.top)/b.height*CN]},done:()=>restart()}));
shC.push(DK.bindShapes($('c-k'),{n:()=>CV.k,arr:()=>K,st:CV,val:()=>CV.val,thick:()=>1,brush:()=>1,pos:(e)=>{const b=e.target.getBoundingClientRect();return[(e.clientX-b.left)/b.width*CV.k,(e.clientY-b.top)/b.height*CV.k]},done:()=>{CV.kp='custom';$('c-kp').value='custom';restart()}}));
bindDraw($('c-in'),()=>CN,(x,y,er)=>{const e=er||CV.erase,r=1.1;for(let j=Math.floor(y-2);j<=y+2;j++)for(let i=Math.floor(x-2);i<=x+2;i++){if(i<0||j<0||i>=CN||j>=CN)continue;const d=Math.hypot(i+0.5-x,j+0.5-y),q=j*CN+i;if(e){if(d<=r+0.3)I[q]=0}else if(d<=r)I[q]=1;else if(d<=r+0.8)I[q]=Math.max(I[q],0.5)}},()=>restart());
bindDraw($('c-k'),()=>CV.k,(x,y,er)=>{const i=Math.floor(x),j=Math.floor(y),k=CV.k;if(i<0||j<0||i>=k||j>=k)return;K[j*k+i]=(er||CV.erase)?0:CV.val},()=>{CV.kp='custom';$('c-kp').value='custom';restart()});
// ---------- Shared correlation engine ----------
const QN=64,QM=128,QS=2*QN-1;
function corr(fa,ga,rm,out){let mf=0,mg=0;if(rm){for(let k=0;k<QN*QN;k++){mf+=fa[k];mg+=ga[k]}mf/=QN*QN;mg/=QN*QN}
 const ar=new Float32Array(QM*QM),ai=new Float32Array(QM*QM),br=new Float32Array(QM*QM),bi=new Float32Array(QM*QM),f=getFFT(QM);let nf=0,ng=0;
 for(let j=0;j<QN;j++)for(let i=0;i<QN;i++){const a=fa[j*QN+i]-mf,b=ga[j*QN+i]-mg;ar[j*QM+i]=a;br[j*QM+i]=b;nf+=a*a;ng+=b*b}
 for(let r=0;r<QN;r++){f(ar,ai,r*QM,1);f(br,bi,r*QM,1)}for(let c=0;c<QM;c++){f(ar,ai,c,QM);f(br,bi,c,QM)}
 for(let k=0;k<QM*QM;k++){const xr=ar[k]*br[k]+ai[k]*bi[k],xi=ai[k]*br[k]-ar[k]*bi[k];ar[k]=xr;ai[k]=-xi}
 for(let r=0;r<QM;r++)f(ar,ai,r*QM,1);for(let c=0;c<QM;c++)f(ar,ai,c,QM);
 const nrm=Math.sqrt(nf*ng)||1;let mn=Infinity,mx=-Infinity,pk=0;
 for(let dr=-(QN-1);dr<QN;dr++)for(let dc=-(QN-1);dc<QN;dc++){const v=ar[((dr+QM)%QM)*QM+((dc+QM)%QM)]/(QM*QM)/nrm,q=(dr+QN-1)*QS+dc+QN-1;out[q]=v;if(v<mn)mn=v;if(v>mx){mx=v;pk=q}}
 return{mn,mx,pk:[(pk%QS)-(QN-1),(QN-1)-Math.floor(pk/QS)],area:nf}}
const at=(M,sx,sy)=>M[(QN-1-sy)*QS+sx+QN-1];
function cutPlot(id,vals,cur,lab,lo,hi,ana){const s=$(id),W=s.clientWidth,H=s.clientHeight;if(!W)return;const m={l:48,r:12,t:16,b:34},hn=QN-1,X=v=>m.l+(v+hn)/(2*hn)*(W-m.l-m.r),Y=v=>m.t+(1-(v-lo)/((hi-lo)||1))*(H-m.t-m.b);
 let h='';for(let k=0;k<=4;k++){const t=lo+(hi-lo)*k/4;h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(t)+4}" text-anchor="end">${+t.toPrecision(2)}</text>`}
 for(const t of(W<300?[-60,0,60]:[-60,-30,0,30,60]))h+=`<text x="${X(t)}" y="${H-m.b+18}" text-anchor="middle">${t}</text>`;
 if(lo<0&&hi>0)h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(0)}" y2="${Y(0)}" stroke="var(--mut)"/>`;
 h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${H-m.b}" y2="${H-m.b}" stroke="var(--ink)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">${lab} (px)</text>`;
 if(ana){let d='';for(let i=0;i<=200;i++){const v=-hn+i*2*hn/200;d+=(i?'L':'M')+X(v).toFixed(1)+','+Y(ana(v)).toFixed(1)}h+=`<path d="${d}" fill="none" stroke="var(--ink)" stroke-width="1.6" stroke-dasharray="6 4"/>`}
 let d='';vals.forEach((v,i)=>{d+=(i?'L':'M')+X(i-hn).toFixed(1)+','+Y(v).toFixed(1)});h+=`<path d="${d}" fill="none" stroke="var(--acc)" stroke-width="2.4"/>`;
 h+=`<line x1="${X(cur)}" x2="${X(cur)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--blue)" stroke-width="1.5"/>`;
 if(ana)h+=`<text class="lb" x="${W-m.r-4}" y="${m.t+12}" text-anchor="end">dashed: disc</text>`;s.innerHTML=h}
const rowOf=(M,sy)=>Array.from({length:QS},(_,i)=>M[(QN-1-sy)*QS+i]);
const colOf=(M,sx)=>Array.from({length:QS},(_,i)=>M[(QS-1-i)*QS+sx+QN-1]);
function drawSig(id,a){const c=$(id);if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=QN;const ox=o.getContext('2d'),img=ox.createImageData(QN,QN);
 for(let k=0;k<QN*QN;k++){const v=Math.max(0,Math.min(1,a[k]))*235+8;img.data[4*k]=v;img.data[4*k+1]=v;img.data[4*k+2]=v;img.data[4*k+3]=255}
 ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);if(w/QN>=5*dpr)drawGrid(x,w,h,QN)}
function digit64(d){const c=document.createElement('canvas');c.width=c.height=QN;const x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,QN,QN);x.fillStyle='#fff';x.font='bold 54px system-ui,"Segoe UI",Arial,sans-serif';x.textAlign='center';x.textBaseline='middle';x.fillText(d,QN/2,QN/2+3);const D=x.getImageData(0,0,QN,QN).data,a=new Float32Array(QN*QN);for(let k=0;k<QN*QN;k++)a[k]=D[4*k]/255;return a}
function sig(name){const a=new Float32Array(QN*QN),c=QN/2,set=fn=>{for(let j=0;j<QN;j++)for(let i=0;i<QN;i++){const x=i+0.5-c,y=c-(j+0.5);a[j*QN+i]=fn(x,y)}};
 if(name==='digit')return digit64('3');
 if(name==='scene')set((x,y)=>(Math.hypot(x+14,y-11)<=6||Math.hypot(x-14,y+13)<=6||(Math.abs(x-13)<=4.5&&Math.abs(y-12)<=4.5)||(y>=-20&&y<=-8&&Math.abs(x+12)<=(y+20)*0.55))?1:0);
 else if(name==='circs')set((x,y)=>Math.hypot(x,y)<=6?1:0);
 else if(name==='circo')set((x,y)=>Math.hypot(x-10,y+6)<=12?1:0);
 else if(name==='ring')set((x,y)=>{const r=Math.hypot(x,y);return r<=20&&r>=13?1:0});
 else if(name==='gauss')set((x,y)=>Math.exp(-(x*x+y*y)/(2*36)));
 else return shape(name,QN);
 return a}
// ---------- Part 3: cross-correlation ----------
const XV={pf:'scene',pg:'circs',br:3,erase:false,rm:false};
try{const s=JSON.parse(localStorage.getItem('optXC1')||'null');if(s)Object.assign(XV,s)}catch(e){}
const saveX=()=>{try{localStorage.setItem('optXC1',JSON.stringify(XV))}catch(e){}};
let Xf=sig(XV.pf==='custom'?'scene':XV.pf),Xg=sig(XV.pg==='custom'?'circs':XV.pg),XC=new Float32Array(QS*QS),XR={mn:0,mx:1,pk:[0,0]},xcur=null,xQ=0;
const xUpd=()=>{if(xQ)return;xQ=requestAnimationFrame(()=>{xQ=0;XR=corr(Xf,Xg,XV.rm,XC);xDraw()})};
function xDraw(){drawSig('x-f',Xf);drawSig('x-g',Xg);const[cx,cy]=xcur||XR.pk,sg=XR.mn<-1e-6*Math.max(1e-9,Math.abs(XR.mx));
 const c=$('x-map');if(c.clientWidth){const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=QS;const ox=o.getContext('2d'),img=ox.createImageData(QS,QS),ma=Math.max(Math.abs(XR.mn),Math.abs(XR.mx))||1;
  for(let k=0;k<QS*QS;k++){const cl=sg?DIV(XC[k]/ma):inf(XR.mx>0?XC[k]/XR.mx:0);img.data[4*k]=cl[0];img.data[4*k+1]=cl[1];img.data[4*k+2]=cl[2];img.data[4*k+3]=255}
  ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);const sc=w/QS,px=(cx+QN-1+0.5)*sc,py=(QN-1-cy+0.5)*sc;
  x.setLineDash([5*dpr,4*dpr]);x.strokeStyle='rgba(255,255,255,.75)';x.lineWidth=1.2*dpr;x.beginPath();x.moveTo(0,py);x.lineTo(w,py);x.moveTo(px,0);x.lineTo(px,h);x.stroke();x.setLineDash([]);
  const[pkx,pky]=XR.pk;x.strokeStyle='#ffd21f';x.lineWidth=2*dpr;x.beginPath();x.arc((pkx+QN-1+0.5)*sc,(QN-1-pky+0.5)*sc,7*dpr,0,7);x.stroke();
  x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText(sg?'purple < 0 < yellow':'normalised by √(Σf² Σg²)',10*dpr,h-12*dpr)}
 const hi=Math.max(1e-9,XR.mx),lo=XR.mn< -1e-3*hi?XR.mn:0;
 cutPlot('x-xc',rowOf(XC,cy),cx,'sₓ',lo,hi);cutPlot('x-yc',colOf(XC,cx),cy,'sᵧ',lo,hi);
 $('x-kf').innerHTML=[['Peak',`s = (${XR.pk[0]}, ${XR.pk[1]}) px`,`C = ${XR.mx.toFixed(3)}`],['Cuts through',`(${cx}, ${cy}) px`,`C = ${at(XC,cx,cy).toFixed(3)}${xcur?' · set by hand':' · at the peak'}`]].map(k=>`<div><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('')}
$('x-pf').value=XV.pf==='custom'?'blank':XV.pf;$('x-pg').value=XV.pg==='custom'?'blank':XV.pg;$('x-br').value=XV.br;$('x-brv').textContent=XV.br+' px';$('x-rm').checked=XV.rm;
$('x-pf').addEventListener('change',e=>{XV.pf=e.target.value;Xf=sig(XV.pf);xcur=null;saveX();xUpd()});
$('x-pg').addEventListener('change',e=>{XV.pg=e.target.value;Xg=sig(XV.pg);xcur=null;saveX();xUpd()});
$('x-br').addEventListener('input',e=>{XV.br=+e.target.value;$('x-brv').textContent=XV.br+' px';saveX()});
DK.toolbar($('x-tools'),XV,()=>{saveX();for(const h of shX)h.cur()});const shX=[];
$('x-swap').addEventListener('click',()=>{[Xf,Xg]=[Xg,Xf];[XV.pf,XV.pg]=[XV.pg,XV.pf];$('x-pf').value=XV.pf==='custom'?'blank':XV.pf;$('x-pg').value=XV.pg==='custom'?'blank':XV.pg;xcur=null;saveX();xUpd()});
$('x-rm').addEventListener('change',e=>{XV.rm=e.target.checked;saveX();xUpd()});
$('x-pk').addEventListener('click',()=>{xcur=null;xDraw()});
const paintX=(arr,x,y,er)=>{const r=XV.br/2;for(let j=Math.floor(y-r-1);j<=y+r+1;j++)for(let i=Math.floor(x-r-1);i<=x+r+1;i++){if(i<0||j<0||i>=QN||j>=QN)continue;if(Math.hypot(i+0.5-x,j+0.5-y)<=Math.max(0.5,r))arr[j*QN+i]=er?0:1}};
for(const[id,get,key]of[['x-f',()=>Xf,'pf'],['x-g',()=>Xg,'pg']])shX.push(DK.bindShapes($(id),{n:()=>QN,arr:get,st:XV,thick:()=>XV.br,brush:()=>XV.br,pos:(e)=>{const b=e.target.getBoundingClientRect();return[(e.clientX-b.left)/b.width*QN,(e.clientY-b.top)/b.height*QN]},done:()=>{XV[key]='custom';xUpd()}}));
bindDraw($('x-f'),()=>QN,(x,y,er)=>paintX(Xf,x,y,er||XV.erase),()=>{XV.pf='custom';xUpd()});
bindDraw($('x-g'),()=>QN,(x,y,er)=>paintX(Xg,x,y,er||XV.erase),()=>{XV.pg='custom';xUpd()});
{const c=$('x-map');let dn=false;const set=e=>{const b=c.getBoundingClientRect();const sx=Math.max(-(QN-1),Math.min(QN-1,Math.floor((e.clientX-b.left)/b.width*QS)-(QN-1))),sy=Math.max(-(QN-1),Math.min(QN-1,(QN-1)-Math.floor((e.clientY-b.top)/b.height*QS)));xcur=[sx,sy];xDraw()};
 c.addEventListener('pointerdown',e=>{dn=true;c.setPointerCapture(e.pointerId);set(e)});c.addEventListener('pointermove',e=>{if(dn)set(e)});const up=()=>{dn=false};c.addEventListener('pointerup',up);c.addEventListener('pointercancel',up)}
// ---------- Part 4: autocorrelation ----------
const QV={pre:'circ',sp:1,loop:true};
try{const s=(()=>{let s=JSON.parse(localStorage.getItem('optAC2')||'null');if(!s){s=JSON.parse(localStorage.getItem('optAC1')||'null');if(s)delete s.sp}return s})();if(s)Object.assign(QV,s)}catch(e){}
const saveQ=()=>{try{localStorage.setItem('optAC2',JSON.stringify(QV))}catch(e){}};
const QSP=[30,60,120,240,480,960,1920,3840,Infinity];
let QP=new Float32Array(QN*QN),QA=new Float32Array(QS*QS),qpos=0,qplay=true,qacc=0,qhold=0,qman=null,qarea=1;
function qSet(src){QP=src;qarea=corr(QP,QP,false,QA).area||1;qpos=0;qhold=0;qman=null}
const qShift=()=>{if(qman)return qman;const p=Math.min(qpos,QS*QS-1);return[(p%QS)-(QN-1),(QN-1)-Math.floor(p/QS)]};
function qOverlap(sx,sy){let s=0;for(let j=0;j<QN;j++)for(let i=0;i<QN;i++){const ii=i-sx,jj=j+sy;if(ii<0||jj<0||ii>=QN||jj>=QN)continue;s+=QP[j*QN+i]*QP[jj*QN+ii]}return s}
const discM=v=>{const q=Math.abs(v)/(0.8*QN);return q>=1?0:2/Math.PI*(Math.acos(q)-q*Math.sqrt(1-q*q))};
function qDraw(){const[sx,sy]=qShift(),done=!qman&&qpos>=QS*QS;
 const c1=$('q-ov');if(c1.clientWidth){const{w,h}=fit(c1),x=c1.getContext('2d'),G=2*QN,o=document.createElement('canvas');o.width=o.height=G;const ox=o.getContext('2d'),img=ox.createImageData(G,G),off=QN/2;
  for(let j=0;j<G;j++)for(let i=0;i<G;i++){const a=(i-off>=0&&j-off>=0&&i-off<QN&&j-off<QN)?QP[(j-off)*QN+(i-off)]:0,ii=i-off-sx,jj=j-off+sy,b=(ii>=0&&jj>=0&&ii<QN&&jj<QN)?QP[jj*QN+ii]:0,q=4*(j*G+i);
   const ov=Math.min(a,b),pa=a-ov,pb=b-ov;img.data[q]=Math.min(255,ov*255+pa*150+pb*255);img.data[q+1]=Math.min(255,ov*255+pa*90+pb*200);img.data[q+2]=Math.min(255,ov*255+pa*220+pb*30);img.data[q+3]=255}
  ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);const sc=w/G;x.strokeStyle='#ffd21f';x.lineWidth=2;x.beginPath();x.moveTo(w/2,h/2);x.lineTo(w/2+sx*sc,h/2-sy*sc);x.stroke();x.fillStyle='#ffd21f';x.beginPath();x.arc(w/2+sx*sc,h/2-sy*sc,4,0,7);x.fill()}
 const c2=$('q-map');if(c2.clientWidth){const{w,h,dpr}=fit(c2),x=c2.getContext('2d'),o=document.createElement('canvas');o.width=o.height=QS;const ox=o.getContext('2d'),img=ox.createImageData(QS,QS),lim=qman||done?QS*QS:qpos;
  for(let k=0;k<QS*QS;k++){const q=4*k;if(k<lim){const cl=inf(QA[k]);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2]}else{img.data[q]=10;img.data[q+1]=10;img.data[q+2]=10}img.data[q+3]=255}
  ox.putImageData(img,0,0);x.imageSmoothingEnabled=false;x.drawImage(o,0,0,w,h);const sc=w/QS,px=(sx+QN-1+0.5)*sc,py=(QN-1-sy+0.5)*sc;
  x.setLineDash([5*dpr,4*dpr]);x.strokeStyle='rgba(255,255,255,.5)';x.lineWidth=1*dpr;x.beginPath();x.moveTo(0,(QN-0.5)*sc);x.lineTo(w,(QN-0.5)*sc);x.moveTo((QN-0.5)*sc,0);x.lineTo((QN-0.5)*sc,h);x.stroke();x.setLineDash([]);
  x.strokeStyle='#fff';x.lineWidth=2*dpr;x.strokeRect(px-4*dpr,py-4*dpr,8*dpr,8*dpr);
  x.fillStyle='#fff';x.font=`${13*dpr}px ${FONT}`;x.fillText('normalised to 1 at s = 0',10*dpr,h-12*dpr)}
 const ana=QV.pre==='circ'?discM:null;cutPlot('q-xc',rowOf(QA,0),sx,'sₓ',0,1,ana);cutPlot('q-yc',colOf(QA,0),sy,'sᵧ',0,1,ana);
 const ovl=qOverlap(sx,sy);
 $('q-kf').innerHTML=[['Shift',`s = (${sx}, ${sy}) px`,qman?'set by hand':done?'scan finished':'scanning'],['Overlap',`${(100*ovl/qarea).toFixed(1)} %`,`${ovl.toFixed(0)} px² of ${qarea.toFixed(0)} px²`]].map(k=>`<div><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 $('q-pg').style.width=`${qman?100:Math.min(100,100*qpos/(QS*QS))}%`}
function qStep(dt){if(qplay&&!qman){if(qpos<QS*QS){const r=QSP[QV.sp];if(!isFinite(r))qpos=QS*QS;else{qacc+=r*dt;const n=Math.floor(qacc);qacc-=n;qpos=Math.min(QS*QS,qpos+n)}}else if(QV.loop){if(++qhold>90){qpos=0;qhold=0}}}qDraw()}
$('q-pre').value=QV.pre==='custom'?'circ':QV.pre;$('q-sp').value=QV.sp;$('q-loop').checked=QV.loop;
const qspL=()=>{const r=QSP[QV.sp];$('q-spv').textContent=isFinite(r)?`${r} px/s`:'instant'};qspL();
$('q-pre').addEventListener('change',e=>{QV.pre=e.target.value;qSet(shape(QV.pre,QN));saveQ()});
$('q-use').addEventListener('click',()=>{const N=F.N,r=N/QN,a=new Float32Array(QN*QN);for(let j=0;j<QN;j++)for(let i=0;i<QN;i++){let s=0;for(let b=0;b<r;b++)for(let c=0;c<r;c++)s+=A[(j*r+b)*N+i*r+c];a[j*QN+i]=s/(r*r)}QV.pre='custom';qSet(a)});
$('q-play').addEventListener('click',()=>{qman=null;qplay=!qplay;if(qplay&&qpos>=QS*QS){qpos=0;qhold=0}$('q-play').textContent=qplay?'Pause':'Play'});
$('q-rst').addEventListener('click',()=>{qman=null;qpos=0;qhold=0});
$('q-all').addEventListener('click',()=>{qman=null;qpos=QS*QS;qplay=false;$('q-play').textContent='Play'});
$('q-sp').addEventListener('input',e=>{QV.sp=+e.target.value;qspL();saveQ()});
$('q-loop').addEventListener('change',e=>{QV.loop=e.target.checked;saveQ()});
{const c=$('q-ov');let drag=false;const set=e=>{const b=c.getBoundingClientRect(),G=2*QN;let sx=Math.round(((e.clientX-b.left)/b.width-0.5)*G),sy=Math.round((0.5-(e.clientY-b.top)/b.height)*G);sx=Math.max(-(QN-1),Math.min(QN-1,sx));sy=Math.max(-(QN-1),Math.min(QN-1,sy));qman=[sx,sy];qplay=false;$('q-play').textContent='Play'};
 c.addEventListener('pointerdown',e=>{drag=true;c.setPointerCapture(e.pointerId);c.style.cursor='grabbing';set(e)});c.addEventListener('pointermove',e=>{if(drag)set(e)});const up=()=>{drag=false;c.style.cursor='grab'};c.addEventListener('pointerup',up);c.addEventListener('pointercancel',up)}
qSet(shape(QV.pre==='custom'?'circ':QV.pre,QN));if(QV.pre==='custom')QV.pre='circ';
// boot
digit(CV.dig);K=kernel(CV.kp==='custom'?'edge':CV.kp,CV.k);if(CV.kp==='custom'){CV.kp='edge';$('c-kp').value='edge'}restart();ftUpd();xUpd();requestAnimationFrame(loop);
const ro=new ResizeObserver(()=>{drawIn();drawOut();drawC();xDraw()});for(const id of['f-in','f-out','c-in','c-k','c-out','c-pr','q-ov','q-map','q-xc','q-yc','x-f','x-g','x-map','x-xc','x-yc'])ro.observe($(id));
}
