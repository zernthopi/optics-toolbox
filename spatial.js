// Spatial filtering in a 4f system: object -> Fourier plane (drawn mask) -> filtered image.
{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI;
const num=v=>parseFloat(String(v).replace(',','.'));
const f3=v=>{const a=Math.abs(v);return!isFinite(v)?'–':a===0?'0':a>=1e4||a<1e-3?v.toExponential(2):a>=100?v.toFixed(1):a>=10?v.toFixed(2):v.toFixed(3)};
const pc=v=>{const p=100*v;return!isFinite(p)?'–':p>=99.995&&p<100?'> 99.99 %':p<0.01&&p>0?'< 0.01 %':(p>=10?p.toFixed(1):p.toFixed(2))+' %'};
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const LUT=new Uint8Array(256*3);for(let k=0;k<256;k++){const t=k/255;let c=INF[8][1];for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);c=ca.map((v,j)=>v+(cb[j]-v)*u);break}LUT[3*k]=c[0];LUT[3*k+1]=c[1];LUT[3*k+2]=c[2]}
function fft1(re,im,n,inv){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){let t=re[i];re[i]=re[j];re[j]=t;t=im[i];im[i]=im[j];im[j]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=(inv?2:-2)*PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=s+k,b=a+h,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
function fft2(re,im,N,inv){const r=new Float64Array(N),i=new Float64Array(N);
 for(let y=0;y<N;y++){const o=y*N;for(let x=0;x<N;x++){r[x]=re[o+x];i[x]=im[o+x]}fft1(r,i,N,inv);for(let x=0;x<N;x++){re[o+x]=r[x];im[o+x]=i[x]}}
 for(let x=0;x<N;x++){for(let y=0;y<N;y++){r[y]=re[y*N+x];i[y]=im[y*N+x]}fft1(r,i,N,inv);for(let y=0;y<N;y++){re[y*N+x]=r[y];im[y*N+x]=i[y]}}
 if(inv){const s=1/(N*N);for(let k=0;k<N*N;k++){re[k]*=s;im[k]*=s}}}
// index of the frequency at centred position (u,v): fftshift
const sh=(u,N)=>(u+N/2)%N;

const DEF={img:'mesh',typ:'amp',ph:0.5,N:256,mk:'none',r:0.25,mode:'stop',sym:true,same:true,lam:0.633,f:200,L:10,tool:'brush',br:6,fill:true,erase:false};
let S={...DEF};try{const s=JSON.parse(localStorage.getItem('optSF1')||'null');if(s)S={...S,...s}}catch(e){}
if(S.img==='up')S.img='mesh';
const save=()=>{try{localStorage.setItem('optSF1',JSON.stringify(S))}catch(e){}};
let UP=null,G=null,R=null,FT=null,OUT=null;

// ---------- objects ----------
function raster(k,N){const c=document.createElement('canvas');c.width=c.height=N;const x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,N,N);
 if(k==='up'&&UP){const s=Math.min(UP.width,UP.height);x.imageSmoothingQuality='high';x.drawImage(UP,(UP.width-s)/2,(UP.height-s)/2,s,s,0,0,N,N)}
 else{x.save();x.scale(N/256,N/256);
  if(k==='bars'){x.fillStyle='#fff';let X=14;for(const w of[12,8,6,4,3,2]){const l=5*w;for(let b=0;b<3;b++)x.fillRect(X+2*w*b,24,w,l);for(let b=0;b<3;b++)x.fillRect(X,24+l+8+2*w*b,l,w);X+=Math.max(6*w,l)+10;if(X>220)X=220}
   x.font='bold 22px sans-serif';x.textAlign='center';x.fillText('BAR TARGET',128,232);x.font='11px sans-serif';x.fillText('12  8  6  4  3  2 px',128,250)}
  else if(k==='cells'){let s=9;const r=()=>(s=s*16807%2147483647)/2147483647;for(let i=0;i<26;i++){const cx=20+r()*216,cy=20+r()*216,rr=8+r()*22,gr=x.createRadialGradient(cx,cy,0,cx,cy,rr);const v=Math.round(120+r()*135);gr.addColorStop(0,`rgb(${v},${v},${v})`);gr.addColorStop(0.75,`rgba(${v},${v},${v},.8)`);gr.addColorStop(1,'rgba(0,0,0,0)');x.fillStyle=gr;x.beginPath();x.arc(cx,cy,rr,0,TAU);x.fill()}}
  else{OTLOGO.draw(x,(256-170)/2,16,170);x.fillStyle='#fff';x.textAlign='center';x.font='bold 28px sans-serif';x.fillText('Optics Toolbox',128,150);x.font='18px serif';x.fillText('4f spatial filter',128,182);x.font='12px sans-serif';x.fillText('small print 12 px',128,210);x.font='9px sans-serif';x.fillText('smaller print 9 px',128,230)}
  x.restore()}
 const d=x.getImageData(0,0,N,N).data,g=new Float64Array(N*N);for(let q=0;q<N*N;q++)g[q]=(0.2126*d[4*q]+0.7152*d[4*q+1]+0.0722*d[4*q+2])/255;
 if(k==='mesh'){const P=Math.max(4,Math.round(N/32)),w=Math.max(1,Math.round(P/4));for(let j=0;j<N;j++)for(let i=0;i<N;i++)if(i%P<w||j%P<w)g[j*N+i]*=0.12}
 if(k==='stripes'){for(let j=0;j<N;j++)for(let i=0;i<N;i++){const q=j*N+i;g[q]=0.72*g[q]+0.28*(0.5+0.5*Math.cos(TAU*(22*i+14*j)/N))}}
 return g}

// ---------- forward transform of the object (cached) ----------
function forward(){const N=S.N,g=raster(S.img,N),re=new Float64Array(N*N),im=new Float64Array(N*N),phm=S.ph*PI;
 for(let q=0;q<N*N;q++){if(S.typ==='ph'){re[q]=Math.cos(phm*g[q]);im[q]=Math.sin(phm*g[q])}else re[q]=g[q]}
 const Iin=new Float64Array(N*N);for(let q=0;q<N*N;q++)Iin[q]=re[q]*re[q]+im[q]*im[q];
 const tr=re.slice(),ti=im.slice();fft2(tr,ti,N,false);
 // centred spectrum
 const Fr=new Float64Array(N*N),Fi=new Float64Array(N*N);let P=0;for(let v=0;v<N;v++)for(let u=0;u<N;u++){const s=sh(v,N)*N+sh(u,N),d=v*N+u;Fr[d]=tr[s];Fi[d]=ti[s];P+=tr[s]*tr[s]+ti[s]*ti[s]}
 // log display of |F|²
 let mx=0;const L=new Float32Array(N*N);for(let q=0;q<N*N;q++){const p=Fr[q]*Fr[q]+Fi[q]*Fi[q];L[q]=p;if(p>mx)mx=p}for(let q=0;q<N*N;q++)L[q]=Math.max(0,1+Math.log10(L[q]/mx+1e-30)/7);
 G={N,g,Iin,Fr,Fi,P,L,psdIn:psd(Iin,N)}}
function psd(I,N){const re=new Float64Array(N*N),im=new Float64Array(N*N);let m=0;for(let q=0;q<N*N;q++)m+=I[q];m/=N*N;for(let q=0;q<N*N;q++)re[q]=I[q]-m;fft2(re,im,N,false);
 const nb=N/2,s=new Float64Array(nb+1),c=new Float64Array(nb+1);for(let v=0;v<N;v++)for(let u=0;u<N;u++){const ku=u<N/2?u:u-N,kv=v<N/2?v:v-N,r=Math.round(Math.hypot(ku,kv));if(r<=nb){s[r]+=re[v*N+u]**2+im[v*N+u]**2;c[r]++}}
 for(let k=0;k<=nb;k++)s[k]=c[k]?s[k]/c[k]:0;return s}

// ---------- mask ----------
const newMask=()=>{R=new Float32Array(S.N*S.N)};
function preset(){const N=S.N,c=N/2,rr=S.r*N/2;newMask();
 for(let v=0;v<N;v++)for(let u=0;u<N;u++){const r=Math.hypot(u-c,v-c),q=v*N+u;let b=0;
  switch(S.mk){case'low':b=r>rr;break;case'high':b=r<rr;break;case'band':b=r>rr||r<rr*0.5;break;case'hslit':b=Math.abs(v-c)>Math.max(0.5,rr*0.15);break;case'vslit':b=Math.abs(u-c)>Math.max(0.5,rr*0.15);break;case'dc':case'zern':b=r<=Math.max(0.7,rr*0.12);break}
  R[q]=b?1:0}
 if(S.mk==='zern'){S.mode='ph';$('sf-mode').value='ph'}else if(S.mk!=='none'&&S.mode==='ph'&&S.mk!=='dc'){S.mode='stop';$('sf-mode').value='stop'}}
function effMask(){const N=S.N,E=new Float32Array(N*N);for(let v=0;v<N;v++)for(let u=0;u<N;u++){const q=v*N+u;let m=R[q];if(S.sym){const u2=(N-u)%N,v2=(N-v)%N;m=Math.max(m,R[v2*N+u2])}E[q]=m}return E}

// ---------- filtering ----------
function filter(){const N=S.N,E=effMask(),re=new Float64Array(N*N),im=new Float64Array(N*N);let Po=0,open=0,dc='passed';
 for(let v=0;v<N;v++)for(let u=0;u<N;u++){const d=v*N+u,s=sh(v,N)*N+sh(u,N),m=E[d];let a=G.Fr[d],b=G.Fi[d];
  if(m>0){if(S.mode==='ph'){const t=a;a=-b;b=t}else{a=0;b=0}if(u===N/2&&v===N/2)dc=S.mode==='ph'?'shifted by π/2':'blocked'}else open++;
  re[s]=a;im[s]=b;Po+=a*a+b*b}
 fft2(re,im,N,true);const I=new Float64Array(N*N);for(let q=0;q<N*N;q++)I[q]=re[q]*re[q]+im[q]*im[q];
 OUT={E,I,Po,open:open/(N*N),dc,psd:psd(I,N)}}

// ---------- drawing ----------
const put=(c,N,fn)=>{c.width=N;c.height=N;const x=c.getContext('2d'),id=x.createImageData(N,N);for(let q=0;q<N*N;q++){const o=fn(q);id.data[4*q]=o[0];id.data[4*q+1]=o[1];id.data[4*q+2]=o[2];id.data[4*q+3]=255}x.putImageData(id,0,0)};
const grey=v=>{const k=Math.max(0,Math.min(255,Math.round(255*v)));return[k,k,k]};
function drawIn(){const N=S.N;if(S.typ==='ph'){put($('sf-in'),N,q=>grey(G.g[q]));$('sf-ih').textContent=`Object: phase, 0 to ${f3(S.ph)}π (intensity is uniform)`}else{let m=0;for(const v of G.Iin)if(v>m)m=v;put($('sf-in'),N,q=>grey(G.Iin[q]/(m||1)));$('sf-ih').textContent='Object: intensity |t|²'}}
function drawFT(){const N=S.N,E=OUT.E,ph=S.mode==='ph';put($('sf-ft'),N,q=>{const k=Math.round(255*G.L[q]),r=LUT[3*k],g=LUT[3*k+1],b=LUT[3*k+2];if(E[q]>0)return ph?[r*0.45+127*0.55,g*0.45+224*0.55,b*0.45+255*0.55]:[r*0.18+176*0.42,g*0.18+108*0.42,b*0.18+255*0.42];return[r,g,b]})}
function drawOut(){const N=S.N;let m=0;for(const v of OUT.I)if(v>m)m=v;if(S.same){let mi=0;for(const v of G.Iin)if(v>mi)mi=v;m=Math.max(m,mi)}put($('sf-out'),N,q=>grey(Math.sqrt(Math.min(1,OUT.I[q]/(m||1)))**2));
 $('sf-oc').textContent=S.same?'Same intensity scale as the object (or the brightest of the two): the light removed by the mask shows as a darker image.':'Scaled to its own maximum.'}
function drawPSD(){const s=$('sf-psd'),W=s.clientWidth,H=s.clientHeight;if(!W||!OUT)return;const N=S.N,nb=N/2,m={l:56,r:44,t:12,b:30};s.setAttribute('viewBox',`0 0 ${W} ${H}`);
 const a=G.psdIn,b=OUT.psd;let mx=0,mn=Infinity;for(let k=1;k<=nb;k++){for(const v of[a[k],b[k]]){if(v>mx)mx=v;if(v>0&&v<mn)mn=v}}const y1=Math.ceil(Math.log10(mx||1)),y0=Math.max(y1-9,Math.floor(Math.log10(mn||1e-9)));
 const X=k=>m.l+Math.log10(k)/Math.log10(nb)*(W-m.l-m.r),Y=v=>m.t+(1-(Math.log10(Math.max(v,10**y0))-y0)/(y1-y0))*(H-m.t-m.b),Yt=t=>m.t+(1-t)*(H-m.t-m.b);
 const fs=1/S.L;// cycles per mm per frequency step
 let h='';for(let e=0;e<=Math.log10(nb)+1e-9;e++)for(const d of[1,2,5]){const k=d*10**e;if(k>nb)continue;const xx=X(k);h+=`<line x1="${xx}" x2="${xx}" y1="${m.t}" y2="${H-m.b}" stroke="#2e2e2c"/><text x="${xx}" y="${H-m.b+16}" text-anchor="middle">${+(k*fs).toPrecision(3)}</text>`}
 for(let e=y0;e<=y1;e+=Math.max(1,Math.round((y1-y0)/5))){const yy=Y(10**e);h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${yy}" y2="${yy}" stroke="#2e2e2c"/><text x="${m.l-6}" y="${yy+4}" text-anchor="end">10${String(e).split('').map(c=>'⁻⁰¹²³⁴⁵⁶⁷⁸⁹'['-0123456789'.indexOf(c)]).join('')}</text>`}
 for(const t of[0,0.5,1])h+=`<text x="${W-m.r+6}" y="${Yt(t)+4}" style="fill:#b06cff">${t*100}%</text>`;
 h+=`<text x="${W-m.r}" y="${H-2}" text-anchor="end">spatial frequency (cycles/mm in the object)</text>`;
 // mask transmission per ring
 const E=OUT.E,c=N/2,tr=new Float64Array(nb+1),cn=new Float64Array(nb+1);for(let v=0;v<N;v++)for(let u=0;u<N;u++){const r=Math.round(Math.hypot(u-c,v-c));if(r<=nb){tr[r]+=E[v*N+u]>0&&S.mode==='stop'?0:1;cn[r]++}}
 const pth=(f,y)=>{let d='';for(let k=1;k<=nb;k++)d+=(d?'L':'M')+X(k).toFixed(1)+','+y(f(k)).toFixed(1);return d};
 h+=`<path d="${pth(k=>tr[k]/cn[k],Yt)}" fill="none" stroke="#b06cff" stroke-width="1.5"/>`;
 h+=`<path d="${pth(k=>a[k],Y)}" fill="none" stroke="#e8e8e2" stroke-width="1.4" stroke-dasharray="5 4"/><path d="${pth(k=>b[k],Y)}" fill="none" stroke="#ffd21f" stroke-width="2"/>`;
 s.innerHTML=h+'<g id="sf-pm"></g>';PG={m,W,H,nb,a,b,tr,cn,X,Y,Yt,fs,y0,y1};if(RING)psdMark(RING);
 let ea=0,eb=0;for(let k=1;k<=nb;k++){ea+=a[k]*k;eb+=b[k]*k}
 $('sf-pc').textContent=`Ring average, mean removed. Variance of the image fluctuations after filtering: ${pc(ea>0?eb/ea:NaN)} of the object's.`}
function figs(){const N=S.N,P=G.P,Po=OUT.Po,st=a=>{let m=0;for(const v of a)m+=v;m/=a.length;let s2=0;for(const v of a)s2+=(v-m)**2;return[m,Math.sqrt(s2/a.length)]},[mi,si]=st(G.Iin),[mo,so]=st(OUT.I);
 const px=S.lam*1e-3*S.f/S.L;// mm per frequency step in the Fourier plane
 $('sf-kf').innerHTML=[['Light transmitted',pc(Po/P),'through the Fourier plane (Parseval)'],['Light lost',pc(1-Po/P),S.mode==='ph'?'none blocked: phase mask':'blocked by the mask'],['Open area of the Fourier plane',pc(OUT.open),`${N} × ${N} frequencies`],
  ['Zero order',OUT.dc,'the undiffracted light'],['Intensity contrast σ/mean',`${f3(si/(mi||1))} → ${f3(so/(mo||1))}`,'object → filtered image'],['Fourier-plane pixel',`${f3(px*1e3)} µm`,`λf/L; full width ${f3(px*N)} mm`]].map((k,i)=>`<div class="${i===1?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 $('sf-fc').textContent=`log |F|² over 7 decades. ${S.mode==='ph'?'Turquoise: phase shifted by π/2.':'Purple: blocked.'} Draw with the tools; right-click or Subtract removes mask.`}
function all(){if(!G)forward();if(!R||R.length!==S.N*S.N){newMask();preset()}filter();drawIn();drawFT();drawOut();figs();drawPSD()}
let pend=0;const sched=()=>{if(!pend)pend=requestAnimationFrame(()=>{pend=0;filter();drawFT();drawOut();figs();drawPSD()})};

// ---------- linked cursor: ring on the Fourier plane <-> frequency on the PSD ----------
let PG=null,RING=0;
function ringOv(k){const c=$('sf-ftov'),dpr=Math.min(2,window.devicePixelRatio||1),w=Math.round(c.clientWidth*dpr),hh=Math.round(c.clientHeight*dpr);if(c.width!==w||c.height!==hh){c.width=w;c.height=hh}const x=c.getContext('2d');x.clearRect(0,0,w,hh);if(!k)return;
 const r=k/S.N*w,cx=w/2+0.5*w/S.N,cy=hh/2+0.5*hh/S.N;x.lineWidth=1.6*dpr;x.strokeStyle='rgba(0,0,0,.7)';x.beginPath();x.arc(cx,cy,r,0,TAU);x.stroke();x.strokeStyle='#7fe0ff';x.setLineDash([5*dpr,4*dpr]);x.beginPath();x.arc(cx,cy,r,0,TAU);x.stroke();x.setLineDash([]);
 const t=`${f3(k/S.L)} cycles/mm`;x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;const tw=x.measureText(t).width,tx=Math.min(w-tw-6*dpr,cx+r*0.71+4*dpr),ty=Math.max(14*dpr,cy-r*0.71-4*dpr);x.fillStyle='rgba(0,0,0,.7)';x.fillRect(tx-4*dpr,ty-12*dpr,tw+8*dpr,16*dpr);x.fillStyle='#7fe0ff';x.fillText(t,tx,ty)}
function psdMark(k){const g=$('sf-pm');if(!g||!PG)return;if(!k){g.innerHTML='';return}const{m,W,H,nb,a,b,tr,cn,X,Y,fs}=PG,kk=Math.max(1,Math.min(nb,k)),ki=Math.max(1,Math.min(nb,Math.round(kk))),xx=X(kk),T=cn[ki]?tr[ki]/cn[ki]:1,att=a[ki]>0&&b[ki]>0?10*Math.log10(b[ki]/a[ki]):NaN;
 const lines=[`ν = ${f3(kk*fs)} cycles/mm (ring ${ki} of ${nb})`,`object ${a[ki].toExponential(2)} · filtered ${b[ki].toExponential(2)}`,`${isFinite(att)?`change ${att.toFixed(1)} dB · `:''}mask open ${Math.round(100*T)} %`],bw=Math.max(...lines.map(l=>l.length))*6.6+14,bx=xx+bw+10>W-m.r?xx-bw-8:xx+8;
 g.innerHTML=`<line x1="${xx}" x2="${xx}" y1="${m.t}" y2="${H-m.b}" stroke="#7fe0ff" stroke-width="1.5" stroke-dasharray="5 4"/><circle cx="${xx}" cy="${Y(a[ki])}" r="3.5" fill="#e8e8e2"/><circle cx="${xx}" cy="${Y(b[ki])}" r="4" fill="#ffd21f"/><rect x="${bx}" y="${m.t+4}" width="${bw}" height="56" rx="4" fill="rgba(0,0,0,.78)" stroke="#3a3a38"/>`+lines.map((l,i)=>`<text x="${bx+7}" y="${m.t+21+16*i}" style="fill:${i===0?'#7fe0ff':'#e8e8e2'};font-size:12px">${l}</text>`).join('')}
function ring(k){RING=k;ringOv(k);psdMark(k)}

// ---------- drawing tools on the Fourier plane ----------
const ft=$('sf-ft');
const pos=e=>{const b=ft.getBoundingClientRect();return[(e.clientX-b.left)/b.width*S.N,(e.clientY-b.top)/b.height*S.N]};
DK.toolbar($('sf-tools'),S,()=>{save();shp.cur()});
const shp=DK.bindShapes(ft,{n:()=>S.N,arr:()=>R,st:S,thick:()=>S.br,brush:()=>S.br,pos,done:()=>{S.mk='custom';sched();save()}});
ft.addEventListener('pointermove',e=>{const p=pos(e);ring(Math.hypot(p[0]-(S.N/2+0.5),p[1]-(S.N/2+0.5)))});ft.addEventListener('pointerleave',()=>ring(0));
{const sv=$('sf-psd');sv.addEventListener('pointermove',e=>{if(!PG)return;const b=sv.getBoundingClientRect(),x=(e.clientX-b.left)*(PG.W/b.width),f=(x-PG.m.l)/(PG.W-PG.m.l-PG.m.r);if(f<0||f>1){ring(0);return}ring(PG.nb**f)});sv.addEventListener('pointerleave',()=>ring(0))}
{let last=null,er=false;const paint=(x,y)=>{const N=S.N,r=Math.max(0.5,S.br/2),i0=Math.max(0,Math.floor(x-r)),i1=Math.min(N-1,Math.ceil(x+r)),j0=Math.max(0,Math.floor(y-r)),j1=Math.min(N-1,Math.ceil(y+r));for(let j=j0;j<=j1;j++)for(let i=i0;i<=i1;i++)if(Math.hypot(i+0.5-x,j+0.5-y)<=r)R[j*N+i]=er?0:1};
 const seg=(a,b)=>{const d=Math.hypot(b[0]-a[0],b[1]-a[1]),n=Math.max(1,Math.ceil(d/Math.max(0.5,S.br/4)));for(let k=1;k<=n;k++)paint(a[0]+(b[0]-a[0])*k/n,a[1]+(b[1]-a[1])*k/n)};
 ft.addEventListener('contextmenu',e=>e.preventDefault());
 ft.addEventListener('pointerdown',e=>{if(S.tool!=='brush')return;e.preventDefault();ft.setPointerCapture(e.pointerId);er=e.button===2||!!S.erase;last=pos(e);paint(...last);S.mk='custom';sched()});
 ft.addEventListener('pointermove',e=>{if(!last)return;const p=pos(e);seg(last,p);last=p;sched()});
 const up=()=>{if(last){last=null;save()}};ft.addEventListener('pointerup',up);ft.addEventListener('pointercancel',up)}

// ---------- controls ----------
function loadImg(f){if(!f||!/^image\//.test(f.type)){$('sf-img').value=S.img;return}const im=new Image();im.onload=()=>{UP=im;S.img='up';$('sf-img').value='up';$('sf-iname').textContent=`${f.name} · ${im.width} × ${im.height} px, centre square resampled to ${S.N} × ${S.N}`;G=null;all()};im.onerror=()=>{$('sf-iname').textContent='This file could not be read as an image.'};im.src=URL.createObjectURL(f)}
$('sf-load').addEventListener('click',()=>$('sf-up').click());$('sf-up').addEventListener('change',e=>{loadImg(e.target.files&&e.target.files[0]);e.target.value=''});
{const d=$('sf-drop');for(const ev of['dragenter','dragover'])d.addEventListener(ev,e=>{e.preventDefault();d.classList.add('over')});for(const ev of['dragleave','drop'])d.addEventListener(ev,()=>d.classList.remove('over'));d.addEventListener('drop',e=>{e.preventDefault();loadImg(e.dataTransfer.files&&e.dataTransfer.files[0])})}
$('sf-img').addEventListener('change',e=>{const v=e.target.value;if(v==='up'&&!UP){e.target.value=S.img;$('sf-up').click();return}S.img=v;if(v==='cells'&&S.typ!=='ph'){S.typ='ph';$('sf-typ').value='ph'}if(v!=='up')$('sf-iname').textContent='';G=null;save();sync();all()});
$('sf-typ').addEventListener('change',e=>{S.typ=e.target.value;G=null;save();sync();all()});
$('sf-N').addEventListener('change',e=>{S.N=+e.target.value;G=null;R=null;save();all()});
$('sf-mk').addEventListener('change',e=>{S.mk=e.target.value;preset();save();sched()});
$('sf-mode').addEventListener('change',e=>{S.mode=e.target.value;save();sched()});
$('sf-sym').addEventListener('change',e=>{S.sym=e.target.checked;save();sched()});
$('sf-same').addEventListener('change',e=>{S.same=e.target.checked;save();drawOut()});
$('sf-inv').addEventListener('click',()=>{for(let q=0;q<R.length;q++)R[q]=R[q]>0?0:1;S.mk='custom';sched()});
$('sf-clr').addEventListener('click',()=>{newMask();S.mk='none';$('sf-mk').value='none';sched();save()});
for(const[k,r,n]of[['ph','sf-pR','sf-pN'],['r','sf-rR','sf-rN'],['br','sf-bR','sf-bN']])for(const id of[r,n])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>0))return;S[k]=k==='br'?Math.round(v):v;$(id===r?n:r).value=S[k];save();if(k==='ph'){G=null;all()}else if(k==='r'&&S.mk!=='custom'&&S.mk!=='none'){preset();sched()}});
for(const[k,id]of[['lam','sf-lam'],['f','sf-f'],['L','sf-L']])$(id).addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S[k]=v;save();figs();drawPSD()}});
function sync(){$('sf-img').value=S.img;$('sf-typ').value=S.typ;$('sf-N').value=String(S.N);$('sf-mk').value=S.mk==='custom'?'none':S.mk;$('sf-mode').value=S.mode;$('sf-sym').checked=S.sym;$('sf-same').checked=S.same;
 for(const[k,r,n]of[['ph','sf-pR','sf-pN'],['r','sf-rR','sf-rN'],['br','sf-bR','sf-bN']]){$(r).value=S[k];$(n).value=S[k]}$('sf-lam').value=S.lam;$('sf-f').value=S.f;$('sf-L').value=S.L;$('sf-phrow').hidden=S.typ!=='ph'}
if(S.mk==='custom')S.mk='none';
sync();
let started=false;const start=()=>{if(started||$('v-spatial').hidden)return;started=true;all()};
addEventListener('hashchange',()=>setTimeout(start,0));setTimeout(start,0);
new ResizeObserver(()=>{if(started){drawPSD();ringOv(RING)}}).observe($('sf-psd'));
}
