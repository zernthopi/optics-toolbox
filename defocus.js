{
const $=id=>document.getElementById(id);
const PI=Math.PI,TAU=2*PI;
const DEF={N:17.75,lam:1,dz:1,c:15,norm:false,log:false,sd:1,ext:true,img:'usaf',fov:1000,st2:false};
let P={...DEF};
try{const s=JSON.parse(localStorage.getItem('optDef1')||'null');if(s)P={...DEF,...s}}catch(e){}
const save=()=>{try{localStorage.setItem('optDef1',JSON.stringify(P))}catch(e){}};
const f3=v=>{const a=Math.abs(v);return a===0?'0':a>=100?v.toFixed(0):a>=10?v.toFixed(1):a>=1?v.toFixed(2):a>=0.01?v.toFixed(3):v.toExponential(2)};
const len=mm=>Math.abs(mm)>=1?f3(mm)+' mm':f3(mm*1000)+' µm';
const nm=mm=>{const v=mm*1e6;return Math.abs(v)>=1e4?f3(v/1000)+' µm':f3(v)+' nm'};
const pc=v=>{const p=100*v;return p<0.1?'< 0.1 %':p>=99.95?'100 %':(p>=10?p.toFixed(1):p.toFixed(2))+' %'};
const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
// Bessel J0 (Numerical Recipes rational approximations)
const J0=x=>{const ax=Math.abs(x);if(ax<8){const y=x*x;return(57568490574+y*(-13362590354+y*(651619640.7+y*(-11214424.18+y*(77392.33017+y*-184.9052456)))))/(57568490411+y*(1029532985+y*(9494680.718+y*(59272.64853+y*(267.8532712+y)))))}
 const z=8/ax,y=z*z,xx=ax-0.785398164,a1=1+y*(-0.1098628627e-2+y*(0.2734510407e-4+y*(-0.2073370639e-5+y*0.2093887211e-6))),a2=-0.1562499995e-1+y*(0.1430488765e-3+y*(-0.6911147651e-5+y*(0.7621095161e-6-y*0.934935152e-7)));return Math.sqrt(0.636619772/ax)*(Math.cos(xx)*a1-z*Math.sin(xx)*a2)};

// ---------- optics ----------
// pupil coordinate s = rho^2 in [0,1]; exact defocus phase k dz (1 - sqrt(1 - NA^2 s)); field U = int_0^1 J0(k NA r sqrt(s)) e^{-i phi} ds
function geo(){const N=Math.max(0.6,P.N),NA=Math.min(0.999,1/(2*N)),lam=P.lam*1e-3,dz=Math.max(0,P.dz),c=Math.max(0,P.c)*1e-3,tu=NA/Math.sqrt(1-NA*NA);
 let m1=0,m2=0;const K=400;for(let i=0;i<K;i++){const r=(i+0.5)/K,w=1-Math.sqrt(1-NA*NA*r*r),g=2*r/K;m1+=w*g;m2+=w*w*g}
 const k=Math.sqrt(Math.max(0,m2-m1*m1)),kpv=1-Math.sqrt(1-NA*NA),sm=Math.sqrt(-Math.log(0.8))/TAU*lam;
 return{N,NA,lam,dz,c,tu,k,kpv,dofR:lam/4/kpv,dofM:sm/k,dofG:c/(2*tu),sd:k*dz}}
const NSMAX=3000,needNs=(g,zm,rm)=>{const kk=TAU/g.lam;return Math.ceil(1.3*(kk*Math.abs(zm)*g.kpv+kk*g.NA*rm))+48};
// geometric (ray) limit for defocus of many waves: uniform disc of radius |z| tan u carrying the same energy
function geoI(g,r,z){const kk=TAU/g.lam,R=Math.max(Math.abs(z)*g.tu,0.61*g.lam/g.NA);return r<=R?Math.min(1,4/((kk*g.NA*R)**2)):0}
function onAxis(g,z,ns){if(needNs(g,z,0)>NSMAX)return geoI(g,0,z);let re=0,im=0;const kk=TAU/g.lam;for(let i=0;i<ns;i++){const s=(i+0.5)/ns,ph=kk*z*(1-Math.sqrt(1-g.NA*g.NA*s));re+=Math.cos(ph);im-=Math.sin(ph)}re/=ns;im/=ns;return re*re+im*im}
function nsFor(g,zm,rm){const kk=TAU/g.lam;return Math.min(3000,Math.max(48,Math.ceil(1.3*(kk*zm*g.kpv+kk*g.NA*rm))+48))}
function profile(g,z,rs,ns){if(needNs(g,z,rs[rs.length-1])>NSMAX)return rs.map(r=>geoI(g,r,z));const kk=TAU/g.lam,cr=new Float64Array(ns),ci=new Float64Array(ns),sq=new Float64Array(ns);for(let i=0;i<ns;i++){const s=(i+0.5)/ns,ph=kk*z*(1-Math.sqrt(1-g.NA*g.NA*s));cr[i]=Math.cos(ph)/ns;ci[i]=-Math.sin(ph)/ns;sq[i]=Math.sqrt(s)}
 return rs.map(r=>{const v=kk*g.NA*r;let a=0,b=0;for(let i=0;i<ns;i++){const j=J0(v*sq[i]);a+=j*cr[i];b+=j*ci[i]}return a*a+b*b})}

// ---------- key figures ----------
function figs(g){const S=Math.exp(-((TAU*g.sd/g.lam)**2)),Sx=onAxis(g,g.dz,nsFor(g,g.dz,0)),c2=2*g.lam*g.N,reg=g.c<c2;
 const K=[['RMS WFE at Δz',nm(g.sd),`${f3(g.sd/g.lam)} λ · PV ${nm(g.kpv*g.dz)}`,1],['Strehl at Δz',pc(Sx),`Maréchal ${pc(S)}`],['Blur diameter at Δz',len(2*g.dz*g.tu),`geometric, Airy Ø ${len(2.44*g.lam*g.N)}`],
  ['DoF, λ/4 PV',`± ${len(g.dofR)}`,`full ${len(2*g.dofR)} · paraxial ±2λN²`,reg?2:0],['DoF, Strehl 80 %',`± ${len(g.dofM)}`,`full ${len(2*g.dofM)}`],['DoF, blur c',`± ${len(g.dofG)}`,`full ${len(2*g.dofG)} · ±cN`,reg?0:2],
  ['Blur at the λ/4 limit',len(2*g.dofR*g.tu),`c = 2λN; yours ${len(g.c)}`],['Regime',reg?'Diffraction':'Geometric',reg?'c < 2λN: the λ/4 value applies':'c > 2λN: the ±cN value applies']];
 $('df-kf').innerHTML=K.map(x=>`<div class="${x[3]===1?'hot':x[3]===2?'go':''}"><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('')}

// ---------- caustic map ----------
let CAU=null;
let ZL=null;
function ranges(g){let zm=Math.max(3*g.dofR,1.6*g.dofG,1e-6);if(P.ext||g.dz<=4*zm)zm=Math.max(zm,1.15*g.dz);if(ZL)zm=ZL;const rm=Math.max(1.1*zm*g.tu,3.2*g.lam*g.N,0.65*g.c);return{zm,rm}}
function cauCalc(g){{const{zm,rm}=ranges(g);if(needNs(g,zm,rm)>NSMAX){const nz=420,nr=110,I=new Float32Array(nz*nr);for(let q=0;q<nz;q++){const z=-zm+(q+0.5)/nz*2*zm;for(let j=0;j<nr;j++)I[q*nr+j]=geoI(g,(j+0.5)/nr*rm,z)}CAU={I,nz,nr,zm,rm,geo:true};return}}const{zm,rm}=ranges(g),ns=nsFor(g,zm,rm),nz=ns>1200?300:420,nr=ns>1200?90:110,kk=TAU/g.lam,sq=new Float64Array(ns),J=new Float64Array(nr*ns),Er=new Float64Array(ns),Ei=new Float64Array(ns),I=new Float32Array(nz*nr);
 for(let i=0;i<ns;i++)sq[i]=Math.sqrt((i+0.5)/ns);
 for(let j=0;j<nr;j++){const v=kk*g.NA*(j+0.5)/nr*rm;for(let i=0;i<ns;i++)J[j*ns+i]=J0(v*sq[i])}
 for(let q=0;q<nz;q++){const z=-zm+(q+0.5)/nz*2*zm;for(let i=0;i<ns;i++){const ph=kk*z*(1-Math.sqrt(1-g.NA*g.NA*(i+0.5)/ns));Er[i]=Math.cos(ph);Ei[i]=-Math.sin(ph)}
  for(let j=0;j<nr;j++){let a=0,b=0;const o=j*ns;for(let i=0;i<ns;i++){const jj=J[o+i];a+=jj*Er[i];b+=jj*Ei[i]}I[q*nr+j]=(a*a+b*b)/(ns*ns)}}
 CAU={I,nz,nr,zm,rm}}
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
const unit=mm=>mm>=2?['mm',1]:['µm',1000];
function nice(span){const r=span/6,p=10**Math.floor(Math.log10(r)),m=r/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p}
function cauDraw(g){const c=$('df-cau');if(!c.clientWidth||!CAU)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),{I,nz,nr,zm,rm}=CAU,m={l:58*dpr,r:14*dpr,t:14*dpr,b:34*dpr},W=w-m.l-m.r,H=h-m.t-m.b;
 x.fillStyle='#000';x.fillRect(0,0,w,h);
 const o=document.createElement('canvas');o.width=nz;o.height=2*nr;const ox=o.getContext('2d'),img=ox.createImageData(nz,2*nr);
 const cm=new Float32Array(nz);for(let q=0;q<nz;q++){let mx=0;for(let j=0;j<nr;j++)mx=Math.max(mx,I[q*nr+j]);cm[q]=mx||1}
 for(let q=0;q<nz;q++)for(let j=0;j<nr;j++){let v=I[q*nr+j];if(P.norm)v/=cm[q];const cl=inf(P.log?(Math.log10(Math.max(v,1e-4))+4)/4:Math.sqrt(v));for(const row of[nr-1-j,nr+j]){const p=4*(row*nz+q);img.data[p]=cl[0];img.data[p+1]=cl[1];img.data[p+2]=cl[2];img.data[p+3]=255}}
 ox.putImageData(img,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,m.l,m.t,W,H);
 const X=z=>m.l+(z+zm)/(2*zm)*W,Y=r=>m.t+(1-(r+rm)/(2*rm))*H;
 x.save();x.beginPath();x.rect(m.l,m.t,W,H);x.clip();x.lineWidth=1.5*dpr;
 x.strokeStyle='rgba(255,255,255,.75)';x.setLineDash([6*dpr,5*dpr]);x.beginPath();x.moveTo(X(-zm),Y(zm*g.tu));x.lineTo(X(zm),Y(-zm*g.tu));x.moveTo(X(-zm),Y(-zm*g.tu));x.lineTo(X(zm),Y(zm*g.tu));x.stroke();
 x.strokeStyle='#b06cff';x.setLineDash([]);x.lineWidth=2*dpr;x.strokeRect(X(-g.dofG),Y(g.c/2),X(g.dofG)-X(-g.dofG),Y(-g.c/2)-Y(g.c/2));
 x.fillStyle='rgba(255,210,31,.13)';x.fillRect(X(-g.dofR),m.t,X(g.dofR)-X(-g.dofR),H);x.strokeStyle='#ffd21f';x.lineWidth=2*dpr;x.beginPath();for(const s of[-1,1]){x.moveTo(X(s*g.dofR),m.t);x.lineTo(X(s*g.dofR),m.t+H)}x.stroke();
 {const zs=scanZ(g);if(Math.abs(zs)<=zm){x.strokeStyle='#7fe0ff';x.lineWidth=2.5*dpr;x.beginPath();x.moveTo(X(zs),m.t);x.lineTo(X(zs),m.t+H);x.stroke();x.fillStyle='#7fe0ff';for(const yy of[m.t,m.t+H]){x.beginPath();x.moveTo(X(zs)-6*dpr,yy);x.lineTo(X(zs)+6*dpr,yy);x.lineTo(X(zs),yy+(yy===m.t?8:-8)*dpr);x.fill()}}}
 x.restore();CAU.map={l:m.l/dpr,W:W/dpr,zm};
 const[zu,zf]=unit(zm),[ru,rf]=unit(rm);x.fillStyle='#ccc';x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;x.textAlign='center';
 const sz=nice(2*zm*zf);for(let t=-Math.floor(zm*zf/sz)*sz;t<=zm*zf+1e-9;t+=sz)x.fillText(`${+t.toPrecision(4)}`,X(t/zf),h-m.b+16*dpr);x.fillText(`defocus z (${zu})`,m.l+W/2,h-4*dpr);
 x.textAlign='right';const sr=nice(2*rm*rf);for(let t=-Math.floor(rm*rf/sr)*sr;t<=rm*rf+1e-9;t+=sr)x.fillText(`${+t.toPrecision(4)}`,m.l-6*dpr,Y(t/rf)+4*dpr);
 x.save();x.translate(14*dpr,m.t+H/2);x.rotate(-PI/2);x.textAlign='center';x.fillText(`radius (${ru})`,0,0);x.restore();
 x.textAlign='left';x.fillStyle='#ffd21f';x.fillText(`λ/4: ±${len(g.dofR)}`,Math.min(X(g.dofR)+6*dpr,w-110*dpr),m.t+16*dpr);{const t=`c = ${len(g.c)}: ±${len(g.dofG)}`,tx=Math.min(X(g.dofG)+6*dpr,w-160*dpr),ty=Math.max(m.t+34*dpr,Y(g.c/2)-8*dpr),tw=x.measureText(t).width;x.fillStyle='rgba(0,0,0,.65)';x.fillRect(tx-3*dpr,ty-13*dpr,tw+6*dpr,17*dpr);x.fillStyle='#c79bff';x.fillText(t,tx,ty)}
 x.fillStyle='#7fe0ff';if(g.dz<=zm){const xs=X(scanZ(g));if(xs>m.l+W-100*dpr){x.textAlign='right';x.fillText(`Δz ${len(g.dz)}`,xs-8*dpr,m.t+H-12*dpr);x.textAlign='center'}else{x.textAlign='left';x.fillText(`Δz ${len(g.dz)}`,xs+8*dpr,m.t+H-12*dpr);x.textAlign='center'}}else{x.textAlign='right';x.fillText(`Δz = ${len(g.dz)} is off the map →`,m.l+W-6*dpr,m.t+H-8*dpr)}
 $('df-cap').textContent=`F/${P.N}, λ = ${P.lam} µm, sin u = 1/2N. Radius stretched ×${f3((2*zm)/(2*rm)*(H/W))} relative to z. ${P.norm?'Each plane normalised to its own peak.':'Intensity normalised to the in-focus peak.'}${CAU.geo?' Defocus of many waves: the map uses the geometric (ray) model.':''}${!P.norm&&zm>30*g.dofR?' Tick “Normalise each plane” to see the beam far from focus.':''}`}

// ---------- Strehl vs defocus ----------
function strDraw(g){const s=$('df-str'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const{zm}=ranges(g),m={l:46,r:14,t:30,b:36},[zu,zf]=unit(zm),X=z=>m.l+(z+zm)/(2*zm)*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b),ns=nsFor(g,zm,0);
 let h='';for(const v of[0,0.2,0.4,0.6,0.8,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="${v===0.8?'0':'2 4'}"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${v*100}%</text>`;
 const sz=nice(2*zm*zf);for(let t=-Math.floor(zm*zf/sz)*sz;t<=zm*zf+1e-9;t+=sz)h+=`<text x="${X(t/zf)}" y="${H-m.b+16}" text-anchor="middle">${+t.toPrecision(4)}</text>`;h+=`<text x="${(m.l+W-m.r)/2}" y="${H-4}" text-anchor="middle">defocus z (${zu})</text>`;
 h+=`<rect x="${X(-g.dofR)}" y="${m.t}" width="${X(g.dofR)-X(-g.dofR)}" height="${H-m.t-m.b}" fill="rgba(255,210,31,.10)"/>`;
 for(const sg of[-1,1])h+=`<line x1="${X(sg*g.dofG)}" x2="${X(sg*g.dofG)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--blue)" stroke-width="1.6" stroke-dasharray="5 4"/>`;
 let a='',b='';for(let i=0;i<=300;i++){const z=-zm+2*zm*i/300;a+=(i?'L':'M')+X(z).toFixed(1)+','+Y(onAxis(g,z,ns)).toFixed(1);b+=(i?'L':'M')+X(z).toFixed(1)+','+Y(Math.exp(-((TAU*g.k*Math.abs(z)/g.lam)**2))).toFixed(1)}
 h+=`<path d="${b}" fill="none" stroke="var(--mut)" stroke-width="1.8" stroke-dasharray="6 4"/><path d="${a}" fill="none" stroke="var(--acc)" stroke-width="2.6"/>`;
 if(g.dz>zm)h+=`<text class="lb" x="${W-m.r}" y="${Y(0.5)}" text-anchor="end" style="fill:#7fe0ff">Δz ${len(g.dz)} off the plot: ${pc(onAxis(g,g.dz,nsFor(g,g.dz,0)))}</text>`;
 if(g.dz<=zm){const v=onAxis(g,g.dz,ns);h+=`<circle cx="${X(g.dz)}" cy="${Y(v)}" r="5" fill="#7fe0ff"/><text class="lb" x="${X(g.dz)+8}" y="${Y(v)-8}" style="fill:#7fe0ff">${pc(v)}</text>`}
 h+=`<text class="lb" x="${W-m.r}" y="14" text-anchor="end"><tspan style="fill:var(--acc)">exact</tspan> · <tspan style="fill:var(--mut)">Maréchal</tspan> · <tspan style="fill:var(--acc)">band: λ/4</tspan> · <tspan style="fill:var(--blue)">dashes: ±cN</tspan></text>`;
 s.innerHTML=h}

// ---------- radial profiles ----------
function proDraw(g){const s=$('df-pro'),W=s.clientWidth,H=s.clientHeight;if(!W)return;const rm=Math.max(3*1.22*g.lam*g.N,0.75*g.c,Math.min(1.15*g.dz*g.tu,2*Math.max(3*1.22*g.lam*g.N,0.75*g.c))),m={l:46,r:14,t:30,b:36},[ru,rf]=unit(rm),X=r=>m.l+r/rm*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 const cases=[[0,'in focus','#fff'],[g.dofR,'λ/4 limit','var(--acc)']];if(g.dz>0&&Math.abs(g.dz-g.dofR)>0.02*g.dofR)cases.push([g.dz,'your Δz','#7fe0ff']);
 const nr=220,rs=Array.from({length:nr},(_,i)=>i/(nr-1)*rm);
 let h='';for(const v of[0,0.25,0.5,0.75,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${v}</text>`;
 const sr=nice(rm*rf);for(let t=0;t<=rm*rf+1e-9;t+=sr)h+=`<text x="${X(t/rf)}" y="${H-m.b+16}" text-anchor="middle">${+t.toPrecision(4)}</text>`;h+=`<text x="${(m.l+W-m.r)/2}" y="${H-4}" text-anchor="middle">radius (${ru})</text>`;
 h+=`<line x1="${X(g.c/2)}" x2="${X(g.c/2)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--blue)" stroke-width="1.8"/><text class="lb" x="${X(g.c/2)+5}" y="${m.t+14}" style="fill:var(--blue)">c/2</text>`;
 h+=`<line x1="${X(1.22*g.lam*g.N)}" x2="${X(1.22*g.lam*g.N)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--mut)" stroke-dasharray="3 4"/><text class="lb" x="${X(1.22*g.lam*g.N)+5}" y="${m.t+30}" style="fill:var(--mut)">Airy 1.22λN</text>`;
 let lg='';for(const[z,lab,col]of cases){const I=profile(g,z,rs,nsFor(g,z,rm));h+=`<path d="${rs.map((r,i)=>(i?'L':'M')+X(r).toFixed(1)+','+Y(Math.min(1,I[i])).toFixed(1)).join('')}" fill="none" stroke="${col}" stroke-width="2.2"/>`;lg+=`<tspan style="fill:${col}">${lab} (${len(z)})</tspan>  `}
 h+=`<text class="lb" x="${W-m.r}" y="14" text-anchor="end">${lg}</text>`;s.innerHTML=h}

// ---------- scan plane ----------
function scanZ(g){return(P.sd<0?-1:1)*g.dz}
function psfDraw(g){const c=$('df-psf');if(!c.clientWidth)return;const z=scanZ(g),{rm}=ranges(g),{w,h,dpr}=fit(c),x=c.getContext('2d'),half=rm,nr=320,rs=Array.from({length:nr},(_,i)=>i/(nr-1)*half*1.45),ns=nsFor(g,Math.abs(z),half*1.45),I=profile(g,z,rs,ns);
 let pk=0;for(const v of I)pk=Math.max(pk,v);const nm0=P.norm?(pk||1):1,dr=rs[1]-rs[0],at=r=>{const f=r/dr,i=Math.floor(f);if(i>=nr-1)return 0;return(I[i]*(1-(f-i))+I[i+1]*(f-i))/nm0};
 const nd=220,o=document.createElement('canvas');o.width=o.height=nd;const ox=o.getContext('2d'),img=ox.createImageData(nd,nd);
 for(let j=0;j<nd;j++)for(let i=0;i<nd;i++){const u=-half+(i+0.5)/nd*2*half,v=-half+(j+0.5)/nd*2*half,val=at(Math.hypot(u,v)),cl=inf(P.log?(Math.log10(Math.max(val,1e-4))+4)/4:Math.sqrt(Math.min(1,val))),q=4*(j*nd+i);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2];img.data[q+3]=255}
 ox.putImageData(img,0,0);const S0=Math.min(w,h),x0=(w-S0)/2,y0=(h-S0)/2;x.fillStyle='#000';x.fillRect(0,0,w,h);x.imageSmoothingEnabled=true;x.drawImage(o,x0,y0,S0,S0);
 const sc=S0/(2*half),cx=w/2,cy=h/2,circ=(r,col,dash)=>{x.strokeStyle=col;x.lineWidth=1.6*dpr;x.setLineDash(dash.map(d=>d*dpr));x.beginPath();x.arc(cx,cy,r*sc,0,7);x.stroke();x.setLineDash([])};
 circ(g.c/2,'#b06cff',[]);circ(1.22*g.lam*g.N,'rgba(255,255,255,.6)',[4,4]);if(Math.abs(z)*g.tu>0.5*g.lam*g.N)circ(Math.abs(z)*g.tu,'rgba(255,255,255,.85)',[1.5,4]);
 const[ru,rf]=unit(half);PSFX.draw(c,{f:(u,v)=>at(Math.hypot(u,v)/rf),half:half*rf,unit:ru,through:'through the centre',log:P.log,dec:4,rect:[x0,y0,S0,S0],dpr,note:P.norm?'1 = peak of this plane':'1 = in-focus peak'});
 x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;x.fillStyle='#fff';x.fillText(`z = ${len(z)}`,x0+10*dpr,y0+18*dpr);x.fillStyle='#c79bff';x.fillText(`c/2 = ${len(g.c/2)}`,x0+10*dpr,y0+34*dpr);
 // figures
 const kk=TAU/g.lam,tot=4*PI/((kk*g.NA)**2),ne=240,re=g.c/2;let ee=0;{const rr=Array.from({length:ne},(_,i)=>(i+0.5)/ne*re),Ie=profile(g,z,rr,nsFor(g,Math.abs(z),re));for(let i=0;i<ne;i++)ee+=Ie[i]*TAU*rr[i]*(re/ne)}ee/=tot;
 const S=onAxis(g,z,nsFor(g,Math.abs(z),0)),sd=g.k*Math.abs(z);
 $('df-sh').textContent=`Image at Δz = ${len(Math.abs(z))}`;
 $('df-skf').innerHTML=[['Δz',len(Math.abs(z)),Math.abs(z)<=g.dofR?'inside the λ/4 depth of focus':'outside the λ/4 depth of focus'],['Strehl (on axis)',pc(S),`peak ${pc(pk)} of in-focus`],['RMS WFE',nm(sd),`${f3(sd/g.lam)} λ`],['Geometric blur Ø',len(2*Math.abs(z)*g.tu),`Airy Ø ${len(2.44*g.lam*g.N)}`],['Energy inside c',pc(Math.min(1,ee)),`disc Ø ${len(g.c)}`],['Within ±cN?',Math.abs(z)<=g.dofG?'Yes':'No',`±${len(g.dofG)}`]].map(r=>`<div><span>${r[0]}</span><b class="num">${r[1]}</b><span>${r[2]}</span></div>`).join('')}
// ---------- image blurred by the scan-plane PSF ----------
const NI=256,NQ=512;
function fft1(re,im,o,st,n,inv){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){const a=o+i*st,c=o+j*st;let t=re[a];re[a]=re[c];re[c]=t;t=im[a];im[a]=im[c];im[c]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=(inv?2:-2)*PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=o+(s+k)*st,b=o+(s+k+h)*st,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
function fft2(re,im,n,inv){for(let j=0;j<n;j++)fft1(re,im,j*n,1,n,inv);for(let i=0;i<n;i++)fft1(re,im,i,n,n,inv)}
let IMG=null,IMGF=null,UPL=null;
function makeImg(){const c=document.createElement('canvas');c.width=c.height=NI;const x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,NI,NI);x.fillStyle='#fff';x.strokeStyle='#fff';
 const k=P.img;
 if(k==='usaf'){let y=14;for(const wd of[12,9,7,5,4,3,2,1.5]){let xx=14;for(let g=0;g<2;g++){for(let b=0;b<3;b++){if(g===0)x.fillRect(xx+b*2*wd,y,wd,5*wd);else x.fillRect(xx,y+b*2*wd,5*wd,wd)}xx+=Math.max(6*wd,5*wd)+10}y+=5*wd+10;if(y>NI-20)break}
  x.font='bold 46px sans-serif';x.fillText('F',170,90);x.fillRect(150,130,90,2);x.fillRect(150,150,90,1);x.beginPath();x.arc(195,205,30,0,7);x.lineWidth=2;x.stroke()}
 else if(k==='star'){const n=36,cx=NI/2,cy=NI/2,R=NI*0.47;for(let i=0;i<n;i++){const a0=i*2*PI/n,a1=a0+PI/n;x.beginPath();x.moveTo(cx,cy);x.arc(cx,cy,R,a0,a1);x.closePath();x.fill()}}
 else if(k==='pts'){for(let j=0;j<5;j++)for(let i=0;i<5;i++)x.fillRect(Math.round((i+0.5)*NI/5),Math.round((j+0.5)*NI/5),1,1)}
 else if(k==='text'){const lw=176;OTLOGO.draw(x,(NI-lw)/2,10,lw);x.fillStyle='#fff';x.textAlign='center';x.font='bold 29px sans-serif';x.fillText('Optics Toolbox',NI/2,142);x.font='18px serif';x.fillText('λ/D · F/# · Strehl',NI/2,176);x.font='12px sans-serif';x.fillText('small print 12 px',NI/2,204);x.font='9px sans-serif';x.fillText('smaller print 9 px',NI/2,226)}
 else if(k==='fib'){const pix=P.fov/NI,r=Math.max(0.6,P.c/2/pix);for(let j=0;j<3;j++)for(let i=0;i<3;i++){x.beginPath();x.arc((i+0.5)*NI/3,(j+0.5)*NI/3,r,0,7);x.fill()}}
 else if(k==='up'&&UPL){const s=Math.min(UPL.width,UPL.height);x.drawImage(UPL,(UPL.width-s)/2,(UPL.height-s)/2,s,s,0,0,NI,NI)}
 const d=x.getImageData(0,0,NI,NI).data;IMG=new Float32Array(NI*NI);for(let q=0;q<NI*NI;q++)IMG[q]=(0.2126*d[4*q]+0.7152*d[4*q+1]+0.0722*d[4*q+2])/255;
 // spectrum of the image, padded with its border level so the padding adds no edge
 let bs=0;for(let t=0;t<NI;t++)bs+=IMG[t]+IMG[(NI-1)*NI+t]+IMG[t*NI]+IMG[t*NI+NI-1];const bg=bs/(4*NI),o=(NQ-NI)/2,re=new Float64Array(NQ*NQ).fill(bg),im=new Float64Array(NQ*NQ);
 for(let j=0;j<NI;j++)for(let i=0;i<NI;i++)re[(j+o)*NQ+i+o]=IMG[j*NI+i];fft2(re,im,NQ,false);IMGF={re,im}}
function grayDraw(c,A,mx,g,lab){if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),o=document.createElement('canvas');o.width=o.height=NI;const ox=o.getContext('2d'),img=ox.createImageData(NI,NI);
 for(let q=0;q<NI*NI;q++){const v=Math.max(0,Math.min(255,Math.round(255*A[q]/mx)));img.data[4*q]=img.data[4*q+1]=img.data[4*q+2]=v;img.data[4*q+3]=255}ox.putImageData(img,0,0);x.imageSmoothingEnabled=true;x.drawImage(o,0,0,w,h);
 const um=P.fov,bar=[1,2,5,10,20,50,100,200,500,1000,2000,5000].find(b=>b/um*w>w/6)||um/4,bw=bar/um*w;x.fillStyle='#ffd21f';x.fillRect(10*dpr,h-14*dpr,bw,3*dpr);x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`${bar} µm`,10*dpr,h-20*dpr);
 if(lab){x.fillStyle='#fff';x.fillText(lab,10*dpr,18*dpr)}}
let OUT=null;
function imgDraw(g){const ci=$('df-in'),co=$('df-out');if(!ci.clientWidth)return;if(!IMG)makeImg();
 const z=scanZ(g),{zm}=ranges(g);
 const pix=P.fov*1e-3/NI,rmax=Math.min(NQ/2*pix,1.5*Math.abs(z)*g.tu+15*1.22*g.lam*g.N),nr=700,rs=Array.from({length:nr},(_,i)=>i/(nr-1)*rmax),I=profile(g,z,rs,nsFor(g,Math.abs(z),rmax)),dr=rs[1]-rs[0];
 const kr=new Float64Array(NQ*NQ),ki=new Float64Array(NQ*NQ);let ks=0;
 for(let j=0;j<NQ;j++){const dy=(j<NQ/2?j:j-NQ)*pix;for(let i=0;i<NQ;i++){const dx=(i<NQ/2?i:i-NQ)*pix,f=Math.hypot(dx,dy)/dr,a=Math.floor(f);const v=a>=nr-1?0:I[a]*(1-(f-a))+I[a+1]*(f-a);kr[j*NQ+i]=v;ks+=v}}
 if(ks>0)for(let q=0;q<kr.length;q++)kr[q]/=ks;fft2(kr,ki,NQ,false);
 const re=new Float64Array(NQ*NQ),im=new Float64Array(NQ*NQ);for(let q=0;q<re.length;q++){const a=IMGF.re[q],b=IMGF.im[q],c=kr[q],d=ki[q];re[q]=a*c-b*d;im[q]=a*d+b*c}fft2(re,im,NQ,true);
 const o=(NQ-NI)/2,n2=NQ*NQ;OUT=new Float32Array(NI*NI);let mo=0,mi=0;for(let j=0;j<NI;j++)for(let i=0;i<NI;i++){const v=Math.max(0,re[(j+o)*NQ+i+o]/n2);OUT[j*NI+i]=v;if(v>mo)mo=v}for(const v of IMG)if(v>mi)mi=v;
 grayDraw(ci,IMG,mi||1,g,'');grayDraw(co,OUT,P.st2?(mo||1):(mi||1),g,`Δz = ${len(Math.abs(z))}${P.st2?' · stretched ×'+f3((mi||1)/(mo||1)):''}`);
 $('df-oh').textContent=`After defocus, Δz = ${len(Math.abs(z))}`;$('df-iname').textContent=P.img==='up'&&UPL?`${UPL.fname||'Your image'} · ${UPL.width} × ${UPL.height} px, centre square resampled to ${NI} × ${NI}`:'';
 $('df-icap').textContent=`Image ${P.fov} µm wide, ${NI} × ${NI} pixels of ${f3(P.fov/NI)} µm. Airy diameter ${len(2.44*g.lam*g.N)} = ${f3(2.44*g.lam*g.N*1000/(P.fov/NI))} pixels; geometric blur at z: ${len(2*Math.abs(z)*g.tu)}. The PSF is sampled at the pixel centres${P.fov/NI>1.22*g.lam*g.N*1000?': the image pixels are coarser than the Airy core, so in focus the PSF is under-resolved':''}.`}
// ---------- controls ----------
const pairs=[['N','df-FR','df-FN'],['lam','df-LR','df-LN'],['dz','df-ZR','df-ZN'],['c','df-CR','df-CN']];
const zS=v=>v>0?Math.log10(v):-3.2,zV=s=>s<-3?0:+(10**s).toPrecision(3);
function sync(){for(const[k,r,n]of pairs){$(r).value=k==='dz'?zS(P[k]):P[k];$(n).value=P[k]}$('df-ext').checked=P.ext;$('df-norm').checked=P.norm;$('df-log').checked=P.log}
let pend=0,heavy=false;
function upd(full){save();const g=geo();figs(g);if(full)heavy=true;if(!pend)pend=requestAnimationFrame(()=>{pend=0;const g=geo();if(heavy){cauCalc(g);heavy=false}cauDraw(g);strDraw(g);proDraw(g);psfDraw(g);imgDraw(g)})}
for(const[k,r,n]of pairs)for(const id of[r,n])$(id).addEventListener('input',e=>{let v=parseFloat(String(e.target.value).replace(',','.'));if(k==='dz'&&id===r)v=zV(v);if(!isFinite(v)||v<0||((k==='N'||k==='lam')&&v<=0))return;P[k]=v;ZL=null;if(k==='dz')P.sd=1;if(id===r)$(n).value=v;else $(r).value=k==='dz'?zS(v):v;if(k==='c'&&P.img==='fib')IMG=null;upd(k!=='c'||true)});
$('df-ext').addEventListener('change',e=>{P.ext=e.target.checked;ZL=null;upd(true)});
$('df-norm').addEventListener('change',e=>{P.norm=e.target.checked;upd(false)});
$('df-log').addEventListener('change',e=>{P.log=e.target.checked;upd(false)});
$('df-rst').addEventListener('click',()=>{P={...DEF};ZL=null;sync();upd(true)});
sync();upd(true);
const ro=new ResizeObserver(()=>upd(false));for(const id of['df-cau','df-str','df-pro','df-psf','df-out'])ro.observe($(id));
{const c=$('df-cau');c.style.cursor='ew-resize';c.style.touchAction='none';let dn=false;const setZ=e=>{if(!CAU||!CAU.map)return;const b=c.getBoundingClientRect(),m=CAU.map,f=(e.clientX-b.left-m.l)/m.W,z=Math.max(-m.zm,Math.min(m.zm,-m.zm+f*2*m.zm));ZL=m.zm;P.sd=z<0?-1:1;P.dz=+Math.abs(z).toPrecision(3);$('df-ZN').value=P.dz;$('df-ZR').value=zS(P.dz);upd(false)};
 c.addEventListener('pointerdown',e=>{dn=true;c.setPointerCapture(e.pointerId);setZ(e)});c.addEventListener('pointermove',e=>{if(dn)setZ(e)});c.addEventListener('pointerup',()=>dn=false);c.addEventListener('pointercancel',()=>dn=false)}
$('df-img').value=P.img==='up'?'usaf':P.img;if(P.img==='up')P.img='usaf';$('df-fov').value=P.fov;$('df-str2').checked=P.st2;
$('df-img').addEventListener('change',e=>{if(e.target.value==='up'){$('df-up').click();return}P.img=e.target.value;IMG=null;upd(false)});
function loadImg(f){if(!f||!/^image\//.test(f.type)){$('df-img').value=P.img;return}const im=new Image();im.onload=()=>{UPL=im;UPL.fname=f.name;P.img='up';$('df-img').value='up';IMG=null;upd(false)};im.onerror=()=>{$('df-iname').textContent='This file could not be read as an image.';$('df-img').value=P.img};im.src=URL.createObjectURL(f)}
$('df-up').addEventListener('change',e=>{loadImg(e.target.files&&e.target.files[0]);e.target.value=''});
$('df-load').addEventListener('click',()=>$('df-up').click());
{const d=$('df-drop');d.addEventListener('click',()=>$('df-up').click());for(const ev of['dragenter','dragover'])d.addEventListener(ev,e=>{e.preventDefault();d.classList.add('over')});for(const ev of['dragleave','drop'])d.addEventListener(ev,()=>d.classList.remove('over'));d.addEventListener('drop',e=>{e.preventDefault();loadImg(e.dataTransfer.files&&e.dataTransfer.files[0])})}
$('df-fov').addEventListener('input',e=>{const v=parseFloat(String(e.target.value).replace(',','.'));if(isFinite(v)&&v>0){P.fov=v;if(P.img==='fib')IMG=null;upd(false)}});
$('df-str2').addEventListener('change',e=>{P.st2=e.target.checked;upd(false)});
}
