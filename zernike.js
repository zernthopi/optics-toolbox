{
const $=id=>document.getElementById(id);
const JM=200,TAU=2*Math.PI;
const pc=v=>{const p=100*v;return p>=99.95?'100 %':p>=10?p.toFixed(1)+' %':p>=0.1?p.toFixed(2)+' %':p>0?'< 0.1 %':'0 %'};

const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};

const num=s=>{const v=parseFloat(String(s).replace(',','.'));return isFinite(v)?v:NaN};
const fact=k=>{let r=1;for(let i=2;i<=k;i++)r*=i;return r};
const MB=['','Coma','Astigmatism','Trefoil','Quadrafoil','Pentafoil','Hexafoil','Heptafoil','Octafoil','Nonafoil','Decafoil'];
const zname=(n,m,c)=>{if(n===0)return'Piston';if(n===1)return c>0?'Tilt X':'Tilt Y';if(m===0)return n===2?'Defocus':n===4?'Spherical':n===6?'2nd spherical':`Spherical, order ${n}`;const b=m<MB.length?MB[m]:`${m}-foil`;const o=(m===n||(m===1&&n===3))?'':(m===n-2||(m===1&&n===5))?'2nd ':'';const nm=o?o+b.toLowerCase():b;return nm+(o||m===n||(m===1&&n===3)?'':` (n = ${n})`)+(c>0?' cos':' sin')};
const M=[null];
for(let j=1;j<=JM;j++){const n=Math.floor((-1+Math.sqrt(8*j-7))/2),p=j-n*(n+1)/2,m=n%2===0?2*Math.floor(p/2):2*Math.floor((p-1)/2)+1,c=m===0?0:(j%2===0?1:-1);
 const T=[];for(let s=0;s<=(n-m)/2;s++)T.push([Math.round((s%2?-1:1)*fact(n-s)/(fact(s)*fact((n+m)/2-s)*fact((n-m)/2-s))),n-2*s]);
 const k=m===0?n+1:2*(n+1),N=Math.sqrt(k);let pv=2*N;
 if(m===0){let lo=Infinity,hi=-Infinity;for(let i=0;i<=4000;i++){const r=i/4000;let v=0;for(const[a,q]of T)v+=a*r**q;lo=Math.min(lo,v);hi=Math.max(hi,v)}pv=N*(hi-lo)}
 M.push({j,n,m,c,T,k,N,pv,name:zname(n,m,c)})}
const val=(o,x,y)=>{const r=Math.hypot(x,y);let R=0;for(const[a,q]of o.T)R+=a*r**q;if(o.m===0)return o.N*R;const t=Math.atan2(y,x);return o.N*R*(o.c>0?Math.cos(o.m*t):Math.sin(o.m*t))};
const ZC={},zg=(j,res)=>{const key=res+'_'+j;if(ZC[key])return ZC[key];const o=M[j],a=new Float64Array(res*res);for(let i=0;i<res;i++){const y=1-(2*i+1)/res;for(let k=0;k<res;k++){const x=(2*k+1)/res-1;if(x*x+y*y<=1.0001)a[i*res+k]=val(o,x,y)}}return ZC[key]=a};
const MKC={},mask=res=>{const key=res+'_'+S.eps;if(MKC[key])return MKC[key];const m=new Uint8Array(res*res),e2=S.eps*S.eps;for(let i=0;i<res;i++){const y=1-(2*i+1)/res;for(let k=0;k<res;k++){const x=(2*k+1)/res-1,r2=x*x+y*y;m[i*res+k]=r2<=1&&r2>=e2?1:0}}return MKC[key]=m};
// state
const EX={sel:[2,3,56],amp:{2:30,3:-20,56:40},f:56};
let S={lam:1.65,unit:'nm',eps:0,log:true,lt:0.6328,tf:0,td:0,Dmm:100,...EX,amp:{...EX.amp}};
try{const s=JSON.parse(localStorage.getItem('optZer1')||'null');if(s&&Array.isArray(s.sel))S={...S,...s}}catch(e){}
const save=()=>{try{localStorage.setItem('optZer1',JSON.stringify(S))}catch(e){}};
const sel=()=>new Set(S.sel);
const lnm=()=>S.lam*1000;
const UL={nm:'nm RMS',nmpv:'nm PV',rad:'rad RMS',wv:'λ RMS'};
const toU=(j,a)=>S.unit==='nm'?a:S.unit==='nmpv'?a*M[j].pv:S.unit==='rad'?a*TAU/lnm():a/lnm();
const fromU=(j,v)=>S.unit==='nm'?v:S.unit==='nmpv'?(M[j].pv?v/M[j].pv:0):S.unit==='rad'?v*lnm()/TAU:v*lnm();
const fv=v=>{if(!v)return '0';const a=Math.abs(v);return a>=1000?v.toFixed(0):a>=10?String(+v.toFixed(2)):String(+v.toPrecision(4))};
const nmS=v=>Math.abs(v)>=1e4?fv(v/1000)+' µm':fv(v)+' nm';
const SUP='⁰¹²³⁴⁵⁶⁷⁸⁹',SUB='₀₁₂₃₄₅₆₇₈₉',sup=s=>String(s).replace(/\d/g,d=>SUP[d]),sub=s=>String(s).replace(/\d/g,d=>SUB[d]);
function texOf(o,lhs){const r=Math.sqrt(o.k),nr=Number.isInteger(r)?(r===1?'':String(r)):`\\sqrt{${o.k}}`;
 const t=o.T.map(([a,p],i)=>(a<0?' - ':i?' + ':'')+((Math.abs(a)===1&&p>0)?'':Math.abs(a))+(p===0?'':p===1?'\\rho':`\\rho^{${p}}`)).join('');
 const R=o.T.length>1&&(nr||o.m)?`(${t})`:t,ang=o.m===0?'':`\\${o.c>0?'cos':'sin'}${o.m===1?'\\theta':` ${o.m}\\theta`}`;
 return (lhs?`Z_{${o.j}} = `:'')+(nr?nr+'\\,':'')+R+(ang?'\\,'+ang:'')}
const esc=t=>t.replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const K=(t,d)=>{try{if(window.katex)return katex.renderToString(t,{throwOnError:false,displayMode:!!d})}catch(e){}return esc(t)};
// colours
const col={};function colors(){const p=$('cProbe');for(const k of['ink','mut','pan','line','acc','blue','bg']){p.style.color=`var(--${k})`;col[k]=getComputedStyle(p).color.match(/[\d.]+/g).slice(0,3).map(Number)}}
const div=(f,shade)=>{const c=inf((f+1)/2),s=shade??1;return[c[0]*s,c[1]*s,c[2]*s]};
const hot=inf;
const fit=c=>{const dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(c.clientWidth*dpr));c.height=Math.max(1,Math.round(c.clientHeight*dpr));return{w:c.width,h:c.height,dpr}};
// list
$('z-list').innerHTML=M.slice(1).map(o=>`<div class="zm" id="z-r${o.j}" data-j="${o.j}"><input type="checkbox" aria-label="Include Z${o.j}"><img class="zth" alt="" width="44" height="44"><span><b>Z${o.j}</b> ${o.name}<small>n = ${o.n}, m = ${o.m}</small></span><span class="pv num">${o.j===1?'—':o.pv.toFixed(2)}</span><input type="text" inputmode="decimal" aria-label="Amplitude of Z${o.j}"><span class="zx">${K(texOf(o,true))}</span></div>`).join('');
{const TS=44,c=document.createElement('canvas');c.width=c.height=TS;const x=c.getContext('2d');const B=[23,105,166],P=[255,210,31];for(let j=1;j<=JM;j++){const o=M[j],img=x.createImageData(TS,TS),v=new Float64Array(TS*TS);let mx=1e-12;for(let a=0;a<TS;a++)for(let b=0;b<TS;b++){const X=(2*b+1)/TS-1,Y=1-(2*a+1)/TS;if(X*X+Y*Y>1){v[a*TS+b]=NaN;continue}const w=val(o,X,Y);v[a*TS+b]=w;mx=Math.max(mx,Math.abs(w))}for(let q=0;q<TS*TS;q++){if(isNaN(v[q]))continue;const cl=inf(((j===1?0:v[q]/mx)+1)/2);img.data[4*q]=cl[0];img.data[4*q+1]=cl[1];img.data[4*q+2]=cl[2];img.data[4*q+3]=255}x.clearRect(0,0,TS,TS);x.putImageData(img,0,0);x.strokeStyle='rgba(255,255,255,.28)';x.lineWidth=1;x.beginPath();x.arc(TS/2,TS/2,TS/2-0.5,0,7);x.stroke();document.querySelector(`#z-r${j} .zth`).src=c.toDataURL()}}
const row=j=>$('z-r'+j);
function rows(only){const s=sel();for(let j=only||1;j<=(only||JM);j++){const r=row(j),on=s.has(j),inp=r.children[4];r.classList.toggle('s',on);r.classList.toggle('f',j===S.f);r.children[0].checked=on;if(document.activeElement!==inp){const a=S.amp[j]||0;inp.value=on||a?fv(toU(j,a)):''}}$('z-uh').textContent=UL[S.unit]}
let amax=0;
// range of the focused mode: up to the amplitude where the Strehl ratio (Maréchal, with the other selected modes) falls to 1 %
let A1=0;const setAmax=()=>{const L=lnm(),j=S.f,sm=L*Math.sqrt(Math.log(100))/(2*Math.PI);let so=0;for(const k of S.sel)if(k!==j&&k>3)so+=(S.amp[k]||0)**2;
 A1=j===1?0.25*L:(j===2||j===3)?2*L:Math.max(0.02*L,Math.sqrt(Math.max(0,sm*sm-so)));amax=Math.max(A1,Math.abs(S.amp[S.f]||0))};
function focusJ(j){const p=S.f;S.f=j;row(p)?.classList.remove('f');row(j).classList.add('f');setAmax()}
function include(j){if(!S.sel.includes(j)){S.sel.push(j);if(!S.amp[j])S.amp[j]=+(0.05*lnm()).toFixed(1)}}
const L=$('z-list');
L.addEventListener('click',e=>{const r=e.target.closest('.zm');if(!r||e.target.tagName==='INPUT')return;const j=+r.dataset.j;focusJ(j);include(j);rows();render()});
L.addEventListener('change',e=>{if(e.target.type!=='checkbox')return;const j=+e.target.closest('.zm').dataset.j;if(e.target.checked)include(j);else S.sel=S.sel.filter(x=>x!==j);focusJ(j);rows();render()});
L.addEventListener('input',e=>{if(e.target.type!=='text')return;const j=+e.target.closest('.zm').dataset.j,v=num(e.target.value);if(!isFinite(v))return;S.amp[j]=fromU(j,v);if(v&&!S.sel.includes(j))S.sel.push(j);if(j!==S.f)focusJ(j);if(Math.abs(S.amp[j])>amax||j!==S.f)setAmax();rows(j);render()});
L.addEventListener('focusin',e=>{if(e.target.type==='text'){const j=+e.target.closest('.zm').dataset.j;if(j!==S.f){focusJ(j);render()}}});
L.addEventListener('focusout',e=>{if(e.target.type==='text')rows(+e.target.closest('.zm').dataset.j)});
const norm=s=>s.normalize('NFD').replace(/[̀-ͯ]/g,'').toLowerCase().trim();
$('z-q').addEventListener('input',e=>{const q=norm(e.target.value),s=sel(),mn=q.match(/^n\s*=\s*(\d+)$/),mm=q.match(/^m\s*=\s*(\d+)$/);for(const o of M.slice(1)){let ok=!q;if(!ok){if(/^\d+$/.test(q))ok=String(o.j).startsWith(q);else if(mn)ok=o.n===+mn[1];else if(mm)ok=o.m===+mm[1];else if(q.startsWith('tick')||q.startsWith('sel'))ok=s.has(o.j);else ok=norm(o.name).includes(q)}row(o.j).style.display=ok?'':'none'}});
// controls
$('z-lam').value=S.lam;$('z-unit').value=S.unit;$('z-eps').value=S.eps;$('z-log').checked=S.log;
$('z-lam').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S.lam=v;setAmax();rows();render()}});
$('z-unit').addEventListener('change',e=>{S.unit=e.target.value;rows();render()});
$('z-eps').addEventListener('input',e=>{const v=num(e.target.value);if(v>=0&&v<0.95){S.eps=v;render()}});
$('z-log').addEventListener('change',e=>{S.log=e.target.checked;drawPsf()});
$('z-cog').checked=!!S.cog;$('z-cog').addEventListener('change',e=>{S.cog=e.target.checked;save();drawPsf()});
$('z-cogt').value=S.cogt??1;$('z-cogt').addEventListener('input',e=>{const v=parseFloat(String(e.target.value).replace(',','.'));if(v>=0&&v<100){S.cogt=v;save();drawPsf()}});
$('z-ex').addEventListener('click',()=>{stop();S.sel=[...EX.sel];S.amp={...EX.amp};focusJ(EX.f);rows();render()});
$('z-clr').addEventListener('click',()=>{stop();S.sel=[];rows();render()});
$('z-solo').addEventListener('click',()=>{stop();S.sel=[S.f];if(!S.amp[S.f])S.amp[S.f]=+(0.05*lnm()).toFixed(1);rows();render()});
$('z-sl').addEventListener('input',e=>{const v=num(e.target.value);S.amp[S.f]=fromU(S.f,v);if(!S.sel.includes(S.f))S.sel.push(S.f);rows(S.f);render()});
$('z-Dmm').value=S.Dmm;$('z-Dmm').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S.Dmm=v;drawPsd();save()}});
$('z-lt').value=S.lt;$('z-tf').value=S.tf;$('z-td').value=String(S.td);
$('z-lt').addEventListener('input',e=>{const v=num(e.target.value);if(v>0){S.lt=v;drawInt();save()}});
$('z-tf').addEventListener('input',e=>{S.tf=+e.target.value;drawInt();save()});
$('z-td').addEventListener('change',e=>{S.td=+e.target.value;drawInt();save()});
// FFT 256
const N=256,NP=64,OFF=(N-NP)/2,LG=8,rev=new Uint16Array(N),cs=new Float64Array(N/2),sn=new Float64Array(N/2);
for(let i=0;i<N;i++){let r=0;for(let b=0;b<LG;b++)r|=((i>>b)&1)<<(LG-1-b);rev[i]=r}
for(let i=0;i<N/2;i++){cs[i]=Math.cos(-TAU*i/N);sn[i]=Math.sin(-TAU*i/N)}
const fft1=(re,im,o,st)=>{for(let i=0;i<N;i++){const j=rev[i];if(j>i){const a=o+i*st,b=o+j*st;let t=re[a];re[a]=re[b];re[b]=t;t=im[a];im[a]=im[b];im[b]=t}}
 for(let sz=2;sz<=N;sz<<=1){const h=sz>>1,stp=N/sz;for(let i=0;i<N;i+=sz)for(let k=0;k<h;k++){const a=o+(i+k)*st,b=a+h*st,wr=cs[k*stp],wi=sn[k*stp],xr=re[b]*wr-im[b]*wi,xi=re[b]*wi+im[b]*wr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi}}};
const RE=new Float64Array(N*N),IM=new Float64Array(N*N);
const comp=(res,skip,noTT)=>window.MB&&window.MB.basis!=='zer'?window.MB.W(res):compZ(res,skip,noTT);
const compZ=(res,skip,noTT)=>{const W=new Float64Array(res*res);for(const j of S.sel){if(j===skip||(noTT&&(j===2||j===3)))continue;const a=S.amp[j]||0;if(!a)continue;const z=zg(j,res);for(let i=0;i<W.length;i++)W[i]+=a*z[i]}return W};
let G2,G3,PS,ckey='',CD=null;
function stats(){const R=128,W=comp(R),mk=mask(R);let n=0,s=0,sx=0,sy=0,xx=0,yy=0,lo=Infinity,hi=-Infinity;
 for(let i=0;i<R;i++){const y=1-(2*i+1)/R;for(let k=0;k<R;k++){const q=i*R+k;if(!mk[q])continue;const x=(2*k+1)/R-1,w=W[q];n++;s+=w;lo=Math.min(lo,w);hi=Math.max(hi,w)}}
 const mean=n?s/n:0;let v=0;for(let i=0;i<R;i++){const y=1-(2*i+1)/R;for(let k=0;k<R;k++){const q=i*R+k;if(!mk[q])continue;const x=(2*k+1)/R-1,w=W[q]-mean;v+=w*w;sx+=w*x;sy+=w*y;xx+=x*x;yy+=y*y}}
 const bx=xx?sx/xx:0,by=yy?sy/yy:0;let vt=0;for(let i=0;i<R;i++){const y=1-(2*i+1)/R;for(let k=0;k<R;k++){const q=i*R+k;if(!mk[q])continue;const x=(2*k+1)/R-1,w=W[q]-mean-bx*x-by*y;vt+=w*w}}
 G2={W,mk,mean,rms:n?Math.sqrt(v/n):0,rtt:n?Math.sqrt(vt/n):0,pv:n?hi-lo:0,mx:n?Math.max(hi-mean,mean-lo):0}}
function psf(){const W=comp(NP),mk=mask(NP),k=TAU/lnm();RE.fill(0);IM.fill(0);let np=0;
 for(let i=0;i<NP;i++)for(let c=0;c<NP;c++){const q=i*NP+c;if(!mk[q])continue;np++;const ph=k*W[q],d=(i+OFF)*N+c+OFF;RE[d]=Math.cos(ph);IM[d]=Math.sin(ph)}
 for(let r=OFF;r<OFF+NP;r++)fft1(RE,IM,r*N,1);for(let c=0;c<N;c++)fft1(RE,IM,c,N);
 let mx=0;for(let i=0;i<N*N;i++){const v=RE[i]*RE[i]+IM[i]*IM[i];RE[i]=v;if(v>mx)mx=v}PS={np,S:np?mx/(np*np):0}}
function render(){if(!playing)setAmax();
 stats();psf();polar3();
 drawMap();draw3();drawPsf();drawInt();drawPsd();
 const l=lnm(),mar=Math.exp(-((TAU*G2.rtt/l)**2));
 const kf=[['PV',nmS(G2.pv),`${fv(G2.pv/l)} λ`],['RMS',nmS(G2.rms),`${fv(G2.rms/l)} λ · ${fv(TAU*G2.rms/l)} rad`],['RMS without tip-tilt',nmS(G2.rtt),`${fv(G2.rtt/l)} λ`],['Peak Strehl (PSF)',pc(PS.S),`at λ = ${S.lam} µm`],['Maréchal Strehl',pc(mar),'σ without tip-tilt'],['Modes included',String(S.sel.length),S.sel.length?S.sel.slice().sort((a,b)=>a-b).slice(0,6).map(j=>'Z'+j).join(' ')+(S.sel.length>6?' …':''):'none']];
 $('z-kf').innerHTML=kf.map((x,i)=>`<div class="${i===3?'hot':''}"><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('');
 focusCard();
 $('z-mini').innerHTML=[['Peak Strehl',pc(PS.S),`at λ = ${S.lam} µm`],['RMS',nmS(G2.rms),`PV ${nmS(G2.pv)}`]].map((x,i)=>`<div class="${i===0?'hot':''}"><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('');
 const key=JSON.stringify([S.f,S.lam,S.eps,amax,S.sel.filter(j=>j!==S.f).map(j=>[j,S.amp[j]])]);if(key!==ckey){ckey=key;curve()}drawCurve();
 if(!playing)save()}
function focusCard(){const o=M[S.f],a=S.amp[S.f]||0,l=lnm();
 $('z-ft').textContent=`Z${o.j} · ${o.name}`;if($('z-frm').dataset.j!=String(o.j)){$('z-frm').innerHTML=K(texOf(o,true),false);$('z-frm').dataset.j=o.j}
 $('z-fc').innerHTML=[['n, m',`${o.n}, ${o.m}${o.m?(o.c>0?' (cos)':' (sin)'):''}`],['Normalisation',`√${o.k} = ${o.N.toFixed(4)}`],['PV / RMS, full disc',o.j===1?'—':o.pv.toFixed(4)],['Coefficient',`${fv(a)} nm RMS · ${fv(a*o.pv)} nm PV`],['Phase',`${fv(a*TAU/l)} rad RMS · ${fv(a/l)} λ RMS`],['Surface in reflection',`${fv(a/2)} nm RMS · ${fv(a*o.pv/2)} nm PV`],['Included in the sum',S.sel.includes(o.j)?'yes':'no']].map(r=>`<tr><td>${r[0]}</td><td class="r num" style="white-space:normal">${r[1]}</td></tr>`).join('');
 const sl=$('z-sl'),A=toU(S.f,amax)||1;sl.min=-A;sl.max=A;sl.step=A/500;if(document.activeElement!==sl)sl.value=toU(S.f,a);
 $('z-sll').textContent=`Amplitude of Z${o.j} (${UL[S.unit]}) · ${o.j===1?'±λ/4':o.j<=3?'±2λ: image shift ±8 λ/D':'range down to Strehl 1 %'}`;$('z-cm').textContent=`Z${o.j} · ${o.name}`;$('z-slv').textContent=`${fv(toU(S.f,a))} ${UL[S.unit]}`}
function curve(){const j=S.f,R=NP,mk=mask(R),B=comp(R,j,true),Z=zg(j,R),k=TAU/lnm(),tt=j===2||j===3,idx=[];for(let i=0;i<mk.length;i++)if(mk[i])idx.push(i);
 const pts=[],mar=[],K=61;for(let s=0;s<K;s++){const a=-amax+2*amax*s/(K-1);let cr=0,ci=0,sm=0,sq=0;for(const i of idx){const w=B[i]+(tt?0:a*Z[i]),ph=k*w;cr+=Math.cos(ph);ci+=Math.sin(ph);sm+=w;sq+=w*w}
  const n=idx.length||1,me=sm/n;pts.push([a,(cr*cr+ci*ci)/(n*n)]);mar.push([a,Math.exp(-(k*k)*Math.max(0,sq/n-me*me))])}CD={pts,mar}}
function drawCurve(){const s=$('z-cur'),W=s.clientWidth,H=s.clientHeight;if(!W||!CD)return;const m={l:50,r:14,t:12,b:34},X=a=>m.l+(a+amax)/(2*amax)*(W-m.l-m.r),Y=v=>m.t+(1-v)*(H-m.t-m.b);
 let h='';for(const t of[0,0.25,0.5,0.75,1])h+=`<line x1="${m.l}" x2="${W-m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(t)+4}" text-anchor="end">${t*100} %</text>`;
 for(const f of[-1,-0.5,0,0.5,1]){const a=f*amax;h+=`<text x="${X(a)}" y="${H-m.b+18}" text-anchor="${f===-1?'start':f===1?'end':'middle'}">${fv(toU(S.f,a))}</text>`}
 h+=`<line x1="${X(0)}" x2="${X(0)}" y1="${m.t}" y2="${H-m.b}" stroke="var(--line)"/><text x="${W-m.r}" y="${H-4}" text-anchor="end">${UL[S.unit]}</text>`;
 const pd=P=>P.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(1)+','+Y(p[1]).toFixed(1)).join('');
 h+=`<path d="${pd(CD.mar)}" fill="none" stroke="var(--ink)" stroke-width="1.6" stroke-dasharray="6 4"/><path d="${pd(CD.pts)}" fill="none" stroke="var(--blue)" stroke-width="2.4"/>`;
 const a=Math.max(-amax,Math.min(amax,S.amp[S.f]||0));h+=`<circle cx="${X(a)}" cy="${Y(PS.S)}" r="6" fill="var(--acc)"/>`;s.innerHTML=h}
function drawMap(){const c=$('z-map');if(!c.clientWidth||!G2)return;const{w,h}=fit(c),x=c.getContext('2d'),R=128,o=document.createElement('canvas');o.width=o.height=R;const ox=o.getContext('2d'),img=ox.createImageData(R,R),mx=G2.mx||1;
 for(let q=0;q<R*R;q++){if(!G2.mk[q])continue;const v=div((G2.W[q]-G2.mean)/mx);img.data[4*q]=v[0];img.data[4*q+1]=v[1];img.data[4*q+2]=v[2];img.data[4*q+3]=255}
 ox.putImageData(img,0,0);const sz=Math.min(w,h);x.imageSmoothingEnabled=true;x.drawImage(o,(w-sz)/2,(h-sz)/2,sz,sz);
 x.strokeStyle=`rgb(${col.line})`;x.lineWidth=1.5;x.beginPath();x.arc(w/2,h/2,sz/2-1,0,7);x.stroke();
 $('z-cb').style.background='linear-gradient(90deg,#000004,#1f0c48,#550f6d,#88226a,#ba3655,#e35933,#f98c0a,#f9c932,#fcffa4)';
 $('z-cbl').innerHTML=`<span>−${nmS(G2.mx)}</span><span>+${nmS(G2.mx)}</span>`}
let yaw=-0.6,tilt=0.95;const NR=34,NT=120;
const PZ={},zp=j=>{const key=j+'_'+S.eps;if(PZ[key])return PZ[key];const o=M[j],a=new Float64Array(NR*NT);for(let i=0;i<NR;i++){const r=S.eps+(1-S.eps)*i/(NR-1);for(let t=0;t<NT;t++){const th=TAU*t/NT;a[i*NT+t]=val(o,r*Math.cos(th),r*Math.sin(th))}}return PZ[key]=a};
function polar3(){const W=new Float64Array(NR*NT);if(window.MB&&window.MB.basis!=='zer'){const R=128,G=window.MB.W(R),at=(a,b)=>G[Math.max(0,Math.min(R-1,b))*R+Math.max(0,Math.min(R-1,a))];for(let i=0;i<NR;i++){const r=S.eps+(1-S.eps)*i/(NR-1);for(let t=0;t<NT;t++){const th=TAU*t/NT,fx=(r*Math.cos(th)*0.999+1)/2*R-0.5,fy=(1-r*Math.sin(th)*0.999)/2*R-0.5,i0=Math.floor(fx),j0=Math.floor(fy),u=fx-i0,v=fy-j0;W[i*NT+t]=(at(i0,j0)*(1-u)+at(i0+1,j0)*u)*(1-v)+(at(i0,j0+1)*(1-u)+at(i0+1,j0+1)*u)*v}}}else for(const j of S.sel){const a=S.amp[j]||0;if(!a)continue;const z=zp(j);for(let i=0;i<W.length;i++)W[i]+=a*z[i]}
 let me=0,ws=0;for(let i=0;i<NR;i++){const r=S.eps+(1-S.eps)*i/(NR-1),wt=Math.max(r,1e-3);for(let t=0;t<NT;t++){me+=W[i*NT+t]*wt;ws+=wt}}me/=ws;let mx=0;for(const v of W)mx=Math.max(mx,Math.abs(v-me));G3={W,mean:me,mx}}
function draw3(){const c=$('z-3d');if(!c.clientWidth||!G3)return;const{w,h}=fit(c),x=c.getContext('2d');x.clearRect(0,0,w,h);
 const{W,mean}=G3,mx=G3.mx||1,cy=Math.cos(yaw),sy=Math.sin(yaw),ct=Math.cos(tilt),st=Math.sin(tilt),sc=Math.min(w,h)*0.47,X0=w/2,Y0=h/2,hz=0.4;
 const V=new Float64Array(NR*NT*3);for(let i=0;i<NR;i++){const r=S.eps+(1-S.eps)*i/(NR-1);for(let t=0;t<NT;t++){const q=i*NT+t,th=TAU*t/NT,X=r*Math.cos(th),Y=r*Math.sin(th),Z=(W[q]-mean)/mx*hz,x1=X*cy-Y*sy,y1=X*sy+Y*cy;V[3*q]=x1;V[3*q+1]=y1*ct+Z*st;V[3*q+2]=-y1*st+Z*ct}}
 const Q=[];for(let i=0;i<NR-1;i++)for(let t=0;t<NT;t++){const a=i*NT+t,b=i*NT+(t+1)%NT,d=a+NT,e=b+NT;Q.push([a,b,e,d,(V[3*a+2]+V[3*b+2]+V[3*d+2]+V[3*e+2])/4])}
 Q.sort((p,q)=>p[4]-q[4]);const Lx=-0.35,Ly=0.55,Lz=0.76;
 for(const[a,b,e,d]of Q){const ux=V[3*e]-V[3*a],uy=V[3*e+1]-V[3*a+1],uz=V[3*e+2]-V[3*a+2],vx=V[3*d]-V[3*b],vy=V[3*d+1]-V[3*b+1],vz=V[3*d+2]-V[3*b+2];let nx=uy*vz-uz*vy,ny=uz*vx-ux*vz,nz=ux*vy-uy*vx;const nl=Math.hypot(nx,ny,nz)||1;if(nz<0){nx=-nx;ny=-ny;nz=-nz}
  const sh=0.6+0.4*Math.max(0,(nx*Lx+ny*Ly+nz*Lz)/nl),f=((W[a]+W[b]+W[d]+W[e])/4-mean)/mx,cl=div(f,sh),fs=`rgb(${cl[0]|0},${cl[1]|0},${cl[2]|0})`;
  x.fillStyle=fs;x.strokeStyle=fs;x.lineWidth=0.8;x.beginPath();for(const p of[a,b,e,d])x.lineTo(X0+V[3*p]*sc,Y0-V[3*p+1]*sc);x.closePath();x.fill();x.stroke()}}
function drawPsf(){const c=$('z-psf');if(!c.clientWidth||!PS)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),CR=96,o=document.createElement('canvas');o.width=o.height=CR;const ox=o.getContext('2d'),img=ox.createImageData(CR,CR),n2=PS.np*PS.np||1;
 for(let v=0;v<CR;v++)for(let u=0;u<CR;u++){const kx=(u-CR/2+N)%N,ky=(v-CR/2+N)%N,I=RE[ky*N+kx]/n2,t=S.log?(Math.log10(Math.max(I,1e-6))+4)/4:I,cl=hot(t),q=4*(v*CR+u);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2];img.data[q+3]=255}
 ox.putImageData(img,0,0);const sz=Math.min(w,h);x.imageSmoothingEnabled=true;x.drawImage(o,(w-sz)/2,(h-sz)/2,sz,sz);
 {const at=(a,b)=>RE[((b%N)+N)%N*N+((a%N)+N)%N]/n2,smp=(u,v)=>{const fx=u*4,fy=-v*4,i0=Math.floor(fx),j0=Math.floor(fy),a=fx-i0,b=fy-j0;return(at(i0,j0)*(1-a)+at(i0+1,j0)*a)*(1-b)+(at(i0,j0+1)*(1-a)+at(i0+1,j0+1)*a)*b};
  let pk=-1,pu=0,pv=0;for(let v=-CR/2;v<CR/2;v++)for(let u=-CR/2;u<CR/2;u++){const t=at(u,v);if(t>pk){pk=t;pu=u/4;pv=-v/4}}
  PSFX.draw(c,{f:smp,half:CR/8,unit:'λ/D',through:'through the peak',log:S.log,dec:4,cx:pu,cy:pv,rect:[(w-sz)/2,(h-sz)/2,sz,sz],dpr,ctx:x,note:'1 = unaberrated peak'})}
 x.fillStyle='#fff';x.font=`${13*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`S = ${pc(PS.S)}`,(w-sz)/2+10*dpr,(h-sz)/2+22*dpr);
 const cap=$('z-psfc'),base='Field ±12 λ/D, sampled at λ/4D, normalised to the unaberrated peak.';
 if(!S.cog){cap.textContent=base;return}
 let st=0,sx=0,sy=0,pk=-1,px=0,py=0;for(let ky=0;ky<N;ky++){const yy=ky<N/2?ky:ky-N;for(let kx=0;kx<N;kx++){const v=RE[ky*N+kx],xx=kx<N/2?kx:kx-N;if(v>pk){pk=v;px=xx;py=yy}}}const thr=Math.max(0,+(S.cogt??1))/100*pk;let nin=0;
 for(let ky=0;ky<N;ky++){const yy=ky<N/2?ky:ky-N;for(let kx=0;kx<N;kx++){const v=RE[ky*N+kx];if(v<thr)continue;const xx=kx<N/2?kx:kx-N;st+=v;sx+=v*xx;sy+=v*yy;nin++}}
 const cx=sx/st/4,cy=sy/st/4,pxd=px/4,pyd=py/4,sc=sz/(CR/4),X0=(w-sz)/2+sz/2,Y0=(h-sz)/2+sz/2,P2=(a,b)=>[X0+a*sc,Y0+b*sc];
 x.lineWidth=1.2*dpr;x.strokeStyle='rgba(255,255,255,.45)';x.setLineDash([4*dpr,4*dpr]);x.beginPath();x.moveTo(X0-sz/2,Y0);x.lineTo(X0+sz/2,Y0);x.moveTo(X0,Y0-sz/2);x.lineTo(X0,Y0+sz/2);x.stroke();x.setLineDash([]);
 const[gx,gy]=P2(cx,cy),r=9*dpr;x.strokeStyle='#7fe0ff';x.lineWidth=2*dpr;x.beginPath();x.arc(gx,gy,r,0,7);x.moveTo(gx-1.8*r,gy);x.lineTo(gx+1.8*r,gy);x.moveTo(gx,gy-1.8*r);x.lineTo(gx,gy+1.8*r);x.stroke();
 const[qx,qy]=P2(pxd,pyd);x.strokeStyle='#ffd21f';x.beginPath();x.rect(qx-5*dpr,qy-5*dpr,10*dpr,10*dpr);x.stroke();
 x.fillStyle='#7fe0ff';x.fillText(`COG (${cx.toFixed(2)}, ${(-cy).toFixed(2)}) λ/D`,(w-sz)/2+10*dpr,(h+sz)/2-30*dpr);x.fillStyle='#ffd21f';x.fillText(`peak (${pxd.toFixed(2)}, ${(-pyd).toFixed(2)}) λ/D`,(w-sz)/2+10*dpr,(h+sz)/2-12*dpr);
 cap.textContent=`${base} COG over the ${nin} samples above ${+(S.cogt??1)} % of the peak. Cyan cross: centre of gravity, ${Math.hypot(cx,cy).toFixed(3)} λ/D from the axis (set by the mean wavefront slope, i.e. G-tilt). Yellow square: brightest sample. x right, y up.`}
const M_=M;const N2=256,R2E=new Float32Array(N2*N2),I2E=new Float32Array(N2*N2);
function drawPsd(){const s=$('z-psd');if(!s.clientWidth||!G2)return;const N=128,M=N2,o=(M-N)/2,{W,mk,mean}=G2;R2E.fill(0);I2E.fill(0);let np=0;
 for(let j=0;j<N;j++)for(let i=0;i<N;i++){const q=j*N+i;if(!mk[q])continue;np++;R2E[(j+o)*M+i+o]=W[q]-mean}
 const f=fft1;for(let r=o;r<o+N;r++)f(R2E,I2E,r*M,1);for(let c=0;c<M;c++)f(R2E,I2E,c,M);
 const df=N/M,nb=M/2,sum=new Float64Array(nb+1),cnt=new Float64Array(nb+1);
 for(let l=0;l<M;l++){const ky=l<=M/2?l:l-M;for(let k=0;k<M;k++){const kx=k<=M/2?k:k-M,b=Math.round(Math.hypot(kx,ky));if(b>nb)continue;sum[b]+=(R2E[l*M+k]**2+I2E[l*M+k]**2)/(Math.max(1,np)*M*M*df*df);cnt[b]++}}
 const Dmm=S.Dmm>0?S.Dmm:100,pts=[];let v2=0;for(let b=1;b<=nb;b++){const P=cnt[b]?sum[b]/cnt[b]:0,fa=b*df;v2+=P*2*Math.PI*fa*df;if(P>0)pts.push([fa/Dmm,P*Dmm*Dmm])}
 const W0=s.clientWidth,H0=s.clientHeight,m={l:62,r:14,t:14,b:38};if(!pts.length){s.innerHTML='';$('z-psdc').textContent='No aberration selected.';return}
 const xs=pts.map(p=>p[0]),ys=pts.map(p=>p[1]),x0=Math.log10(Math.min(...xs)),x1=Math.log10(Math.max(...xs)),ymx=Math.log10(Math.max(...ys)),y0=Math.max(ymx-10,Math.log10(Math.min(...ys))),y1=Math.ceil(ymx);
 const X=v=>m.l+(Math.log10(v)-x0)/((x1-x0)||1)*(W0-m.l-m.r),Y=v=>m.t+(1-(Math.log10(Math.max(v,10**y0))-y0)/((y1-y0)||1))*(H0-m.t-m.b);
 let h='';for(let e=Math.ceil(y0);e<=y1;e+=Math.max(1,Math.ceil((y1-y0)/6)))h+=`<line x1="${m.l}" x2="${W0-m.r}" y1="${Y(10**e)}" y2="${Y(10**e)}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${m.l-6}" y="${Y(10**e)+4}" text-anchor="end">1e${e}</text>`;
 for(let e=Math.floor(x0);e<=Math.ceil(x1);e++)for(const mlt of[1,2,5]){const v=mlt*10**e;if(Math.log10(v)<x0-1e-9||Math.log10(v)>x1+1e-9)continue;h+=`<line x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H0-m.b}" stroke="var(--line)" stroke-dasharray="2 4"/><text x="${X(v)}" y="${H0-m.b+18}" text-anchor="middle">${+v.toPrecision(2)}</text>`}
 h+=`<line x1="${m.l}" x2="${W0-m.r}" y1="${H0-m.b}" y2="${H0-m.b}" stroke="var(--ink)"/><text x="${W0-m.r}" y="${H0-4}" text-anchor="end">f (cycles/mm)</text><text x="${m.l}" y="${m.t-2}" text-anchor="start">nm²·mm²</text>`;
 h+=`<path d="${pts.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(1)+','+Y(p[1]).toFixed(1)).join('')}" fill="none" stroke="var(--acc)" stroke-width="2.2"/>`;
 const sel=S.sel.filter(j=>S.amp[j]&&j>1);for(const j of sel){const fa=Math.max(1,M_[j].n)/2/Dmm;if(Math.log10(fa)<x0||Math.log10(fa)>x1)continue;h+=`<line x1="${X(fa)}" x2="${X(fa)}" y1="${m.t}" y2="${H0-m.b}" stroke="var(--blue)" stroke-width="1" stroke-dasharray="3 3"/><text class="lb" x="${X(fa)+4}" y="${m.t+14}">Z${j}</text>`}
 s.innerHTML=h;$('z-psdc').textContent=`D = ${Dmm} mm: ${fv(df/Dmm)} to ${fv(nb*df/Dmm)} cycles/mm (${fv(df)} to ${nb*df} cycles per aperture). ∫ 2πf·PSD df gives σ = ${fv(Math.sqrt(v2))} nm, against RMS ${fv(G2.rms)} nm on the grid. Dashed lines: n/2 cycles per aperture for each selected mode.`}
function drawInt(){const c=$('z-int');if(!c.clientWidth)return;const{w,h,dpr}=fit(c),x=c.getContext('2d'),lt=(S.lt>0?S.lt:0.6328)*1000,al=S.td*Math.PI/180,ca=Math.cos(al),sa=Math.sin(al);
 // first pass at 128 to estimate the fringe count, then pick the grid
 const sz0=Math.min(w,h);let R=256;{const r0=128,W0=comp(r0),m0=mask(r0);let fm=0;for(let i=0;i<r0;i++){const y=1-(2*i+1)/r0;for(let k=0;k+1<r0;k++){const q=i*r0+k;if(!m0[q]||!m0[q+1])continue;const xx=(2*k+1)/r0-1,t=2/r0*S.tf/2*TAU;const gx=TAU*(W0[q+1]-W0[q])/lt+TAU*S.tf*ca/r0,gy=i+1<r0&&m0[q+r0]?TAU*(W0[q+r0]-W0[q])/lt-TAU*S.tf*sa/r0:0;fm=Math.max(fm,Math.hypot(gx,gy)/TAU)}}
  R=Math.round(Math.min(Math.max(256,sz0),800,Math.max(256,128*fm/0.3)))}
 const W=comp(R),mk=mask(R);let s=0,n=0,lo=Infinity,hi=-Infinity;for(let q=0;q<R*R;q++)if(mk[q]){s+=W[q];n++;lo=Math.min(lo,W[q]);hi=Math.max(hi,W[q])}const me=n?s/n:0;
 const PH=new Float32Array(R*R);for(let i=0;i<R;i++){const y=1-(2*i+1)/R;for(let k=0;k<R;k++){const q=i*R+k;if(!mk[q])continue;const xx=(2*k+1)/R-1;PH[q]=TAU*(W[q]-me)/lt+TAU*S.tf*(xx*ca+y*sa+1)/2}}
 // local fringe frequency (fringes per pixel); fringes above ~0.5 per pixel would alias, so their contrast is faded to grey (what a detector would record)
 const o=document.createElement('canvas');o.width=o.height=R;const ox=o.getContext('2d'),img=ox.createImageData(R,R);let nb=0;
 for(let i=0;i<R;i++)for(let k=0;k<R;k++){const q=i*R+k,p=4*q;if(!mk[q]){img.data[p+3]=0;continue}
  const gx=k+1<R&&mk[q+1]?PH[q+1]-PH[q]:k>0&&mk[q-1]?PH[q]-PH[q-1]:0,gy=i+1<R&&mk[q+R]?PH[q+R]-PH[q]:i>0&&mk[q-R]?PH[q]-PH[q-R]:0,f=Math.hypot(gx,gy)/TAU,g=Math.max(0,Math.min(1,(0.45-f)/0.2));if(f>0.45)nb++;
  const v=Math.round(255*0.5*(1+g*Math.cos(PH[q])));img.data[p]=v;img.data[p+1]=v;img.data[p+2]=v;img.data[p+3]=255}
 ox.putImageData(img,0,0);x.clearRect(0,0,w,h);const sz=Math.min(w,h);x.imageSmoothingEnabled=true;x.drawImage(o,(w-sz)/2,(h-sz)/2,sz,sz);
 const pvw=n?(hi-lo)/lt:0,dens=pvw+S.tf,fb=n?nb/n:0;$('z-tfv').textContent=`${S.tf}`;
 // screen resolution check: the drawn image has sz device pixels across
 const scr=R>sz?sz/R:1,warn=fb>0.02;
 if(warn){const t=fb>0.002?`⚠ ${(100*fb).toFixed(fb<0.1?1:0)} % of the pupil: fringes too dense, shown grey`:'⚠ fringes close to the screen resolution';x.font=`${12*dpr}px ${getComputedStyle(document.body).fontFamily}`;const tw=x.measureText(t).width;x.fillStyle='rgba(0,0,0,.72)';x.fillRect((w-sz)/2+6*dpr,(h-sz)/2+6*dpr,tw+12*dpr,20*dpr);x.fillStyle='#ffb347';x.fillText(t,(w-sz)/2+12*dpr,(h-sz)/2+20*dpr)}
 $('z-intc').textContent=`PV = ${fv(pvw)} waves at ${fv(lt)} nm, so about ${fv(pvw)} fringes before tilt. One fringe = ${fv(lt)} nm of wavefront = ${fv(lt/2)} nm of surface in reflection. Computed on ${R} × ${R} pixels.${fb>0.02?` Where the local fringe spacing falls below about 2 pixels the pattern would alias (false moiré fringes), so those zones fade to grey, as on a real detector. Lower the amplitude or the tilt fringes, or use a longer test wavelength, to resolve them.`:''}`}
// 3D drag
const c3=$('z-3d');let drag=null;
c3.addEventListener('pointerdown',e=>{drag=[e.clientX,e.clientY,yaw,tilt];c3.setPointerCapture(e.pointerId);c3.style.cursor='grabbing'});
c3.addEventListener('pointermove',e=>{if(!drag)return;yaw=drag[2]+(e.clientX-drag[0])*0.01;tilt=Math.max(0,Math.min(1.5,drag[3]+(e.clientY-drag[1])*0.008));draw3()});
const up=()=>{drag=null;c3.style.cursor='grab'};c3.addEventListener('pointerup',up);c3.addEventListener('pointercancel',up);
// animation
let playing=0,t0=0;const stop=()=>{if(playing)cancelAnimationFrame(playing);playing=0;$('z-play').textContent='Animate from 0 to max'};
function step(t){if(!t0)t0=t;const u=Math.min(1,(t-t0)/3500);S.amp[S.f]=amax*u;rows(S.f);render();if(u<1)playing=requestAnimationFrame(step);else{stop();save()}}
$('z-play').addEventListener('click',()=>{if(playing){stop();save();return}if(!S.sel.includes(S.f))S.sel.push(S.f);rows();t0=0;$('z-play').textContent='Stop';playing=requestAnimationFrame(step)});
// boot
colors();setAmax();rows();render();
const ro=new ResizeObserver(()=>{drawMap();draw3();drawPsf();drawInt();drawPsd();drawCurve()});for(const id of['z-map','z-3d','z-psf','z-int','z-psd','z-cur'])ro.observe($(id));
const mo=new MutationObserver(()=>{colors();drawMap();draw3()});mo.observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
matchMedia('(prefers-color-scheme: dark)').addEventListener('change',()=>{colors();drawMap();draw3()});
window.ZX={render:()=>render(),comp:res=>comp(res),compZ:res=>compZ(res),zg:(j,res)=>zg(j,res),lam:()=>lnm(),nmodes:()=>Object.keys(M).length};
}
