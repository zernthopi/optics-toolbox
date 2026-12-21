{
const GLASS={
 s3001:{name:'Suprasil 3001',c:[0.473115591,0.631038719,0.906404498,0.012995717,0.0041280922,98.7685322],r:[0.2,3.5]},
 bk7:{name:'N-BK7',c:[1.03961212,0.231792344,1.01046945,0.00600069867,0.0200179144,103.560653],r:[0.3,2.5]},
 sio2:{name:'Fused silica',c:[0.6961663,0.4079426,0.8974794,0.0684043**2,0.1162414**2,9.896161**2],r:[0.21,3.7]},
 caf2:{name:'CaF₂',c:[0.5675888,0.4710914,3.8484723,0.050263605**2,0.1003909**2,34.649040**2],r:[0.23,9.7]},
 sf11:{name:'N-SF11',c:[1.73759695,0.313747346,1.89878101,0.013188707,0.0623068142,155.23629],r:[0.37,2.5]}
};
const nGlass=(g,l)=>{const c=GLASS[g].c,l2=l*l;return Math.sqrt(1+c[0]*l2/(l2-c[3])+c[1]*l2/(l2-c[4])+c[2]*l2/(l2-c[5]))};
const NZ=37;
const noll=j=>{const n=Math.floor((-1+Math.sqrt(8*j-7))/2),p=j-n*(n+1)/2;const m=n%2===0?2*Math.floor(p/2):2*Math.floor((p-1)/2)+1;return{n,m,c:m===0?0:(j%2===0?1:-1)}};
const fact=k=>{let r=1;for(let i=2;i<=k;i++)r*=i;return r};
const zern=(j,r,ph)=>{const{n,m,c}=noll(j);let R=0;for(let s=0;s<=(n-m)/2;s++)R+=(s%2?-1:1)*fact(n-s)/(fact(s)*fact((n+m)/2-s)*fact((n-m)/2-s))*r**(n-2*s);return m===0?Math.sqrt(n+1)*R:Math.sqrt(2*(n+1))*R*(c>0?Math.cos(m*ph):Math.sin(m*ph))};
const solve=(M,b)=>{const k=b.length,A=M.map((r,i)=>[...r,b[i]]);for(let c=0;c<k;c++){let p=c;for(let r=c+1;r<k;r++)if(Math.abs(A[r][c])>Math.abs(A[p][c]))p=r;[A[c],A[p]]=[A[p],A[c]];for(let r=0;r<k;r++)if(r!==c){const f=A[r][c]/A[c][c];for(let q=c;q<=k;q++)A[r][q]-=f*A[c][q]}}return A.map((r,i)=>r[k]/r[i])};
const gram=B=>B.map(a=>B.map(b=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s}));
const proj=(B,v)=>B.map(a=>{let s=0;for(let i=0;i<v.length;i++)s+=a[i]*v[i];return s});
const grid=G=>{const X=[],Y=[];for(let i=0;i<G;i++)for(let k=0;k<G;k++){const x=(2*i+1)/G-1,y=(2*k+1)/G-1;if(x*x+y*y<=1){X.push(x);Y.push(y)}}return[Float64Array.from(X),Float64Array.from(Y)]};
const [PX,PY]=grid(60),NP=PX.length,ONE=new Float64Array(NP).fill(1);
const ZM=[];for(let j=1;j<=NZ;j++){const a=new Float64Array(NP);for(let i=0;i<NP;i++)a[i]=zern(j,Math.hypot(PX[i],PY[i]),Math.atan2(PY[i],PX[i]));ZM.push(a)}
const ZG=gram(ZM);
const [SX,SY]=grid(30);
// W(k) for the plate: optical path of the plane-wave component minus that of the air slab it replaces
function plateW(t,n,sT,cT,kx,ky,kz){const c=ky*sT+kz*cT;return t*(Math.sqrt(n*n-1+c*c)-c)}
function compute(p){
 const{t,n,th,N,lam}=p,NA=1/(2*N),r=th*Math.PI/180,sT=Math.sin(r),cT=Math.cos(r);
 const W0=plateW(t,n,sT,cT,0,0,1);
 const W=new Float64Array(NP),U=new Float64Array(NP);
 for(let i=0;i<NP;i++){const kx=NA*PX[i],ky=NA*PY[i],kz=Math.sqrt(1-kx*kx-ky*ky);U[i]=(1-kz)/(NA*NA/2);W[i]=plateW(t,n,sT,cT,kx,ky,kz)-W0}
 const B4=[ONE,PX,PY,U],a=solve(gram(B4),proj(B4,W));
 const R=new Float64Array(NP);let s2=0;for(let i=0;i<NP;i++){R[i]=W[i]-a[0]-a[1]*PX[i]-a[2]*PY[i]-a[3]*U[i];s2+=R[i]*R[i]}
 const rms=Math.sqrt(s2/NP);
 const B3=[ONE,PX,PY],b=solve(gram(B3),proj(B3,W));let s3=0;for(let i=0;i<NP;i++){const e=W[i]-b[0]-b[1]*PX[i]-b[2]*PY[i];s3+=e*e}
 const rmsNoFoc=Math.sqrt(s3/NP);
 const z=solve(ZG,proj(ZM,R));
 const dz=2*a[3]/(NA*NA),dx=-a[0+1]/NA,dy=-a[2]/NA;
 // exact ray trace for the spot diagram
 const m=[0,sT,cT],A=[],Bv=[];
 for(let i=0;i<SX.length;i++){const k=[NA*SX[i],NA*SY[i],0];k[2]=Math.sqrt(1-k[0]*k[0]-k[1]*k[1]);const c=k[1]*sT+k[2]*cT,cp=Math.sqrt(1-(1-c*c)/(n*n));
  const kp=[0,1,2].map(q=>(k[q]-c*m[q])/n+cp*m[q]),d=[0,1,2].map(q=>t*(kp[q]/cp-k[q]/c));
  A.push([d[0]-d[2]*k[0]/k[2],d[1]-d[2]*k[1]/k[2]]);Bv.push([k[0]/k[2],k[1]/k[2]])}
 const mean=(L,q)=>L.reduce((s,v)=>s+v[q],0)/L.length,Am=[mean(A,0),mean(A,1)],Bm=[mean(Bv,0),mean(Bv,1)];
 let num=0,den=0;for(let i=0;i<A.length;i++)for(const q of[0,1]){num+=(A[i][q]-Am[q])*(Bv[i][q]-Bm[q]);den+=(Bv[i][q]-Bm[q])**2}
 const zf=-num/den,cx=Am[0]+zf*Bm[0],cy=Am[1]+zf*Bm[1];
 const spot=A.map((v,i)=>[v[0]+zf*Bv[i][0]-cx,v[1]+zf*Bv[i][1]-cy]);
 const spotRms=Math.sqrt(spot.reduce((s,v)=>s+v[0]*v[0]+v[1]*v[1],0)/spot.length);
 // third-order Seidel (u = NA, ubar = theta)
 const K=t*(n*n-1)/n**3,u=NA,ub=r,W040=K*u**4/8,W131=K*u**3*ub/2,W222=K*u*u*ub*ub/2;
 const Dchief=t*sT*(1-cT/Math.sqrt(n*n-sT*sT));
 return{NA,W0,a,rms,rmsNoFoc,z,dz,dx,dy,zf,spot,spotRms,cy,W040,W131,W222,Dchief,
  seid:{sph:W040/(6*Math.sqrt(5)),coma:W131/(6*Math.sqrt(2)),ast:W222/(2*Math.sqrt(6))}};
}


const INF=[[0,[0,0,4]],[0.13,[31,12,72]],[0.25,[85,15,109]],[0.38,[136,34,106]],[0.5,[186,54,85]],[0.63,[227,89,51]],[0.75,[249,140,10]],[0.88,[249,201,50]],[1,[252,255,164]]];
const inf=t=>{t=Math.max(0,Math.min(1,t));for(let i=1;i<INF.length;i++)if(t<=INF[i][0]){const[a,ca]=INF[i-1],[b,cb]=INF[i],u=(t-a)/(b-a);return ca.map((v,k)=>v+(cb[k]-v)*u)}return INF[8][1]};
const pc=v=>{const p=100*v;return p>=99.95?'100 %':p>=10?p.toFixed(1)+' %':p>=0.1?p.toFixed(2)+' %':p>0?'< 0.1 %':'0 %'};
const $=id=>document.getElementById(id);
const DEF={t:10,mat:'s3001',n:1.4504,th:15,fn:17.75,lam:1,l1:0.9,l2:1.1,d:100,exag:true,log:false};
const PRE=[
 ['Suprasil 3001 plate 10 mm, 15°, F/17.75',{t:10,mat:'s3001',th:15,fn:17.75,lam:1,l1:0.9,l2:1.1,d:100}],
 ['ELT silica window 80 mm, F/17.75',{t:80,mat:'sio2',th:0,fn:17.75,lam:1.65,l1:1.45,l2:1.85,d:300}],
 ['45° dichroic, F/17.75',{t:10,mat:'sio2',th:45,fn:17.75,lam:1,l1:0.8,l2:1.2,d:150}],
 ['CaF₂ cryostat window, F/4',{t:8,mat:'caf2',th:3,fn:4,lam:2.2,l1:1.95,l2:2.45,d:40}],
 ['Fast beam N-SF11, F/2',{t:20,mat:'sf11',th:15,fn:2,lam:0.633,l1:0.55,l2:0.75,d:60}]
];
let S={...DEF};
try{const s=JSON.parse(localStorage.getItem('plateAb2')||'null');if(s)S={...DEF,...s}}catch(e){}
const save=()=>{try{localStorage.setItem('plateAb2',JSON.stringify(S))}catch(e){}};
const pairs=[['t','tR','tN'],['n','nR','nN'],['th','thR','thN'],['fn','fnR','fnN'],['lam','lamR','lamN'],['d','dR','dN']];
$('presets').innerHTML=PRE.map((p,i)=>`<button type="button" data-p="${i}">${p[0]}</button>`).join('');
$('presets').addEventListener('click',e=>{const b=e.target.closest('button');if(!b)return;S={...S,...PRE[+b.dataset.p][1]};sync();update()});
const nOf=()=>S.mat==='man'?S.n:nGlass(S.mat,S.lam);
function sync(){if(S.mat!=='man')S.n=+nOf().toFixed(5);for(const[k,r,nb]of pairs){$(r).value=S[k];$(nb).value=S[k]}$('mat').value=S.mat;$('l1').value=S.l1;$('l2').value=S.l2;$('exag').checked=S.exag}
for(const[k,r,nb]of pairs){for(const id of[r,nb])$(id).addEventListener('input',e=>{const v=parseFloat(e.target.value);if(!isFinite(v))return;S[k]=v;if(k==='n')S.mat='man';$(id===r?nb:r).value=v;if(k==='lam'&&S.mat!=='man'){S.n=+nOf().toFixed(5);$('nR').value=S.n;$('nN').value=S.n}$('mat').value=S.mat;update()})}
$('mat').addEventListener('change',e=>{S.mat=e.target.value;sync();update()});
for(const id of['l1','l2'])$(id).addEventListener('input',e=>{const v=parseFloat(e.target.value);if(isFinite(v)&&v>0){S[id]=v;update()}});
$('exag').addEventListener('change',e=>{S.exag=e.target.checked;update()});
{const zc=$('zb').closest('.card'),zr=new ResizeObserver(()=>requestAnimationFrame(zFit));for(const c of zc.parentElement.children)if(c!==zc)for(const e of c.children)zr.observe(e)}
$('plog').checked=!!S.log;$('plog').addEventListener('change',e=>{S.log=e.target.checked;save();drawPsfP()});
$('reset').addEventListener('click',()=>{S={...DEF};sync();update()});
$('ctl').addEventListener('submit',e=>e.preventDefault());

const f3=v=>{const a=Math.abs(v);return a===0?'0':a>=100?v.toFixed(0):a>=10?v.toFixed(1):a>=1?v.toFixed(2):a>=0.01?v.toFixed(3):v.toPrecision(2)};
const nmS=mm=>{const v=mm*1e6;return Math.abs(v)>=1e4?f3(v/1000)+' µm':f3(v)+' nm'};
const ZN=j=>{if(j<=NAMES.length)return NAMES[j-1];const{n,m}=noll(j),base=m===0?4:m===1?3:m,k=(n-base)/2+1,ord=k<=4?['','2nd ','3rd ','4th '][k-1]:k+'th ',fam=['spherical','coma','astig.','trefoil',k>1?'quadraf.':'quadrafoil','pentafoil','hexafoil','heptafoil','octafoil'][m],ev=j%2===0,sf=m===0?'':(m===2||m===4)?(ev?' 0°':' 45°'):(ev?' X':' Y'),s=ord+fam+sf;return s[0].toUpperCase()+s.slice(1)};
function zFit(){const sc=$('zsc');if(!sc)return;const card=sc.closest('.card'),cr=card.getBoundingClientRect();if(!cr.width)return;
 const sib=[...card.parentElement.children].filter(c=>c!==card&&Math.abs(c.getBoundingClientRect().top-cr.top)<2);
 let h=480;if(sib.length){const nat=c=>c.lastElementChild.getBoundingClientRect().bottom-c.getBoundingClientRect().top+parseFloat(getComputedStyle(c).paddingBottom);
  h=Math.max(...sib.map(nat))-(sc.getBoundingClientRect().top-cr.top)-parseFloat(getComputedStyle(card).paddingBottom)}
 sc.style.maxHeight=Math.max(150,Math.floor(h))+'px';zFade()}
function zFade(){const sc=$('zsc');if(sc)sc.classList.toggle('fade',sc.scrollTop+sc.clientHeight<sc.scrollHeight-2)}
const lenS=mm=>Math.abs(mm)>=1?f3(mm)+' mm':f3(mm*1000)+' µm';
const NAMES=['Piston','Tilt X','Tilt Y','Defocus','Astig. 45°','Astig. 0°','Coma Y','Coma X','Trefoil Y','Trefoil X','Spherical','2nd astig. 0°','2nd astig. 45°','Quadrafoil 0°','Quadrafoil 45°','2nd coma X','2nd coma Y','2nd trefoil X','2nd trefoil Y','Pentafoil X','Pentafoil Y','2nd spherical'];
let R=null,Tgt=null,Disp=null,anim=0;
const col={};
function colors(){const p=$('cProbe');for(const k of['ink','mut','pan','line','acc','glass','blue','bg']){p.style.color=`var(--${k})`;col[k]=getComputedStyle(p).color}}
const rgb=c=>c.match(/[\d.]+/g).slice(0,3).map(Number);

function update(){
 save();
 const n=nOf(),p={t:Math.max(0,S.t),n,th:Math.min(Math.max(S.th,0),75),N:Math.max(S.fn,0.6),lam:S.lam};
 R=compute(p);R.p=p;
 const lam=S.lam*1e-3,sig=R.rms/lam,str=Math.exp(-((2*Math.PI*sig)**2)),airy=1.22*S.lam*p.N;
 $('nHint').textContent=S.mat==='man'?'Index typed by hand, no dispersion.':`Sellmeier ${GLASS[S.mat].name} at λ = ${S.lam} µm.`;
 const kf=[['RMS WFE at best focus',nmS(R.rms),`${f3(sig)} λ`],['Strehl (Maréchal)',pc(str),`at λ = ${S.lam} µm`],['Focus shift Δz',lenS(R.dz),'along the axis, exact'],['Lateral shift Δy',lenS(R.dy),'image moves in y'],['RMS spot',f3(R.spotRms*1e3)+' µm',`Airy radius ${f3(airy)} µm`]];
 $('kf').innerHTML=kf.map((k,i)=>`<div class="${i===0?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 $('sbar').innerHTML=`<span>WFE ${nmS(R.rms)}</span><span>Strehl ${pc(str)}</span><span>Δz ${lenS(R.dz)}</span>`;
 const w=[];const g=GLASS[S.mat];
 if(g&&(S.lam<g.r[0]||S.lam>g.r[1]))w.push(`λ is outside the Sellmeier validity range of ${g.name} (${g.r[0]}–${g.r[1]} µm).`);
 const sT=Math.sin(p.th*Math.PI/180),cT=Math.cos(p.th*Math.PI/180),foot=S.d/p.N;
 if(S.d-p.t/(2*cT)-foot/2*Math.abs(sT/cT)<=0)w.push('The focus falls inside or in front of the plate: increase d.');
 if(sig>0.25)w.push('WFE > λ/4: the Maréchal approximation is no longer reliable.');
 $('warn').textContent=w.join(' ');
 // Zernike bars
 const z=R.z.map(v=>v*1e6),mx=Math.max(1e-12,...z.slice(4,36).map(Math.abs));
 const grp=(f)=>Math.sqrt(z.reduce((s,v,i)=>{const q=noll(i+1);return s+(i>=4&&f(q.n,q.m)?v*v:0)},0));
 const G=[['Spherical',grp((n,m)=>m===0)],['Coma',grp((n,m)=>m===1)],['Astigmatism',grp((n,m)=>m===2)],['Trefoil and higher',grp((n,m)=>m>=3)]];
 const gm=Math.max(1e-12,...G.map(x=>x[1]));
 const bar=(v,m,c)=>`<i style="left:0;width:${Math.min(100,Math.abs(v)/m*100)}%;background:${c}"></i>`;
 $('zb').innerHTML=G.map(x=>`<div class="zr gp"><span>${x[0]}</span><span class="tr">${bar(x[1],gm,'var(--acc)')}</span><span class="v num">${f3(x[1])}</span></div>`).join('')+'<div class="zsep"></div>'+
  '<div class="zsc" id="zsc" tabindex="0" aria-label="Zernike coefficients Z5 to Z36">'+z.slice(4,36).map((v,i)=>`<div class="zr" data-j="${i+5}"><span>Z${i+5} ${ZN(i+5)}</span><span class="tr">${bar(v,mx,v<0?'var(--blue)':'var(--ink)')}</span><span class="v num">${Math.abs(v)<1e-6*mx?'≈ 0':f3(v)}</span></div>`).join('')+'</div>';$('zsc').addEventListener('scroll',zFade,{passive:true});zFit();
 // Seidel table
 const sd=R.seid,ex={sph:Math.abs(z[10]),coma:Math.abs(z[6]),ast:Math.abs(z[5])};
 const dev=(a,b)=>b<1e-9&&a<1e-9?'—':((a-b)/Math.max(b,1e-12)*100).toFixed(1)+' %';
 const dzp=p.t*(1-1/p.n);
 $('sei').innerHTML=[['Spherical |Z11|',nmS(sd.sph),nmS(ex.sph/1e6),dev(ex.sph,sd.sph*1e6)],['Coma |Z7|',nmS(sd.coma),nmS(ex.coma/1e6),dev(ex.coma,sd.coma*1e6)],['Astigmatism |Z6|',nmS(sd.ast),nmS(ex.ast/1e6),dev(ex.ast,sd.ast*1e6)],
  ['W040, W131, W222 (PV)',`${nmS(R.W040)}, ${nmS(R.W131)}, ${nmS(R.W222)}`,'',''],
  ['Δz, t(n−1)/n paraxial',lenS(dzp),lenS(R.dz),dev(R.dz,dzp)],['Δy, chief ray',lenS(R.Dchief),lenS(R.dy),dev(R.dy,R.Dchief)]]
  .map(r=>`<tr><td>${r[0]}</td><td class="r num">${r[1]}</td><td class="r num">${r[2]}</td><td class="r num">${r[3]}</td></tr>`).join('');
 // geometry + chromatism
 const rows=[['Index at λ',`n = ${p.n.toFixed(5)}`],['Numerical aperture',`NA = ${R.NA.toFixed(4)}`],['Beam footprint on the plate',`Ø ${f3(foot)} mm`],['Airy radius 1.22 λF#',`${f3(airy)} µm`],['WFE without refocusing',`${nmS(R.rmsNoFoc)} RMS (piston and tilt removed)`],['Best spot focus (ray trace)',`Δz = ${lenS(R.zf)}`]];
 if(S.mat!=='man'){const n1=nGlass(S.mat,S.l1),n2=nGlass(S.mat,S.l2),dzc=p.t*(1/n2-1/n1),D=n=>p.t*sT*(1-cT/Math.sqrt(n*n-sT*sT)),dyc=D(n1)-D(n2),wc=Math.abs(dzc)/(16*Math.sqrt(3)*p.N*p.N);
  rows.push(['n(λmin), n(λmax)',`${n1.toFixed(5)}, ${n2.toFixed(5)}`],['Axial colour Δz(λmin) − Δz(λmax)',lenS(dzc)],['Equivalent defocus over the band',`${nmS(wc)} RMS`],['Lateral colour Δy',p.th>0?`${f3(dyc*1000)} µm, i.e. ${f3(Math.abs(dyc*1000)/airy)} Airy radius`:'0 (plate not tilted)']);
  $('chCap').textContent=`Band ${S.l1}–${S.l2} µm, ${GLASS[S.mat].name} dispersion`}
 else $('chCap').textContent='Pick a catalogue glass to get chromatic effects.';
 $('geo').innerHTML=rows.map(r=>`<tr><td>${r[0]}</td><td class="r num" style="white-space:normal">${r[1]}</td></tr>`).join('');
 {const t=p.t,n=p.n,th=p.th*Math.PI/180,N=p.N,K=t*(n*n-1)/n**3,W222=K*th*th/(8*N*N),W131=K*th/(16*N**3),W040=K/(128*N**4),dz=t*(n-1)/n,st=Math.sin(th),ct=Math.cos(th);
  const set=(id,h)=>{$(id).innerHTML=h};
  set('rt-dz',lenS(dz));set('rt-dy',p.th>0?lenS(t*st*(1-ct/Math.sqrt(n*n-st*st))):'0 (not tilted)');set('rt-ast',p.th>0?lenS(t*th*th*(n*n-1)/n**3):'0');
  set('rt-w222',`${nmS(W222/(2*Math.sqrt(6)))} RMS<br><small>W₂₂₂ ${nmS(W222)}</small>`);set('rt-w131',`${nmS(W131/(6*Math.sqrt(2)))} RMS<br><small>W₁₃₁ ${nmS(W131)}</small>`);set('rt-w040',`${nmS(W040/(6*Math.sqrt(5)))} RMS<br><small>W₀₄₀ ${nmS(W040)}</small>`);
  set('rt-def',`${nmS(dz/(16*Math.sqrt(3)*N*N))} RMS`);
  if(S.mat!=='man'){const a=nGlass(S.mat,S.l1),b=nGlass(S.mat,S.l2),D=m=>t*st*(1-ct/Math.sqrt(m*m-st*st));set('rt-cz',`${lenS(Math.abs(t*(1/b-1/a)))}<br><small>${S.l1}–${S.l2} µm</small>`);set('rt-cy',p.th>0?lenS(Math.abs(D(a)-D(b))):'0 (not tilted)')}
  else{set('rt-cz','pick a catalogue glass');set('rt-cy','—')}}
 $('sCap').textContent=`At the plane of smallest spot. Circle: Airy radius ${f3(airy)} µm.`;
 Tgt={t:p.t,th:p.th,d:S.d,n:p.n,Nd:S.exag?Math.min(p.N,4):p.N};
 if(!Disp||matchMedia('(prefers-reduced-motion: reduce)').matches)Disp={...Tgt};
 if(!anim)anim=requestAnimationFrame(tick);
 drawMap();drawSpot();drawPsfP();
}
function tick(){anim=0;let moving=false;for(const k in Tgt){const d=Tgt[k]-Disp[k];if(Math.abs(d)>1e-4*Math.max(1,Math.abs(Tgt[k]))){Disp[k]+=d*0.2;moving=true}else Disp[k]=Tgt[k]}drawLay();if(moving)anim=requestAnimationFrame(tick)}

const svg=$('lay');
function drawLay(){
 const W=svg.clientWidth,H=svg.clientHeight;if(!W||!Tgt)return;
 const{t,th,d,n,Nd}=Disp,NA=1/(2*Nd),r=th*Math.PI/180,m=[Math.cos(r),Math.sin(r)],pv=[-m[1],m[0]],C=[-d,0];
 const foot=d*2*NA,Hp=Math.max(foot*1.6,t*0.7,d*0.04);
 const dzp=t*(1-1/n),zs=-(d+t/2+Math.max(0.55*d,t,8)),ze=Math.max(dzp,0)+Math.max(0.35*d,t*0.5,4);
 const dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
 const trace=s=>{const k=[Math.sqrt(1-s*s),s],kc=dot(k,m),lf=(dot(C,m)-t/2)/kc,E=[lf*k[0],lf*k[1]],cp=Math.sqrt(1-(1-kc*kc)/(n*n)),kp=[(k[0]-kc*m[0])/n+cp*m[0],(k[1]-kc*m[1])/n+cp*m[1]],mu=t/dot(kp,m),X=[E[0]+mu*kp[0],E[1]+mu*kp[1]],S0=[zs,zs*k[1]/k[0]],nu=(ze-X[0])/k[0];return{S:S0,E,X,Z:[ze,X[1]+nu*k[1]],k}};
 const rays=[-1,-0.5,0,0.5,1].map(f=>trace(f*NA));
 const a=trace(0.08*NA),b=trace(-0.08*NA);
 const it=(p,q)=>{const den=p.k[0]*q.k[1]-p.k[1]*q.k[0];if(Math.abs(den)<1e-14)return[dzp,0];const s=((q.X[0]-p.X[0])*q.k[1]-(q.X[1]-p.X[1])*q.k[0])/den;return[p.X[0]+s*p.k[0],p.X[1]+s*p.k[1]]};
 const Fp=it(a,b);
 const corners=[[1,1],[1,-1],[-1,-1],[-1,1]].map(([i,j])=>[C[0]+i*t/2*m[0]+j*Hp/2*pv[0],C[1]+i*t/2*m[1]+j*Hp/2*pv[1]]);
 let ym=0;for(const q of[...corners,...rays.flatMap(r=>[r.S,r.Z])])ym=Math.max(ym,Math.abs(q[1]));
 const zmin=Math.min(zs,...corners.map(c=>c[0])),zmax=ze,padX=26,padT=34,padB=46;
 const sc=Math.min((W-2*padX)/(zmax-zmin),(H-padT-padB)/(2*ym));
 const ox=padX+((W-2*padX)-(zmax-zmin)*sc)/2,oy=padT+(H-padT-padB)/2;
 const X=q=>(ox+(q[0]-zmin)*sc).toFixed(1),Y=q=>(oy-q[1]*sc).toFixed(1),P=q=>X(q)+','+Y(q);
 const tx=(q,s,anc,dy,c)=>`<text x="${X(q)}" y="${(+Y(q)+(dy||0)).toFixed(1)}" text-anchor="${anc||'middle'}" fill="${c||'var(--ink)'}">${s}</text>`;
 let h=`<style>#lay text{font:14px UIsym,KaTeX_Main,serif;paint-order:stroke;stroke:var(--pan);stroke-width:4px}</style>`;
 h+=`<line x1="${X([zmin,0])}" y1="${Y([0,0])}" x2="${X([zmax,0])}" y2="${Y([0,0])}" stroke="var(--mut)" stroke-dasharray="6 5" stroke-width="1"/>`;
 for(const q of[rays[0],rays[4]])h+=`<line x1="${X(q.E)}" y1="${Y(q.E)}" x2="${X([0,0])}" y2="${Y([0,0])}" stroke="var(--mut)" stroke-dasharray="3 4" stroke-width="1"/>`;
 h+=`<polygon points="${corners.map(P).join(' ')}" fill="var(--glass)" fill-opacity=".55" stroke="var(--blue)" stroke-width="1.5"/>`;
 const nl=Math.max(Hp*0.7,t);h+=`<line x1="${X(C)}" y1="${Y(C)}" x2="${X([C[0]+nl*m[0],C[1]+nl*m[1]])}" y2="${Y([C[0]+nl*m[0],C[1]+nl*m[1]])}" stroke="var(--blue)" stroke-dasharray="4 3"/>`;
 rays.forEach((q,i)=>{const w=i===2?1.2:i%4===0?1.8:1.1;h+=`<polyline points="${[q.S,q.E,q.X,q.Z].map(P).join(' ')}" fill="none" stroke="var(--ink)" stroke-width="${w}" stroke-linejoin="round"/>`;h+=`<line x1="${X(q.E)}" y1="${Y(q.E)}" x2="${X(q.X)}" y2="${Y(q.X)}" stroke="var(--blue)" stroke-width="${w+0.4}"/>`});
 h+=`<circle cx="${X([0,0])}" cy="${Y([0,0])}" r="5" fill="var(--pan)" stroke="var(--ink)" stroke-width="1.5"/>`;
 h+=`<circle cx="${X(Fp)}" cy="${Y(Fp)}" r="5.5" fill="var(--acc)"/>`;
 const yb=Math.min(H-14,+Y([0,-ym])+30);
 h+=`<line x1="${X([0,0])}" y1="${yb}" x2="${X(Fp)}" y2="${yb}" stroke="var(--acc)" stroke-width="1.5"/><line x1="${X([0,0])}" y1="${yb-5}" x2="${X([0,0])}" y2="${yb+5}" stroke="var(--acc)"/><line x1="${X(Fp)}" y1="${yb-5}" x2="${X(Fp)}" y2="${yb+5}" stroke="var(--acc)"/>`;
 h+=tx([0,0],'F₀','middle',-12)+tx(Fp,'F′','middle',-12,'var(--acc)');
 const top=corners.reduce((a,c)=>c[1]>a[1]?c:a);
 h+=tx(top,`t ${f3(Tgt.t)} mm · n ${Tgt.n.toFixed(3)} · θ ${f3(Tgt.th)}°`,'middle',-12);
 h+=`<text x="${((+X([0,0])+ +X(Fp))/2).toFixed(1)}" y="${yb+18}" text-anchor="middle" fill="var(--acc)">Δz ${lenS(R.dz)}${Math.abs(R.dy)>1e-6?' · Δy '+lenS(R.dy):''}</text>`;
 h+=`<text x="${padX}" y="20" fill="var(--mut)">${S.exag&&Tgt.Nd<R.p.N?`Cone drawn at F/${f3(Tgt.Nd)}, computed at F/${f3(R.p.N)}`:`To scale, F/${f3(R.p.N)}`}</text>`;
 svg.innerHTML=h;
}
function fitCanvas(c){const w=c.clientWidth,h=c.clientHeight,dpr=Math.min(2,window.devicePixelRatio||1);c.width=Math.max(1,Math.round(w*dpr));c.height=Math.max(1,Math.round(h*dpr));return{w:c.width,h:c.height,dpr}}
function drawMap(){
 const c=$('wmap');if(!R||!c.clientWidth)return;const{w,h}=fitCanvas(c),x=c.getContext('2d');
 const{t,n,th}=R.p,NA=R.NA,rr=th*Math.PI/180,sT=Math.sin(rr),cT=Math.cos(rr),a=R.a,S0=Math.min(w,h),r0=S0/2-2,cx=w/2,cy=h/2;
 const img=x.createImageData(w,h),vals=new Float64Array(w*h).fill(NaN);let mx=1e-15,lo=Infinity,hi=-Infinity;
 for(let j=0;j<h;j++)for(let i=0;i<w;i++){const px=(i+0.5-cx)/r0,py=-(j+0.5-cy)/r0;if(px*px+py*py>1)continue;const kx=NA*px,ky=NA*py,kz=Math.sqrt(1-kx*kx-ky*ky),u=(1-kz)/(NA*NA/2);const v=plateW(t,n,sT,cT,kx,ky,kz)-R.W0-a[0]-a[1]*px-a[2]*py-a[3]*u;vals[j*w+i]=v;mx=Math.max(mx,Math.abs(v));lo=Math.min(lo,v);hi=Math.max(hi,v)}
 for(let k=0;k<w*h;k++){const v=vals[k];if(isNaN(v))continue;const c=inf(hi>lo?(v-lo)/(hi-lo):0.5);img.data[4*k]=c[0];img.data[4*k+1]=c[1];img.data[4*k+2]=c[2];img.data[4*k+3]=255}
 x.putImageData(img,0,0);x.strokeStyle=col.line;x.lineWidth=1.5;x.beginPath();x.arc(cx,cy,r0,0,7);x.stroke();
 $('cbar').style.background='linear-gradient(90deg,#000004,#1f0c48,#550f6d,#88226a,#ba3655,#e35933,#f98c0a,#f9c932,#fcffa4)';
 $('cbl').innerHTML=`<span>${nmS(isFinite(lo)?lo:0)}</span><span>PV ${nmS(isFinite(hi)?hi-lo:0)} · RMS ${nmS(R.rms)}</span><span>${nmS(isFinite(hi)?hi:0)}</span>`;
}
// ---- PSF by FFT of the pupil field at best focus ----
function fft1(re,im,o,st,n){for(let i=1,j=0;i<n;i++){let b=n>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){const a=o+i*st,c=o+j*st;let t=re[a];re[a]=re[c];re[c]=t;t=im[a];im[a]=im[c];im[c]=t}}
 for(let L=2;L<=n;L<<=1){const h=L>>1,ang=-2*Math.PI/L,wr=Math.cos(ang),wi=Math.sin(ang);for(let s=0;s<n;s+=L){let cr=1,ci=0;for(let k=0;k<h;k++){const a=o+(s+k)*st,b=o+(s+k+h)*st,xr=re[b]*cr-im[b]*ci,xi=re[b]*ci+im[b]*cr;re[b]=re[a]-xr;im[b]=im[a]-xi;re[a]+=xr;im[a]+=xi;const t=cr*wr-ci*wi;ci=cr*wi+ci*wr;cr=t}}}}
let PSFc=null;
function psfCalc(){const{t,n,th,N}=R.p,NA=R.NA,rr=th*Math.PI/180,sT=Math.sin(rr),cT=Math.cos(rr),a=R.a,lam=S.lam*1e-3;
 // pupil samples M across, FFT size Nf; PSF pixel = (M/Nf) lambda F
 const sl=R.spotRms*1e3/(S.lam*N),M=sl>6?256:sl>3?128:64,Nf=M*4,re=new Float64Array(Nf*Nf),im=new Float64Array(Nf*Nf),o=(Nf-M)/2;let np=0;
 for(let j=0;j<M;j++)for(let i=0;i<M;i++){const px=(i+0.5)/M*2-1,py=1-(j+0.5)/M*2;if(px*px+py*py>1)continue;const kx=NA*px,ky=NA*py,kz=Math.sqrt(1-kx*kx-ky*ky),u=(1-kz)/(NA*NA/2),w=plateW(t,n,sT,cT,kx,ky,kz)-R.W0-a[0]-a[1]*px-a[2]*py-a[3]*u,ph=2*Math.PI*w/lam,q=(j+o)*Nf+i+o;re[q]=Math.cos(ph);im[q]=Math.sin(ph);np++}
 for(let j=0;j<Nf;j++)fft1(re,im,j*Nf,1,Nf);for(let i=0;i<Nf;i++)fft1(re,im,i,Nf,Nf);
 const I=new Float64Array(Nf*Nf);let mx=0,sx=0,sy=0,st=0;for(let j=0;j<Nf;j++)for(let i=0;i<Nf;i++){const q=((j+Nf/2)%Nf)*Nf+(i+Nf/2)%Nf,v=re[q]*re[q]+im[q]*im[q];I[j*Nf+i]=v;if(v>mx)mx=v;sx+=v*i;sy+=v*j;st+=v}
 PSFc={I,Nf,M,px:M/Nf*S.lam*N,S:mx/(np*np),cx:sx/st,cy:sy/st}}
function drawPsfP(){const c=$('ppsf');if(!R||!c.clientWidth)return;const lfx=S.lam*R.p.N,slx=R.spotRms*1e3/lfx;
 if(slx>12){const{w,h,dpr}=fitCanvas(c),x=c.getContext('2d');x.fillStyle='#000';x.fillRect(0,0,w,h);x.fillStyle='#ccc';x.font=`${14*dpr}px ${getComputedStyle(document.body).fontFamily}`;x.textAlign='center';
  for(const[k,t]of['Geometric regime','RMS spot = '+f3(slx)+' λF: the PSF is the spot diagram,','far wider than the diffraction pattern.','Strehl ≈ 0.'].entries())x.fillText(t,w/2,h/2+(k-1.5)*22*dpr);
  $('pCap').textContent=`At best focus, λ = ${S.lam} µm. Aberrations are many waves, so diffraction no longer shapes the image.`;PSFX.draw(c,{off:true});return}
 psfCalc();const{w,h,dpr}=fitCanvas(c),x=c.getContext('2d'),{I,Nf,px}=PSFc,lf=S.lam*R.p.N;
 const half=Math.min(Nf/2*px*0.98,Math.max(4*lf,3*R.spotRms*1e3)),nd=200,o=document.createElement('canvas');o.width=o.height=nd;const ox=o.getContext('2d'),img=ox.createImageData(nd,nd);let mx=0;for(let k=0;k<I.length;k++)if(I[k]>mx)mx=I[k];
 const smp=(xm,ym)=>{const fi=PSFc.cx+xm/px,fj=PSFc.cy+ym/px,i0=Math.floor(fi),j0=Math.floor(fj);if(i0<0||j0<0||i0>=Nf-1||j0>=Nf-1)return 0;const u=fi-i0,t=fj-j0;return((I[j0*Nf+i0]*(1-u)+I[j0*Nf+i0+1]*u)*(1-t)+(I[(j0+1)*Nf+i0]*(1-u)+I[(j0+1)*Nf+i0+1]*u)*t)/mx};
 const lg=S.log;for(let j=0;j<nd;j++)for(let i=0;i<nd;i++){const xm=-half+(i+0.5)/nd*2*half,ym=-half+(j+0.5)/nd*2*half;let v=smp(xm,ym);const cl=inf(lg?(Math.log10(Math.max(v,1e-4))+4)/4:Math.sqrt(v)),q=4*(j*nd+i);img.data[q]=cl[0];img.data[q+1]=cl[1];img.data[q+2]=cl[2];img.data[q+3]=255}
 ox.putImageData(img,0,0);x.imageSmoothingEnabled=true;const S0=Math.min(w,h);x.fillStyle='#000';x.fillRect(0,0,w,h);x.drawImage(o,(w-S0)/2,(h-S0)/2,S0,S0);
 let pk=0,pi=0;for(let k=0;k<I.length;k++)if(I[k]>pk){pk=I[k];pi=k}const pkx=((pi%Nf)-PSFc.cx)*px,pky=-(Math.floor(pi/Nf)-PSFc.cy)*px;
 PSFX.draw(c,{f:(u,v)=>smp(u,-v),half,unit:'µm',through:'through the peak',log:lg,dec:4,cx:Math.abs(pkx)<half?pkx:0,cy:Math.abs(pky)<half?pky:0,rect:[(w-S0)/2,(h-S0)/2,S0,S0],dpr,ctx:x});
 const sc=S0/(2*half),cx=w/2,cy=h/2;x.strokeStyle='rgba(255,255,255,.55)';x.setLineDash([4*dpr,4*dpr]);x.lineWidth=1*dpr;x.beginPath();x.arc(cx,cy,1.22*lf*sc,0,7);x.stroke();x.setLineDash([]);
 const bar=[1,2,5,10,20,50,100,200,500,1000].find(b=>b*sc>S0/6)||1000;x.fillStyle='#fff';x.fillRect(12*dpr,h-18*dpr,bar*sc,3*dpr);x.font=`${12*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`${bar} µm`,12*dpr,h-24*dpr);
 x.fillStyle='#ffd21f';x.fillText(`Strehl ${pc(PSFc.S)} (FFT)`,10*dpr,18*dpr);
 const lam=S.lam*1e-3,mar=Math.exp(-((2*Math.PI*R.rms/lam)**2));$('pCap').textContent=`At best focus, λ = ${S.lam} µm. Dashed circle: Airy radius ${f3(1.22*lf)} µm. Peak ratio Strehl ${pc(PSFc.S)}, Maréchal ${pc(mar)}. Centred on the PSF centroid.`}
function drawSpot(){
 const c=$('spot');if(!R||!c.clientWidth)return;const{w,h,dpr}=fitCanvas(c),x=c.getContext('2d');x.clearRect(0,0,w,h);
 const airy=1.22*S.lam*R.p.N*1e-3,mr=Math.max(airy,...R.spot.map(v=>Math.hypot(v[0],v[1]))),sc=(Math.min(w,h)/2-28*dpr)/mr,cx=w/2,cy=h/2-8*dpr;
 x.strokeStyle=col.line;x.lineWidth=1;x.beginPath();x.moveTo(cx-mr*sc,cy);x.lineTo(cx+mr*sc,cy);x.moveTo(cx,cy-mr*sc);x.lineTo(cx,cy+mr*sc);x.stroke();
 x.setLineDash([5*dpr,4*dpr]);x.strokeStyle=col.blue;x.lineWidth=1.5*dpr;x.beginPath();x.arc(cx,cy,airy*sc,0,7);x.stroke();x.setLineDash([]);
 x.fillStyle=col.acc;for(const v of R.spot){x.beginPath();x.arc(cx+v[0]*sc,cy-v[1]*sc,1.6*dpr,0,7);x.fill()}
 const nice=[0.1,0.2,0.5,1,2,5,10,20,50,100,200,500,1000,2000,5000],target=mr*1000*0.6,bl=nice.reduce((a,b)=>b<=target?b:a,nice[0]);
 const y0=h-12*dpr,x0=14*dpr;x.strokeStyle=col.ink;x.lineWidth=2*dpr;x.beginPath();x.moveTo(x0,y0);x.lineTo(x0+bl/1000*sc,y0);x.stroke();
 x.fillStyle=col.ink;x.font=`${13*dpr}px UIsym,KaTeX_Main,serif`;x.fillText(`${bl} µm`,x0+bl/1000*sc+8*dpr,y0+4*dpr);
 x.fillStyle=col.mut;x.textAlign='right';x.fillText(`RMS ${f3(R.spotRms*1e3)} µm`,w-12*dpr,y0+4*dpr);x.textAlign='left';
}
$('copy').addEventListener('click',async()=>{if(!R)return;const p=R.p,lam=S.lam*1e-3,txt=[`Plate t=${p.t} mm, n=${p.n.toFixed(5)} (${S.mat==='man'?'manual':GLASS[S.mat].name}), θ=${p.th}°, F/${p.N}, λ=${S.lam} µm`,`RMS WFE at best focus: ${nmS(R.rms)} (${f3(R.rms/lam)} λ), Strehl ${pc(Math.exp(-((2*Math.PI*R.rms/lam)**2)))}`,`Δz = ${lenS(R.dz)}, Δy = ${lenS(R.dy)}, WFE without refocusing ${nmS(R.rmsNoFoc)}`,`Z6 astig ${nmS(R.z[5])}, Z7 coma ${nmS(R.z[6])}, Z11 spherical ${nmS(R.z[10])}`].join('\n');
 const b=$('copy');try{await navigator.clipboard.writeText(txt);b.textContent='Copied'}catch(e){b.textContent='Copy refused'}setTimeout(()=>b.textContent='Copy results',1600)});
const redraw=()=>{colors();drawLay();drawMap();drawSpot()};
const ro=new ResizeObserver(()=>{drawLay();drawMap();drawSpot();drawPsfP()});ro.observe(svg);ro.observe($('wmap'));ro.observe($('spot'));ro.observe($('ppsf'));
const mo=new MutationObserver(redraw);mo.observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
matchMedia('(prefers-color-scheme: dark)').addEventListener('change',redraw);
colors();sync();update();
}
