// Glass map: achromatic doublet designer and glass-pair chooser
(()=>{'use strict';
const $=id=>document.getElementById(id);
const L=window.GLM;if(!L||!$('gd-form'))return;
const {G,nIdx,DB,COL}=L;
const num=v=>{const s=String(v).trim().toLowerCase();if(s==='inf'||s==='∞'||s==='infinity'||s==='flat')return Infinity;return parseFloat(s.replace(',','.'))};
const fx=(v,d)=>v==null||!isFinite(v)?'–':v.toFixed(d);
const sg=(v,d)=>v==null||!isFinite(v)?'–':(v>=0?'+':'−')+Math.abs(v).toFixed(d);
const sig=(v,n=3)=>{if(v==null||!isFinite(v))return'–';const a=Math.abs(v);if(a===0)return'0';const d=Math.max(0,n-1-Math.floor(Math.log10(a)));return v.toFixed(Math.min(d,6))};
const BANDS={vis:['Visible: F, d, C',0.486133,0.587562,0.656273],vise:["Visible: F', e, C'",0.479991,0.546074,0.643847],vbb:['Visible broadband: g, e, C',0.435835,0.546074,0.656273],nir:['Near-IR: 0.70–1.00 µm',0.70,0.85,1.00],J:['J band: 1.10–1.40 µm',1.10,1.25,1.40],H:['H band: 1.50–1.80 µm',1.50,1.65,1.80],JH:['J + H: 1.00–1.80 µm',1.00,1.35,1.80],tel:['Telecom C band: 1.53–1.565 µm',1.530,1.550,1.565],cus:['Custom']};
const byName=(n,m)=>G.find(g=>g.name===n&&(m==null||g.m===m));
const DEF={a:null,b:null,f:100,D:20,band:'vis',ls:0.486133,lc:0.587562,ll:0.656273,cfg:'cem',gap:0.5,bend:'eq',X:0,autoT:true,t1:5,t2:2.5,mode:'des',man:null,pm:'partner',sort:'sec',mdv:10,same:false};
let S={...DEF};try{const s=JSON.parse(localStorage.getItem('optGD1')||'null');if(s)S={...S,...s}}catch(e){}
if(S.a==null||!G[S.a]){const g=byName('N-BK7',0);S.a=g?g.i:0}if(S.b==null||!G[S.b]){const g=byName('N-F2',0);S.b=g?g.i:1}
const save=()=>{try{localStorage.setItem('optGD1',JSON.stringify(S))}catch(e){}};
const CL={s:'#7fe0ff',c:'#ffd21f',l:'#ff6fa8'};

// ---------- optics ----------
const nAt=(g,l)=>g?nIdx(g,l):1;
const gV=(g,s,c,l)=>{const ns=nIdx(g,s),nc=nIdx(g,c),nl=nIdx(g,l);return{V:(nc-1)/(ns-nl),P:(ns-nc)/(ns-nl),nc}};
const sag=(c,r)=>{const q=c*c*r*r;return q>=1?NaN:c*r*r/(1+Math.sqrt(1-q))};
// surfaces: {c, g (glass after the surface, null = air), t (to the next vertex)}
function parax(Sf,l,y0=1,u0=0){let y=y0,u=u0,n=1;for(let k=0;k<Sf.length;k++){const n2=nAt(Sf[k].g,l),u2=(n*u-y*(n2-n)*Sf[k].c)/n2;u=u2;n=n2;if(k<Sf.length-1)y+=Sf[k].t*u}return{y,u}}
const efl=(Sf,l)=>-1/parax(Sf,l).u;
const bfl=(Sf,l)=>{const r=parax(Sf,l);return-r.y/r.u};
function rtrace(Sf,l,h,path){let z=-1,y=h,Lx=1,My=0,n=1,zv=0;if(path)path.push([z,y]);
 for(let k=0;k<Sf.length;k++){const c=Sf[k].c,X0=z-zv,Y0=y,B=c*(X0*Lx+Y0*My)-Lx,C=c*(X0*X0+Y0*Y0)-2*X0,disc=B*B-c*C;if(disc<0)return null;
  const t=C/(-B+Math.sqrt(disc));z+=t*Lx;y+=t*My;if(path)path.push([z,y]);const x=z-zv;let Nx=1-c*x,Ny=-c*y;const nn=Math.hypot(Nx,Ny);Nx/=nn;Ny/=nn;
  const n2=nAt(Sf[k].g,l),mu=n/n2,ci=Nx*Lx+Ny*My,kk=1-mu*mu*(1-ci*ci);if(kk<0)return null;const q=Math.sqrt(kk)-mu*ci;Lx=mu*Lx+q*Nx;My=mu*My+q*Ny;n=n2;if(k<Sf.length-1)zv+=Sf[k].t}
 if(Math.abs(My)<1e-12)return null;const tz=-y/My;return{l:z+tz*Lx-zv,s:Math.abs(My),z,y,Lx,My,zv}}
const zLast=Sf=>Sf.slice(0,-1).reduce((a,s)=>a+s.t,0);
// element list: [front surface index, back surface index]
const elems=Sf=>Sf.length===3?[[0,1],[1,2]]:[[0,1],[2,3]];

function build(pa,pb,X,ga,gb,lc,re){const na=nIdx(ga,lc),nb=nIdx(gb,lc),da=pa/(na-1),ca1=da*(X+1)/2,ca2=da*(X-1)/2,cb1=ca2,cb2=cb1-pb/(nb-1);
 let t1=S.t1,t2=S.t2;if(S.autoT){const tmin=Math.max(1,0.08*2*re),emin=Math.max(0.8,0.05*2*re);t1=Math.max(tmin,emin+sag(ca1,re)-sag(ca2,re));t2=Math.max(tmin,emin+sag(cb1,re)-sag(cb2,re));if(!isFinite(t1))t1=tmin;if(!isFinite(t2))t2=tmin}
 return S.cfg==='cem'?[{c:ca1,g:ga,t:t1},{c:ca2,g:gb,t:t2},{c:cb2,g:null,t:0}]:[{c:ca1,g:ga,t:t1},{c:ca2,g:null,t:S.gap},{c:cb1,g:gb,t:t2},{c:cb2,g:null,t:0}]}
function solve(X,W){const{ga,gb,ls,lc,ll,f,re}=W,a=gV(ga,ls,lc,ll),b=gV(gb,ls,lc,ll);if(Math.abs(a.V-b.V)<0.5)return null;
 let p=[a.V/(a.V-b.V)/f,-b.V/(a.V-b.V)/f];const res=p=>{const Sf=build(p[0],p[1],X,ga,gb,lc,re);return[(efl(Sf,lc)-f)/f,(bfl(Sf,ls)-bfl(Sf,ll))/f]};let ok=false;
 for(let it=0;it<40;it++){const r=res(p);if(!r.every(isFinite))break;if(Math.abs(r[0])<1e-11&&Math.abs(r[1])<1e-11){ok=true;break}
  const J=[[0,0],[0,0]];for(let j=0;j<2;j++){const h=1e-7*(Math.abs(p[j])+1/f),q=p.slice();q[j]+=h;const r2=res(q);J[0][j]=(r2[0]-r[0])/h;J[1][j]=(r2[1]-r[1])/h}
  const det=J[0][0]*J[1][1]-J[0][1]*J[1][0];if(!det||!isFinite(det))break;let d0=(-r[0]*J[1][1]+r[1]*J[0][1])/det,d1=(-r[1]*J[0][0]+r[0]*J[1][0])/det;
  const lim=0.3*Math.max(Math.abs(p[0]),Math.abs(p[1])),m=Math.max(Math.abs(d0),Math.abs(d1));if(m>lim){d0*=lim/m;d1*=lim/m}p=[p[0]+d0,p[1]+d1]}
 const r=res(p);if(Math.abs(r[0])<1e-8&&Math.abs(r[1])<1e-8)ok=true;return{Sf:build(p[0],p[1],X,ga,gb,lc,re),p,ok}}
function aber(Sf,W){const{lc,D}=W,h=D/2,b0=bfl(Sf,lc),f0=efl(Sf,lc),m=rtrace(Sf,lc,h),z=rtrace(Sf,lc,h*Math.SQRT1_2);const ch=parax(Sf,lc,0,0.01),lxp=-ch.y/ch.u;
 if(!m)return{lsa:NaN,zone:NaN,osc:NaN};const osc=(h/m.s)/f0*(b0-lxp)/(m.l-lxp)-1;return{lsa:m.l-b0,zone:z?z.l-b0:NaN,osc}}
function bend(W){if(S.bend==='eq')return solve(0,W);if(S.bend==='free')return solve(S.X,W);
 const met=X=>{const r=solve(X,W);if(!r||!r.ok)return Infinity;const a=aber(r.Sf,W),v=S.bend==='sa'?Math.abs(a.lsa):Math.abs(a.osc);return isFinite(v)?v:Infinity};
 let bx=0,bv=Infinity;for(let X=-3;X<=3.0001;X+=0.1){const v=met(X);if(v<bv){bv=v;bx=X}}
 let a=bx-0.1,b=bx+0.1;const gr=(Math.sqrt(5)-1)/2;let c=b-gr*(b-a),d=a+gr*(b-a),fc=met(c),fd=met(d);for(let i=0;i<30;i++){if(fc<fd){b=d;d=c;fd=fc;c=b-gr*(b-a);fc=met(c)}else{a=c;c=d;fc=fd;d=a+gr*(b-a);fd=met(d)}}
 const X=(a+b)/2,r=solve(X,W);if(r)r.X=X;return r}
function manual(W){const m=S.man;if(!m)return null;const c=m.R.map(R=>!isFinite(R)||R===0?0:1/R);const{ga,gb}=W;
 return S.cfg==='cem'?[{c:c[0],g:ga,t:m.t1},{c:c[1],g:gb,t:m.t2},{c:c[2],g:null,t:0}]:[{c:c[0],g:ga,t:m.t1},{c:c[1],g:null,t:m.gap},{c:c[2],g:gb,t:m.t2},{c:c[3],g:null,t:0}]}
function mass(Sf,re){let tot=0;for(const[a,b]of elems(Sf)){const g=Sf[a].g,tc=Sf[a].t,n=60;let v=0;for(let i=0;i<n;i++){const r=(i+0.5)/n*re,th=tc-sag(Sf[a].c,r)+sag(Sf[b].c,r);v+=2*Math.PI*r*th*re/n}tot+=v/1000*(g.dens||NaN)}return tot}

// ---------- state from the form ----------
function W(){const ls=Math.min(S.ls,S.ll),ll=Math.max(S.ls,S.ll);return{ga:G[S.a],gb:G[S.b],ls,lc:S.lc,ll,f:S.f,D:S.D,re:0.55*S.D}}
let R=null;
function compute(){const w=W(),{ga,gb,ls,lc,ll}=w,warn=[];let sol=null,Sf=null;
 if(S.mode==='des'){sol=bend(w);if(!sol)warn.push('The two glasses have almost the same dispersion at these wavelengths: no achromat is possible.');else{Sf=sol.Sf;if(!sol.ok)warn.push('The thick-lens solution did not converge: the radii shown are approximate.')}}
 else Sf=manual(w);
 {const va=gV(ga,ls,lc,ll).V,vb=gV(gb,ls,lc,ll).V,amp=Math.max(Math.abs(va),Math.abs(vb))/Math.abs(va-vb);if(amp>5&&isFinite(amp))warn.push(`V = ${fx(va,1)} and ${fx(vb,1)} at these wavelengths: the elements are ${fx(amp,1)}× stronger than the doublet. Pick glasses with a larger ΔV in this band (see the pair chooser below).`)}
 for(const g of[ga,gb])if(ls<g.rng[0]-1e-6||ll>g.rng[1]+1e-6)warn.push(`${g.name}: its dispersion formula is valid over ${g.rng[0]}–${g.rng[1]} µm only.`);
 if(Sf){for(let k=0;k<Sf.length;k++)if(!isFinite(sag(Sf[k].c,w.re)))warn.push(`Surface ${k+1}: the radius is smaller than the semi-diameter ${fx(w.re,2)} mm.`);
  for(const[a,b]of elems(Sf)){const e=Sf[a].t-sag(Sf[a].c,w.re)+sag(Sf[b].c,w.re);if(e<0.3)warn.push(`Element ${a===0?1:2}: edge thickness ${fx(e,2)} mm at Ø ${fx(2*w.re,1)} mm.`)}
  if(Sf.length===4){const e=Sf[1].t-sag(Sf[1].c,w.re)+sag(Sf[2].c,w.re);if(e<0)warn.push(`The elements touch before the edge (air gap ${fx(e,2)} mm at the rim).`)}}
 R={w,sol,Sf,warn}}

// ---------- output ----------
function render(noTab){compute();const{w,Sf,sol,warn}=R,{ga,gb,ls,lc,ll,D}=w;const a=gV(ga,ls,lc,ll),b=gV(gb,ls,lc,ll);
 window.GLD={pair:Object.assign([S.a,S.b],{sg:a.V>=b.V?['+','−']:['−','+']})};L.drawMap();
 $('gd-N').textContent=`F/${fx(S.f/S.D,2)} · λ ${ls}, ${lc}, ${ll} µm`;
 $('gd-roles').innerHTML=`<span style="color:${COL[ga.m]}">●</span> ${ga.name}: V = ${fx(a.V,2)}, P = ${fx(a.P,4)} &nbsp; <span style="color:${COL[gb.m]}">●</span> ${gb.name}: V = ${fx(b.V,2)}, P = ${fx(b.P,4)}`;
 $('gd-warn').innerHTML=warn.map(t=>`<p class="hint" style="color:#ff8a3d;margin:4px 0">${t}</p>`).join('');
 if(!Sf){$('gd-kf').innerHTML='';$('gd-lens').innerHTML='';$('gd-zoom').innerHTML='';R.zb=null;$('gd-fs').innerHTML='';if(!noTab)table();return}
 const f0=efl(Sf,lc),b0=bfl(Sf,lc),N=f0/D,dof=2*lc*N*N*1e-3,sec=((bfl(Sf,ls)+bfl(Sf,ll))/2-b0),prim=bfl(Sf,ls)-bfl(Sf,ll),est=-f0*(a.P-b.P)/(a.V-b.V);
 let mn=Infinity,mx=-Infinity;for(let i=0;i<=80;i++){const l=ls+(ll-ls)*i/80,v=bfl(Sf,l);mn=Math.min(mn,v);mx=Math.max(mx,v)}const spread=mx-mn,sing=f0/a.V;
 const ab=aber(Sf,w),tol=16*lc*N*N*1e-3,ms=mass(Sf,w.re),len=zLast(Sf);
 const pa=sol?sol.p[0]:null,pb=sol?sol.p[1]:null;R.mid=(mn+mx)/2-b0;R.dof=dof;
 const um=v=>(!isFinite(v)?'–':Math.abs(v)<1e-7?'0 µm':Math.abs(v)<10?`${sig(v*1e3,3)} µm`:`${sig(v,3)} mm`).replace('-','−');let emn=Infinity,emx=-Infinity;for(let i=0;i<=80;i++){const v=efl(Sf,ls+(ll-ls)*i/80);emn=Math.min(emn,v);emx=Math.max(emx,v)}
 const ok=spread<=2*dof;
 $('gd-kf').innerHTML=[[`Focal length at ${lc} µm`,`${fx(f0,3)} mm`,`back focal length ${fx(b0,3)} mm · F/${fx(N,2)}`],
  ['Secondary spectrum',um(sec),`mean focus of the short and long λ minus focus at the centre; thin-lens estimate ${um(est)}`],
  ['Focus spread over the band',um(spread),`${ok?'inside':'outside'} the depth of focus ±${um(dof)} (±2λN²)`],
  ['Primary colour',um(prim),S.mode==='des'?'BFL at λ short − λ long: zero by design':'BFL at λ short − λ long; zero for an achromat'],
  ['Singlet in '+(a.V>=b.V?ga.name:gb.name),`${sig(Math.abs(f0/(a.V>=b.V?a.V:b.V)),3)} mm`,`chromatic focal shift f/V, ${fx(Math.abs(f0/(a.V>=b.V?a.V:b.V))/Math.max(spread,1e-9),0)}× the doublet's spread`],
  ['Element focal lengths',pa?`${fx(1/pa,1)} / ${fx(1/pb,1)} mm`:'–',pa?`thin lenses: ${ga.name} / ${gb.name}`:'analysis mode'],
  ['Spherical aberration',um(ab.lsa),`marginal, at ${lc} µm; zone 0.7: ${um(ab.zone)}; tolerance 16λN² = ${um(tol)}`],
  ['Sine condition',isFinite(ab.osc)?sg(ab.osc,4):'–','OSC, coma; tolerance about ±0.0025'],
  ['Focal length spread',um(emx-emn),`EFL over the band; lateral colour ≈ spread × tan(field angle)`],
  ['Mass and length',isFinite(ms)?`${fx(ms,1)} g`:'–',`${fx(len,2)} mm thick, Ø ${fx(2*w.re,1)} mm (clear Ø ${fx(D,1)} mm + 10 %)`]]
  .map((k,i)=>`<div class="${i===1||i===2?'hot':''}"><span>${k[0]}</span><b class="num">${k[1]}</b><span>${k[2]}</span></div>`).join('');
 if(!noTab)table();else updBfl();lens();curve()}

function table(){const t=$('gd-tab'),Sf=R.Sf,w=R.w,man=S.mode==='man';
 const rows=Sf?Sf.map((s,k)=>({R:Math.abs(s.c)<1e-12?Infinity:1/s.c,t:s.t,g:s.g})):[];
 if(man&&!S.man){S.man={cfg:S.cfg,R:S.cfg==='cem'?[60,-45,-150]:[60,-45,-45,-150],t1:5,t2:2.5,gap:S.gap}}
 const src=man?S.man:null,last=(S.cfg==='cem'?3:4);
 let h=`<thead><tr><th>Surface</th><th class="r">Radius (mm)</th><th class="r">To next (mm)</th><th>Medium after</th><th class="r">Semi-Ø (mm)</th></tr></thead><tbody>`;
 for(let k=0;k<last;k++){const r=man?{R:src.R[k],t:k===0?src.t1:(S.cfg==='cem'?(k===1?src.t2:0):(k===1?src.gap:k===2?src.t2:0))}:rows[k]||{};
  const med=S.cfg==='cem'?[G[S.a].name,G[S.b].name,'air'][k]:[G[S.a].name,'air',G[S.b].name,'air'][k];
  const Rv=r.R==null?'–':!isFinite(r.R)?'∞':fx(r.R,3).replace('-','−'),tv=k===last-1?(Sf?`BFL ${fx(bfl(Sf,w.lc),3)}`:'–'):fx(r.t,3),bid=k===last-1?' id="gd-bflc"':'';
  const tkey=S.cfg==='cem'?['t1','t2'][k]:['t1','gap','t2'][k];
  h+=`<tr><td>${k+1}</td><td class="r">${man?`<input type="text" data-r="${k}" value="${!isFinite(src.R[k])?'inf':src.R[k]}">`:`<span class="num">${Rv}</span>`}</td><td class="r">${man&&k<last-1?`<input type="text" data-t="${tkey}" value="${src[tkey]}">`:`<span class="num"${bid}>${tv}</span>`}</td><td>${med}</td><td class="r num">${fx(w.re,2)}</td></tr>`}
 t.innerHTML=h+'</tbody>';
 $('gd-edit').hidden=man||!Sf;$('gd-back').hidden=!man}
$('gd-tab').addEventListener('input',e=>{const el=e.target;if(!S.man)return;const v=num(el.value);if(!(isFinite(v)||v===Infinity))return;if(el.dataset.r!=null)S.man.R[+el.dataset.r]=v;else if(el.dataset.t){if(!(v>0))return;S.man[el.dataset.t]=v}save();
 render(true)});
function updBfl(){const c=$('gd-bflc');if(c&&R.Sf)c.textContent=`BFL ${fx(bfl(R.Sf,R.w.lc),3)}`}

// rays for the drawings: last segment of each real ray (z, y, slope) after the lens
function fans(Sf,w,hs){const out=[];for(const[key,l]of[['s',w.ls],['c',w.lc],['l',w.ll]])for(const fr of hs){const p=[],r=rtrace(Sf,l,fr*w.D/2,p);if(r)out.push({key,fr,p,z:r.z,y:r.y,b:r.My/r.Lx})}return out}
function bestFocus(Sf,w){const F=fans(Sf,w,[-1,-.85,-.7,-.55,-.4,-.25,-.1,.1,.25,.4,.55,.7,.85,1]);let ab=0,bb=0;for(const r of F){const a=r.y-r.z*r.b;ab+=a*r.b;bb+=r.b*r.b}return{z:-ab/bb,F}}
function lens(){const s=$('gd-lens'),Wd=s.clientWidth,H=s.clientHeight;if(!Wd)return;s.setAttribute('viewBox',`0 0 ${Wd} ${H}`);const Sf=R.Sf,w=R.w,re=w.re;
 const zv=[0];for(let k=0;k<Sf.length-1;k++)zv.push(zv[k]+Sf[k].t);const zl=zv[zv.length-1],bf=bfl(Sf,w.lc),BF=bestFocus(Sf,w),zb=BF.z;R.zb=BF;
 // lens at equal aspect; beyond a break the propagation is compressed so the focus is always in view
 let sc=(H-40)/(2*re);const lensW=(zl+0.9*re+28/sc)*sc;if(lensW>0.55*Wd)sc*=0.55*Wd/lensW;const z0=-(28/sc),zEndN=z0+(Wd-12)/sc,zFar=zb+0.1*(zb-zl);
 let zB=Infinity,kc=sc;if(zFar>zEndN){zB=zl+0.6*re;const xB=(zB-z0)*sc;kc=(Wd-12-xB)/(zFar-zB)}
 const X=z=>z<=zB?(z-z0)*sc:(zB-z0)*sc+(z-zB)*kc,Y=y=>H/2-y*sc,zEnd=zB<Infinity?zFar:zEndN;
 const prof=(k,dir)=>{const pts=[];for(let i=0;i<=40;i++){const y=re*(dir?1-2*i/40:-1+2*i/40),zz=zv[k]+sag(Sf[k].c,Math.abs(y));pts.push(`${X(zz).toFixed(1)},${Y(y).toFixed(1)}`)}return pts};
 let h=`<line x1="0" x2="${Wd}" y1="${H/2}" y2="${H/2}" stroke="#555" stroke-dasharray="6 4"/>`;
 elems(Sf).forEach(([a,b],k)=>{const g=Sf[a].g,col=k?'#b06cff':'#ffd21f';if(!isFinite(sag(Sf[a].c,re))||!isFinite(sag(Sf[b].c,re)))return;const p=prof(a,true).concat(prof(b,false));h+=`<polygon points="${p.join(' ')}" fill="${col}" fill-opacity=".16" stroke="${col}" stroke-width="1.4"/>`;
  h+=`<text x="${k?X(zv[a]+Sf[a].t/2)+4:4}" y="${k?Y(-re)+15:Y(re)-6}" text-anchor="start" fill="${col}">${g.name}</text>`});
 for(const r of fans(Sf,w,[-1,-0.5,0.5,1])){const p=r.p.slice();p[0]=[z0,r.fr*w.D/2];if(zB<Infinity&&r.z<zB)p.push([zB,r.y+(zB-r.z)*r.b]);p.push([zEnd,r.y+(zEnd-r.z)*r.b]);
  h+=`<polyline points="${p.map(([z,y])=>`${X(z).toFixed(1)},${Y(y).toFixed(1)}`).join(' ')}" fill="none" stroke="${CL[r.key]}" stroke-width="1" stroke-opacity=".8"/>`}
 if(zB<Infinity){const xb=X(zB);h+=`<path d="M${xb-7},${H/2+7}l6,-14M${xb+1},${H/2+7}l6,-14" stroke="#ccc" stroke-width="1.4"/><text x="${xb+10}" y="${H-4}" text-anchor="start">${Wd>420?'distances after the break ':''}÷${fx(sc/kc,1)}</text>`}
 const xf=X(zb);h+=`<line x1="${xf}" x2="${xf}" y1="${H/2-9}" y2="${H/2+9}" stroke="#fff" stroke-width="1.6"/><text x="${Math.min(xf,Wd-4)}" y="14" text-anchor="end">best focus ${fx(zb-zl,2)} mm${Wd>420?' after the last vertex':''}</text>`;
 s.innerHTML=h;zoom()}
function zoom(){const s=$('gd-zoom'),Wd=s.clientWidth,H=s.clientHeight;if(!Wd||!R.zb)return;s.setAttribute('viewBox',`0 0 ${Wd} ${H}`);const Sf=R.Sf,w=R.w,zl=zLast(Sf),zb=R.zb.z,zp=zl+bfl(Sf,w.lc),dof=R.dof,m={l:8,r:8,t:22,b:22};
 const D=fans(Sf,w,[-1,-0.5,0.5,1]),cr=R.zb.F.map(r=>r.z-r.y/r.b);let hw=Math.max(...cr.map(z=>Math.abs(z-zb)),Math.abs(zp-zb),2.5*dof)*1.25;
 let ym=0;for(const r of D)for(const z of[zb-hw,zb+hw])ym=Math.max(ym,Math.abs(r.y+(z-r.z)*r.b));ym*=1.02;
 const X=z=>m.l+(z-zb+hw)/(2*hw)*(Wd-m.l-m.r),Y=y=>m.t+(1-(y+ym)/(2*ym))*(H-m.t-m.b),um=v=>v<1?`${sig(v*1e3,2)} µm`:`${sig(v,3)} mm`;
 let h=`<rect x="${m.l}" y="${m.t}" width="${Wd-m.l-m.r}" height="${H-m.t-m.b}" fill="#000" stroke="#444"/><rect x="${X(zb-dof)}" y="${m.t}" width="${X(zb+dof)-X(zb-dof)}" height="${H-m.t-m.b}" fill="#ffd21f" fill-opacity=".1"/><line x1="${m.l}" x2="${Wd-m.r}" y1="${Y(0)}" y2="${Y(0)}" stroke="#555" stroke-dasharray="4 3"/>`;
 h+=`<clipPath id="gd-zc"><rect x="${m.l}" y="${m.t}" width="${Wd-m.l-m.r}" height="${H-m.t-m.b}"/></clipPath><g clip-path="url(#gd-zc)">`;
 for(const r of D){const z1=zb-hw,z2=zb+hw;h+=`<line x1="${X(z1)}" y1="${Y(r.y+(z1-r.z)*r.b)}" x2="${X(z2)}" y2="${Y(r.y+(z2-r.z)*r.b)}" stroke="${CL[r.key]}" stroke-width="1.2" stroke-opacity=".9"/>`}
 h+=`<line x1="${X(zp)}" x2="${X(zp)}" y1="${m.t}" y2="${H-m.b}" stroke="#fff" stroke-dasharray="3 3" stroke-opacity=".7"/><line x1="${X(zb)}" x2="${X(zb)}" y1="${Y(0)-10}" y2="${Y(0)+10}" stroke="#fff" stroke-width="1.8"/></g>`;
 h+=`<text x="${m.l}" y="14" text-anchor="start">Focus zoom</text><text x="${m.l}" y="${H-5}" text-anchor="start">z ±${um(hw)}</text><text x="${Wd-m.r}" y="${H-5}" text-anchor="end">y ±${um(ym)}</text>`;
 s.innerHTML=h}

let CV=null;
function curve(){const s=$('gd-fs'),Wd=s.clientWidth,H=s.clientHeight;if(!Wd)return;s.setAttribute('viewBox',`0 0 ${Wd} ${H}`);const Sf=R.Sf,w=R.w,{ga,gb,ls,lc,ll}=w,m={l:62,r:14,t:14,b:34};
 const c0=Math.max(ga.rng[0],gb.rng[0]),c1=Math.min(ga.rng[1],gb.rng[1]),dl=ll-ls||0.1;let L0=Math.max(c0,ls-0.4*dl,0.25),L1=Math.min(c1,ll+0.4*dl);if(!(L1>L0)){L0=ls-0.1;L1=ll+0.1}
 const b0=bfl(Sf,lc),e0=efl(Sf,lc),pts=[];for(let i=0;i<=200;i++){const l=L0+(L1-L0)*i/200;pts.push([l,(bfl(Sf,l)-b0)*1e3,(efl(Sf,l)-e0)*1e3])}
 const dof=R.dof*1e3,mid=R.mid*1e3;let y0=Math.min(mid-dof,...pts.map(p=>Math.min(p[1],p[2]))),y1=Math.max(mid+dof,...pts.map(p=>Math.max(p[1],p[2])));const pd=(y1-y0)*0.08||1;y0-=pd;y1+=pd;
 const X=l=>m.l+(l-L0)/(L1-L0)*(Wd-m.l-m.r),Y=v=>m.t+(1-(v-y0)/(y1-y0))*(H-m.t-m.b);CV={X,Y,L0,L1,m,Wd,H,Sf,b0,e0};
 const nice=(sp,n)=>{const r=sp/n,p=10**Math.floor(Math.log10(r)),q=r/p;return(q<1.5?1:q<3.5?2:q<7.5?5:10)*p},sx=nice(L1-L0,6),sy=nice(y1-y0,6);
 let h=`<rect x="${m.l}" width="${Wd-m.l-m.r}" y="${Y(mid+dof)}" height="${Y(mid-dof)-Y(mid+dof)}" fill="#ffd21f" fill-opacity=".09"/>`;
 for(let l=Math.ceil(L0/sx)*sx;l<=L1+1e-9;l+=sx)h+=`<line x1="${X(l)}" x2="${X(l)}" y1="${m.t}" y2="${H-m.b}" stroke="#2e2e2c"/><text x="${X(l)}" y="${H-m.b+16}" text-anchor="middle">${+l.toFixed(3)}</text>`;
 for(let v=Math.ceil(y0/sy)*sy;v<=y1+1e-9;v+=sy)h+=`<line x1="${m.l}" x2="${Wd-m.r}" y1="${Y(v)}" y2="${Y(v)}" stroke="${Math.abs(v)<sy/1e6?'#555':'#2e2e2c'}"/><text x="${m.l-6}" y="${Y(v)+4}" text-anchor="end">${+v.toFixed(6)}</text>`;
 for(const[k,l]of[['s',ls],['c',lc],['l',ll]])h+=`<line x1="${X(l)}" x2="${X(l)}" y1="${m.t}" y2="${H-m.b}" stroke="${CL[k]}" stroke-opacity=".7" stroke-dasharray="3 4"/>`;
 h+=`<path d="${pts.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(1)+','+Y(p[2]).toFixed(1)).join('')}" fill="none" stroke="#7fe0ff" stroke-width="1.4" stroke-dasharray="5 4"/>`;
 h+=`<path d="${pts.map((p,i)=>(i?'L':'M')+X(p[0]).toFixed(1)+','+Y(p[1]).toFixed(1)).join('')}" fill="none" stroke="#ffd21f" stroke-width="2.2"/>`;
 
 h+=`<text x="${Wd-m.r}" y="${H-3}" text-anchor="end">λ (µm)</text><text x="14" y="${m.t+(H-m.t-m.b)/2}" transform="rotate(-90 14 ${m.t+(H-m.t-m.b)/2})" text-anchor="middle">Δ (µm)</text><g id="gd-cur"></g>`;
 s.innerHTML=h}
$('gd-fs').addEventListener('pointermove',e=>{if(!CV)return;const b=$('gd-fs').getBoundingClientRect(),px=e.clientX-b.left,l=CV.L0+(px-CV.m.l)/(CV.Wd-CV.m.l-CV.m.r)*(CV.L1-CV.L0),g=$('gd-cur');if(!g)return;if(l<CV.L0||l>CV.L1){g.innerHTML='';return}
 const v=(bfl(CV.Sf,l)-CV.b0)*1e3,ef=(efl(CV.Sf,l)-CV.e0)*1e3,x=CV.X(l),right=x>CV.Wd*0.62;g.innerHTML=`<line x1="${x}" x2="${x}" y1="${CV.m.t}" y2="${CV.H-CV.m.b}" stroke="#fff" stroke-opacity=".5"/><circle cx="${x}" cy="${CV.Y(v)}" r="4" fill="#ffd21f"/><text x="${right?x-8:x+8}" y="${CV.Y(v)-10}" text-anchor="${right?'end':'start'}" fill="#fff">${l.toFixed(3)} µm: focus ${sig(v,3)} µm, EFL ${sig(ef,3)} µm</text>`});
$('gd-fs').addEventListener('pointerleave',()=>{const g=$('gd-cur');if(g)g.innerHTML=''});

// ---------- glass pairing ----------
function pairs(){const w=W(),{ls,lc,ll,f}=w,el=$('gp-tab');const cov=g=>ls>=g.rng[0]-1e-6&&ll<=g.rng[1]+1e-6;
 const LS=[];for(let k=0;k<=8;k++)LS.push(ls+(ll-ls)*k/8);LS.push(lc);
 const mk=g=>{const o={g,...gV(g,ls,lc,ll)},ns=nIdx(g,ls),nl=nIdx(g,ll);o.d=new Float64Array(LS.map(l=>(nIdx(g,l)-o.nc)/(ns-nl)));return o};
 const pool=G.filter(g=>L.visible(g)&&cov(g)).map(mk);const A=G[S.a],av=mk(A);
 const K=S.pm==='partner'?15:20,top=[];let n=0;const spr=(p,q)=>{let a=Infinity,b=-Infinity;for(let k=0;k<p.d.length;k++){const v=p.d[k]-q.d[k];if(v<a)a=v;if(v>b)b=v}return b-a};
 const push=(p,q)=>{const dV=p.V-q.V;if(!(Math.abs(dV)>=S.mdv))return;n++;const kk=S.sort==='sec'?spr(p,q)/Math.abs(dV):-Math.abs(dV);if(top.length===K&&kk>=top[K-1].k)return;
  const pos=dV>0?p:q,neg=dV>0?q:p,DV=Math.abs(dV);const o={k:kk,pos,neg,DV,sec:-f*(pos.P-neg.P)/DV,spr:f*spr(p,q)/DV,fp:DV/pos.V,dn:neg.nc-pos.nc};let i=top.length;top.push(o);while(i>0&&top[i-1].k>kk){top[i]=top[i-1];i--}top[i]=o;if(top.length>K)top.pop()};
 if(S.pm==='partner'){for(const q of pool)if(q.g!==A)push(av,q)}else{for(let i=0;i<pool.length;i++)for(let j=i+1;j<pool.length;j++){if(S.same&&pool[i].g.m!==pool[j].g.m)continue;push(pool[i],pool[j])}}
 const out={length:n};
 const um2=v=>(Math.abs(v)<1e-4?`${sig(v*1e6,2)} nm`:Math.abs(v)<10?`${sig(v*1e3,3)} µm`:`${sig(v,3)} mm`).replace('-','−');
 const nm=p=>`<span style="color:${COL[p.g.m]}">●</span> ${p.g.name} <small style="color:var(--mut)">${DB.makers[p.g.m]}</small>`;
 el.innerHTML=`<thead><tr><th>Positive element</th><th>Negative element</th><th class="r">V₊</th><th class="r">V₋</th><th class="r">ΔV</th><th class="r">P₊ − P₋</th><th class="r">f₊ / f</th><th class="r">n₋ − n₊</th><th class="r">Secondary spectrum</th><th class="r">Spread over the band</th></tr></thead><tbody>${top.map((r,k)=>{const cur=(r.pos.g.i===S.a&&r.neg.g.i===S.b)||(r.pos.g.i===S.b&&r.neg.g.i===S.a);return`<tr data-p="${r.pos.g.i}" data-n="${r.neg.g.i}" title="Use this pair in the doublet"${cur?' class="on"':''}><td>${nm(r.pos)}</td><td>${nm(r.neg)}</td><td class="r num">${fx(r.pos.V,2)}</td><td class="r num">${fx(r.neg.V,2)}</td><td class="r num">${fx(r.DV,2)}</td><td class="r num">${sg(r.pos.P-r.neg.P,5)}</td><td class="r num">${fx(r.fp,3)}</td><td class="r num">${sg(r.dn,3)}</td><td class="r num">${um2(r.sec)}</td><td class="r num">${um2(r.spr)}</td></tr>`}).join('')}</tbody>`;
 $('gp-cap').textContent=`${out.length.toLocaleString('en')} ${S.pm==='partner'?'partners of '+A.name:'pairs'} with |ΔV| ≥ ${S.mdv} among the ${pool.length} glasses shown on the map whose formulas cover ${ls}–${ll} µm. V and P at the doublet wavelengths; thin-lens values at f = ${S.f} mm, the spread includes the tertiary spectrum. Click a row to use the pair.`}
$('gp-tab').addEventListener('click',e=>{const tr=e.target.closest('tr[data-p]');if(!tr)return;const p=+tr.dataset.p,n=+tr.dataset.n;
 if(S.pm==='partner'){S.b=S.a===p?n:p}else{S.a=p;S.b=n}S.mode='des';syncForm();upd()});

// ---------- form ----------
const F=id=>$(id);
function syncForm(){F('gd-a').value=G[S.a].name;F('gd-b').value=G[S.b].name;F('gd-band').value=S.band;F('gd-ls').value=S.ls;F('gd-lc').value=S.lc;F('gd-ll').value=S.ll;F('gd-mode').value=S.mode;F('gd-f').value=S.f;F('gd-D').value=S.D;F('gd-cfg').value=S.cfg;F('gd-gap').value=S.gap;F('gd-bend').value=S.bend;F('gd-X').value=S.X;F('gd-at').checked=S.autoT;F('gd-t1').value=S.t1;F('gd-t2').value=S.t2;
 F('gd-gapw').hidden=S.cfg!=='air'||S.mode==='man';F('gd-Xw').hidden=S.bend!=='free';const des=S.mode==='des';F('gd-f').disabled=!des;F('gd-bend').disabled=!des;F('gd-X').disabled=!des;F('gd-at').disabled=!des;F('gd-t1').disabled=!des||S.autoT;F('gd-t2').disabled=!des||S.autoT;
 F('gd-dw').hidden=!des;F('gp-pm').value=S.pm;F('gp-sort').value=S.sort;F('gp-mdv').value=S.mdv;F('gp-same').checked=S.same;F('gp-samew').hidden=S.pm!=='pairs'}
function pick(id,key){const el=F(id),v=el.value.trim().toUpperCase().replace(/[\s_-]/g,'');const g=G.find(x=>x.key===v&&L.visible(x))||G.find(x=>x.key===v);if(g&&g.i!==S[key]){S[key]=g.i;upd()}}
F('gd-a').addEventListener('change',()=>pick('gd-a','a'));F('gd-b').addEventListener('change',()=>pick('gd-b','b'));
F('gd-a').addEventListener('input',()=>pick('gd-a','a'));F('gd-b').addEventListener('input',()=>pick('gd-b','b'));
F('gd-swap').addEventListener('click',()=>{[S.a,S.b]=[S.b,S.a];syncForm();upd()});
F('gd-from').addEventListener('click',()=>{const s=L.sel();if(s.length>=2){S.a=s[0];S.b=s[1];syncForm();upd()}else F('gd-fromh').textContent='Select two glasses on the map first.'});
F('gd-band').innerHTML=Object.entries(BANDS).map(([k,v])=>`<option value="${k}">${v[0]}</option>`).join('');
F('gd-band').addEventListener('change',e=>{S.band=e.target.value;const b=BANDS[S.band];if(b.length>1){S.ls=b[1];S.lc=b[2];S.ll=b[3]}syncForm();upd()});
for(const k of['ls','lc','ll'])F('gd-'+k).addEventListener('input',e=>{const v=num(e.target.value);if(v>0.2&&v<20){S[k]=v;S.band='cus';F('gd-band').value='cus';upd()}});
F('gd-mode').addEventListener('change',e=>{if(e.target.value==='man'&&!S.man)toMan();S.mode=e.target.value;syncForm();upd()});
for(const k of['f','D','gap','X','t1','t2'])F('gd-'+k).addEventListener('input',e=>{const v=num(e.target.value);if(k==='X'?isFinite(v):v>0){S[k]=v;if(k==='gap'&&S.man)S.man.gap=v;upd()}});
F('gd-cfg').addEventListener('change',e=>{S.cfg=e.target.value;if(S.mode==='man')toMan(true);syncForm();upd()});
F('gd-bend').addEventListener('change',e=>{S.bend=e.target.value;if(S.bend==='free'&&R&&R.sol&&R.sol.X!=null)S.X=+R.sol.X.toFixed(3);syncForm();upd()});
F('gd-at').addEventListener('change',e=>{S.autoT=e.target.checked;if(!S.autoT&&R&&R.Sf){const el=elems(R.Sf);S.t1=+R.Sf[el[0][0]].t.toFixed(2);S.t2=+R.Sf[el[1][0]].t.toFixed(2)}syncForm();upd()});
function toMan(fromCfg){const Sf=R&&R.Sf;if(Sf&&!fromCfg){const Rs=Sf.map(s=>Math.abs(s.c)<1e-12?Infinity:+(1/s.c).toFixed(3)),e=elems(Sf);S.man={cfg:S.cfg,R:Rs,t1:+Sf[e[0][0]].t.toFixed(3),t2:+Sf[e[1][0]].t.toFixed(3),gap:Sf.length===4?Sf[1].t:S.gap}}else{const o=S.man;S.man=null;if(o&&o.R){const R4=S.cfg==='cem'?[o.R[0],o.R[1],o.R[o.R.length-1]]:[o.R[0],o.R[1],o.R[1],o.R[o.R.length-1]];S.man={cfg:S.cfg,R:R4,t1:o.t1,t2:o.t2,gap:S.gap}}}}
F('gd-edit').addEventListener('click',()=>{toMan();S.mode='man';syncForm();upd()});
F('gd-back').addEventListener('click',()=>{S.mode='des';syncForm();upd()});
F('gp-pm').addEventListener('change',e=>{S.pm=e.target.value;syncForm();save();pairs()});F('gp-sort').addEventListener('change',e=>{S.sort=e.target.value;save();pairs()});
F('gp-mdv').addEventListener('input',e=>{const v=num(e.target.value);if(v>=0){S.mdv=v;save();pairs()}});F('gp-same').addEventListener('change',e=>{S.same=e.target.checked;save();pairs()});

let started=false,pend=0;
function upd(){save();if(!started)return;render();clearTimeout(pend);pend=setTimeout(pairs,30)}
const start=()=>{if(started||$('v-glass').hidden)return;started=true;syncForm();upd()};
addEventListener('hashchange',()=>setTimeout(start,0));setTimeout(start,0);
document.addEventListener('gl-filter',()=>{if(started)pairs()});
new ResizeObserver(()=>{if(started&&R&&R.Sf){lens();curve()}}).observe($('gd-fig'));
window.GLDtest={R:()=>R,S:()=>S,bfl,efl,rtrace};
})();
