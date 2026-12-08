{
const $=id=>document.getElementById(id);
const PI=Math.PI,AS=PI/648000;
let A=AS,last='as',T={D:39.3,F:17.75,L:1.65,P:15},Om=(PI/10800)**2,lastS='am2';
try{const s=JSON.parse(localStorage.getItem('optAng1')||'null');if(s){if(isFinite(s.A))A=s.A;if(s.T)T={...T,...s.T};if(isFinite(s.Om))Om=s.Om}}catch(e){}
const save=()=>{try{localStorage.setItem('optAng1',JSON.stringify({A,T,Om}))}catch(e){}};
const fl=()=>T.F*T.D;
const num=s=>{const v=parseFloat(String(s).replace(',','.').replace(/\s/g,''));return isFinite(v)?v:NaN};
const fmt=v=>{if(!isFinite(v))return '—';if(v===0)return '0';const a=Math.abs(v);if(a>=1e-4&&a<1e9)return String(+v.toPrecision(9));const[m,e]=v.toExponential(6).split('e');return (+m)+'e'+(+e)};
const lin=f=>[a=>a/f(),x=>x*f()];
const foc=sc=>[a=>Math.abs(a)>=PI/2?NaN:fl()*Math.tan(a)/sc(),x=>Math.atan(x*sc()/fl())];
const U=[
 ['dms','Degrés, minutes, secondes','d° m′ s″','dms'],
 ['hms','Heures, minutes, secondes','h m s','hms'],
 ['rad','Radian','rad',lin(()=>1),true],
 ['mrad','Milliradian','mrad',lin(()=>1e-3)],
 ['urad','Microradian','µrad',lin(()=>1e-6)],
 ['nrad','Nanoradian','nrad',lin(()=>1e-9)],
 ['deg','Degré','°',lin(()=>PI/180),true],
 ['am','Minute d\'arc','′',lin(()=>PI/10800)],
 ['as','Seconde d\'arc','″',lin(()=>AS)],
 ['mas','Milliseconde d\'arc','mas',lin(()=>AS*1e-3)],
 ['uas','Microseconde d\'arc','µas',lin(()=>AS*1e-6)],
 ['h','Heure d\'angle','h (15°)',lin(()=>PI/12),true],
 ['ts','Seconde de temps','s (15″)',lin(()=>PI/43200)],
 ['gon','Grade','gon',lin(()=>PI/200)],
 ['tr','Tour','tr',lin(()=>2*PI)],
 ['ld','Largeur λ/D','λ/D au λ choisi',lin(()=>T.L*1e-6/T.D),true],
 ['fum','Plan focal','µm, x = f·tan α',foc(()=>1e-6)],
 ['fmm','Plan focal','mm',foc(()=>1e-3)],
 ['px','Détecteur','pixels',foc(()=>T.P*1e-6)]
];
const sexa=(v,u1,u2,u3,dec)=>{const s=v<0?'−':'',a=Math.abs(v);let d=Math.floor(a),m=Math.floor((a-d)*60),x=((a-d)*60-m)*60;x=+x.toFixed(dec);if(x>=60){x=0;m++}if(m>=60){m=0;d++}return `${s}${d}${u1} ${String(m).padStart(2,'0')}${u2} ${x.toFixed(dec).padStart(dec+3,'0')}${u3}`};
const parseSexa=s=>{const neg=/^\s*[-−]/.test(s),n=(s.match(/\d+(?:[.,]\d+)?/g)||[]).map(x=>parseFloat(x.replace(',','.')));if(!n.length)return NaN;const v=(n[0]||0)+(n[1]||0)/60+(n[2]||0)/3600;return neg?-v:v};
$('a-rows').innerHTML=U.map(u=>`<div class="ur${u[4]?' sep':''}" id="a-r-${u[0]}"><label for="a-u-${u[0]}">${u[1]}<small>${u[2]}</small></label><input type="text" inputmode="${u[3]==='dms'||u[3]==='hms'?'text':'decimal'}" id="a-u-${u[0]}" autocomplete="off" spellcheck="false"></div>`).join('');
const toVal=(u,a)=>u[3]==='dms'?sexa(a*180/PI,'°','′','″',3):u[3]==='hms'?sexa(a*12/PI,'h','m','s',4):fmt(u[3][0](a));
function rows(skip){for(const u of U){if(u[0]===skip)continue;$('a-u-'+u[0]).value=toVal(u,A)}for(const u of U)$('a-r-'+u[0]).classList.toggle('on',u[0]===last)}
for(const u of U)$('a-u-'+u[0]).addEventListener('input',e=>{const s=e.target.value;let a;if(u[3]==='dms')a=parseSexa(s)*PI/180;else if(u[3]==='hms')a=parseSexa(s)*PI/12;else a=u[3][1](num(s));if(!isFinite(a))return;A=a;last=u[0];rows(u[0]);big();save()});
for(const u of U)$('a-u-'+u[0]).addEventListener('blur',()=>rows());
function big(){$('a-big').textContent=sexa(A*180/PI,'°','′','″',3);$('a-big2').textContent=`${fmt(A)} rad · ${fmt(A/AS)}″ · ${fmt(T.F*T.D*Math.tan(A)*1e3)} mm au plan focal`}
// telescope
const TP=[['D','a-D'],['F','a-F'],['L','a-L'],['P','a-P']];
for(const[k,id]of TP){$(id).value=T[k];$(id).addEventListener('input',e=>{const v=num(e.target.value);if(v>0){T[k]=v;tel();rows();big();save()}})}
function tel(){const f=fl(),ps=1/(f*1e3)/AS,ld=T.L*1e-6/T.D/AS*1e3,ppl=T.L*T.F/T.P;
 const k=[['Focale f = F/# · D',`${fmt(+f.toPrecision(5))} m`,''],['Plate scale',`${(1/ps).toPrecision(4)} mm/″`,`${ps.toPrecision(4)} ″/mm`],['Échelle pixel',`${(ps*T.P*1e-3*1e3).toPrecision(4)} mas/px`,`pixel de ${T.P} µm`],['λ/D',`${ld.toPrecision(4)} mas`,`à λ = ${T.L} µm`],['FWHM de diffraction',`${(1.03*ld).toPrecision(4)} mas`,`1,03 λ/D · ${(1.03*T.L*T.F).toPrecision(4)} µm`],['Échantillonnage',`${ppl.toPrecision(3)} px par λ/D`,`Nyquist : pixel ≤ λF/2 = ${(T.L*T.F/2).toPrecision(4)} µm`]];
 $('a-kf').innerHTML=k.map(x=>`<div><span>${x[0]}</span><b class="num">${x[1]}</b><span>${x[2]}</span></div>`).join('')}
// solid angle
const SU=[['sr','Stéradian','sr',1],['deg2','Degré carré','deg²',(PI/180)**2],['am2','Minute d\'arc carrée','arcmin²',(PI/10800)**2],['as2','Seconde d\'arc carrée','arcsec²',AS*AS],['sky','Fraction du ciel','4π sr = 1',4*PI],['cone','Cône de même angle solide','diamètre apparent en ″',null]];
$('a-sol').innerHTML=SU.map(u=>`<div class="ur" id="a-s-${u[0]}"><label for="a-v-${u[0]}">${u[1]}<small>${u[2]}</small></label><input type="text" inputmode="decimal" id="a-v-${u[0]}" autocomplete="off"></div>`).join('');
const sv=(u,o)=>u[3]?o/u[3]:2*Math.acos(Math.max(-1,1-o/(2*PI)))/AS;
function sol(skip){for(const u of SU){if(u[0]!==skip)$('a-v-'+u[0]).value=fmt(sv(u,Om));$('a-s-'+u[0]).classList.toggle('on',u[0]===lastS)}}
for(const u of SU)$('a-v-'+u[0]).addEventListener('input',e=>{const v=num(e.target.value);if(!(v>=0))return;Om=u[3]?v*u[3]:2*PI*(1-Math.cos(v*AS/2));lastS=u[0];sol(u[0]);save()});
for(const u of SU)$('a-v-'+u[0]).addEventListener('blur',()=>sol());
$('a-ref').innerHTML=[['1 rad','57,29578° = 206 264,806″'],['1°','17,45329 mrad = 3 600″'],['1″','4,848137 µrad'],['1 mas','4,848137 nrad'],['1 µrad','0,2062648″ = 206,26 mas'],['1 s de temps','15″'],['Ciel entier','4π sr = 41 252,96 deg²'],['1 deg²','3,046174 × 10⁻⁴ sr']].map(r=>`<tr><td>${r[0]}</td><td class="r num">${r[1]}</td></tr>`).join('');
tel();rows();big();sol();
}
