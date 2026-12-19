(function(){
'use strict';
const D=DATA, NF=D.feats.length;
const COMP=['Piperine','Cmpd 1','Cmpd 2','Cmpd 3'], LV=['EC20','EC50','EC90'];
const CV={DMSO:'var(--dmso)','Piperine':'var(--pip)','Cmpd 1':'var(--c1)','Cmpd 2':'var(--c2)','Cmpd 3':'var(--c3)'};
const CONDS=D.conds, NC=CONDS.length;
const $=(s,r)=>(r||document).querySelector(s), $$=(s,r)=>Array.from((r||document).querySelectorAll(s));
const MINUS='\u2212';
const fmt=(x,d)=>{d=d===undefined?2:d;if(!Number.isFinite(x))return '\u2014';return x.toFixed(d).replace('-',MINUS)};
const sg=(x,d)=>(x>0?'+':'')+fmt(x,d===undefined?1:d);
const pc=(x,d)=>fmt(100*x,d===undefined?0:d)+'%';
const esc=s=>String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
const cname=c=>c.comp==='DMSO'?'DMSO':c.comp+' '+c.lvl;

/* ---------- data ---------- */
const ZW={}; Object.keys(D.z).forEach(w=>{ZW[w]=Float64Array.from(D.z[w])});
const FT=D.feats;
const CNT_IX=FT.findIndex(f=>f.cnt);
const SETS={
  all:{name:'Усі 108',short:'усі 108',bk:false,cnt:false},
  nobk:{name:'Без 13 Bckg',short:'без Bckg',bk:true,cnt:false},
  nocnt:{name:'Без Nuclei Count',short:'без Count',bk:false,cnt:true},
  both:{name:'Без Bckg і Count',short:'без Bckg і Count',bk:true,cnt:true}
};
const SETKEYS=Object.keys(SETS);
const maskOf=(k,extraNoBk)=>{const s=SETS[k];const a=[];for(let j=0;j<NF;j++){const f=FT[j];if((s.bk||extraNoBk)&&f.bk)continue;if(s.cnt&&f.cnt)continue;a.push(j)}return a};
const MASKS={};SETKEYS.forEach(k=>{MASKS[k]=maskOf(k)});
const S={set:'all',sel:3,dim:'o',mode:'share',tbset:'ALL',lv3:'EC90',lv4:'EC90',met4:'ratio',sort:{k:'abs',d:-1},hmrows:'c',hmscale:'log',hmbk:false};
const mk=()=>MASKS[S.set];
const med4=(a,b,c,d)=>{const s=[a,b,c,d].sort((x,y)=>x-y);return (s[1]+s[2])/2};
const PROF=CONDS.map(c=>{const p=new Float64Array(NF);const w=c.wells.map(x=>ZW[x]);for(let j=0;j<NF;j++)p[j]=med4(w[0][j],w[1][j],w[2][j],w[3][j]);return p});
const rmsOn=(v,m)=>{let s=0;for(const j of m)s+=v[j]*v[j];return Math.sqrt(s/m.length)};
const mabsOn=(v,m)=>{let s=0;for(const j of m)s+=Math.abs(v[j]);return s/m.length};
const distOn=(a,b,m)=>{let s=0;for(const j of m){const d=a[j]-b[j];s+=d*d}return Math.sqrt(s)};
const cosOn=(a,b,m)=>{let p=0,x=0,y=0;for(const j of m){p+=a[j]*b[j];x+=a[j]*a[j];y+=b[j]*b[j]}return p/Math.sqrt(x*y)};
const wellRms=(w,m)=>rmsOn(ZW[w],m);
const cIdx=(comp,lvl)=>CONDS.findIndex(c=>c.comp===comp&&c.lvl===lvl);
const spreadOf=(ci,m)=>{const w=CONDS[ci].wells;let s=0,n=0;for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){s+=distOn(ZW[w[a]],ZW[w[b]],m);n++}return s/n};
const cache={};
function memo(key,fn){if(!(key in cache))cache[key]=fn();return cache[key]}
const setSpread=()=>memo('sp'+S.set,()=>CONDS.map((c,i)=>spreadOf(i,mk())));
function bootCI(ci,m,key){return memo('bt'+key+ci,()=>{
  const w=CONDS[ci].wells.map(x=>ZW[x]);const out=[];
  for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++){
    let s=0;for(const j of m){const v=med4(w[a][j],w[b][j],w[c][j],w[d][j]);s+=v*v}out.push(Math.sqrt(s/m.length))}
  out.sort((x,y)=>x-y);return [out[Math.floor(.05*out.length)],out[Math.floor(.95*out.length)]]})}

/* ---------- ui helpers ---------- */
const tip=$('#tip');
function showTip(html,e){tip.innerHTML=html;tip.style.display='block';const r=tip.getBoundingClientRect();let x=e.clientX+14,y=e.clientY+14;if(x+r.width>innerWidth-6)x=e.clientX-r.width-12;if(y+r.height>innerHeight-6)y=e.clientY-r.height-12;tip.style.left=Math.max(4,x)+'px';tip.style.top=Math.max(4,y)+'px'}
function hideTip(){tip.style.display='none'}
function seg(el,opts,get,set,aria){el.innerHTML=opts.map(o=>`<button type="button" data-v="${esc(o[0])}" aria-pressed="${get()===o[0]}">${esc(o[1])}</button>`).join('');
  el.onclick=e=>{const b=e.target.closest('button');if(!b)return;set(b.dataset.v)}}
function marker(comp,x,y,r,extra){extra=extra||'';const f=`fill="${CV[comp]}" stroke="var(--panel)" stroke-width=".8" `+extra;
  switch(comp){
    case 'Piperine':return `<circle cx="${x}" cy="${y}" r="${r}" ${f}/>`;
    case 'Cmpd 1':return `<rect x="${x-r}" y="${y-r}" width="${2*r}" height="${2*r}" ${f}/>`;
    case 'Cmpd 2':return `<polygon points="${x},${y-r*1.2} ${x+r*1.15},${y+r*.85} ${x-r*1.15},${y+r*.85}" ${f}/>`;
    case 'Cmpd 3':return `<polygon points="${x},${y-r*1.3} ${x+r*1.2},${y} ${x},${y+r*1.3} ${x-r*1.2},${y}" ${f}/>`;
    default:return `<path d="M${x-r},${y-r}L${x+r},${y+r}M${x-r},${y+r}L${x+r},${y-r}" stroke="${CV.DMSO}" stroke-width="2" fill="none" ${extra}/>`}}
const mkSvg=(comp,r)=>`<svg width="${r*2.8}" height="${r*2.8}" viewBox="${-r*1.4} ${-r*1.4} ${r*2.8} ${r*2.8}" style="vertical-align:middle">${marker(comp,0,0,r)}</svg>`;
const condLabel=ci=>{const c=CONDS[ci];return `<span class="cn">${mkSvg(c.comp,5)} ${esc(cname(c))}</span>`};
const setName=()=>SETS[S.set].name+' ('+mk().length+' ознак)';
const WV={wv1:'ДНК',wv2:'ЕР',wv3:'ядерця',wv4:'мембрана/Гольджі',wv5:'мітохондрії'};
const FAMN={'size/shape':'розмір/форма','position/technical':'положення/технічні','intensity':'інтенсивність','background':'фон (Bckg)','texture':'текстура','count':'кількість (Count)'};
const FAMS=['size/shape','position/technical','intensity','background','texture','count'];
const tags=f=>(f.bk?'<span class="tag bk" title="Назва містить Bckg: залежить від фону">Bckg</span>':'')+(f.br?'<span class="tag rt" title="Відношення до фону: зростає, коли фон падає">ratio/фон</span>':f.ra?'<span class="tag rt" title="Відношення двох величин">ratio</span>':'')+(f.cnt?'<span class="tag ct" title="Життєздатність, не морфологія">Count</span>':'');

/* ---------- set controls ---------- */
function renderSetCtl(){$$('.setctl').forEach(el=>seg(el,SETKEYS.map(k=>[k,SETS[k].name+' ('+MASKS[k].length+')']),()=>S.set,v=>{S.set=v;renderAll()}))}

/* ---------- scheme ---------- */
function bkShare(ci){let t=0,b=0;for(let j=0;j<NF;j++){const q=PROF[ci][j]**2;t+=q;if(FT[j].bk)b+=q}return b/t}
function sepCount(lvl,m){let n=0,tot=0;const sp=setSpread();
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){const i=cIdx(COMP[a],lvl),j=cIdx(COMP[b],lvl);const r=distOn(PROF[i],PROF[j],m)/((sp[i]+sp[j])/2);tot++;if(r>1)n++}return [n,tot]}
function renderScheme(){
  const m=mk();const r=CONDS.map((c,i)=>rmsOn(PROF[i],m));
  let mx=0;for(let i=1;i<NC;i++)if(r[i]>r[mx])mx=i;
  const bk=[];for(let i=1;i<NC;i++)if(CONDS[i].lvl!=='EC20')bk.push(bkShare(i));
  const c3=[r[cIdx('Cmpd 3','EC50')],r[cIdx('Cmpd 3','EC90')]];
  const sc=LV.map(l=>sepCount(l,m));
  const cards=[
    ['1','Міра відмінності',`RMS z від DMSO: від <b>${fmt(r[0])}</b> (DMSO) до <b>${fmt(r[mx])}</b> (${esc(cname(CONDS[mx]))}). Є середнє |z| і відношення ширини.`,'s1'],
    ['2','Доза',`Piperine, Cmpd 1, Cmpd 2 ростуть; <b>Cmpd 3: EC50 ${fmt(c3[0])} &gt; EC90 ${fmt(c3[1])}</b> — немонотонна. 4 лунки поодинці.`,'s2'],
    ['3','Які ознаки',`Σz² за об’єктом/каналом/типом міри; Bckg дає <b>${pc(Math.min(...bk))}–${pc(Math.max(...bk))}</b> Σz² (EC50/EC90, 108 ознак). Окремі ознаки зі знаком.`,'s3'],
    ['4','Розділення',`Пар сполук із відношенням &gt;1: EC20 <b>${sc[0][0]}/${sc[0][1]}</b>, EC50 <b>${sc[1][0]}/${sc[1][1]}</b>, EC90 <b>${sc[2][0]}/${sc[2][1]}</b> (набір: ${esc(SETS[S.set].short)}).`,'s4'],
    ['5','Візуалізація',`Теплова карта 13 умов × 108 ознак, згрупована за об’єктом → каналом → типом міри; Bckg позначено; підказка з z.`,'s5']];
  $('#scheme').innerHTML=cards.map((c,i)=>`<a class="sc" href="#${c[3]}"><div class="n">Підзавдання ${c[0]}</div><div class="t">${c[1]}</div><div class="v">${c[2]}</div></a>`).join('<span class="arrow" aria-hidden="true">\u203A</span>');
}

/* ---------- section 1 ---------- */
function sec1(){
  const m=mk();$('#setinfo').textContent='Поточний набір: '+setName();
  let h='<table><thead><tr><th>Умова</th><th class="num">RMS z</th><th class="num">середнє |z|</th><th class="num">RMS / середнє |z|</th><th class="num">медіана |z|</th><th class="num">частка |z|&gt;2</th><th class="num" title="частка Σz² від 13 Bckg-ознак, на всіх 108">Σz² від Bckg (з 108)</th></tr></thead><tbody>';
  const R=PROF.map(p=>rmsOn(p,m));const mxr=Math.max(...R);
  let maxd=0;
  CONDS.forEach((c,i)=>{const p=PROF[i];const ma=mabsOn(p,m);const abs=m.map(j=>Math.abs(p[j])).sort((a,b)=>a-b);const md=(abs[(abs.length-1)>>1]+abs[abs.length>>1])/2;const s2=abs.filter(v=>v>2).length/abs.length;
    h+=`<tr><td>${condLabel(i)}</td><td class="num"><span class="hbar" style="width:${Math.round(110*R[i]/mxr)}px;background:${CV[c.comp]}"></span>${fmt(R[i])}</td><td class="num">${fmt(ma)}</td><td class="num">${fmt(R[i]/ma)}</td><td class="num">${fmt(md)}</td><td class="num">${pc(s2)}</td><td class="num">${i?pc(bkShare(i)):pc(bkShare(i))}</td></tr>`;
    const e=D.repo_eff[c.id];if(S.set==='all')maxd=Math.max(maxd,Math.abs(R[i]-e.rms),Math.abs(rmsOn(PROF[i],m)*Math.sqrt(m.length)-e.norm),Math.abs(md-e.med),Math.abs(s2-e.s2))});
  $('#t1').innerHTML=h+'</tbody></table>';
  let mr=0;CONDS.forEach((c,i)=>{const ref=D.ref[c.id];for(let j=0;j<NF;j++)mr=Math.max(mr,Math.abs(PROF[i][j]-ref[j]))});
  $('#chk1').textContent='Самоперевірка: макс. |профіль, перерахований тут − results/warmup/profiles.csv| = '+mr.toExponential(1)+' (z у сторінці округлено до 4 знаків)'+(S.set==='all'?'; макс. |RMS, норма, медіана|z|, частка|z|>2 − results/main/effect_measures.csv| = '+maxd.toExponential(1)+'.':'. Звірка з effect_measures.csv доступна лише для набору «усі 108».');
  // sensitivity
  let t='<table><thead><tr><th>Умова</th>'+SETKEYS.map(k=>`<th class="num">${esc(SETS[k].name)} (${MASKS[k].length})</th>`).join('')+'<th class="num">макс. зміна від «усі 108»</th></tr></thead><tbody>';
  CONDS.forEach((c,i)=>{const v=SETKEYS.map(k=>rmsOn(PROF[i],MASKS[k]));const ch=Math.max(...v.map(x=>Math.abs(x/v[0]-1)));
    t+=`<tr class="${i&&c.lvl==='EC20'&&0?'':''}"><td>${condLabel(i)}</td>${v.map((x,q)=>`<td class="num" ${SETKEYS[q]===S.set?'style="font-weight:700"':''}>${fmt(x)}</td>`).join('')}<td class="num">${pc(ch,1)}</td></tr>`});
  $('#t1b').innerHTML=t+'</tbody></table>';
}

/* ---------- section 2 ---------- */
function sec2(){
  const m=mk();$('#setinfo2').textContent='Набір: '+setName();
  const key=S.set;
  const all=[];const P=CONDS.map((c,i)=>({prof:rmsOn(PROF[i],m),ci:bootCI(i,m,key),w:c.wells.map(w=>wellRms(w,m)),cells:c.wells.map(w=>100*D.cells[w]/D.ctrl_cells)}));
  P.forEach(p=>{all.push(p.prof,p.ci[1],...p.w)});
  const gmax=Math.max(...all);
  const nice=v=>{const s=[5,10,15,20,25,30,40,50];return s.find(x=>x>=v)||Math.ceil(v/10)*10};
  const showCI=$('#c2ci').checked,shared=$('#c2sh').checked,lab=$('#c2lab').checked;
  const W=250,H=346,L=36,R=34,T=26,B1=T+190,B2=B1+34,B3=B2+60;
  let html='';
  COMP.forEach(comp=>{
    const idx=LV.map(l=>cIdx(comp,l));
    const mxl=shared?gmax:Math.max(...idx.flatMap(i=>[P[i].prof,P[i].ci[1],...P[i].w]));
    const ym=nice(mxl*1.04);const y=v=>B1-(v/ym)*(B1-T);const x=k=>L+(W-L-R)*(k+.5)/3;
    const mono=P[idx[0]].prof<=P[idx[1]].prof&&P[idx[1]].prof<=P[idx[2]].prof;
    let s=`<svg viewBox="0 0 ${W} ${H}" style="width:100%;height:auto" role="img" aria-label="Доза-ефект ${comp}"><text x="${L}" y="14" font-weight="650" font-size="13">${esc(comp)}</text><text x="${W-2}" y="14" font-size="11" text-anchor="end" class="mut" style="fill:${mono?'var(--muted)':'var(--warn)'};font-weight:${mono?400:700}">${mono?'монотонна: так':'монотонна: НІ'}</text>`;
    const step=ym<=10?2:ym<=25?5:10;
    for(let v=0;v<=ym;v+=step){s+=`<line x1="${L}" x2="${W-2}" y1="${y(v)}" y2="${y(v)}" class="ax"/><text x="${L-4}" y="${y(v)+3.5}" font-size="10" text-anchor="end" class="mut">${v}</text>`}
    // DMSO well band
    const dm=P[0].w.reduce((a,b)=>a+b)/4;
    s+=`<line x1="${L}" x2="${W-2}" y1="${y(dm)}" y2="${y(dm)}" stroke="var(--dmso)" stroke-dasharray="4 3"/><text x="${W-2}" y="${y(dm)-3}" font-size="9.5" text-anchor="end" class="mut">DMSO, лунки ≈${fmt(dm,1)}</text>`;
    s+=`<text x="10" y="${(T+B1)/2}" font-size="10.5" class="mut" transform="rotate(-90 10 ${(T+B1)/2})" text-anchor="middle">RMS z</text>`;
    idx.forEach((i,k)=>{const p=P[i],cx=x(k);
      if(showCI)s+=`<g stroke="var(--ink)" stroke-width="1.3"><line x1="${cx}" x2="${cx}" y1="${y(p.ci[0])}" y2="${y(p.ci[1])}"/><line x1="${cx-6}" x2="${cx+6}" y1="${y(p.ci[0])}" y2="${y(p.ci[0])}"/><line x1="${cx-6}" x2="${cx+6}" y1="${y(p.ci[1])}" y2="${y(p.ci[1])}"/></g>`;
      s+=`<line x1="${cx-20}" x2="${cx+20}" y1="${y(p.prof)}" y2="${y(p.prof)}" stroke="var(--ink)" stroke-width="3"/><text x="${cx+22}" y="${y(p.prof)+4}" font-size="11" font-weight="650" style="font-family:var(--mono)">${fmt(p.prof)}</text>`;
      const md=[...p.w].sort((a,b)=>a-b);const medw=(md[1]+md[2])/2;
      p.w.forEach((v,q)=>{const px=cx-15+q*10;
        s+=`<g class="pt" data-i="${i}" data-q="${q}">${marker(comp,px,y(v),4.6)}<rect x="${px-6}" y="${y(v)-7}" width="12" height="14" fill="transparent"/></g>`;
        if(lab&&v>1.5*medw)s+=`<text x="${px}" y="${y(v)-8}" font-size="10" text-anchor="middle" font-weight="650">${CONDS[i].wells[q]}</text>`});
      // cells strip
      const cy=v=>B3-(Math.min(v,130)/130)*(B3-B2-8);
      p.cells.forEach((v,q)=>{const px=cx-15+q*10;s+=`<g class="pt" data-i="${i}" data-q="${q}">${marker(comp,px,cy(v),3.6,'fill-opacity=".8"')}<rect x="${px-6}" y="${cy(v)-6}" width="12" height="12" fill="transparent"/></g>`});
      s+=`<text x="${cx}" y="${B3+14}" font-size="11.5" text-anchor="middle" font-weight="600">${LV[k]}</text>`;
    });
    // cell strip axis
    const cy2=v=>B3-(v/130)*(B3-B2-8);
    [0,50,100].forEach(v=>{s+=`<line x1="${L}" x2="${W-2}" y1="${cy2(v)}" y2="${cy2(v)}" class="ax" ${v===100?'stroke-dasharray="3 3"':''}/><text x="${L-4}" y="${cy2(v)+3.5}" font-size="9.5" text-anchor="end" class="mut">${v}</text>`});
    s+=`<text x="${L}" y="${B2-2}" font-size="10" class="mut">клітин, % від DMSO</text>`;
    s+=`<text x="${(L+W-R)/2}" y="${H-3}" font-size="10" text-anchor="middle" class="mut">рівень ефекту (категорії, не мкМ)</text></svg>`;
    html+=`<div>${s}</div>`;
  });
  const el=$('#p2');el.innerHTML=html;
  el.onmousemove=e=>{const g=e.target.closest('.pt');if(!g){hideTip();return}const i=+g.dataset.i,q=+g.dataset.q,w=CONDS[i].wells[q];
    showTip(`<b>${esc(cname(CONDS[i]))}, лунка ${w}</b><br>RMS лунки: ${fmt(P[i].w[q])}<br>клітин: ${D.cells[w]} (${fmt(P[i].cells[q],0)}% від DMSO)<br>RMS профілю умови: ${fmt(P[i].prof)}${showCI?'; 90% інтервал '+fmt(P[i].ci[0])+'–'+fmt(P[i].ci[1]):''}`,e)};
  el.onmouseleave=hideTip;
  $('#lg2').innerHTML=COMP.map(c=>`<span>${mkSvg(c,5)} ${c}</span>`).join('')+'<span><svg width="30" height="10"><line x1="2" x2="28" y1="5" y2="5" stroke="var(--ink)" stroke-width="3"/></svg> RMS медіанного профілю умови</span><span><svg width="14" height="14"><g stroke="var(--ink)"><line x1="7" x2="7" y1="1" y2="13"/><line x1="3" x2="11" y1="1" y2="1"/><line x1="3" x2="11" y1="13" y2="13"/></g></svg> 90% bootstrap</span><span class="small">RMS лунки вищий за RMS профілю на шумову складову: у DMSO ≈0.9 проти 0.22.</span>';
  // table
  let t='<table><thead><tr><th>Умова</th><th class="num">RMS профілю</th><th class="num">90% bootstrap</th><th class="num">RMS 4 лунок</th><th class="num">клітин, % DMSO</th></tr></thead><tbody>';
  CONDS.forEach((c,i)=>{const p=P[i];t+=`<tr><td>${condLabel(i)}</td><td class="num">${fmt(p.prof)}</td><td class="num">${fmt(p.ci[0])}–${fmt(p.ci[1])}</td><td class="num">${p.w.map(v=>fmt(v,1)).join(' / ')}</td><td class="num">${p.cells.map(v=>fmt(v,0)).join(' / ')}</td></tr>`});
  $('#t2').innerHTML=t+'</tbody></table>';
  // cmpd3
  let u='<table><thead><tr><th>Лунка</th><th>Умова</th><th class="num">RMS</th><th class="num">клітин</th><th class="num">% DMSO</th><th class="num">r з медіаною EC50†</th></tr></thead><tbody>';
  const e50=PROF[cIdx('Cmpd 3','EC50')];
  ['EC50','EC90'].forEach(l=>{const i=cIdx('Cmpd 3',l);CONDS[i].wells.forEach((w,q)=>{
    let ma=0,mb=0;for(const j of m){ma+=ZW[w][j];mb+=e50[j]}ma/=m.length;mb/=m.length;let sab=0,saa=0,sbb=0;for(const j of m){const a=ZW[w][j]-ma,b=e50[j]-mb;sab+=a*b;saa+=a*a;sbb+=b*b}
    u+=`<tr><td class="mono">${w}</td><td>${l}</td><td class="num">${fmt(P[i].w[q],1)}</td><td class="num">${D.cells[w]}</td><td class="num">${fmt(P[i].cells[q],0)}</td><td class="num">${fmt(sab/Math.sqrt(saa*sbb),2)}</td></tr>`})});
  $('#t2c3').innerHTML=u+'</tbody></table>';
  $('#n2c3').innerHTML='† Pearson між z лунки та медіанним профілем Cmpd 3 EC50 (на поточному наборі ознак); в EC90 напрям подібний (≈0.83–0.85), а амплітуда менша — окрім L5.';
}

/* ---------- section 3 ---------- */
const DIMS={o:{name:'Об’єкт',key:f=>f.o,groups:['Nuclei','Cells','Organelles']},
  c:{name:'Канал',key:f=>f.c,groups:['wv1','wv2','wv3','wv4','wv5']},
  oc:{name:'Об’єкт × канал',key:f=>f.o+' '+f.c,groups:['Nuclei wv1','Nuclei wv2','Nuclei wv3','Nuclei wv5','Cells wv2','Cells wv3','Cells wv4','Cells wv5','Organelles wv4']},
  fam:{name:'Тип міри',key:f=>f.fam,groups:FAMS}};
function groupStats(ci,m,dim){const g={};DIMS[dim].groups.forEach(k=>g[k]={ss:0,n:0});let tot=0;
  for(const j of m){const f=FT[j];const k=DIMS[dim].key(f);const q=PROF[ci][j]**2;g[k].ss+=q;g[k].n++;tot+=q}
  Object.values(g).forEach(o=>{o.sh=tot?o.ss/tot:0;o.ex=o.n/m.length;o.en=o.ex?o.sh/o.ex:0});return g}
function sec3matrix(){
  const m=mk();const mnb=maskOf(S.set,true);$('#setinfo3').textContent='Основний набір: '+setName()+'; дрібніше — той самий без Bckg ('+mnb.length+')';
  const dim=S.dim,groups=DIMS[dim].groups;const val=o=>S.mode==='share'?o.sh:o.en;
  const bothSame=m.length===mnb.length;
  const g0=groupStats(0,m,dim);
  let h=`<table class="mtx"><thead><tr><th style="text-align:left">Умова</th>${groups.map(k=>{const lab=dim==='c'?`${k}<br><span class="small">${WV[k]}</span>`:dim==='fam'?FAMN[k]:k;return `<th>${lab}<br><span class="small">n=${g0[k].n}</span></th>`}).join('')}</tr></thead><tbody>`;
  let flips=0,fl=[];
  for(let i=1;i<NC;i++){const a=groupStats(i,m,dim),b=groupStats(i,mnb,dim);
    const top=k=>groups.reduce((q,x)=>val(k[x])>val(k[q])?x:q,groups[0]);const ta=top(a),tb=top(b);if(ta!==tb){flips++;fl.push(cname(CONDS[i]))}
    const mxv=Math.max(...groups.map(k=>val(a[k])));
    h+=`<tr class="${i===S.sel?'sel':''}" data-ci="${i}" style="cursor:pointer"><td style="text-align:left;font-family:var(--font)" class="cn">${condLabel(i)}</td>`+groups.map(k=>{const v=val(a[k]),v2=val(b[k]);const isTop=k===ta;
      const bg=`background:color-mix(in srgb,var(--accent) ${Math.round(45*v/(mxv||1))}%,transparent)`;
      const txt=a[k].n===0?'\u2014':(S.mode==='share'?pc(v):fmt(v,2)+'\u00d7');const t2=a[k].n===0||bothSame?'':`<br><span class="small">без Bckg: ${b[k].n===0?'\u2014':(S.mode==='share'?pc(v2):fmt(v2,2)+'\u00d7')}</span>`;
      return `<td style="${bg};${isTop?'font-weight:800;outline:2px solid var(--accent);outline-offset:-2px':''}">${isTop?'\u25B2 ':''}${txt}${t2}</td>`}).join('')+'</tr>';}
  $('#m3').innerHTML=h+'</tbody></table>';
  $('#m3').onclick=e=>{const tr=e.target.closest('tr[data-ci]');if(tr){S.sel=+tr.dataset.ci;$('#cond3').value=S.sel;sec3matrix();sec3table()}};
  $('#f3').innerHTML=bothSame?'Поточний набір уже без Bckg, тож дрібних чисел немає.':`Після виключення 13 Bckg найвища група (${DIMS[dim].name}) змінюється у <b>${flips} із 12</b> умов${flips?': '+fl.map(esc).join(', '):''}. «Збагачення» ≈1× — група дає стільки Σz², скільки очікуємо за її розміром. Клацніть рядок, щоб вибрати умову для таблиці ознак нижче.`;
}
function sec3tb(){
  const rows=D.tiebreak.filter(r=>r[0]===S.tbset);const dims=['object','channel','objchan','family'];
  const keys=[];rows.forEach(r=>{const k=r[2]+'|'+r[1];if(!keys.includes(k))keys.push(k)});
  let h=`<table><thead><tr><th>Умова</th>${['Об’єкт','Канал','Об’єкт×канал','Тип міри'].map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>`;
  keys.forEach(k=>{const [c,l]=k.split('|');h+=`<tr><td class="cn">${mkSvg(c,5)} ${c} ${l}</td>`+dims.map(d=>{const r=rows.find(x=>x[2]===c&&x[1]===l&&x[3]===d);const f=r[5]/r[6];return `<td>${esc(r[4])}: <b class="${f>=.8?'ok':'bad'}">${r[5]}/${r[6]}</b></td>`}).join('')+'</tr>'});
  $('#tb3').innerHTML=h+'</tbody></table><p class="small">«група: n/32» — у скількох із 32 порядків відбору найвища група лишається тією самою (зелений ≥80%, помаранчевий &lt;80%). EC20 команда цим не перевіряла.</p>';
}
function sec3table(){
  const m=mk();const inSet=new Set(m);const ci=S.sel;const p=PROF[ci];
  let tot=0;for(const j of m)tot+=p[j]*p[j];
  const fo=$('#fo').value,fc=$('#fc').value,ff=$('#ff').value,fb=$('#fb').value,fz=+$('#fz').value||0,fs=$('#fs').value.toLowerCase().trim();
  let rows=[];for(let j=0;j<NF;j++){const f=FT[j];
    if(fo&&f.o!==fo)continue;if(fc&&f.c!==fc)continue;if(ff&&f.fam!==ff)continue;
    if(fb==='bk'&&!f.bk)continue;if(fb==='nobk'&&f.bk)continue;if(fb==='ra'&&!f.ra)continue;if(fb==='br'&&!f.br)continue;
    if(Math.abs(p[j])<fz)continue;if(fs&&!f.n.toLowerCase().includes(fs))continue;
    rows.push({j,f,z:p[j],abs:Math.abs(p[j]),sh:inSet.has(j)?p[j]*p[j]/tot:NaN,w:CONDS[ci].wells.map(w=>ZW[w][j]),inS:inSet.has(j)})}
  const k=S.sort.k,d=S.sort.d;
  rows.sort((a,b)=>{let r;if(k==='name')r=a.f.n.localeCompare(b.f.n);else if(k==='z')r=a.z-b.z;else if(k==='sh')r=(a.sh||0)-(b.sh||0);else r=a.abs-b.abs;return (r||a.j-b.j)*d});
  const mxz=Math.max(1e-9,...rows.map(r=>r.abs));
  const ar=kk=>S.sort.k===kk?(S.sort.d<0?' \u25BC':' \u25B2'):'';
  let h=`<thead><tr><th class="sortable" data-k="name">Ознака${ar('name')}</th><th>Об’єкт · канал</th><th>Тип</th><th>Прапорці</th><th class="sortable num" data-k="z">z (медіана 4 лунок)${ar('z')}</th><th class="sortable num" data-k="abs">|z|${ar('abs')}</th><th class="sortable num" data-k="sh" title="частка Σz² профілю на поточному наборі">частка Σz²${ar('sh')}</th><th>лунки (z)</th></tr></thead><tbody>`;
  rows.forEach(r=>{const f=r.f;const wm=Math.max(1e-9,...r.w.map(Math.abs));const bw=Math.round(80*r.abs/mxz);
    const col=r.z<0?'var(--neg)':'var(--pos)';
    const dots=r.w.map((v,q)=>{const x=45+45*v/wm;return `<circle cx="${x}" cy="8" r="3" fill="${col}" stroke="var(--panel)"/>`}).join('');
    h+=`<tr class="${r.inS?'':'dim'}" title="${r.inS?'':'поза поточним набором ознак'}"><td>${esc(f.n)}</td><td class="cn">${f.o} ${f.c}</td><td class="cn">${FAMN[f.fam]}</td><td>${tags(f)}${r.inS?'':'<span class="tag">поза набором</span>'}</td>`+
      `<td class="num"><span class="hbar" style="width:${bw}px;background:${col};margin-left:${r.z<0?0:0}px"></span><b>${r.z<0?MINUS:'+'}</b> ${fmt(Math.abs(r.z),2)}</td><td class="num">${fmt(r.abs,2)}</td><td class="num">${r.inS?pc(r.sh,1):'\u2014'}</td>`+
      `<td><svg width="90" height="16" aria-label="z лунок: ${r.w.map(v=>fmt(v,1)).join(', ')}"><title>${r.w.map((v,q)=>CONDS[ci].wells[q]+': '+fmt(v,1)).join('; ')}</title><line x1="45" x2="45" y1="0" y2="16" class="ax"/>${dots}</svg></td></tr>`});
  $('#t3').innerHTML=h+'</tbody>';
  $('#fcnt').innerHTML=`Умова: <b>${esc(cname(CONDS[ci]))}</b> · показано ${rows.length} із ${NF} ознак · у поточному наборі ${m.length}; Bckg-похідних серед показаних: ${rows.filter(r=>r.f.bk).length}.`;
  $$('#t3 th.sortable').forEach(th=>th.onclick=()=>{const kk=th.dataset.k;if(S.sort.k===kk)S.sort.d*=-1;else S.sort={k:kk,d:kk==='name'?1:-1};sec3table()});
}
function sec3core(){
  const lv=S.lv3;const nb=MASKS.nobk;const ps=COMP.map(c=>PROF[cIdx(c,lv)]);
  const core=nb.filter(j=>{const v=ps.map(p=>p[j]);return v.every(x=>Math.abs(x)>=2)&&(v.every(x=>x>0)||v.every(x=>x<0))}).sort((a,b)=>Math.min(...ps.map(p=>Math.abs(p[b])))-Math.min(...ps.map(p=>Math.abs(p[a]))));
  const spec={};COMP.forEach((c,q)=>{const top=nb.slice().sort((a,b)=>Math.abs(ps[q][b])-Math.abs(ps[q][a])||a-b).slice(0,20);
    spec[c]=top.filter(j=>COMP.filter((o,r)=>r!==q).filter(o=>{const v=ps[COMP.indexOf(o)][j];return Math.abs(v)<1||v*ps[q][j]<0}).length>=2)});
  const row=(j,tag)=>`<tr><td>${esc(FT[j].n)}</td><td>${tag}</td><td>${tags(FT[j])}</td>${ps.map(p=>`<td class="num">${sg(p[j],1)}</td>`).join('')}</tr>`;
  let h=`<table><thead><tr><th>Ознака</th><th>Клас</th><th>Прапорці</th>${COMP.map(c=>`<th class="num">${c}</th>`).join('')}</tr></thead><tbody>`;
  core.forEach(j=>h+=row(j,'ядро (усі 4)'));
  COMP.forEach(c=>spec[c].forEach(j=>h+=row(j,'специфічна: '+c)));
  $('#core3').innerHTML=`<p class="small">${lv}: ядро — <b>${core.length}</b> ознак; специфічних: ${COMP.map(c=>c+' '+spec[c].length).join(', ')}.</p><div class="scroll" style="max-height:340px">${h}</tbody></table></div>`;
  return {core,spec};
}

/* ---------- section 4 ---------- */
function pairInfo(i,j,m,sp){const dist=distOn(PROF[i],PROF[j],m);const w=(sp[i]+sp[j])/2;return {dist,w,ratio:dist/w,cos:cosOn(PROF[i],PROF[j],m)}}
function sec4(){
  const m=mk();const sp=setSpread();$('#setinfo4').textContent='Набір: '+setName();
  const lv=S.lv4;let h='<table><thead><tr><th>Пара (рівень '+lv+')</th><th class="num">відстань між профілями</th><th class="num">середній розкид повторів</th><th class="num">відношення</th><th>шкала відношення (риска = 1)</th><th class="num">косинус</th><th>висновок</th></tr></thead><tbody>';
  let nsep=0,maxd=0;
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){const i=cIdx(COMP[a],lv),j=cIdx(COMP[b],lv);const r=pairInfo(i,j,m,sp);if(r.ratio>1)nsep++;
    if(S.set==='all'){const rs=D.repo_sep.find(x=>(x[0]===CONDS[i].id&&x[1]===CONDS[j].id)||(x[0]===CONDS[j].id&&x[1]===CONDS[i].id));maxd=Math.max(maxd,Math.abs(rs[4]-r.ratio),Math.abs(rs[2]-r.dist))}
    const bw=Math.min(240,r.ratio*40);
    h+=`<tr><td class="cn">${mkSvg(COMP[a],5)} ${COMP[a]} vs ${mkSvg(COMP[b],5)} ${COMP[b]}</td><td class="num">${fmt(r.dist,1)}</td><td class="num">${fmt(r.w,1)}</td><td class="num"><b>${fmt(r.ratio,2)}</b></td><td><svg width="250" height="14"><rect x="0" y="3" width="${bw}" height="8" fill="${r.ratio>1?'var(--accent)':'var(--warn)'}"/><line x1="40" x2="40" y1="0" y2="14" stroke="var(--ink)" stroke-width="1.5"/></svg></td><td class="num">${lv==='EC20'?'<span class="small" title="напрямок на EC20 ненадійний">'+fmt(r.cos,2)+'*</span>':fmt(r.cos,2)}</td><td>${r.ratio>1?'<span class="ok">\u2714 розділені</span>':'<span class="bad">\u2716 не розділені</span>'}</td></tr>`}
  $('#t4').innerHTML=`<p><b>${lv}: ${nsep} із 6 пар розділені</b> (відношення &gt; 1).</p>`+h+'</tbody></table>'+(lv==='EC20'?'<p class="small">* Для EC20 косинус не інтерпретуємо: напрямок профілю там ненадійний (див. таблицю праворуч).</p>':'');
  $('#chk4').textContent=S.set==='all'?'Самоперевірка: макс. |відстань, відношення − results/main/condition_separation.csv| для цих пар = '+maxd.toExponential(1)+'.':'Звірка з condition_separation.csv доступна лише для набору «усі 108».';
  // matrix
  const met=S.met4;let g='<table class="mtx"><thead><tr><th></th>'+CONDS.map((c,i)=>`<th title="${esc(cname(c))}">${mkSvg(c.comp,4)}<br>${c.comp==='DMSO'?'DMSO':esc(c.comp.replace('Cmpd ','C')+' '+c.lvl.slice(2))}</th>`).join('')+'</tr></thead><tbody>';
  const mxr=8;
  CONDS.forEach((c,i)=>{g+=`<tr><th style="text-align:left;white-space:nowrap">${mkSvg(c.comp,4)} ${esc(cname(c))}</th>`;
    CONDS.forEach((c2,j)=>{if(i===j){g+='<td>\u2014</td>';return}
      const r=pairInfo(i,j,m,sp);let v,txt,bg='',cls='';
      if(met==='ratio'){v=r.ratio;txt=fmt(v,2);bg=`background:color-mix(in srgb,var(--accent) ${Math.round(55*Math.min(v,mxr)/mxr)}%,transparent)`;if(v<=1)cls='no'}
      else if(met==='dist'){v=r.dist;txt=fmt(v,0);bg=`background:color-mix(in srgb,var(--accent) ${Math.round(55*Math.min(v,250)/250)}%,transparent)`}
      else{if(i===0||j===0){g+='<td class="small" title="косинус до DMSO не визначений">n/a</td>';return}v=r.cos;txt=fmt(v,2);bg=`background:color-mix(in srgb,var(--${v>=0?'accent':'warn'}) ${Math.round(55*Math.abs(v))}%,transparent)`;if(c.lvl==='EC20'||c2.lvl==='EC20')cls='no'}
      const same=c.lvl===c2.lvl&&c.comp!==c2.comp&&c.comp!=='DMSO'&&c2.comp!=='DMSO';
      g+=`<td class="${cls}" style="${bg};${same&&c.lvl===lv?'font-weight:800':''}" title="${esc(cname(c))} — ${esc(cname(c2))}: відстань ${fmt(r.dist,1)}, розкид ${fmt(r.w,1)}, відношення ${fmt(r.ratio,2)}, косинус ${fmt(r.cos,2)}">${txt}</td>`});g+='</tr>'});
  $('#mx4').innerHTML=g+'</tbody></table>'+(met==='cos'?'<p class="small">Для косинуса пунктирна рамка = умова EC20 (напрямок ненадійний). До DMSO косинус не визначений. Жирним — пари сполук на вибраному рівні.</p>':'<p class="small">Жирним — пари різних сполук на вибраному рівні.</p>');
  // spread
  const mxs=Math.max(...sp);let s='<table><thead><tr><th>Умова</th><th class="num">розкид 4 лунок</th></tr></thead><tbody>';
  CONDS.forEach((c,i)=>{s+=`<tr><td>${condLabel(i)}</td><td class="num"><span class="hbar" style="width:${Math.round(110*sp[i]/mxs)}px;background:${CV[c.comp]}"></span>${fmt(sp[i],1)}</td></tr>`});
  $('#sp4').innerHTML=s+'</tbody></table><p class="small">Середня попарна евклідова відстань між z-векторами 4 лунок (6 пар); та сама одиниця, що й відстань між профілями. Розкид Cmpd 1 EC20, Cmpd 2 EC20 і Cmpd 3 EC50 найбільший.</p>';
  // reliability
  const nStable=Object.values(D.dropout).reduce((a,v)=>a+v.filter(x=>x[1]).length,0),nTot=Object.values(D.dropout).reduce((a,v)=>a+v.length,0);
  const unst=Object.entries(D.dropout).filter(([k,v])=>v.some(x=>!x[1])).map(([k,v])=>k+' ('+v.filter(x=>!x[1]).map(x=>x[0]).join(', ')+')');
  let r='<p class="small"><b>Вилучення однієї лунки</b> (для кожної з 52 лунок профіль умови з 3 решти; чи лишається найближча умова тією самою): <b>'+nStable+' із '+nTot+'</b> стабільні. Нестабільні: '+esc(unst.join('; '))+'.</p>';
  r+='<p class="small"><b>Стеля косинуса</b> між двома половинами лунок (2+2):</p><table><thead><tr><th>Умова</th><th class="num">усі 108</th><th class="num">без Bckg</th><th class="num">без Bckg і Count</th></tr></thead><tbody>'+D.split_half.map(x=>`<tr class="${x[1]==='EC20'?'dim':''}"><td>${x[0]} ${x[1]}</td><td class="num">${fmt(x[2],2)}</td><td class="num">${fmt(x[3],2)}</td><td class="num">${fmt(x[4],2)}</td></tr>`).join('')+'</tbody></table><p class="small">Для EC20 стеля нижча за 0.9 (подекуди ≈0): напрямок профілю там — шум; косинус між сполуками на EC20 не показує схожості.</p>';
  $('#rel4').innerHTML=r;
}

/* ---------- section 5: heatmap ---------- */
const GROUPS=[];(function(){let prev=null;FT.forEach((f,j)=>{const g=f.cnt?'Count':f.o+' '+f.c;if(g!==prev){GROUPS.push({g,s:j,e:j});prev=g}else GROUPS[GROUPS.length-1].e=j})})();
const FAMCOL={'size/shape':'#8e8e8e','position/technical':'#c9c9c9','intensity':'#555','background':'#000','texture':'#b3b3b3','count':'#444'};
let HM={};
function colorOf(z){
  let t;const sc=S.hmscale;
  if(sc==='log')t=Math.sign(z)*Math.log1p(Math.abs(z))/Math.log1p(40);else{const c=sc==='l40'?40:sc==='l10'?10:3;t=z/c}
  const a=Math.min(1,Math.abs(t));const base=t<0?[31,95,168]:[217,84,30];
  const r=Math.round(255+(base[0]-255)*a),g=Math.round(255+(base[1]-255)*a),b=Math.round(255+(base[2]-255)*a);return `rgb(${r},${g},${b})`}
const clipOf=()=>S.hmscale==='log'||S.hmscale==='l40'?40:S.hmscale==='l10'?10:3;
function sec5(){
  const m=mk();const byW=S.hmrows==='w';
  const rows=[];
  if(!byW)CONDS.forEach((c,i)=>rows.push({lab:cname(c),comp:c.comp,v:PROF[i],ci:i,rms:rmsOn(PROF[i],m),wr:c.wells.map(w=>wellRms(w,m)),cells:c.wells.map(w=>100*D.cells[w]/D.ctrl_cells)}));
  else CONDS.forEach((c,i)=>c.wells.forEach(w=>rows.push({lab:w+' · '+cname(c),comp:c.comp,v:ZW[w],ci:i,rms:wellRms(w,m),wr:[],cells:[100*D.cells[w]/D.ctrl_cells],w})));
  const LBL=byW?150:112,cw=7.8,gg=5,rh=byW?8.4:15,top=58,gapC=byW?3:5;
  // column x
  const cx=[];let x=LBL;let prevg=null;GROUPS.forEach(G=>{if(prevg!==null)x+=gg;for(let j=G.s;j<=G.e;j++){cx[j]=x;x+=cw}G.x0=cx[G.s];G.x1=x;prevg=G.g});
  const gridW=x;const RP=gridW+14;const rpW=byW?100:176;const W=RP+rpW;
  // row y
  const ry=[];let y=top;let prevc=-1;rows.forEach((r,k)=>{if(r.ci!==prevc&&k>0)y+=gapC;prevc=r.ci;ry[k]=y;y+=rh});
  const H=y+8;const clip=clipOf();
  let s='';
  // headers
  GROUPS.forEach(G=>{const w=G.x1-G.x0;const nm=G.g==='Count'?'Count':G.g;s+=`<text x="${G.x0+w/2}" y="12" font-size="${w<50?8.5:10}" text-anchor="middle" font-weight="600">${esc(nm.replace('Organelles','Organ.'))}</text><line x1="${G.x0}" x2="${G.x1}" y1="16" y2="16" stroke="#555" stroke-width="1"/>`});
  s+=`<text x="${LBL-4}" y="${24+5}" font-size="9" text-anchor="end" class="mut">тип міри</text><text x="${LBL-4}" y="${34+6}" font-size="9" text-anchor="end" class="mut">Bckg ◆=ratio</text>`;
  FT.forEach((f,j)=>{s+=`<rect x="${cx[j]}" y="21" width="${cw-.6}" height="9" fill="${FAMCOL[f.fam]}"><title>${esc(FAMN[f.fam])}</title></rect>`;
    if(f.bk)s+=`<rect x="${cx[j]}" y="32" width="${cw-.6}" height="9" fill="#000"/>`;
    if(f.br)s+=`<polygon points="${cx[j]+cw/2-.3},33.2 ${cx[j]+cw-1.2},36.5 ${cx[j]+cw/2-.3},39.8 ${cx[j]+.6},36.5" fill="#fff"/>`;
    else if(f.ra)s+=`<circle cx="${cx[j]+cw/2-.3}" cy="${f.bk?36.5:36.5}" r="1.5" fill="none" stroke="#000" stroke-width=".8"/>`});
  // cells
  let cells='';const dim=$('#hmbk').checked;
  rows.forEach((r,k)=>{
    s+=`<g>${r.comp==='DMSO'?'':''}<text x="${LBL-6}" y="${ry[k]+rh*.72}" font-size="${byW?7.5:10.5}" text-anchor="end">${esc(r.lab)}</text></g>`;
    s+=marker(r.comp,6,ry[k]+rh/2,byW?2.4:3.6);
    for(let j=0;j<NF;j++){const z=r.v[j];const f=FT[j];const fade=dim&&!f.bk?' opacity=".28"':'';
      cells+=`<rect x="${cx[j]}" y="${ry[k]}" width="${cw-.4}" height="${rh-.8}" fill="${colorOf(z)}" data-r="${k}" data-c="${j}"${fade}/>`;
      if(Math.abs(z)>clip)cells+=`<circle cx="${cx[j]+cw/2-.2}" cy="${ry[k]+rh/2-.4}" r="${byW?1.1:1.6}" fill="#fff" stroke="#000" stroke-width=".4" pointer-events="none"/>`}
  });
  s+=cells;
  // right panel
  const rmax=Math.max(...rows.map(r=>Math.max(r.rms,...r.wr)))*1.02;
  s+=`<text x="${RP}" y="30" font-size="9.5" class="mut">RMS z (${esc(SETS[S.set].short)})</text>`+(byW?`<text x="${RP}" y="42" font-size="9" class="mut">· клітин, % DMSO</text>`:`<text x="${RP}" y="42" font-size="9" class="mut">точки — лунки, риска — профіль</text><text x="${RP+98}" y="54" font-size="9" class="mut">клітин, % DMSO</text>`);
  rows.forEach((r,k)=>{const yy=ry[k]+rh/2;const bw=(r.rms/rmax)*(byW?60:70);
    s+=`<rect x="${RP}" y="${ry[k]+rh*.2}" width="${bw}" height="${rh*.6}" fill="${CV[r.comp]}" opacity="${byW?.9:.45}"/>`;
    if(!byW){r.wr.forEach(v=>{s+=`<circle cx="${RP+(v/rmax)*70}" cy="${yy}" r="1.9" fill="${CV[r.comp]}" stroke="#fff" stroke-width=".5"/>`});s+=`<line x1="${RP+bw}" x2="${RP+bw}" y1="${ry[k]+1}" y2="${ry[k]+rh-1}" stroke="#000" stroke-width="1.6"/>`;
      s+=`<text x="${RP+98}" y="${yy+3.5}" font-size="9.5" font-family="var(--mono)">${r.cells.map(v=>fmt(v,0)).join(' ')}</text>`}
    else s+=`<text x="${RP+64}" y="${yy+2.8}" font-size="7" font-family="var(--mono)">${fmt(r.rms,1)} · ${fmt(r.cells[0],0)}%</text>`});
  const cur=`<rect id="hmcur" x="0" y="0" width="${cw+1}" height="${rh+.4}" fill="none" stroke="#000" stroke-width="1.6" style="display:none" pointer-events="none"/>`;
  const svg=$('#hm');svg.setAttribute('viewBox',`0 0 ${W} ${H}`);svg.innerHTML=s+cur;
  HM={rows,cx,rh,cw,ry,k:0,j:1};
  $('#hmread').textContent='Наведіть курсор на комірку або натисніть Tab і стрілки.';
  // legend
  const tk=[-40,-10,-3,-1,0,1,3,10,40].filter(v=>Math.abs(v)<=clip||v===0);const N=41;let L='<svg width="380" height="40" role="img" aria-label="Кольорова шкала z">';
  for(let q=0;q<N;q++){const t=-1+2*q/(N-1);const z=S.hmscale==='log'?Math.sign(t)*(Math.expm1(Math.abs(t)*Math.log1p(40))):t*clip;L+=`<rect x="${22+q*8}" y="2" width="8" height="12" fill="${colorOf(z)}"/>`}
  tk.forEach(v=>{const t=S.hmscale==='log'?Math.sign(v)*Math.log1p(Math.abs(v))/Math.log1p(40):v/clip;const xx=22+(t+1)/2*328;L+=`<line x1="${xx}" x2="${xx}" y1="14" y2="19" stroke="#888"/><text x="${xx}" y="30" font-size="10" text-anchor="middle">${v<0?MINUS+Math.abs(v):v}</text>`});
  L+='</svg>';
  $('#hmleg').innerHTML=L+`<span><b>Шкала:</b> ${S.hmscale==='log'?'signed-log, t = sign(z)·log(1+|z|)/log(1+40)':'лінійна, t = z/'+clip}; обрізка |z| = ${clip}; білі крапки — значення за обрізкою (зараз ${HM.rows.reduce((a,r)=>a+r.v.reduce((q,z)=>q+(Math.abs(z)>clip),0),0)} комірок).</span><span>${'<svg width="14" height="12"><rect width="14" height="12" fill="#8e8e8e"/></svg> тип міри (підказка при наведенні)'}</span><span><svg width="14" height="12"><rect width="14" height="12" fill="#000"/><polygon points="7,2 12,6 7,10 2,6" fill="#fff"/></svg> Bckg-ознака, ◆ відношення до фону</span><span><svg width="14" height="12"><rect x="1" y="1" width="12" height="10" fill="none" stroke="#000"/><circle cx="7" cy="6" r="1.5" fill="none" stroke="#000"/></svg> інше відношення (ratio)</span>`;
}
function hmCell(k,j,e){const r=HM.rows[k],f=FT[j],z=r.v[j];
  const cur=$('#hmcur');cur.setAttribute('x',HM.cx[j]-.5);cur.setAttribute('y',HM.ry[k]-.2);cur.style.display='';
  const fl=[f.bk?'Bckg-похідна':'',f.br?'відношення до фону':f.ra?'відношення':'',f.cnt?'Nuclei Count (життєздатність)':''].filter(Boolean).join(', ');
  const txt=`${r.lab} × ${f.n}: z = ${sg(z,2)}${Math.abs(z)>clipOf()?' (за обрізкою шкали)':''} · ${f.o} ${f.c} · ${FAMN[f.fam]}${fl?' · '+fl:''}`;
  $('#hmread').textContent=txt;
  if(e){let ex='';if(HM.rows[k].ci!==undefined&&S.hmrows==='c'){ex='<br>лунки: '+CONDS[r.ci].wells.map(w=>w+' '+sg(ZW[w][j],1)).join(', ')}
    showTip(`<b>${esc(f.n)}</b><br>${esc(r.lab)}: <b>z = ${sg(z,2)}</b>${ex}<br>${f.o} ${f.c} · ${FAMN[f.fam]}${fl?'<br>'+esc(fl):''}`,e)}}
function sec5init(){
  const svg=$('#hm');
  svg.onmousemove=e=>{const t=e.target;if(t.dataset&&t.dataset.r!==undefined){HM.k=+t.dataset.r;HM.j=+t.dataset.c;hmCell(HM.k,HM.j,e)}else hideTip()};
  svg.onmouseleave=hideTip;
  svg.onclick=e=>{const t=e.target;if(t.dataset&&t.dataset.r!==undefined){HM.k=+t.dataset.r;HM.j=+t.dataset.c;hmCell(HM.k,HM.j,null);svg.focus()}};
  svg.onkeydown=e=>{const n=HM.rows.length;let k=HM.k,j=HM.j;
    if(e.key==='ArrowRight')j=Math.min(NF-1,j+1);else if(e.key==='ArrowLeft')j=Math.max(0,j-1);else if(e.key==='ArrowDown')k=Math.min(n-1,k+1);else if(e.key==='ArrowUp')k=Math.max(0,k-1);else return;
    e.preventDefault();HM.k=k;HM.j=j;hmCell(k,j,null)};
  $('#hmrows').onchange=e=>{S.hmrows=e.target.value;sec5()};
  $('#hmscale').onchange=e=>{S.hmscale=e.target.value;sec5()};
  $('#hmbk').onchange=()=>sec5();
}

/* ---------- plate ---------- */
function plate(){
  const cell={};CONDS.forEach(c=>c.wells.forEach(w=>{cell[w]=c}));
  const rows='BCDEFGHIJKLMNO'.split(''),cols=[2,3,4,5];
  let h='<h3>Розкладка (з main_plate_map_verified.csv)</h3><table class="plate"><thead><tr><th></th>'+cols.map(c=>`<th style="position:static;text-align:center">${c}</th>`).join('')+'</tr></thead><tbody>';
  rows.forEach(r=>{h+=`<tr><th style="position:static">${r}</th>`+cols.map(c=>{const w=r+c;const cd=cell[w];if(!cd)return '<td class="small">\u2014</td>';
    return `<td style="border-left:5px solid ${CV[cd.comp]}" title="${w}: ${esc(cname(cd))}">${mkSvg(cd.comp,4)} ${cd.comp==='DMSO'?'DMSO':esc(cd.comp.replace('Cmpd ','C').replace('Piperine','Pip')+' '+cd.lvl.slice(2))}</td>`}).join('')+'</tr>'});
  $('#plate').innerHTML=h+'</tbody></table><p class="small">Ряд K порожній: EC20 для Cmpd 2 винесено в ряд O (так в офіційному описі). Кожна умова займає рівно один ряд, DMSO — лише ряд B. Позначення: Pip = Piperine, C1 = Cmpd 1 тощо; число = рівень (20/50/90) EC.</p>';
  $('#plr').innerHTML=`<h3>Що з цього випливає</h3>
  <p><b>Ряд і доза — одна й та сама змінна</b> (кожна умова в одному ряду), тож ефект ряду <b>принципово не вимірюваний</b>. Контролі стоять лише в ряду B, тому будь-яка систематика, залежна від ряду, z-оцінкою не знімається — для жодної сполуки.</p>
  <p>Стовпці 2–5 повністю схрещені з умовами, тому <b>ефект стовпця перевірено</b> перестановками (2000, seed 11) на залишках після вилучення середнього умови:</p>
  <table><thead><tr><th>Показник</th><th class="num">пояснено стовпцем</th><th class="num">очікувано випадково</th><th class="num">p</th></tr></thead><tbody>
  <tr><td>Морфологія (108 ознак, 52 лунки)</td><td class="num">7.8%</td><td class="num">7.1%</td><td class="num"><b>0.40</b></td></tr>
  <tr><td>Кількість клітин (z)</td><td class="num">2.5%</td><td class="num">—</td><td class="num">0.84</td></tr></tbody></table>
  <p>Чутливість: SD залишку 3.24 z на ознаку, SE середнього по стовпцю 0.90 z → виявили б лише рівномірний зсув &gt; ≈1.8 z. Залишок кількості клітин по стовпцях 2/3/4/5: −79/+17/+42/+20 клітин (описово). <b>Ефекту стовпця не виявлено</b>, але «не виявлено» ≠ «нуль».</p>`;
}

/* ---------- boot ---------- */
function renderAll(){
  renderSetCtl();renderScheme();sec1();sec2();sec3matrix();sec3table();sec3core();sec4();sec5();
}
function init(){
  const dimOpts=Object.keys(DIMS).map(k=>[k,DIMS[k].name]);
  function initDim(){seg($('#dim3'),dimOpts,()=>S.dim,v=>{S.dim=v;initDim();sec3matrix()})}
  function initMode(){seg($('#mode3'),[['share','частка Σz²'],['enr','збагачення (частка ÷ частка ознак)']],()=>S.mode,v=>{S.mode=v;initMode();sec3matrix()})}
  function initTb(){seg($('#tbset'),[['ALL','усі 108'],['NoBckg','без Bckg']],()=>S.tbset,v=>{S.tbset=v;initTb();sec3tb()})}
  function initLv3(){seg($('#lv3'),[['EC50','EC50'],['EC90','EC90']],()=>S.lv3,v=>{S.lv3=v;initLv3();sec3core()})}
  function initLv4(){seg($('#lv4'),LV.map(l=>[l,l]),()=>S.lv4,v=>{S.lv4=v;initLv4();sec4()})}
  function initMet(){seg($('#met4'),[['ratio','відношення розділення'],['dist','відстань'],['cos','косинус']],()=>S.met4,v=>{S.met4=v;initMet();sec4()})}
  initDim();initMode();initTb();initLv3();initLv4();initMet();
  $('#cond3').innerHTML=CONDS.map((c,i)=>i?`<option value="${i}">${esc(cname(c))}</option>`:'').join('');$('#cond3').value=S.sel;
  $('#cond3').onchange=e=>{S.sel=+e.target.value;sec3matrix();sec3table()};
  $('#ff').innerHTML='<option value="">усі</option>'+FAMS.map(f=>`<option value="${f}">${FAMN[f]}</option>`).join('');
  ['fo','fc','ff','fb','fz','fs'].forEach(id=>{$('#'+id).oninput=sec3table;$('#'+id).onchange=sec3table});
  $('#fr').onclick=()=>{$('#fo').value='';$('#fc').value='';$('#ff').value='';$('#fb').value='';$('#fz').value=0;$('#fs').value='';sec3table()};
  ['c2ci','c2sh','c2lab'].forEach(id=>$('#'+id).onchange=sec2);
  sec5init();sec3tb();plate();renderAll();
  // active nav
  const links=$$('.bar nav a');
  const io=new IntersectionObserver(es=>{es.forEach(en=>{if(en.isIntersecting){links.forEach(a=>a.classList.toggle('on',a.getAttribute('href')==='#'+en.target.id))}})},{rootMargin:'-30% 0px -60% 0px'});
  $$('section.sec').forEach(s=>io.observe(s));
}
window.__S=S;window.__renderAll=renderAll;
init();
})();
