/* Sections added on top of app.js: steps, feature axes, plate maps, method
   validation, bonus task. app.js keeps its internals inside its own IIFE, so this
   file carries its own small helpers rather than reaching into it. */
(function(){
"use strict";
const E=EXTRA;
if(!E){return}
const $=s=>document.querySelector(s);
const MINUS='\u2212';
const esc=s=>String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
const fmt=(x,d)=>{d=d===undefined?2:d;return Number.isFinite(x)?x.toFixed(d).replace('-',MINUS):'\u2014'};
const sg=(x,d)=>(x>0?'+':'')+fmt(x,d===undefined?2:d);
const tipEl=$('#tip');
function showTip(html,e){tipEl.innerHTML=html;tipEl.style.display='block';
  const r=tipEl.getBoundingClientRect();let x=e.clientX+14,y=e.clientY+14;
  if(x+r.width>innerWidth-6)x=e.clientX-r.width-12;
  if(y+r.height>innerHeight-6)y=e.clientY-r.height-12;
  tipEl.style.left=Math.max(4,x)+'px';tipEl.style.top=Math.max(4,y)+'px'}
function hideTip(){tipEl.style.display='none'}
function seg(el,opts,get,set){
  const paint=()=>{el.innerHTML=opts.map(o=>`<button type="button" data-v="${esc(o[0])}" aria-pressed="${get()===o[0]}">${esc(o[1])}</button>`).join('')};
  paint();
  el.onclick=ev=>{const b=ev.target.closest('button');if(!b)return;set(b.dataset.v);paint()}}
/* p from a Monte-Carlo run of n draws cannot be read below 1/n. */
const pTxt=p=>p<=0?'&lt; 0,001':fmt(p,p<0.01?4:3).replace('.',',');
const num=x=>`<td class="num">${x}</td>`;

/* ---------------------------------------------------------------- steps */
function steps(){
  $('#steps').innerHTML=E.steps.map(s=>`<details class="not"><summary><b>Крок ${s.n}.</b> ${esc(s.title)}</summary>
    <table style="margin-top:6px"><tbody>
      <tr><th style="width:9em;text-align:left">Що</th><td>${esc(s.what)}</td></tr>
      <tr><th style="text-align:left">Як саме</th><td>${esc(s.how)}</td></tr>
      <tr><th style="text-align:left">Код</th><td><code>${esc(s.where)}</code></td></tr>
      <tr><th style="text-align:left">Вихід</th><td><code>${esc(s.out)}</code></td></tr>
      <tr><th style="text-align:left">Перевірка</th><td>${esc(s.check)}</td></tr>
    </tbody></table></details>`).join('');
}

/* ------------------------------------------------------------ feature axes */
function axes(){
  const a=E.axes,obj=a.objects,ch=a.channels;
  let h='<table class="mtx"><thead><tr><th style="text-align:left">Об’єкт</th>'
    +ch.map(c=>`<th>${esc(c)}<br><span class="small">${esc(a.dyes[c]||'?')}†</span></th>`).join('')
    +'<th>разом</th></tr></thead><tbody>';
  obj.forEach(o=>{
    let tot=0;
    const cells=ch.map(c=>{const n=a.grid[o+'|'+c]||0;tot+=n;
      return n?`<td title="${esc(o)} × ${esc(c)}: ${n} ознак">${n}</td>`:'<td class="small">\u2014</td>'}).join('');
    h+=`<tr><th style="text-align:left">${esc(o)}</th>${cells}<td><b>${tot}</b></td></tr>`});
  const colTot=ch.map(c=>obj.reduce((s,o)=>s+(a.grid[o+'|'+c]||0),0));
  h+='<tr><th style="text-align:left">разом</th>'+colTot.map(n=>`<td><b>${n}</b></td>`).join('')
    +`<td><b>${a.total}</b></td></tr></tbody></table>`;
  $('#axes').innerHTML=h;
}

/* ---------------------------------------------------------------- plates */
const PC={'DMSO':'var(--dmso)','X':'var(--accent)','Piperine':'var(--pip)',
  'Cmpd 1':'var(--c1)','Cmpd 2':'var(--c2)','Cmpd 3':'var(--c3)'};
const shortCmp=c=>c==='DMSO'?'DMSO':c.replace('Cmpd ','C').replace('Piperine','Pip');
let plateKey='main';
function plateMap(){
  const p=E.plates[plateKey];
  let h=`<h3>${esc(p.label)}</h3><table class="plate"><thead><tr><th></th>`
    +p.cols.map(c=>`<th style="position:static;text-align:center">${c}</th>`).join('')
    +'</tr></thead><tbody>';
  p.rows.forEach(r=>{
    h+=`<tr><th style="position:static">${esc(r)}</th>`+p.cols.map(c=>{
      const cd=p.cells[r+c];
      if(!cd)return '<td class="small">\u2014</td>';
      const col=PC[cd.cmp]||'var(--muted)';
      const lab=cd.cmp?esc(shortCmp(cd.cmp)+(cd.dose&&cd.dose!=='vehicle'?' '+cd.dose.slice(2):'')):'\u2014';
      return `<td data-w="${esc(r+c)}" style="border-left:5px solid ${col};cursor:help">${lab}</td>`}).join('')+'</tr>'});
  h+='</tbody></table>';
  const el=$('#plmap');el.innerHTML=h;
  el.querySelectorAll('td[data-w]').forEach(td=>{
    td.onmousemove=ev=>{const cd=p.cells[td.dataset.w];
      showTip(`<b>${esc(td.dataset.w)}</b><br>${esc(cd.cmp||'—')}${cd.dose?' · '+esc(cd.dose):''}`
        +`<br>роль: ${esc(cd.role)}`+(cd.src?`<br><span style="opacity:.8">підпис у карті: ${esc(cd.src)}</span>`:''),ev)};
    td.onmouseleave=hideTip});
  const roles={};Object.values(p.cells).forEach(c=>{roles[c.role]=(roles[c.role]||0)+1});
  $('#pllg').innerHTML=Object.keys(roles).sort().map(r=>
    `<span><b>${esc(r)}</b>: ${roles[r]} лунок</span>`).join('');
  $('#plinfo').textContent=plateKey==='main'
    ?'52 лунки в обсязі; ряд K порожній; кожна умова займає рівно один ряд.'
    :`20 лунок в обсязі; ще ${E.plates.bonus_ignored} лунок карти позначені «не входять до набору».`;
}

/* ------------------------------------------------------------ validation */
let vKey='main';
function validation(){
  const v=E.validation[vKey];
  const thrNote=vKey==='main'?` <span class="small">(${esc(v.thr_range)})</span>`:'';
  let h=`<div class="grid2"><div>
    <h3>Що метод показує на чистому шумі</h3>
    <table><tbody>
      <tr><th style="text-align:left">Форма даних</th><td>${esc(v.shape)}</td></tr>
      <tr><th style="text-align:left">E[σ² / оцінка σ²]</th><td><b>${fmt(v.inflation,2)}</b> \u2014 у стільки разів оцінка SD завищує z у середньому за квадратом</td></tr>
      <tr><th style="text-align:left">Шумова підлога</th><td>умова <i>без жодного ефекту</i> набирає RMS \u2248 <b>${fmt(v.floor)}</b></td></tr>
      <tr><th style="text-align:left">Поріг, p&lt;0,05</th><td><b>${fmt(v.thr95)}</b>${thrNote}</td></tr>
      <tr><th style="text-align:left">Поріг, p&lt;0,01</th><td><b>${fmt(v.thr99)}</b></td></tr>
      <tr><th style="text-align:left">Пара «розділена» випадково</th><td>${fmt(100*v.sep_chance,1)}% на пару; максимум з усіх пар: p95 ${fmt(v.sep_max_p95)}, p99 ${fmt(v.sep_max_p99)}</td></tr>
      <tr><th style="text-align:left">Ряд випадково зростає</th><td>${fmt(100*v.monotone,1)}% <span class="small">(теорія для обмінюваних: 16,7%)</span></td></tr>
    </tbody></table>
    <p class="small">Поріг узято як 95-й процентиль <b>найбільшої</b> умови планшета, бо в реальному досліді ми дивимося на всі умови й називаємо найсильнішу.</p>
    </div><div>
    <h3>Реальні умови проти порога</h3>
    <table><thead><tr><th>Умова</th><th class="num">RMS</th><th class="num">p</th><th>висновок</th></tr></thead><tbody>`;
  v.verdicts.forEach(([n,r,p])=>{
    const ok=r>v.thr95;
    h+=`<tr><td>${esc(n)}</td>${num(fmt(r))}${num(pTxt(p))}`
      +`<td class="${ok?'ok':'bad'}">${ok?(r>v.thr99?'вище p&lt;0,01':'вище p&lt;0,05'):'НЕ вище порога'}</td></tr>`});
  h+=`</tbody></table>
    <p class="small">p \u2014 частка планшетів без ефекту, де найбільша умова набрала не менше за це значення; вибір максимуму вже враховано.</p>
    </div></div>
    <div class="grid2" style="margin-top:8px"><div>
    <h3>Підсаджений ефект відомого розміру</h3>
    <table><thead><tr><th class="num">зсув, SD</th><th class="num">ознак</th><th class="num">очікуваний RMS</th><th class="num">показав метод</th><th class="num">знайдено ознак</th><th class="num">потужність</th></tr></thead><tbody>`;
  v.positive.forEach(([d,k,exp,got,rec,pow])=>{
    h+=`<tr>${num(fmt(d,1))}${num(k)}${num(fmt(exp))}${num('<b>'+fmt(got)+'</b>')}`
      +num(fmt(100*rec,0)+'%')+num(fmt(100*pow,0)+'%')+'</tr>'});
  h+=`</tbody></table>
    <p class="small">Зсув задано у <b>справжніх</b> контрольних SD. Те, що «показав метод» більше за «очікуваний», і є накрутка від оцінки SD: читати RMS як кількість SD не можна.</p>
    </div><div>
    <h3>Звідки береться підлога</h3>
    <table><thead><tr><th>центр / масштаб</th><th class="num">медіана</th><th class="num">p95</th></tr></thead><tbody>`;
  v.cost.forEach(([n,m,p95])=>{h+=`<tr><td>${esc(n)}</td>${num(fmt(m))}${num(fmt(p95))}</tr>`});
  h+=`</tbody></table>
    <p class="small">Той самий конвеєр, але контрольні середнє та SD підставлено справжні замість оцінених. Різниця між першим і останнім рядком \u2014 ціна оцінювання SD за кількома лунками.</p>
    </div></div>
    <div class="note">${v.notes.map(esc).join('</div><div class="note" style="margin-top:6px">')}</div>
    <p class="small" style="margin-top:6px">Команда: <code>${esc(v.command)}</code></p>`;
  $('#vmain').innerHTML=h;
  $('#vinfo').textContent=vKey==='main'
    ?'Основне завдання: 4 контрольні лунки — найслабше місце всієї статистики.'
    :'Бонус: 11 контрольних лунок, тому підлога шуму майже втричі нижча.';
}

function blind(){
  const b=E.validation.blind;
  let h=`<table><thead><tr><th>Група</th><th class="num">показав метод</th><th class="num">підсаджено</th><th>оцінка</th><th>що було насправді</th></tr></thead><tbody>`;
  b.rows.forEach(([g,rep,pl,call,truth])=>{
    const cls=call==='пропущено'?'bad':call.indexOf('правильно')===0||call==='знайдено'?'ok':'';
    h+=`<tr><td><code>${esc(g)}</code></td>${num(fmt(rep))}${num(fmt(pl))}`
      +`<td class="${cls}">${esc(call)}</td><td>${esc(truth)}</td></tr>`});
  h+=`</tbody><tfoot><tr><td colspan="5" class="small">Поріг ${fmt(b.threshold)}, порахований із залишків самого кейсу \u2014 з ключа в аналіз не йде нічого. Підсумок: ${b.summary.map(esc).join(' · ')}.</td></tr></tfoot></table>`;
  $('#blind').innerHTML=h;
  $('#blindx').innerHTML='<table><thead><tr><th>Що перевірялося</th><th>Результат</th></tr></thead><tbody>'
    +b.extras.map(([k,val])=>`<tr><td>${esc(k)}</td><td>${esc(val)}</td></tr>`).join('')
    +'</tbody></table>';
  $('#blindnote').innerHTML='<b>Найважливіше тут \u2014 дві пропущені групи.</b> Обидві мали справжній підсаджений ефект (2,5 SD на 20 ознаках, очікуваний RMS 1,08), метод показав 1,72 і 1,95 і не зміг відрізнити їх від шуму. Наші реальні EC20 \u2014 2,13, 2,01 і 1,30 \u2014 лежать рівно в цій смузі. Тому «не відрізняється від шуму» означає «ефект такого розміру при чотирьох лунках невидимий», а не «ефекту немає».'
    +`<br><span class="small" style="display:block;margin-top:6px">Команда: <code>${esc(b.command)}</code></span>`;
}

/* ---------------------------------------------------------------- bonus */
let bKey='X | EC80';
function bonus(){
  const b=E.bonus,F=b.features;
  const dupSet=new Set();b.duplicate_pairs.forEach(([x,y])=>dupSet.add(y));

  let h='<table><thead><tr><th>Умова</th><th class="num">лунок</th><th class="num">RMS</th><th class="num">середнє |z|</th><th class="num">макс |z|</th><th>проти порога</th></tr></thead><tbody>';
  b.conditions.forEach(c=>{
    const f=b.effect[c],v=E.validation.bonus;
    const ctl=c.indexOf('DMSO')===0;
    const ok=f.rms>v.thr95;
    h+=`<tr><td>${esc(c)}</td>${num(b.n_wells[c])}${num('<b>'+fmt(f.rms)+'</b>')}`
      +num(fmt(f.mean_abs))+num(fmt(f.max_abs))
      +`<td class="${ctl?'':ok?'ok':'bad'}">${ctl?'контроль':ok?(f.rms>v.thr99?'вище p&lt;0,01':'вище p&lt;0,05'):'НЕ вище порога'}</td></tr>`});
  $('#bfx').innerHTML=h+'</tbody></table>';

  $('#bcos').innerHTML='<table><thead><tr><th>Пара рівнів</th><th class="num">косинус</th><th>читання</th></tr></thead><tbody>'
    +Object.keys(b.cosines).map(k=>{const c=b.cosines[k];
      const read=c>0.6?'той самий напрямок':c>0.3?'частково спільний напрямок':'напрямок не спільний';
      return `<tr><td>${esc(k.replace(/X \| /g,''))}</td>${num(sg(c))}<td class="${c>0.6?'ok':'bad'}">${read}</td></tr>`}).join('')
    +'</tbody></table>';

  const byWell={};b.wells.forEach(w=>{(byWell[w.cond]=byWell[w.cond]||[]).push(w)});
  const perWell=$('#bwell').checked;
  const z=b.z[bKey],ws=byWell[bKey]||[];
  const order=F.map((f,j)=>j).sort((a,c)=>Math.abs(z[c])-Math.abs(z[a]));
  let t='<table><thead><tr><th>Ознака</th><th class="num">z профілю</th>'
    +(perWell?ws.map(w=>`<th class="num">${esc(w.well)}</th>`).join(''):'')
    +'<th>прапорці</th></tr></thead><tbody>';
  order.forEach(j=>{
    const f=F[j],val=z[j];
    const flags=[];
    if(/Count/.test(f))flags.push('<span title="життєздатність, не морфологія">кількість клітин</span>');
    if(dupSet.has(f))flags.push('<span class="bad" title="та сама колонка, що й Nuclei Nuclei Count wv1">дублікат</span>');
    t+=`<tr><td>${esc(f)}</td>${num((Math.abs(val)>2?'<b>':'')+sg(val)+(Math.abs(val)>2?'</b>':''))}`
      +(perWell?ws.map(w=>num(fmt(w.z[j],1))).join(''):'')
      +`<td class="small">${flags.join(' · ')}</td></tr>`});
  $('#btab').innerHTML=t+'</tbody></table>';

  $('#bchk').innerHTML='<table><thead><tr><th>Перевірка</th><th>Результат</th></tr></thead><tbody>'
    +b.checks.map(([k,v])=>{const bad=/НЕ зроблено/.test(v);
      return `<tr><td>${esc(k)}</td><td class="${bad?'bad':'ok'}">${esc(v)}</td></tr>`}).join('')
    +'</tbody></table>';

  $('#bnote').innerHTML='<b>Фенотип на EC80 читається однозначно:</b> клітини значно більші (Cells Area '
    +sg(b.z['X | EC80'][F.indexOf('Cells Area wv5')],1)+'), ядра значно більші (Nuclei Area '
    +sg(b.z['X | EC80'][F.indexOf('Nuclei Area wv1')],1)+'), яскравість ядра падає ('
    +sg(b.z['X | EC80'][F.indexOf('Nuclei Intensity wv1')],1)
    +'), органел на клітину більше, а самих клітин менше ('
    +sg(b.z['X | EC80'][F.indexOf('Nuclei Nuclei Count wv1')],1)
    +'). Збільшене ядро з меншою яскравістю означає, що той самий сигнал розподілений по більшій площі. '
    +'<b>Це опис, а не механізм.</b> Такий набір напрямків сумісний із кількома різними класами сполук, '
    +'і жодна з 19 ознак не міряє клітинний цикл безпосередньо, тож вибір між класами потребує літератури '
    +'й лишається за біологом (docs/biology-briefs, завдання «Біолог 3»).';
}

/* ---------------------------------------------------------------- init */
steps();axes();
seg($('#plsel'),[['main','Основне · 4T1'],['bonus','Бонус · MDA-MB-231']],
  ()=>plateKey,v=>{plateKey=v;plateMap()});
plateMap();
seg($('#vsel'),[['main','Основне завдання'],['bonus','Бонус']],
  ()=>vKey,v=>{vKey=v;validation()});
validation();blind();
seg($('#bsel'),E.bonus.conditions.map(c=>[c,c.replace('X | ','').replace('DMSO | vehicle','DMSO')]),
  ()=>bKey,v=>{bKey=v;bonus()});
$('#bwell').onchange=bonus;
bonus();
})();
