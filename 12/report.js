"use strict";
const D=JSON.parse(document.getElementById('payload').textContent);
const $=id=>document.getElementById(id);
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=n=>Number(n).toLocaleString('en-US');
const pct=(n,d)=>Number(d)>0?`${(100*n/d).toFixed(2)}%`:'—';
const sum=(a,k)=>a.reduce((s,r)=>s+Number(r[k]),0);
const unique=a=>[...new Set(a)];
const num=x=>x==null||x===''?'—':+x===0?'0':Math.abs(+x)<.001?Number(x).toExponential(2):Number(x).toPrecision(3);
const text=x=>x==null||x===''?'—':esc(x);
const groupNames={UNIQUE_QUERY:'单一候选',SHARED_FAMILY:'家族共享',SHARED_SET:'候选集合',NOT_DE:'未达差异门槛',SENSITIVE:'敏感',KEPT:'同向保留'};
const color={E1:'#087760',E2:'#497cb0',E3:'#bc692d',P1:'#087760',P2:'#497cb0',P3:'#bc692d',P4:'#775890'};
const pill=x=>x?`<span class="pill ${esc(x)}">${esc(groupNames[x]||x)}</span>`:'—';
const stat=(a,b,c)=>`<div class="stat"><div>${esc(a)}</div><div class="number">${esc(b)}</div><div class="small">${esc(c)}</div></div>`;
const intro=(a,b)=>`<h2>${esc(a)}</h2><p class="muted">${esc(b)}</p>`;
const card=(title,content)=>`<div class="box"><h3>${esc(title)}</h3>${content}</div>`;
const opts=a=>a.map(x=>`<option value="${esc(Array.isArray(x)?x[0]:x)}">${esc(Array.isArray(x)?x[1]:x)}</option>`).join('');
const select=(id,title,items)=>`<label>${esc(title)}<select id="${id}">${opts(items)}</select></label>`;
const button=(label,id)=>`<button id="${id}">${esc(label)}</button>`;
const pageTitle=D.project.title+' · 切割证据图谱';
document.title=pageTitle;$('title').textContent=pageTitle;$('subtitle').textContent=D.project.subtitle;
const comps=unique(D.de.map(x=>x.comparison));
const nav={home:'总览',relations:'优先关系',sites:'切割峰',network:'调控网络',terms:'功能富集',methods:'质控与方法'};
$('nav').innerHTML=Object.entries(nav).map(([id,label])=>`<button data-page="${id}">${label}</button>`).join('');
function show(id){
  document.querySelectorAll('section').forEach(s=>s.hidden=s.id!==id);
  document.querySelectorAll('#nav button').forEach(b=>b.setAttribute('aria-current',String(b.dataset.page===id)));
  window.scrollTo(0,0);
}
$('nav').onclick=e=>{if(e.target.dataset.page)show(e.target.dataset.page)};
function bars(rows){
  const peak=Math.max(...rows.map(r=>+r[1]),1);
  return rows.map(([label,n,c])=>`<div class="bar"><label>${esc(label)}</label><div><i style="width:${100*n/peak}%;background:${c||color[label]||'#157b67'}"></i></div><strong>${fmt(n)}</strong></div>`).join('');
}
function table(columns,records){
  if(!records.length)return '<div class="empty">当前范围没有符合条件的记录。</div>';
  return `<div class="scroll"><table><thead><tr>${columns.map(c=>`<th>${esc(c[0])}</th>`).join('')}</tr></thead><tbody>`+
    records.map(x=>'<tr>'+columns.map(([a,b,wrap])=>`<td${wrap?' class="wrap"':''}>${typeof b==='function'?b(x):text(x[b])}</td>`).join('')+'</tr>').join('')+'</tbody></table></div>';
}
function saveAs(name,body,type){
  const a=document.createElement('a');a.download=name;
  a.href=URL.createObjectURL(new Blob([body],{type}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
}
function tsv(name,records){
  if(!records.length)return;
  const fields=Object.keys(records[0]);
  const clean=s=>String(s??'').replace(/[\r\n\t]/g,' ');
  saveAs(name+'.tsv','\uFEFF'+fields.join('\t')+'\n'+records.map(r=>fields.map(f=>clean(r[f])).join('\t')).join('\n'),'text/tab-separated-values;charset=utf-8');
}
function exportSVG(id,name){
  const svg=$(id).querySelector('svg');if(!svg)return;
  saveAs(name+'.svg',new XMLSerializer().serializeToString(svg),'image/svg+xml');
}
function pageTable(id,cols,records,limit=30){
  let p=0;
  const draw=()=>{
    $(id).innerHTML=table(cols,records.slice(p,p+limit))+(records.length>limit?
     `<div class="flex" style="padding-top:10px"><button class="prev" ${p?'':'disabled'}>上一页</button><span class="small">${p+1}–${Math.min(records.length,p+limit)} / ${records.length}</span><button class="next" ${p+limit<records.length?'':'disabled'}>下一页</button></div>`:'');
    if(records.length>limit){
      $(id).querySelector('.prev').onclick=()=>{p-=limit;draw()};
      $(id).querySelector('.next').onclick=()=>{p+=limit;draw()};
    }
  };draw();
}
const query=(x,value)=>!value||Object.values(x).join(' ').toLowerCase().includes(value.trim().toLowerCase());
const evFor=(s,g)=>D.ev.filter(r=>r.gene_id===g&&(!s||r.sequence_id===s));
function goSite(g,s='',t='',lib='',p=''){
  const a=evFor(s,g);
  const x=(t&&lib&&p)?a.find(r=>r.transcript_id===t&&r.library===lib&&r.position===p):a[0];
  if(!x)return;
  show('sites');$('eq').value=g;fillRecords(x);drawSite();
}
function attrs(x){
  return `data-g="${esc(x.gene_id)}" data-q="${esc(x.sequence_id)}" data-t="${esc(x.transcript_id)}" data-l="${esc(x.library)}" data-p="${esc(x.position)}"`;
}
function gene(r){
  const comp=r.best_original_comparison||r.best_comparison||r.comparison;
  const a=evFor(r.sequence_id,r.gene_id);
  const same=x=>x.gene_id===r.gene_id&&x.sequence_id===r.sequence_id&&x.comparison===comp;
  const row=r.transcript_id?r:D.pri.find(same);
  const choice=row?.transcript_id?a.find(x=>x.transcript_id===row.transcript_id&&x.position===row.position&&x.library===(row.library||row.selected_library)):
    (r.genomic_bond?a.find(x=>x.genomic_bond===r.genomic_bond):null);
  if(!choice)return text(r.gene_id);
  return `<button class="link" ${attrs(choice)}>${esc(r.gene_id)}</button>`;
}
document.addEventListener('click',e=>{
  const b=e.target.closest('[data-g]');
  if(b)goSite(b.dataset.g,b.dataset.q,b.dataset.t,b.dataset.l,b.dataset.p);
});
const priCols=[['级别',r=>pill(r.priority)],['比较','comparison'],['成熟序列','sequence_id'],['家族','families'],['靶基因',gene],['注释名','symbol'],['方向','call'],['收缩 log₂FC',r=>num(r.shrunk_log2FC)],['校正 P',r=>num(r.padj)],['切割',r=>pill(r.evidence)],['归属',r=>pill(r.assignment)],['选中文库','library'],['U','U']];

function home(){
  const rank=t=>D.primary.filter(r=>r.best_priority===t).length;
  const strong=D.obs.filter(r=>['E1','E2'].includes(r.best_evidence));
  const best=D.pri.filter(r=>r.priority==='P1');
  const untested=D.pri.some(r=>r.grade==='S1'&&r.tier==='T1'&&r.all_scales==='');
  const groups=unique(D.sample.map(r=>r.group));
  const counts=groups.map(g=>g+' × '+D.libs.filter(x=>x.group===g).length);
  const missing=groups.filter(g=>!D.libs.some(x=>x.group===g));
  const unknown=D.libs.filter(x=>x.umi==='UNKNOWN').length;
  const uncertain=D.libs.filter(x=>x.structure==='UNCONFIRMED').length;
  const supported=D.pri.filter(x=>['P1','P2'].includes(x.priority));
  const unassessed=supported.filter(x=>x.target_expression==='NOT_ASSESSED').length;
  $('home').innerHTML=intro('从成熟序列到切割证据','统计单位依次为成熟序列、miRNA–基因关系、基因组切割键。点击带下划线的基因可查看原始峰图。')+
    `<div class="stats">${stat('查询序列',D.guide.length,['S1','S2'].map(g=>g+' × '+D.guide.filter(x=>x.grade===g).length).join('　'))}
    ${stat('正式差异关系',D.primary.length,unique(D.primary.map(x=>x.gene_id)).length+' 个靶基因 · 跨比较去重')}
    ${stat('有定位支持的切割键',strong.length+' / '+D.obs.length,'全查询范围 · E1 或 E2')}
    ${stat('优先验证关系',rank('P1'),'P1 · 涉及 '+unique(best.map(x=>x.sequence_id)).length+' 条成熟序列')}</div>`+
    `<div class="grid">${card('差异 S1 / T1 关系',bars([['P1　优先验证',rank('P1'),color.P1],['P2　补充支持',rank('P2'),color.P2],['P3　预测候选',rank('P3'),color.P3]])+
    '<div class="small">同一关系在不同处理比较中的等级可能不同。这里按最优等级计一次，P4 单独列在优先关系表。</div>')}
    ${card('全量降解组搜索',bars(['E1','E2','E3'].map((e,i)=>[[e+'　强支持',e+'　补充支持',e+'　定位待定'][i],D.obs.filter(r=>r.best_evidence===e).length,color[e]]))+
    `<div class="small">${D.ev.length} 条软件记录合并为 ${D.obs.length} 个独立切割键，其中 ${D.obs.filter(x=>x.assignment!=='UNIQUE_QUERY').length} 个有多个候选 miRNA。</div>`)}</div>`+
    card('本批证据的适用范围',
    `<p>各组降解文库数为 ${esc(counts.join('、'))}。本流程只检索切割支持，未检验组间切割强度差异。</p>`+
    (unknown||uncertain?`<p>${D.libs.length} 个降解库中，${unknown} 个 UMI 状态未知，${uncertain} 个建库结构未确认。两类可能重叠。相关峰高仅反映 reads，独立分子数无法确定。</p>`:'')+
    (supported.length?`<p>按比较计，${supported.length} 条 P1 / P2 关系中有 ${unassessed} 条未评估匹配的靶基因表达。miRNA 变化方向不能推断靶基因表达方向。</p>`:'')+
    '<p>U 仅表示标签在当前转录本参考中可唯一定位。单一候选只限本轮查询，多个候选共享的峰无法分别归因。P1 / P2 用于安排实验，因果关系仍待验证。</p>')+
    card('P1 优先验证名单',(untested?'<p>部分或全部差异 S1/T1 未完成跨情景稳定性评估，相关候选不能列为 P1。</p>':'')+
    `<p class="small">按原比较展示 ${best.length} 行。方向表示分子组相对分母组的 miRNA 表达变化。U 是所选转录本切割点的唯一归属 reads 数。</p>`+
    table(priCols,best)+`<div class="filter">${button('查看全部优先关系','seePri')}${button('导出 P1 表','bestOut')}</div>`)+
    card('各文库的降解标签',table([['文库','library'],['组','group'],['有效标签',x=>fmt(x.retained)],['映射 reads',x=>fmt(x.mapped)],['映射率',x=>pct(x.mapped,x.retained)],['唯一归属 U',x=>fmt(x.unique)],['异构体折叠后唯一',x=>fmt(x.collapsed_unique)],['跨基因',x=>fmt(x.multi_gene)],['有记录切割键','observed_bonds']],D.libs)+
    (missing.length?`<p>未提供降解库的组有 ${esc(missing.join('、'))}。仅使用每项比较中可用的文库，双方都缺库时记 NA。</p>`:'')+
    '<p class="small">全长零错配比对到参考转录本。检出键数按库报告，库间相同位置不能直接相加。</p>');
  $('bestOut').disabled=!best.length;
  $('seePri').onclick=()=>show('relations');$('bestOut').onclick=()=>tsv('P1',best);
}
function priorities(){
  const top=D.primary.filter(x=>['P1','P2'].includes(x.best_priority))
    .map(x=>({...x,priority:x.best_priority,priority_contrasts:x.comparisons})).sort((a,b)=>a.priority.localeCompare(b.priority));
  const fields=[['级别',x=>pill(x.priority)],['成熟序列','sequence_id'],['靶基因',gene],['注释名','symbol'],['家族','families'],
    ['切割',x=>pill(x.evidence)],['归属',x=>pill(x.assignment)]];
  fields.push(['各比较等级','priority_contrasts']);
  $('relations').innerHTML=intro('优先关系与分组证据','同一成熟序列和基因跨比较只计一次，按最优等级归入 P1 或 P2。点击基因名查看代表峰。')+
    card('跨比较去重名单',`<div class="split"><p>共 ${top.length} 对　·　P1 ${top.filter(x=>x.priority==='P1').length} 对　·　P2 ${top.filter(x=>x.priority==='P2').length} 对</p>${button('导出去重名单','pairsOut')}</div>
    <p class="small">共享切割键的候选共用定位证据。分比较的效应量和文库见下方筛选表。</p><div id="pairlist">${table(fields,top)}</div>`)+
    card('按比较筛选候选',`<div class="filter">${select('ptier','范围',[['primary','正式 S1 / T1'],['all','全部差异候选'],'P1','P2','P3','P4'])}
    ${select('pcomp','比较',[['','全部'],...comps])}${select('pstable','标准化',[['','全部'],['SENSITIVE','敏感'],['KEPT','保留']])}
    <input id="pquery" type="search" aria-label="查找优先关系" placeholder="序列、家族或基因"><button class="right" id="pout">导出筛选表</button></div>
    <div id="pcnt" class="small"></div><div id="ptable"></div>`) +
    card('如何读优先级',`<p>${pill('P1')} 差异 S1、精确 T1、同一比较 E1、当前查询范围内只有一条候选，同时满足 08 稳定性筛选。</p>
    <p>${pill('P2')} 差异 S1 / T1 在该比较内有 E1 或 E2。共享切割键、稳定性未评估或未通过、峰证据有限均可能使其停在本层。</p>
    <p>${pill('P3')} 差异 S1 / T1 缺乏可归属的切割支持。E0 表示有可用库但未取得对应证据，NA 表示比较双方都没有适用文库。</p>
    <p>${pill('P4')} S2 或较弱预测，只作补充。相同 miRNA 的表达校正 P 值不会因靶基因数量增加而获得额外独立证据。</p>`);
  $('pairsOut').onclick=()=>tsv('priority_pairs',top);
  function filter(){
    const a=D.pri.filter(r=>($('ptier').value==='all'||($('ptier').value==='primary'?r.priority!=='P4':r.priority===$('ptier').value))
       &&(!$('pcomp').value||r.comparison===$('pcomp').value)&&(!$('pstable').value||r.depth_check===$('pstable').value)
       &&query(r,$('pquery').value));
    $('pcnt').textContent=`${a.length} 行 · ${unique(a.map(r=>r.sequence_id+' '+r.gene_id)).length} 对 · ${unique(a.map(r=>r.gene_id)).length} 个基因`;
    pageTable('ptable',[...priCols.slice(0,6),['分层',r=>r.grade+' / '+r.tier],['标准化',r=>pill(r.depth_check)],...priCols.slice(6),['降解组覆盖','evaluated_groups'],['候选集合','candidates'],['靶基因表达关系','target_expression']],a);
    $('pout').onclick=()=>tsv('priority',a);
  }
  for(const id of ['ptier','pcomp','pstable','pquery'])$(id).oninput=filter;
  filter();
}
const svg=(w,h,content)=>`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="Arial, PingFang SC, sans-serif" font-size="13" fill="#213e3a"><rect width="${w}" height="${h}" fill="#fff"/>${content}</svg>`;
const label=(x,y,t,fill='#365b54',anchor='start',size=13)=>`<text x="${x}" y="${y}" fill="${fill}" text-anchor="${anchor}" font-size="${size}">${esc(t)}</text>`;
function sites(){
  $('sites').innerHTML=intro('切割位置与降解峰','按序列、基因或坐标检索。峰图沿转录本 5′ → 3′ 展示。各文库单独标尺，不比较库间切割强度。')+
    `<div class="box"><div class="filter"><input type="search" aria-label="查找切割峰" id="eq" placeholder="序列、基因或坐标"><span id="found"></span>
    <select id="eidx" aria-label="选中降解记录"></select></div><div id="einfo"></div></div>`+
    card('T-plot · 全转录本峰型',`<div class="filter">${select('zoom','区间',[['all','整个转录本'],['local','切割键附近 ±50 nt']])}
    ${select('trace','显示',[['both','原始与唯一定位'],['u','仅唯一定位'],['w','兼容起点权重']])}
    <button id="svgout" class="right">导出 SVG</button></div><div id="eplot" class="plot"></div>
    <div class="small">上方标注为相同转录本位置的读数。切换为兼容起点权重时，同一序列按不同基因组起点等分。图中各转录本的权重不能相加。</div>`) +
    card('独立切割键与竞争候选',`<div id="esite"></div><p class="small">每个文库中每个切割键只列一次。一个峰可以与多条成熟序列和多个转录本兼容。无软件记录的库不显示在本表，仍可在上图查看原始峰。</p>`);
  $('eq').oninput=()=>{fillRecords();drawSite()};
  for (const id of ['eidx','zoom','trace']) $(id).oninput=drawSite;
  $('svgout').onclick=()=>exportSVG('eplot','Tplot_'+($('eidx').value||'0'));
  fillRecords();drawSite();
}
function fillRecords(chosen){
  const hits=D.ev.map((x,i)=>[x,i]).filter(([x])=>query([x.gene_id,x.transcript_id,x.sequence_id,x.genomic_bond,x.library,x.assignment,x.evidence],$('eq').value));
  $('eidx').innerHTML=opts(hits.map(([x,i])=>[i,`${x.library} · ${x.sequence_id} · ${x.transcript_id} @ ${x.position} · ${x.evidence}`]));
  if(chosen)$('eidx').value=String(D.ev.indexOf(chosen));
  $('found').textContent=hits.length+' 条';
}
function drawSite(){
  const r=D.ev[$('eidx').value];
  if(!r){$('einfo').innerHTML='<p>未检索到切割记录。</p>';$('eplot').innerHTML=$('esite').innerHTML='';return}
  const libs=D.libs,t=r.transcript_id,p=+r.position,end=D.txlen[t];
  $('einfo').innerHTML=`<div class="split"><h3>${esc(r.sequence_id)} → ${esc(r.gene_id)}　${pill(r.evidence)} ${pill(r.assignment)}</h3>
    <code>${esc(r.genomic_bond)}</code></div><div class="small">${esc(r.grade)} / ${esc(r.match)}　·　${esc(r.tools||'独立搜索')}　·　${esc(r.library)} 第 ${esc(r.record_id)} 条　·　转录本坐标 ${p}</div>
    <div class="stats">${stat('软件类别','Cat '+r.category,'按原始转录本峰高')}
    ${stat('原始 / 唯一',r.raw+' / '+r.U,'reads · 同一转录本位置')}
    ${stat('配对罚分 / MFE 比',num(r.score)+' / '+num(r.mfe_ratio),'Allen 配对规则')}
    ${stat('软件名义 P',num(r.p_nominal),'未校正，非全局 FDR')}</div>
    <div class="grid"><div><h4>软件配对展示</h4><pre>${esc(r.duplex.split(' / ').join('\n'))}</pre></div>
    <div><h4>同键候选</h4><p>${esc(r.candidates.split(';').join(' · '))}</p><div class="small">其中本库同键有软件记录的序列为 ${esc(r.coobserved.split(';').join('、'))}。这些记录共用位置证据。</div></div></div>`;
  const local=$('zoom').value==='local',mode=$('trace').value;
  const low=local?Math.max(1,p-50):1,high=local?Math.min(end,p+50):end;
  const X=i=>123+(i-low)/Math.max(1,high-low)*842;
  let body=label(22,22,`${t}   ·   5′ → 3′    /    ${low}–${high} nt`,'#123e39','start',15)+label(969,22,`切割产物起点 ${p}`,'#a34d1c','end',14);
  body+=label(22,46,mode==='w'?'蓝色为兼容权重 W':mode==='u'?'深绿为唯一定位 U':'浅灰为转录本原始丰度，深绿为唯一定位 U。橙色虚线标记所选位置。');
  libs.forEach((m,i)=>{
    const ys=((D.profiles[t]||{})[m.library]||[]).filter(a=>a[0]>=low&&a[0]<=high);
    const cut=ys.find(x=>x[0]===p)||[p,0,0,0];
    const base=189+i*163,top=base-101;
    const indices=mode==='w'?[3]:mode==='u'?[2]:[1,2];
    const ymax=ys.reduce((v,x)=>Math.max(v,...indices.map(j=>x[j])),1);
    body+=label(22,top+12,m.library,'#143d36','start',15)+label(22,top+32,m.group+' 组')+label(117,top+4,num(ymax),'#537069','end',11)+label(117,base+4,'0','#537069','end',11);
    body+=`<path d="M123 ${top}H965 M123 ${base-50}H965 M123 ${base}H965" fill="none" stroke="#dce6df"/>`;
    body+=label(965,top-8,`当前位置　原始 ${cut[1]}　 U ${cut[2]}　 W ${+cut[3].toFixed(3)}`,'#123d36','end');
    for (const j of indices) {
      const path=ys.filter(a=>a[j]>0).map(a=>`M${X(a[0]).toFixed(2)} ${base}v-${Math.max(.7,a[j]/ymax*100).toFixed(2)}`).join('');
      body+=`<path d="${path}" fill="none" stroke="${['','#b3c3c2','#097551','#416fa4'][j]}" stroke-width="${j===1?3:1.8}"/>`;
    }
    body+=`<path d="M${X(p)} ${top-4}V${base+3}" stroke="#c05d26" stroke-dasharray="4 3" stroke-width="1.5" fill="none"/>`;
    if(cut[indices.at(-1)])body+=`<circle cx="${X(p)}" cy="${base-100*cut[indices.at(-1)]/ymax}" r="3.5" fill="#b45218"/>`;
    for(let k=0;k<=4;k++){
      const ix=Math.round(low+(high-low)*k/4);
      body+=label(X(ix),base+18,ix,'#59736c','middle',11);
    }
  });
  $('eplot').innerHTML=svg(1000,62+163*libs.length,body);
  $('esite').innerHTML=table([['文库','library'],['组','group'],['兼容原始数','raw_possible'],['独立 U','U'],['起点可分配 W',x=>num(x.W_allocated)],['软件行数','n_records'],['最佳证据',x=>pill(x.evidence)],['本库有记录的候选','observed_guides']],
     D.site_observations.filter(z=>z.genomic_bond===r.genomic_bond));
}
function network(){
  $('network').innerHTML=intro('按切割键组织的调控网络','每个节点代表一条成熟序列、一个基因组切割键或一个基因。实线表示该比较的差异候选有 E1/E2 同位点支持，虚线标出其他可能解释该峰的序列。')+
  `<div class="box"><div class="filter">${select('networkComp','比较',comps)}
  ${select('networkGrade','范围',[['S1','S1 / T1 正式'],['all','含补充候选']])}
  <input id="networkQuery" type="search" aria-label="筛选网络" placeholder="基因、miRNA 或位点">
  <button id="netsvg" class="right">导出 SVG</button>${button('导出关系表','nettsv')}</div>
  <p class="small" id="netcount"></p><div id="netplot" class="plot"></div><div id="nettable"></div></div>`;
  function draw(){
    const comp=$('networkComp').value,primary=$('networkGrade').value==='S1';
    const allowed=new Set(D.pri.filter(x=>x.comparison===comp&&['P1','P2'].includes(x.priority)).map(x=>x.sequence_id+' '+x.gene_id));
    const all=D.net.filter(x=>x.comparison===comp&&query(x,$('networkQuery').value));
    const active=x=>x.supported_DE_guides.split(';').filter(s=>!primary||allowed.has(s+' '+x.gene_id));
    const net=all.filter(x=>active(x).length).map(x=>{
      const ids=active(x),kept=t=>ids.includes(t.split('=')[0]);
      const refs=x.guide_evidence.split(';').filter(kept);
      return {...x,supported_DE_guides:ids.join(';'),DE_directions:x.DE_directions.split(';').filter(kept).join(';'),
        guide_evidence:refs.join(';'),libraries:unique(refs.map(t=>t.split('=')[1].split(':')[0])).sort().join(';')};
    });
    for(const x of net){
      x.mixed_direction=String(+ (unique(net.filter(r=>r.gene_id===x.gene_id).flatMap(r=>r.DE_directions.split(';').map(z=>z.split('=')[1]))).length>1));
    }
    $('nettsv').onclick=()=>tsv('network_'+comp,net);
    const genes=unique(net.map(x=>x.gene_id));
    const guides=unique(net.flatMap(x=>x.candidates.split(';')));
    let s=label(24,25,'成熟序列')+label(405,25,'切割键（上游 > 下游）')+label(797,25,'基因及注释名');
    const anchors=unique(net.map(x=>x.genomic_bond));
    const h=64+Math.max(guides.length,anchors.length,genes.length)*43;
    const Y=(ids,id)=>46+(ids.indexOf(id)+.5)*(h-57)/ids.length;
    const line=(a,y,b,z,c,dashed)=>`<path d="M${a} ${y}C${(a+b)/2} ${y},${(a+b)/2} ${z},${b} ${z}" stroke="${c}" stroke-width="${dashed?1.2:1.85}" ${dashed?'stroke-dasharray="5,4"':''} opacity=".74" fill="none"/>`;
    function networkMatch(row,q){
      const refs=new Set(row.guide_evidence.split(';').filter(s=>s.startsWith(q+'=')).map(s=>s.split('=')[1]));
      const hits=evFor(q,row.gene_id).filter(z=>z.genomic_bond===row.genomic_bond&&refs.has(z.library+':'+z.evidence));
      hits.sort((a,b)=>a.evidence.localeCompare(b.evidence)||a.category-b.category||b.U-a.U);
      if(!hits.length)throw Error('网络和峰图对应关系缺失');
      return hits[0];
    }
    function netLink(row,q){
      return `<button class="link" ${attrs(networkMatch(row,q))}>${esc(q)}</button>`;
    }
    function node(a,b,w,name,bg,col,which=null){
      return `<g ${which?`${attrs(networkMatch(which,active(which)[0]))} class="interactive"`:''}><rect x="${a}" y="${b-14}" width="${w}" height="28" rx="6" fill="${bg}"/>${label(a+8,b+5,name,col,'start',12)}</g>`;
    }
    for(const x of net){
      const y=Y(anchors,x.genomic_bond);
      for(const q of x.candidates.split(';')){
        const supported=active(x).includes(q);
        s+=line(164,Y(guides,q),357,y,supported?'#11745e':'#978873',!supported);
      }
      s+=line(641,y,774,Y(genes,x.gene_id),'#607a99',false);
    }
    for(const q of guides){
      const act=net.some(x=>active(x).includes(q));
      s+=node(20,Y(guides,q),144,q+(act?'':'  ·  竞争'),act?'#d7eee3':'#f1ede5',act?'#065b44':'#715533');
    }
    for(const k of anchors)s+=node(357,Y(anchors,k),284,k,'#e5edf7','#27466e',net.find(x=>x.genomic_bond===k));
    for(const g of genes){
      const name=net.find(r=>r.gene_id===g).symbol;
      s+=node(774,Y(genes,g),234,g+'   '+(name||'').slice(0,16),'#edf2ec','#214538',net.find(r=>r.gene_id===g));
    }
    $('netcount').textContent=`${comp}　${unique(net.flatMap(active)).length} 条有切割支持的差异候选　·　${anchors.length} 个键　·　${genes.length} 个基因。点击切割键或基因查看代表峰，表中可逐条查看差异候选。`;
    $('netplot').innerHTML=net.length?svg(1025,h,s):'';
    $('nettable').innerHTML=table([['基因','gene_id'],['注释名','symbol'],['当前差异候选',x=>active(x).map(q=>netLink(x,q)).join(' · ')],['全部候选','candidates'],['归属',r=>pill(r.assignment)],['支持文库','libraries'],['切割键','genomic_bond']],net);
  }
  for(const id of ['networkComp','networkGrade','networkQuery'])$(id).oninput=draw;
  $('netsvg').onclick=()=>exportSVG('netplot','network_'+$('networkComp').value);draw();
}

const panelNames={MAIN:'S1 主分析',CLEAVAGE:'S1 有切割支持',CLEAN_ROBUST:'排除标准化敏感',UNSHARED:'仅非共享 T1',S2:'S2 补充',S1_S2:'S1 加 S2',S2_MINUS_TOP:'S2 去首位序列'};
function terms(){
  $('terms').innerHTML=intro('GO 与 KEGG 富集','检验以去重基因为单位。方向属于 miRNA，无法由此判断靶基因的表达方向或通路活性。每个比较、集合、方向及功能库分别进行 BH 校正。')+
  `<div class="box"><div class="filter">${select('cc','比较',comps)}
  ${select('which','集合',unique(D.coverage.map(x=>x.panel)).map(x=>[x,panelNames[x]]))}
  ${select('direction','方向',[['UP','上调'],['DOWN','下调'],['ALL','合并']])}
  ${select('ont','功能库',[['','全部'],'GO_BP','GO_MF','GO_CC','KEGG'])}
  <input id="termFind" type="search" aria-label="查找功能条目" placeholder="编号、功能或基因">
  </div><div class="split"><label><input id="tsig" type="checkbox" checked> 仅显示 BH 校正 P &lt; 0.05</label>
  <div class="flex">${button('导出气泡图','termSvg')}${button('导出所选条目','termOut')}</div></div><div id="termSummary"></div>
  <div id="termFig" class="plot"></div><div id="termTable"></div></div>`+
  card('哪些 miRNA 贡献了主分析信号',`<div class="small">按当前比较和方向查看。列出每条 miRNA 对应的命中基因数，多个候选可共享一个基因。“—”表示该集合未检验此条目。</div><div id="driver"></div>`)+
  card('背景与校正范围',`<div id="bgs"></div><p class="small">背景先限于本比较可评价的同等级 T1 靶基因，再按各功能库的注释覆盖取交集。条目须在有效背景内至少包含 3 个基因。空集、前景等于背景和没有合格条目的情形单独标记。</p>`);
  function draw(){
    const filter=x=>x.comparison===$('cc').value&&x.direction===$('direction').value&&(!$('ont').value||x.family===$('ont').value);
    const inPanel=x=>filter(x)&&x.panel===$('which').value;
    const selected=x=>query(x,$('termFind').value);
    const all=D.ora.filter(inPanel),data=all.filter(x=>selected(x)&&(!$('tsig').checked||+x.padj<.05)).sort((a,b)=>a.padj-b.padj);
    const bg=D.coverage.filter(inPanel);
    $('termSummary').innerHTML=`<p class="small">显示 ${data.length} / ${all.length} 个条目。下图按校正 P 展示前 12 项。圆点面积表示命中基因数，颜色表示注释类别。${bg[0]?.removed_guide?'移除序列 '+esc(bg[0].removed_guide):''}</p>`;
    $('termOut').onclick=()=>tsv('enrichment_'+$('which').value,data);
    const points=data.slice(0,12),x0=505,w=418;
    const colors={GO_BP:'#08765e',GO_MF:'#476eae',GO_CC:'#ac6733',KEGG:'#895587'};
    const max=Math.max(1,Math.ceil(Math.max(0,...points.map(r=>-Math.log10(Math.max(+r.padj,1e-300))))));
    const top=Math.max(1,...points.map(r=>+r.k));
    let chart=label(20,21,`${$('cc').value}  /  ${panelNames[$('which').value]}  /  ${$('direction').value}`,'#133c36','start',14);
    Object.entries(colors).forEach(([k,c],i)=>chart+=label(564+i*105,21,'● '+k,c));
    const h=100+points.length*37;
    for(let j=0;j<=5;j++){
      const x=x0+w*j/5;
      chart+=`<line x1="${x}" y1="37" x2="${x}" y2="${h-48}" stroke="#dbe4df"/>`+label(x,h-29,(max*j/5).toFixed(1),'#53756b','middle',11);
    }
    chart+=label(x0+w/2,h-8,'−log₁₀ (BH 校正 P)','#365b54','middle');
    points.forEach((r,i)=>{
      const y=57+i*37,x=x0+w*(-Math.log10(Math.max(+r.padj,1e-300)))/max;
      chart+=label(12,y+5,r.term_id,colors[r.family],'start',12);
      chart+=label(107,y+5,r.term_name.length>51?r.term_name.slice(0,48)+'…':r.term_name,'#203d38','start',12);
      chart+=`<path stroke="${colors[r.family]}" stroke-opacity=".33" stroke-width="2" d="M${x0} ${y} H${x}"/><circle cx="${x}" cy="${y}" fill="${colors[r.family]}" r="${Math.max(3,12*Math.sqrt(+r.k/top))}"><title>${esc(r.term_name+' · '+r.k+' / '+r.n+' · q '+num(r.padj))}</title></circle>`;
      chart+=label(987,y+5,r.k+'/'+r.n,colors[r.family],'end');
    });
    $('termFig').innerHTML=points.length?svg(1000,h,chart):'';
    pageTable('termTable',[['功能库','family'],['编号','term_id'],['条目','term_name',true],['命中 / 前景',x=>x.k+' / '+x.n],['条目 / 背景',x=>x.K+' / '+x.N],['富集倍数',x=>num(x.fold)],['校正 P',x=>num(x.padj)],['去重基因','genes',true]],data,15);
    $('driver').innerHTML=table([['编号','term_id'],['序列及基因数','guide_degrees',true],['命中数','k'],['有切割支持','n_cut'],['尺度稳健','n_stable'],['主分析 q',x=>num(x.padj)],['去敏感 q',x=>num(x.CLEAN_ROBUST_q)],['非共享 q',x=>num(x.UNSHARED_q)],['切割限定 q',x=>num(x.CLEAVAGE_q)]],D.drivers.filter(x=>filter(x)&&selected(x)));
    $('bgs').innerHTML=table([['库','family'],['原始背景','background'],['有效背景 N','N'],['原始前景','foreground'],['有效前景 n','n'],['双方向基因','mixed'],['校正条目','tests'],['显著条目','significant'],['状态','status']],bg);
  }
  for(const id of ['cc','which','direction','ont','termFind','tsig'])$(id).oninput=draw;
  $('termSvg').onclick=()=>exportSVG('termFig','ORA_'+$('cc').value+'_'+$('which').value+'_'+$('direction').value);
  draw();
}
function methods(){
  const fig={pca:'主成分分析',correlation:'样本相关性',S1_volcano:'S1 差异表达',S1_priority:'S1 差异优先序列'};
  const L=D.libs,all=D.sample;
  const tools=unique(D.sources?Object.keys(D.sources).flatMap(t=>t.split(/[;,]/)):[]);
  $('methods').innerHTML=intro('输入、质控与判定口径','读取 01–09 的既有结果。下方各图保留项目原有分析集与比较方向。')+
    `<div class="stats">${stat('small RNA 文库',all.length,'组别 '+unique(all.map(x=>x.group)).join(' / '))}
    ${stat('Clean reads',fmt(sum(all,'clean')),'全部保留样本')}
    ${stat('成熟序列分级',(D.catalog.S1||0)+' / '+(D.catalog.S2||0),'S1 / S2 · 包括未检出')}
    ${stat('降解文库',L.length,fmt(sum(L,'retained'))+' 条有效标签')}</div>`+
    card('01–07　测序、候选与非冗余计数',table([['样本','sample'],['组','group'],['Clean',x=>fmt(x.clean)],['精确计数',x=>fmt(x.exact)],['S1',x=>fmt(x.S1_reads)],['S2',x=>fmt(x.S2_reads)],['S1 占比',x=>pct(x.S1_reads,x.clean)]],all)+
    (D.guide.some(r=>r.classified_te==='NA')?'<p>TE 分类重叠未评估，不能据此排除转座子来源。</p>':'')+
    (D.qc.length?`<details><summary>查看原始及清洗后读数</summary>${table([['样本','sample'],['组','group'],['原始 reads',x=>fmt(x.raw)],['Clean reads',x=>fmt(x.clean)],['保留率',x=>pct(x.clean,x.raw)],['放行','status']],D.qc)}</details>`:'')+
    `<div class="grid"><div><br><h4>候选双臂的软件支持数</h4>${bars(tools.map(t=>[t,Object.entries(D.sources).filter(([k])=>k.split(/[;,]/).includes(t)).reduce((s,a)=>s+a[1],0)]))}</div>
    <div><br><h4>S1 + S2 精确计数按长度汇总</h4>${bars(D.seq_lengths.map(([k,n])=>[k+' nt',n]))}</div></div>
    <p class="small">一对双臂可由多个软件同时支持。相同成熟序列只计一次，无法由序列计数确定唯一前体来源。</p>`)+
    card('08　表达检验与重复一致性',table([['比较','comparison'],['等级','grade'],['检验范围','tested'],['可评价','evaluated'],['Cook 异常','cook'],['过 FDR','fdr05'],['达到双门槛','priority'],['上调','up'],['下调','down']],D.de)+
      `<div class="grid">${Object.entries(D.images).map(([k,v])=>`<figure><figcaption>${fig[k]}</figcaption><img alt="${fig[k]}" src="${v}"></figure>`).join('')}</div>`)+
    card('09　统一成熟序列和切割位置',`<p>TargetFinder、psRobot、sRNAminer 在同一序列、同一转录本和精确锚点上投票。miRNA 第 10、11 位标准配对且相邻时，至少两款支持记为 T1，一款为 T2。非标准中心保留为 T3。</p>`+
      table([['比较','comparison'],['分层','grade'],['预测级别','tier'],['差异序列','de_guides'],['有预测结果','hit_guides'],['关系数','pairs'],['基因数','genes'],['标准化敏感','sensitive']],D.layers.filter(x=>x.tier==='T1')))+
    card('10　标签去向与分库核验',table([['文库','library'],['原始',r=>fmt(r.raw)],['清洗',r=>fmt(r.clean)],['有效',r=>fmt(r.retained)],['比对',r=>fmt(r.mapped)],['唯一位置',r=>fmt(r.unique)],['多基因',r=>fmt(r.multi_gene)],['同基因多起点',r=>fmt(r.multi_end)],['上游不明',r=>fmt(r.uncertain_bond)],['UMI','umi']],D.libs)+
      '<p>Bowtie 全长精确匹配，展开所有位置。重复转录本投影至同一键只计一次。唯一归属 U 要求相同基因、相同起点、相同上游。W 将标签丰度按不同 5′ 起点等分，上游不明确时只保留起点支持。UMI 未核实的读数不等同于独立分子数。</p>'+
      `<details><summary>展开各文库逐长度映射率</summary>${table([['文库','library'],['长度','nt'],['有效','retained'],['映射','mapped'],['映射率',x=>pct(x.mapped,x.retained)],['唯一归属','unique']],L.flatMap(r=>r.lengths))}</details>`)+
    card('10–12　如何解读',`<p>使用 PAREsnip2 Allen 规则，配对罚分 ≤ 4，MFE 比 ≥ 0.7，名义 P ≤ 0.05，保留类别 0–3。软件 P 值基于转录本，不能解读为全局 FDR。</p>
    <p>${pill('E1')} 同一文库和转录本精确 T1/T2，原类别 0/1，U ≥ 2，剔除不可唯一归属的标签后仍是该转录本最高峰或并列最高峰。</p>
    <p>${pill('E2')} 有精确匹配和唯一定位 reads，但未满足 E1 的全部条件。${pill('E3')} 缺唯一标签或没有精确锚点。${pill('E0')} 未检出符合条件的证据。<b>NA</b> 缺可评价的文库。</p>
    <p>“单一候选”仅限本轮查询范围。候选共享与标签歧义分别评价。标准化敏感保留 08 主结果，P1 要求同一比较在本次全部标准化与留出情景下方向和门槛保持。未检出峰不能排除其他调控机制。</p>
    <p>GO / KEGG 以去重基因为单位做上尾超几何检验。切割限定背景只在同一比较下有可定位切割支持的 S1/T1 关系中取基因。富集反映计算注释关联，相关的 miRNA 和基因家族可能放大显著性。</p>
    <p class="small"><a href="https://academic.oup.com/nar/article/46/17/8730/5051834">PAREsnip2 方法原文</a>　·　<a href="https://bowtie-bio.sourceforge.net/manual.shtml">Bowtie 1 比对说明</a></p>`);
}
home();priorities();sites();network();terms();methods();show('home');
