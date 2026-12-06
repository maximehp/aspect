"""Render the compact source frontier table as an offline, self-contained viewer."""
import csv,json,sys
from pathlib import Path
from source_frontier import labels,methods,colours,options

page=r'''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Aspect World · Spherical illumination</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#0e161f;color:#e9eff4;font:16px/1.5 system-ui,sans-serif}
main{max-width:1180px;margin:auto;padding:28px 4%}h1{font-size:clamp(24px,4vw,40px);font-weight:550;line-height:1.14;margin:8px 0}
p{max-width:900px;color:#b2c1cd}small{letter-spacing:.12em;color:#8bd9ce}
section{background:#17222e;border:1px solid #34424f;border-radius:12px;margin:16px 0;padding:16px}
nav,.series{display:flex;gap:10px;flex-wrap:wrap}button,select{background:#101b25;color:inherit;border:1px solid #526274;border-radius:6px;font:inherit;padding:6px;cursor:pointer}
button[aria-pressed=false]{opacity:.47;text-decoration:line-through}button:focus-visible,select:focus-visible,circle:focus-visible{outline:3px solid white}
.series button{font-size:14px;border-color:var(--ink);border-left:6px solid var(--ink)}svg{display:block;width:100%;min-width:690px;margin:8px 0}
.scroll{overflow-x:auto}circle{cursor:pointer}table{width:100%;border-collapse:collapse;text-align:right;font-variant-numeric:tabular-nums}
td,th{padding:7px;border-bottom:1px solid #34424f;white-space:nowrap}td:first-child,th:first-child{text-align:left}
tr.selected{background:#273e50}code{overflow-wrap:anywhere;color:#a8e2db}strong{color:#fff}#read{min-height:140px}
</style><main><small>ASPECT WORLD &nbsp; / &nbsp; HARD RAYS</small>
<h1>What does a more accurate moving shadow cost?</h1>
<p>Truck Town · 3840 × 2160 · Apple M5 Pro · AC at timing endpoints · Two moving spherical emitters · Direct illumination only. Each point is one renderer configuration over two runs of 24 changing states. Lower left is better.</p>
<section>
<nav>
<label>Reference<br><select id="ref"><option value="cycles">Independent Cycles</option><option value="world">Dense World proxy</option></select></label>
<label>Error region and motion<br><select id="metric"></select></label>
<label>Time<br><select id="clock"><option value="mean_ms">Complete mean</option><option value="p95_ms">Complete p95</option><option value="p99_ms">Complete p99</option><option value="GPU_ms">GPU service</option></select></label>
</nav>
<div class="scroll"><svg id="plot" viewBox="0 0 980 425" role="group" aria-label="Log time against log display error"></svg></div>
<p id="noise"></p>
<div id="series" class="series"></div><p><button id="all">Show all</button> <button id="few">Focus comparison</button> <button id="best">Best measured points on these two axes</button></p>
</section>
<section id="read" aria-live="polite"></section>
<details open><summary>Visible measurements, ordered by time</summary>
<div class="scroll"><table><thead><tr><th>Route and budget</th><th>RMS</th><th>Mean ms</th><th>FPS</th><th>p95 ms</th><th>GPU ms</th><th>Metal MB</th></tr></thead><tbody id="rows"></tbody></table></div></details>
<section><strong>How to read this comparison</strong>
<p>Both axes are logarithmic. Select points or table rows for flags and costs. Lines connect budgets within a family only. Gaps and absent combinations are unmeasured. The direction budget excludes adaptive decisions, discovery and some pilot work. All of that work is charged to the complete frame. The measured frontier button compares only the two current axes within the visible set.</p>
<p>Error is display RGB RMS in 8-bit codes. Motion compares signed frame changes. Worst tile uses disjoint 120 × 120 blocks. The penumbra covers a 240 × 240 native crop at (960,1200). Pose 32 follows a cut. The later penumbra pair exercises warm history. Only the temporal route reuses previous frames. Early stop and temporal filtering can introduce bias. Conventional adaptive and residual methods preserve expectation only under their stated ideal sampling assumptions before display.</p>
<p>Cycles uses two 12-path full-image draws or two 256-path crop draws. World averages eight randomized 256-direction draws before display. The half split gives a noise diagnostic. It cannot detect shared mistakes. The World proxy shares the target model and many code paths. Cycles differs in material, footprint and contact behavior. A point winning one metric cannot establish matched physical or perceptual accuracy. No live presentation, input latency, or external engine with equivalent spherical visibility was measured. Godot Fast point took 3.369 ms (297 FPS) historically on battery and is excluded from the curves.</p>
<p>Reproduce from the Aspect checkout with <code>world/strategy/source_frontier.py</code>. See <code>SOURCE_FRONTIER.md</code> and <code>source_frontier.csv</code> beside it. All data shown here are embedded. No network access is required.</p></section></main>
<script>
const {data,split,labels,colours,flags}=PAYLOAD;
const names={full0:"Full image · 0–1",tile0:"Worst tile · 0–1",motion0:"Full motion · 0–1",motionTile0:"Worst tile motion · 0–1",full31:"Full image · cut",tile31:"Worst tile · cut",motion31:"Full motion · cut",motionTile31:"Worst tile motion · cut",crop0:"Penumbra · 0–1",cropMotion0:"Penumbra motion · 0–1",crop5:"Penumbra · 5–6",cropMotion5:"Penumbra motion · 5–6"};
const $=id=>document.getElementById(id),fmt=(n,d=2)=>Number.isFinite(n)?n.toFixed(d):"—";
const families=Object.keys(labels).filter(f=>data.some(d=>d.mode.startsWith(f)));
let shown=new Set(families),selected="L64",front=false;
for(let [key,v] of Object.entries(names))$("metric").add(new Option(v,key));
$("metric").value="cropMotion5";
function pick(m){selected=m;draw()}
function draw(){
 const e=$("ref").value+"_"+$("metric").value,t=$("clock").value;
 let a=data.filter(d=>shown.has(d.mode[0])&&d[t]>0&&d[e]>0).sort((x,y)=>x[t]-y[t]);
 if(front)a=a.filter((d,i,b)=>b.slice(0,i).every(q=>q[e]>d[e]));
 if(!a.some(d=>d.mode===selected))selected=a[0]?.mode;
 const range=k=>{let v=data.map(d=>Math.log10(d[k]));let l=Math.min(...v)-.04,h=Math.max(...v)+.04;return x=>(Math.log10(x)-l)/(h-l)};
 const rx=range(t),ry=range(e),x=v=>88+850*rx(v),y=v=>350-305*ry(v);
 let s='<g fill="#b8c9d7" font-size="16"><text x="88" y="22">Display RGB RMS · codes</text><text x="500" y="413" text-anchor="middle">'+$("clock").selectedOptions[0].text+' · ms</text>';
 for(let axis of [0,1]){
   let k=axis?e:t,v=data.map(d=>d[k]),lo=Math.min(...v),hi=Math.max(...v);
   for(let i=0;i<=5;i++){
     let q=lo*Math.pow(hi/lo,i/5),p=axis?y(q):x(q);
     s+=axis?`<path stroke="#354553" d="M88 ${p}H938"/><text x="77" y="${p+5}" text-anchor="end">${q.toPrecision(3)}</text>`:`<path stroke="#354553" d="M${p} 45V350"/><text x="${p}" y="376" text-anchor="middle">${q.toPrecision(3)}</text>`;
   }
 }
 s+='</g>';
 for(const f of families){
   let line=a.filter(d=>d.mode[0]===f).sort((u,v)=>+u.mode.slice(1)-v.mode.slice(1)).map(d=>x(d[t])+','+y(d[e])).join(' ');
   if(!front)s+=`<polyline fill="none" stroke="${colours[f]}" points="${line}" opacity=".65" stroke-width="2"/>`;
 }
 for(const d of a){
   let name=d.mode,desc=labels[name[0]]+' '+name.slice(1)+' · '+fmt(d[t])+' ms · '+fmt(d[e],4)+' RMS';
   s+=`<circle role="button" tabindex="0" aria-label="${desc}" data-pick="${name}" cx="${x(d[t])}" cy="${y(d[e])}" r="${selected===name?8:5.5}" stroke="${selected===name?'white':'#121923'}" stroke-width="2" fill="${colours[name[0]]}"><title>${desc}</title></circle>`;
 }
 $("plot").innerHTML=s;
 $("noise").textContent="Reference half-split RMS "+fmt(split[e],4)+" codes. Select a series to hide or restore it.";
 $("series").innerHTML=families.map(f=>`<button style="--ink:${colours[f]}" data-toggle="${f}" aria-pressed="${shown.has(f)}">${f} · ${labels[f]}</button>`).join('');
 $("best").setAttribute("aria-pressed",front);$("best").style.textDecoration="none";$("best").style.opacity=1;
 $("rows").innerHTML=a.map(d=>`<tr class="${selected===d.mode?'selected':''}"><td><button data-pick="${d.mode}">${d.mode} · ${labels[d.mode[0]]}</button></td>${[fmt(d[e],4),fmt(d.mean_ms),fmt(d.fps),fmt(d.p95_ms),fmt(d.GPU_ms),fmt(d.Metal_MB,1)].map(v=>'<td>'+v+'</td>').join('')}</tr>`).join('');
 const d=a.find(d=>d.mode===selected);
 $("read").innerHTML=d?`<strong>${d.mode} · ${labels[d.mode[0]]} · ${fmt(d[e],4)} RMS</strong><p>Complete ${fmt(d.mean_ms)} ms (${fmt(d.fps)} FPS). Run means ${fmt(d.run1_ms)} and ${fmt(d.run2_ms)} ms. P95 / P99 ${fmt(d.p95_ms)} / ${fmt(d.p99_ms)} ms. GPU ${fmt(d.GPU_ms)} ms. Metal ${fmt(d.Metal_MB,1)} MB. Process ${fmt(d.RSS_MB,1)} MB may overlap.</p><code>${flags[d.mode]}</code>`:"No selected measurement.";
}
document.addEventListener('click',ev=>{let b=ev.target.closest('[data-pick],[data-toggle],button');if(!b)return;
 if(b.dataset.pick)return pick(b.dataset.pick);
 let f=b.dataset.toggle;if(f)shown.has(f)?shown.delete(f):shown.add(f);
 if(b.id==='few')shown=new Set('SAJFPVL');
 if(b.id==='all')shown=new Set(families);
 front=b.id==='best'?!front:false;draw()});
document.addEventListener('keydown',ev=>{if(ev.target.tagName==='circle'&&['Enter',' '].includes(ev.key)){ev.preventDefault();pick(ev.target.dataset.pick)}});
document.addEventListener('change',()=>{front=false;draw()});draw();
</script></html>'''

def write(table,dest):
    rows=[]
    with table.open() as f:
        for r in csv.DictReader(f):
            v={k:float(x) for k,x in r.items() if k!='mode' and x}
            if r['mode']=='split':split=v
            else:rows.append(dict(mode=r['mode'],**v))
    flags={}
    for row in rows:
        k=row['mode']
        flags[k]=({'T':'Disposable history build · ','F':'Disposable growing minimum build · '}.get(k[0],''))+options(k[0],int(k[1:]))
    data=dict(data=rows,split=split,labels=labels,colours=colours,flags=flags)
    dest.write_text(page.replace('PAYLOAD',json.dumps(data,allow_nan=False)))

if __name__=='__main__':
    write(Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('source_frontier.csv'),Path(sys.argv[1]))
