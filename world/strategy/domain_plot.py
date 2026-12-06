"""Draw joint model and independent physical error from reusable tables."""
import sys
sys.dont_write_bytecode=True
from domain_frontier import csv,Image,ImageDraw,Path,labels,tiers,worst,np,sf
palette=dict(S='#3acea9',F='#eeca62',A='#68bafb',R='#b7a2fa',P='#ff8755',T='#f3f5f8',C='#ef8cd3')
def plot(files,path,note=None):
    rows=[r for f in files for r in csv.DictReader(Path(f).open())]
    im=Image.new('RGB',(1540,1080),'#111f2c');pen=ImageDraw.Draw(im)
    def label(x,y,s,size=18,fill='white',anchor='la'):
        pen.text((x,y),s,font=sf.font(size),fill=fill,anchor=anchor)
    label(24,20,'Native 4K    /    M5 Pro    /    Kitchen includes metallic return in World only    /    lower left is better',28)
    for i,k in enumerate(palette):
        label(22+210*i,72,'●  '+labels[k],21,palette[k])
    for row,(name,title) in enumerate([('town','Truck Town'),('second','Country Kitchen')]):
        for col,(ref,tier) in enumerate([('model',1),('cycles','working')]):
            limit=dict(tiers(ref))[tier]
            points=[(r['mode'],float(r['mean']),worst(r,ref,limit)) for r in rows
                    if r['scene']==name and r['power']=='AC' and r['mode'][0] in palette]
            if not points:continue
            x0,y0=100+750*col,165+445*row
            label(x0,y0-40,title+'     /     '+('World, s = 1' if not col else 'Cycles, working'),22)
            base=min(.5,min(z for k,t,z in points)*.83)
            top=max(1.2,max(z for k,t,z in points)*1.22)
            left=min(t for k,t,z in points)*.8;right=max(t for k,t,z in points)*1.18
            def px(t):return x0+635*np.log(t/left)/np.log(right/left)
            def py(z):return y0+329*np.log(top/z)/np.log(top/base)
            ticks=[q*10**p for p in range(-2,5) for q in (1,2,5)]
            for t in ticks:
                if left<=t<=right:
                    pen.line((px(t),y0,px(t),y0+329),'#39454c')
                    label(px(t),y0+341,f'{t:g}',anchor='ma')
                if base<=t<=top:
                    pen.line((x0,py(t),x0+635,py(t)),'#c7c8c9' if t==1 else '#39454c')
                    label(x0-13,py(t),f'{t:g}',anchor='rm')
            for f,c in palette.items():
                pos=[(px(t),py(z)) for k,t,z in sorted(points,key=lambda x:int(x[0][1:])) if k[0]==f]
                if len(pos)>1:pen.line(pos,c,3)
                for x,y in pos:pen.ellipse((x-5,y-5,x+5,y+5),fill=c)
    label(25,1002,'Horizontal axis     Complete ms per frame        Vertical axis     Worst error divided by its frozen limit. Tier metrics pass at or below 1.',19)
    label(25,1034,note or 'Both axes logarithmic. Each point is a measured setting. The tables include all variants, reference noise and timing spread.',18,'#c2d0db')
    im.save(path)


def viewer(files,path):
    import json
    from domain_frontier import metrics,groups
    payload=dict(rows=[r for f in files for r in csv.DictReader(Path(f).open())],
                 labels=labels,metrics=metrics,groups=groups,
                 limits={r:dict(tiers(r)) for r in ('cycles','model')})
    page=r'''<!doctype html><html lang=en><meta charset=utf-8>
<meta name=viewport content="width=device-width, initial-scale=1">
<title>Aspect World · Aperture costs</title>
<style>
body{margin:auto;max-width:1120px;padding:28px;background:#101c29;color:#edf6ff;font:16px/1.55 system-ui}
h1{font:500 clamp(23px,4vw,38px)/1.2 system-ui;margin:12px 0}
small{color:#92e6d6;letter-spacing:.12em}p{color:#bfd0de;max-width:920px}
nav{display:flex;flex-wrap:wrap;gap:16px}select,button{background:#162737;color:inherit;border:1px solid #52687b;border-radius:6px;font:inherit;padding:4px 9px;cursor:pointer}
article{background:#162737;border-radius:12px;padding:16px;margin:15px 0}
svg{width:100%;min-width:650px}circle{cursor:pointer}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}
th,td{text-align:right;white-space:nowrap;padding:5px 8px;border-bottom:1px solid #425267}
td:first-child,th:first-child{text-align:left}.pass{color:#92e6d6}.fail{color:#ffbd89}
tr.picked{background:#2c4861}button:focus-visible,circle:focus-visible,select:focus-visible{outline:3px solid white}
</style>
<small>ASPECT WORLD &nbsp; / &nbsp; NATIVE 4K &nbsp; / &nbsp; APPLE M5 PRO</small>
<h1>How much does the required accuracy cost?</h1>
<p>Two animated spherical lights. In Kitchen, World and its dense target retain metallic return. Cycles is direct only. Kitchen threshold results mix differences in transport and accuracy. Each point comes from two runs. Click a point or a table row for its limiting error and ray count.</p>
<nav>
<label>Development scene<br><select id=scene><option value=town>Truck Town</option><option value=second>Country Kitchen</option></select></label>
<label>Reference<br><select id=ref><option value=cycles>Independent Cycles</option><option value=model>Dense World</option></select></label>
<label>Frozen tier<br><select id=tier></select></label>
<label>Structural compilation<br><select id=life><option value=0>Already compiled</option><option>64</option><option>3600</option></select> frames</label>
</nav>
<article><div id=winners></div><div class=scroll><svg viewBox="0 0 990 400" id=plot></svg></div>
<p>Lower left is better. Axes are logarithmic. A score of 1 means the largest error is exactly at its ceiling. Time includes dynamic work and host gaps through offscreen completion. Structural compilation adds its cost divided by the selected lifetime. Other startup, game and display costs are excluded.</p></article>
<article id=detail></article>
<div class=scroll><table><thead><tr><th>Method</th><th>ms</th><th>FPS</th><th>Score</th><th>p95 ms¹</th><th>GPU ms¹</th><th>Metal MB</th><th>Compile ms</th></tr></thead><tbody id=list></tbody></table></div>
<p>¹ Original frame measurements. Peak sampled Metal allocation may overlap host memory. Shadow calls come from a separate instrumented build. Full and crop scores use RMS display RGB, signed frame differences, worst 120² tiles and crop peaks. Split reference errors estimate noise. Passing a tier does not prove physical convergence, perceptual equivalence or broad advantage. No Godot point-light result is eligible.</p>
<script>
const data=DATA, el=id=>document.getElementById(id), val=id=>el(id).value,
 names=['Hardware alternatives','Earlier aperture','New domains'], colours=['#65cfbf','#ffac71','#b4a6ff'],
 f=(x,n=2)=>Number(x).toFixed(n), text=(x,y,t,a='middle')=>`<text x="${x}" y="${y}" text-anchor="${a}" fill="#d4e2ee" font-size="16">${t}</text>`;
let selected;
function choose(id){selected=id;draw()}
function reset(){
 let tiers=Object.keys(data.limits[val('ref')]);if(val('ref')==='model')tiers.sort((a,b)=>b-a);
 el('tier').innerHTML=tiers.map(k=>'<option>'+k+'</option>').join('');
 el('tier').value=val('ref')==='model'?'1':'working';draw()
}
function draw(){
 let ref=val('ref'),limits=data.limits[ref][val('tier')],life=+val('life'),
 rows=data.rows.filter(r=>r.scene===val('scene')),split=rows.find(r=>r.mode==='split'),
 pts=rows.filter(r=>r.power==='AC').map(r=>{
 let time=+r.mean+(life?r.compile/life:0),scores=data.metrics.map((k,i)=>r[ref+'_'+k]/limits[i]),
 y=Math.max(...scores),i=scores.indexOf(y),g=data.groups.findIndex(k=>k.includes(r.mode[0]));
 return {r,time,y,i,g,id:r.mode}
 }).sort((a,b)=>a.time-b.time);
 el('winners').innerHTML=names.map((n,j)=>{
 let p=pts.find(p=>p.g===j&&p.y<=1);
 return `<div style="color:${colours[j]}">${n} · ${p?p.id+' · '+f(p.time)+' ms · '+f(1000/p.time)+' FPS':'none qualified'}</div>`
 }).join('');
 let map=(a,b,lo,hi)=>v=>lo+(hi-lo)*Math.log(v/a)/Math.log(b/a);
 let x=map(.8*pts[0].time,1.2*pts.at(-1).time,89,968), ys=pts.map(p=>p.y),
 y=map(.78*Math.min(1,...ys),1.24*Math.max(1,...ys),340,25);
 let p=pts.find(p=>p.id===selected)||pts.find(p=>p.y<=1)||pts[0];selected=p.id;
 let svg=text(535,394,'Complete ms per frame')+text(5,18,'Score','start');
 for(let i=-3;i<=5;i++)for(let n of [1,2,5]){
 let t=n*10**i,xx=x(t),yy=y(t);
 if(xx>=89&&xx<=968)svg+=`<path d="M${xx} 25V340" stroke="#35495a"/>`+text(xx,366,t);
 if(yy>=25&&yy<=340)svg+=`<path d="M89 ${yy}H968" stroke="${t===1?'white':'#35495a'}"/>`+text(77,yy+5,t,'end');
 }
 for(let q of pts)svg+=`<circle tabindex="0" role="button" aria-label="${q.id}" cx="${x(q.time)}" cy="${y(q.y)}" r="${q===p?9:6}" stroke="${q===p?'white':'#162737'}" fill="${colours[q.g]}" onclick="choose('${q.id}')" onkeydown="if(event.key==='Enter')choose('${q.id}')"><title>${q.id} · ${f(q.time)} ms · score ${f(q.y,3)}</title></circle>`;
 el('plot').innerHTML=svg;
 let k=ref+'_'+data.metrics[p.i],r=p.r;
 el('detail').innerHTML=`<b>${p.id} · ${data.labels[p.id[0]]} · ${f(p.time)} ms · ${f(1000/p.time)} FPS</b><br>Limiting check · ${data.metrics[p.i]} · ${f(r[k],4)} of ${limits[p.i]} codes · split ${f(split[k],4)}<br>Shadow queries in first two frames · ${(+r.rays0).toLocaleString()} / ${(+r.rays1).toLocaleString()}<br>Original run means · ${f(r.run1)} / ${f(r.run2)} ms`;
 el('list').innerHTML=pts.map(q=>`<tr class="${q===p?'picked':''}" onclick="choose('${q.id}')"><td><button>${q.id}</button> ${data.labels[q.id[0]]}</td><td>${f(q.time)}</td><td>${f(1000/q.time)}</td><td class="${q.y<=1?'pass':'fail'}">${f(q.y,4)}</td><td>${f(q.r.p95)}</td><td>${f(q.r.gpu)}</td><td>${f(q.r.metal,1)}</td><td>${f(q.r.compile)}</td></tr>`).join('')
}
el('ref').onchange=reset;for(let k of ['scene','tier','life'])el(k).onchange=draw;reset()
</script></html>'''
    Path(path).write_text(page.replace('const data=DATA','const data='+json.dumps(payload,separators=(',',':'))))

if __name__=='__main__':
    (viewer if sys.argv[1].endswith('.html') else plot)(sys.argv[2:],sys.argv[1])
