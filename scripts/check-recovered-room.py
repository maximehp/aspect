"""Full reference-image and hidden-paper comparison of a restored Schur trial."""
import argparse,gzip,hashlib,json,runpy,subprocess,tempfile
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from flint import ctx
root=Path(__file__).resolve().parents[1]
m=runpy.run_path(root/'research/lighting/exterior-resolvent.py')
def field(g,s):
    out=[]
    for j,b in enumerate(g.bases):
        out.append(dict(bounds=np.array(b['xb'],float).tolist(),axis=b['axis'],d=float(b['d']),exps=b['exps'],
            weights=[[float(x/(m['ball'](1+s.source_error))) for x in s.wallFields[k,-1][j].entries()] for k in range(3)]))
    members=[]
    for b in g.faces:
        W=[]
        for k in range(3):
            _,_,incident,c=s.models[k,-1]
            W.append([float(incident[b['offset']+j,0]*m['ball'](c*Q(b['trace']['color'][k])*b['gain']/(1+s.source_error))) for j in range(len(b['features']))])
        members.append(dict(axis=b['axis'],dims=b['dims'],d=float(b['d']),features=b['features'],weights=W))
    return dict(center=list(map(float,g.c)),scale=float(g.scale),frame=np.array(g.frame,float).tolist(),degree=g.degree,
                ports=[g.wall]+[(v['owner'],v['trace']['side']) for v in g.faces],hub=out,members=members)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--graphs',required=True,type=Path);p.add_argument('--samples',default=128,type=int);a=p.parse_args()
    study='studio';graph=next(r for r in json.loads(a.graphs.read_text()) if r['name']==study)
    record=json.loads((root/'benchmarks/studio-response.json').read_text());raster=record['referenceRaster']
    physical=gzip.decompress((root/'benchmarks'/raster['file']).read_bytes())
    # The recorded SHA covers the compressed asset. Check before comparison.
    assert hashlib.sha256((root/'benchmarks'/raster['file']).read_bytes()).hexdigest()==raster['sha256']
    with ctx.workprec(464):
        g=m['ExteriorExchange'](graph,10);s=m['PreparedExterior'](g)
        export=field(g,s)
    with tempfile.TemporaryDirectory() as w:
        w=Path(w);(w/'field.json').write_text(json.dumps(export))
        data=json.loads(subprocess.check_output(['node','scripts/reference-recovered-room.mjs',str(a.graphs),str(w),str(a.samples)],cwd=root))
        ref=np.frombuffer(physical,dtype='<f4').reshape(-1,3,2)[:,:,0].astype(float)
        assert data['sceneHash']==graph['sceneHash'] and len(ref)==record['width']*record['height']
        before=json.loads((root/'benchmarks/sheet-exchange.json').read_text())['globalSubsolution']['comparison']['mean']
        assert np.max(abs(np.array(before)-data['initialMean']))<2e-11, (before,data['initialMean'])
        for j,v in enumerate(data['trials']):
            image=np.fromfile(w/f'rgb-{j}',dtype='<f8').reshape(-1,3)
            v.update(mean=image.mean(axis=0).tolist(),rmse=np.sqrt(((ref-image)**2).mean(axis=0)).tolist())
    data.update(referenceImageMean=ref.mean(axis=0).tolist(),referenceSHA256=raster['sha256'],samples=a.samples,
        scope='Independent finite-direction integration for verification of restored trial only. Full settled field remains unknown.')
    print(json.dumps(data,indent=2,allow_nan=False))
