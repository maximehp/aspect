"""Independent vertical integration of one surrogate, without its boundary formula."""
import numpy as np
def moments(a):
    a=np.asarray(a,dtype=float)
    r=np.sqrt(a[41]);dist=a[42];cap=a[43]
    size,truth=a[64:66].astype('f4').view('u4')
    e=a[48:64].reshape(4,4)[:size,:3]
    near,far=dist-r,dist*(1-cap)
    s=np.sqrt(cap*(2-cap));l=np.sqrt(2*cap)
    h=e@(.0003*a[4:7])/(s*((2*near+far)/3))-.5*(e@a[24:27])*((1-cap)/s+1/l)
    n=e@np.stack([a[28:31],a[32:35]],axis=1)
    u=np.linalg.norm(n,axis=1);n/=u[:,None];h/=u
    cuts=[-1,1]
    for i,(v,b) in enumerate(zip(n,h)):
        if abs(b)<1:
            t=np.sqrt(1-b*b)*v[1];cuts.extend([b*v[0]-t,b*v[0]+t])
        for j in range(i):
            den=v[0]*n[j,1]-v[1]*n[j,0]
            if abs(den)>1e-15:cuts.append((b*n[j,1]-h[j]*v[1])/den)
    # x=sin(theta) removes the endpoint square root.
    cut=np.arcsin(np.unique(np.clip(cuts,-1,1)))
    q,w=np.polynomial.legendre.leggauss(24)
    d=.5*np.diff(cut)[:,None]
    t=cut[:-1,None]+d*(q+1);x=np.sin(t).ravel();r=np.cos(t).ravel();weight=(d*w).ravel()*r/np.pi
    lines=[-r,r]+[np.clip((b-x*u)/v,-r,r) for (u,v),b in zip(n,h) if abs(v)>1e-12]
    y=np.sort(lines,axis=0);lo,hi=y[:-1],y[1:];mid=.5*(lo+hi)
    bits=sum(((u*x+v*mid>=b).astype('i8')<<j) for j,((u,v),b) in enumerate(zip(n,h)))
    scale=((truth>>bits)&1==0)*(hi-lo)*weight
    return np.array([(scale*f).sum() for f in [1,x,mid,x*x,x*mid,(hi*hi+lo*lo+hi*lo)/3]])
def verify(a,scale,x,ids,diffuse):
    take=lambda name:x[ids[name]]/scale
    ok=take('Status')[:,0]<.5
    print('jobs/admitted/complement',len(a),ok.sum(),int(take('Status')[ok,1].sum().round()))
    print('scalar fallback, single, complement',np.rint(take('AwayLaneStatus').sum(0)))
    print('mean work and signs',take('AwayWork')[ok].mean(0),take('AwaySigns')[ok].mean(0))
    m=np.column_stack((take('AwayL'),take('AwayQ')))
    pick=np.flatnonzero(ok)
    pick=pick[np.lexsort(a[pick,:3].T)]
    pick=pick[np.linspace(0,len(pick)-1,min(128,len(pick))).astype(int)]
    err=m[pick]-np.array([moments(a[i]) for i in pick])
    print('independent moment RMS and peak',np.sqrt(np.mean(err**2)),abs(err).max())
    jets=np.stack([finite_jet(a[i].astype(float)) for i in pick])
    diff=np.einsum('ij,ijk->ik',m[pick],jets)-take('LaneJet')[pick]
    print('finite-difference jet RMS and peak',np.mean(diff**2)**.5,abs(diff).max())
    import fair_check
    pick=np.arange(len(a))
    if 'LaneFast' in ids:pick=np.lexsort(a[:,:3].T)[::max(1,len(a)//2048)]
    exact=np.array([fair_check.integrate(a[i],32)[0] for i in pick])*scale[pick]
    low=np.array([fair_check.integrate(a[i],16)[0] for i in pick])*scale[pick]
    for k in ('order16','LaneTrue2','LaneFast','SnapBare32','SnapBare42','SnapBare63','Snap42_8','LaneSnap8','LaneTrue','LaneTrueJet','LaneTrueR8','Warp64','CV64','Disk','Full32','Full2048','Curve4_8_32'):
        if k=='order16':v=low
        elif k in ids:v=x[ids[k],pick]
        else:continue
        err=v-exact
        print('conditional',k,np.mean(err**2)**.5,abs(err).max(),
              ((v.max(1)<=0)&(exact.max(1)>0)).sum(),((v.max(1)>0)&(exact.max(1)==0)).sum())
    if 'AwayLaneRisk' in ids:
        risk=take('AwayLaneRisk')
        avg=(take('Deep1')+take('Deep2'))*.5
        print('risk quantiles',np.percentile(risk[:,0],[0,25,50,75,95,100]))
        for label in ('LaneTrue2','LaneSnapBare32','LaneSnapBare63'):
            j=np.argmax(abs((take(label)-avg)*scale).max(1))
            print('peak risk',label,risk[j])
        for t in (1,10,30):
            high=risk[:,0]>t*.001
            print('selected expensive',t,high.sum(),len(a))
            for name,low in [('Pick','LaneTrue2'),('Fan32','LaneSnapBare32'),('Fan11','LaneSnap11')]:
                k=f'Lane{name}At{t}'
                replay=np.where(high[:,None],take('LaneSnapBare63'),take(low))
                err=(take(k)-replay)*scale
                err2=x[ids[k],pick]-exact
                print('choice',k,'replay peak',abs(err).max(),'conditional',np.mean(err2**2)**.5,abs(err2).max())
    compare(x,ids,exact,pick)
    print('lane vs group peak',abs(take('LaneDisk')-take('Disk')).max(),
          abs(take('Lane32')-take('Strip32')).max())
    if 'Curve4_0_0' in ids:
        for k,v in [('LaneRaw','Curve4_0_0'),('LaneTrue','LaneRaw'),('LaneSnap8','Snap42_8'),('LaneTrueR8','Quick8')]:
            diff=take(k)-take(v)
            print('layout',k,v,'RMS and peak',np.mean(diff**2)**.5,abs(diff).max())
    if 'Direct' in ids:
        print('direct vs complement peak',abs(take('Direct')-take('Subtract')).max())
        print('serial vs group vs specialized peak',abs(take('Serial32')-take('Group32')).max(),
              abs(take('Group32')-take('Strip32')).max())

def finite_jet(a):
    # Independent finite differences of the original BRDF in Lambert
    # coordinates. Match the implemented normalized-vector identities
    # by restoring unit vectors after reading float storage.
    unit=lambda w:w/np.linalg.norm(w)
    N,V,k=map(unit,[a[4:7],a[8:11],a[24:27]])
    nv,gv,aa=a[44:47];cap=a[43]
    def f(x,y):
        t=(x*x+y*y)*cap
        w=unit((1-t)*k+np.sqrt(cap*(2-t))*(a[28:31]*x+a[32:35]*y))
        H=unit(w+V);n=N@w
        d=1+(aa-1)*(N@H)**2
        G=.5/(n*gv+nv*np.sqrt(aa+(1-aa)*n*n))
        F=a[20:23]+(1-a[20:23])*(1-V@H)**5
        return n*((1-F)*a[16:19]+F*G*aa/(d*d))
    h=.002;c=f(0,0)
    x,X=f(h,0),f(-h,0);y,Y=f(0,h),f(0,-h)
    return np.array([c,(x-X)/(2*h),(y-Y)/(2*h),(x+X-2*c)/(2*h*h),
                     (f(h,h)-f(-h,h)-f(h,-h)+f(-h,-h))/(4*h*h),(y+Y-2*c)/(2*h*h)])

def normalize():
    # Check the small surviving segment proposal including its Jacobian.
    # Substituting u=t**3 removes the fractional power at the tip.
    t,w=np.polynomial.legendre.leggauss(80);t=(t+1)/2;w=1.5*w*t*t
    for h in [-.999999,-.98,-.8,-.03,0,.2999]:
        z=(1+h)*t*t-1
        j=4/(3*np.pi)*(1+h)**1.5*np.sqrt(1-z)
        area=(np.arccos(-h)+h*np.sqrt((1-h)*(1+h)))/np.pi
        first=-2*(1-h*h)**1.5/(3*np.pi)
        np.testing.assert_allclose([w@j,w@(j*z)],[area,first],rtol=1e-7,atol=1e-15)
    print('segment area and first moment OK')

def bvh(d,n,a,x,ids):
    # Same independent CPU checker and bias sensitivity as FAIR. Use ranks
    # separately from explicitly selected high-error coordinates.
    import os,subprocess,json
    from pathlib import Path
    target=.5*(x[ids['Deep1']]+x[ids['Deep2']])
    names=[k for k in ('Warp64','Snap42_8','LaneSnap8','LaneTrue','LaneTrueJet','LaneTrueR8',
                       'Disk','Full32','Full2048','Curve4_8_32') if k in ids]
    ranks=[];peaks=[];jobs=[]
    end=1 if len(json.loads((d/'sphere/frames.json').read_text()))==4 else 6
    for pose,ix in [(0,np.arange(n)),(end,np.arange(n,len(a)))]:
        v=ix[np.lexsort((a[ix,68].view('u4'),a[ix,38],a[ix,37],a[ix,36]))]
        ranks.extend(v[np.linspace(0,len(v)-1,6,dtype=int)])
        for k in names:peaks.append(v[np.argmax(abs(x[ids[k],v]-target[v]).max(1))])
    for i in sorted(set(ranks+peaks)):
        row=a[i,:47].astype(float);row[3:40:4]=0
        jobs.append([int(i),0 if i<n else end,row.tolist(),int(a[i,68:69].view('u4')[0])])
    (d/'checks.json').write_text(json.dumps(jobs,allow_nan=False))
    raw=subprocess.check_output([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
        '-b','--factory-startup','--python-exit-code','1','-P',Path(__file__).resolve().with_name('fair_bvh.py'),
        '--',d/'sphere'],text=True,cwd=d)
    checks={i:np.array(y) for line in raw.splitlines() if line.startswith('spot ') for i,*y in [json.loads(line[5:])]}
    if len(checks)!=len(jobs):raise ValueError('incomplete CPU check')
    for label,which in [('ranks',ranks),('peaks',peaks)]:
        j=sorted(set(which));z=np.stack([checks[i] for i in j]);ref=z[:,:2].mean(1)
        rms=lambda x:float(np.mean(x*x)**.5)
        print('CPU',label,len(j),'half',rms(.5*(z[:,0]-z[:,1])),'smaller offset',rms(ref-z[:,2:].mean(1)))
        for k,p in [('hardware',target)]+[(k,x[ids[k]]) for k in names]:
            print('CPU',label,k,rms(p[j]-ref),abs(p[j]-ref).max())


def compare(x,ids,conditional,pick):
    # Each method gets exactly the same input. Comparing counts alone
    # would let one newly missed opening hide behind an unrelated fix.
    controls=[k for k in ids if k.startswith(('S64','N64','Trig','A64','Zone','Warp','Hardware',
              'Mask1','Mask4','Band','CV','Pair','Edge','Contour','LaneSnap','Snap','LaneRawRay','LaneMask','LaneFan'))]
    refs=[x[ids['Deep1']],x[ids['Deep2']],conditional]
    def score(v):
        losses=[];cost=[]
        for i,z in enumerate(refs):
            if i==2:v=v[pick]
            err=v-z
            cost.extend([np.mean(err**2),abs(err).max()])
            losses.extend([(z.max(1)>0)&(v.max(1)<=0),(z.max(1)==0)&(v.max(1)>0)])
        losses.append(v.min(1)<0)
        return np.array(cost),np.concatenate(losses)
    prior={k:score(x[ids[k]]) for k in controls}
    for k in ('Disk','LaneDisk','LaneFast','LanePickAt1','LanePickAt10','LanePickAt30','LaneJet','LaneCurve','LaneTrue','LaneTrueJet','LaneTrue2','LaneTrueR8',
              'LaneTrueR32','Full32','Full2048','Quick8','Curve4_8_32','Curve6_128_512'):
        if k not in ids:continue
        cost,bad=score(x[ids[k]])
        better=[label for label,(c,b) in prior.items() if np.all(cost<=c) and not np.any(bad&~b)]
        worse=[label for label,(c,b) in prior.items() if np.all(cost>=c) and not np.any(b&~bad)]
        print('no new support errors and both deep halves plus conditional',k,'beats',','.join(better) or '-','behind',','.join(worse) or '-')

if __name__=='__main__':normalize()
