"""Replay equal-input component against actual native paid alternatives."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import fair
from fair import q,h,need
here=Path(__file__).parent
prior=q.install
legacy=False
dense=False
adaptive=False

def modes(smoke):
    jobs=q.jobs[:12]+[('Ref1','longRule<16384,1>'),('Ref2','longRule<16384,2>'),
        ('Deep1','deeper<1>'),('Deep2','deeper<2>'),('Scale','scale'),
        ('Status','posPacked<0,0,2,1>'),('Zone42','zoneRule<4,2,8>'),('Warp64','inverseRule<64,true>')]
    if not smoke:
        for n in (128,1024,4096,16384):
            jobs.extend([(f'Hardware{n}',f'longRule<{n},0>'),(f'Mask{n}',f'maskedRule<{n}>')])
        jobs.extend([('Band32','ringRule<32,true>'),('CV64','corrected<64>'),('CV256','corrected<256>'),
                     ('Edge64','boundary<4,64,false,false>'),('Pair64','pairedRule<64>'),('Contour','boundary<4,0,false,false>'),
                     ('Snap42_8','snapRule<4,2,8>'),('Snap63_32','snapRule<6,3,32>'),('Snap63_128','snapRule<6,3,128>'),
                     ('Warp128','inverseRule<128,true>'),('Zone63_128','zoneRule<6,3,128>'),
                     ('Band64','ringRule<64,true>'),('Zone63','zoneRule<6,3,32>'),
                     ('Direct','posPacked<0,4,1>'),('Subtract','posPacked<0,5,1>'),
                     ('Serial32','posPacked<32,0,0>'),('Group32','posPacked<32,0,1>')])
    for label,n in [('Work',2),('Signs',3),('L',4),('Q',5)]:
        jobs.append(('Away'+label,f'posPacked<32,0,2,{n}>'))
    jobs.append(('Disk','posPacked<0,0,2>'))
    for n in ([32] if smoke else [8,32,128,512,2048]):
        for label,law in [('Strip',0),('Full',1),('MaskBand',2),('Frozen',3)]:
            jobs.append((label+str(n),f'posPacked<{n},{law},2>'))
    for panel,n,material in ([(4,8,32)] if smoke else [(1,0,0),(2,0,0),(4,0,0),(2,8,0),(4,8,0),(4,8,32),(4,32,128),(6,128,512)]):
        jobs.append((f'Curve{panel}_{n}_{material}',f'curvedRule<{panel},{n},{material}>'))
    jobs.extend([('Quick','curvedRule<4,0,0,true>'),('Quick8','curvedRule<4,8,0,true>')])
    jobs.extend([('LaneDisk','posLane<0,false>'),('Lane32','posLane<32,false>'),('LaneCurve','posLane<0,true>')])
    jobs.extend([('Jet','curvedRule<4,0,0,true,true>'),('Jet32','curvedRule<4,8,32,true,true>'),
                 ('LaneJet','posLane<0,false,true>'),('LaneTrue','posScalar<4,false>'),
                 ('LaneRaw','posScalar<4,false,0,0,false,false>'),('LaneTrueJet','posScalar<4,true>'),('LaneTrue2','posScalar<2,false>')])
    for c in ([8] if smoke else [0,8,32]):
        jobs.append((f'LaneSnap{c}',f'posScalar<4,false,{c},2>'))
        if c:jobs.append((f'LaneTrueR{c}',f'posScalar<4,false,{c}>'))
    jobs.append(('AwayLaneStatus','posScalar<4,false,0,0,true>'))
    if dense:jobs=positive_dense.modes(jobs)
    if adaptive:
        for t in (1,10,30):
            for name,n in [('Pick',0),('Fan32',1),('Fan11',2)]:
                jobs.append((f'Lane{name}At{t}',f'posSelect<{t},{n}>'))
        jobs.append(('AwayLaneRisk','posRiskRecord'))
    # Only the final lane block uses a one-thread-per-launch dispatch.
    return [j for j in jobs if not j[0].startswith(('Lane','AwayLane'))]+[j for j in jobs if j[0].startswith(('Lane','AwayLane'))]

def curve():
    # Keep FAIR's complete Boolean topology and emitter orientation. Change
    # only the transported quantity and arc primitive, on disposable source.
    old=(here/'fair.metal').read_text()
    walk=old[old.index('inline float3 fairEdge('):old.index('inline bool nominalOpen(')]
    walk=walk[:walk.index('        if(Fan)')]+"""        curvedArc(a,C,B,F,l,h,float(jump),i==m.size,sum);
    }
    return sum;
}
"""
    walk=walk.replace('inline float3 fairEdge(', 'template<uint Panels> inline PosMom curvedEdge(')
    walk=walk.replace('return 0;','return PosMom{};').replace('float3 sum=0;','PosMom sum={};')
    once=walk.replace('curvedEdge(', 'curvedOnce(').replace('uint i=lane/Panels,part=lane%Panels;','uint i=lane;')
    once=once.replace('float s=(h-l)/Panels;l+=s*part;h=l+s;', '')
    j=once.index('        curvedArc(a,C')
    once=once[:j]+"""        uint count=i==m.size?1:Panels;
        float s=(h-l)/count;
        for(uint part=0;part<count;part++)
            curvedArc(a,C,B,F,l+s*part,l+s*(part+1),float(jump),i==m.size,sum);
    }
    return sum;
}
"""
    fan=old[old.index('inline float3 fairEdge('):old.index('inline bool nominalOpen(')]
    fan=fan[:fan.index('        if(Fan)')]+'''        float width=(h-l)/Panels;
        for(uint p=0;p<Panels;p++)sum+=float(jump)*fanIntegral<Fan>(a,C,B,F,l+p*width,l+(p+1)*width);
    }
    return sum*(.25f*invPi/a.cap);
}
'''
    fan='template<uint Panels,uint Fan> '+fan.replace('fairEdge(', 'posFan(').replace('uint i=lane/Panels,part=lane%Panels;','uint i=lane;').replace('float s=(h-l)/Panels;l+=s*part;h=l+s;','')
    zone=old[old.index('template<uint Count,bool Wide=false>'):old.index('template<uint Panels,uint Radial,uint Count>')]
    zone=zone.replace('zoneResidual(', 'posZone(').replace('uint lane=simd_prefix_exclusive_sum(1u);','uint lane=0;').replace('j+=32','j++').replace('simd_sum(sum)','sum')
    walk+=once+fan+zone
    return (here/'positive_curve.metal').read_text().replace('// Insert the existing sphere-plane arc ownership walk here.',(here/'positive_single.metal').read_text()+walk)

def install(d,extend):
    def more(d,edit):
        extend(d,edit)
        text=(here/'positive.metal').read_text()+(here/'positive_jet.metal').read_text()+curve()+(here/'positive_packed.metal').read_text()
        if dense:text+=positive_dense.source(d,edit)
        if adaptive:text+=(here/'positive_select.metal').read_text()
        if legacy:text=text.replace("return posOrdinary(scene,a,angles);","return posLane<0,false,Jet>(scene,a,original,angles);")
        first=next(i for i,(n,_) in enumerate(q.jobs) if n.startswith(('Lane','AwayLane')))
        edit('world.mm','count*(mode<8?1:32)',f'count*((mode<8||mode>={first})?1:32)')
        edit('world.mm','mode<8?128:32',f'(mode<8||mode>={first})?128:32')
        path=d/'finite.metal';src=path.read_text();j=src.index(f'kernel void replay{first}(')
        src=src[:j]+src[j:].replace('uint i=tid/32;','uint i=tid;').replace('if((tid&31u)==0u)out[','out[')
        path.write_text(src)
        edit('finite.metal','kernel void replay0(',text+'\nkernel void replay0(')
    prior(d,more)

if __name__=='__main__':
    if "--dense" in sys.argv:
        import positive_dense
        sys.argv.remove("--dense");dense=True
    if "--adaptive" in sys.argv:
        if not dense:raise SystemExit("--adaptive needs --dense")
        sys.argv.remove("--adaptive");adaptive=True
    if "--legacy-fallback" in sys.argv:
        sys.argv.remove("--legacy-fallback");legacy=True
    if any(t.startswith("--family") for t in sys.argv):raise SystemExit("This benchmark uses the default direct workload only")
    import fair_check,positive_check
    fair_check.verify=positive_check.verify;fair.independent=positive_check.bvh
    import re,numpy as np
    check_output=fair.subprocess.check_output
    def orders(*args,**kwargs):
        out=check_output(*args,**kwargs)
        if isinstance(out,str) and '\npacked ' in out:
            rows=np.array(re.findall(r'^packed (\d+) (\d+) (\S+)',out,re.M),float).reshape(2,q.K+len(q.sequence),3)[:,q.K:]
            if dense:positive_dense.footprint(kwargs['cwd'],out)
            for i in q.order:
                print('orders',q.jobs[i][0],*rows[rows[:,:,1]==i,2].reshape(2,2).mean(0))
        return out
    fair.subprocess.check_output=orders
    fair.modes=modes;q.install=install
    sys.exit(fair.scratch.managed(fair.main))
