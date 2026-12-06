"""Disposable experiments, only for direct method 36, complete spherical light."""
from reach import *
import transfer_bundle as transfer
D='domain.metal';T='domain_tile.metal';C='contour.metal'
def shell(e):
    def ed(file,a,b):M.edit(e,file,a,b)
    ed(T,'kernel void domainCells',(M.here/'reach_shell.metal').read_text()+'\nkernel void domainCells')
    ed(T,'    float3 x=o,l=D-r-pad','    ReachShell shell=shellAt(D,B,r,pad);\n    float3 x=o,l=D-r-pad')
    ed(T,'domainBox(low.xyz-x-B-pad,high.xyz-x+B+pad,l,h)','shellNode(low.xyz-x,high.xyz-x,B,D,r,max(pad,4e-6f*(1+length(x)+length(D)+length(B)+r)),shell)')
    ed(T,'            uint k=domainCompileFace','            if(shellReject(p+ptr,x,D,B,r,pad,shell)){++i;continue;}\n            uint k=domainCompileFace')
def capacity(e,N):
    # Capacity experiment uses 32 or 64 real entries. Encode success
    # lengths in a high range to avoid colliding with the old sentinels.
    M.edit(e,T,'uint4 edge[10]','uint4 edge[%d]'%N)
    M.edit(e,T,'if(count==10)','if(count==%d)'%N)
    M.edit(e,T,'cell.n=count+(incomplete?16:0);','cell.n=incomplete?11:count+128;')
    M.edit(e,T,'bool incomplete=n>=16;n&=15;','bool incomplete=false;n-=128;')
    M.edit(e,C,'if(count+vars.size>10)','if(count+vars.size>%d)'%N)
    M.edit(e,'domain.h','32+192*lights','32+%d*lights'%(32+16*N))
def patch(e,k):
    if 'j' in k:transfer.patch(e,'joint')
    if 's' in k or 'p' in k:shell(e)
    if 'd' in k:
        # The sampled endpoint uses the unshifted launch. At segment
        # fraction t the shifted path differs by at most .0003*(1-t).
        M.edit(e,T,'abs(lo-D)))<r-pad','abs(lo-D)))<r-pad-.0003f')
    if 'p' in k:
        M.edit(e,T,'inline uint domainRead(',(M.here/'reach_point.metal').read_text()+'\ninline uint domainRead(')
        M.edit(e,T,'    if(n==12)return 3;', '    if(n==13){uint state=reachPoint(g,o,D,r,m);if(state)return state;}\n    if(n==12)return 3;')
    if 'u' in k:
        M.edit(e,T,'inline uint reachPoint(',(M.here/'reach_reduce.metal').read_text()+'\ninline uint reachPoint(')
        M.edit(e,T,'uint state=domainFace(z,x,D,r,pad,m);','uint state=reduceFace(z,x,D,r,pad,f,m);')
    if 't' in k:
        import reach_residual as rr
        rr.retain(e)
        if 'r' in k or 'b' in k:rr.residual(e,'r' in k)
        if 'w' in k:rr.projected(e)
    if 'c' in k:capacity(e,32)
    if 'g' in k:capacity(e,96)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--out',type=Path,required=True);p.add_argument('--variants',nargs='+',default=['s','c'])
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    for k in a.variants:
        v=d/k;v.mkdir()
        shutil.copytree(d/'engine',v/'engine')
        shutil.copytree(d/'sphere',v/'sphere',copy_function=lambda x,y:M.os.link(x,y))
        shutil.copy2(d/'pair.json',v/'pair.json')
        patch(v/'engine',k)
        log('variant',k)
        census(v,a.scene,a.out/(a.scene+'_'+k+'.csv'))
if __name__=='__main__':sys.exit(scratch.managed(main))
