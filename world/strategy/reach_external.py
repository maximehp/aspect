"""Transfer the request census to the existing direct-light external screen."""
from reach_compile import *
import external_ray
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('first','sponza'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--packet',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--variants',nargs='+',default=['o','p','tr'])
    a=p.parse_args()
    external_ray.packet(d,a.scene,False,a.packet)
    M.build(d/'engine',a.src)
    run.put(d/'pair.json',run.load(d/'sphere/frames.json')[:2])
    for k in a.variants:
        v=d/k;v.mkdir()
        shutil.copytree(d/'engine',v/'engine')
        shutil.copytree(d/'sphere',v/'sphere',copy_function=lambda x,y:M.os.link(x,y))
        shutil.copy2(d/'pair.json',v/'pair.json')
        patch(v/'engine',k)
        log('variant',k)
        census(v,a.scene,a.out/(a.scene+'_'+k+'.csv'),(0,1))
if __name__=='__main__':sys.exit(scratch.managed(main))
