"""Analytic transport, hierarchy, checkpoint and crop invariance."""
from refine import *
def check():
    root=src.parent.parent
    with tempfile.TemporaryDirectory() as t:
        tmp=P(t);exe=tmp/'trace';compile_to(exe)
        # Normal ray, water at y=0, unit radiance overhead. No escape light.
        fixture=b'0 1 0 3840 0 -1 0 2160 0 0 0 0 0 0 0 0\n9 9 9 1 1 1 1 1 1\n0 2 0 2 2 1 1 1\n1 0 -1 1 -1 1 0 0 0 -1\n'
        def measure(data,depth=4):
            return np.frombuffer(band(exe,data,(0,0,1,1),16,9,depth,13),'<f4')
        a=measure(fixture);np.testing.assert_allclose(a[:3],((1-1.333)/(1+1.333))**2,rtol=1e-6)
        assert tuple(a[9:])==(0,1,1,0)
        assert not measure(fixture.replace(b'9 9 9 1',b'0 1.5 0 .1').replace(b'.1 1 1 1',b'.1 0 0 0'),1)[:3].any()
        # Matte at normal incidence, very small symmetric panel. Analytic
        # lower/upper use the extremal inverse fourth powers over its square.
        matte=fixture.replace(b'2 2 1 1 1',b'.0001 .0001 1 1 1').replace(b'0 0 0 -1\n',b'1 1 1 0\n')
        # coat at origin is .84 since hash(0,0)=0.
        np.testing.assert_allclose(measure(matte)[:3],.84e-8/(4*np.pi),rtol=1e-6)
        flat=tmp/'flat.cpp';flat.write_text(src.read_text().replace('if(b-a>4)','if(false)'))
        subprocess.run(['c++','-std=c++17','-O3','-ffp-contract=off',flat,'-o',tmp/'flat'],check=True)
        for name in ['rose','lockhouse','held1','held2','replacement']:
            b=(root/'scenes'/(name+'.json')).read_bytes();doc=json.loads(b)
            for i in [0,1,32,51]:
                data=stream(doc,i);crop=(1631,942,8,7)
                def run(binary,c):return band(binary,data,c,4,77,12,3)
                original=run(exe,crop)
                assert original==run(tmp/'flat',crop)
                assert original==run(exe,(1631,942,8,3))+run(exe,(1631,945,8,4))
        args=(exe,doc,dict(input=sha(b)),0,(100,200,2,2),tmp/'cache',1,2,2)
        a,v=refine(*args);b,w=refine(*args)
        assert a==b and np.array_equal(v,w)
        path=next((tmp/'cache').glob('0-*.npz'))
        with np.load(path) as f:values=dict(f)
        values['samples']*=0;values['digest']='bad';atomic(path,**values)
        try:refine(*args)
        except ValueError as e:assert 'checkpoint mismatch' in str(e)
        else:raise AssertionError('corrupt checkpoint accepted')
    print('Analytic, exhaustive traversal, crop, resume and corruption checks passed.')
if __name__=='__main__':check()
