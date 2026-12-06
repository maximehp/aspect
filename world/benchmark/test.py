import sys,unittest,tempfile
sys.dont_write_bytecode=True
from reference import np,Path,checked
from run import tile,worst,measure,put
from report import frontier

class Regression(unittest.TestCase):
    def test_joint_objective(self):
        from coverage_score import count
        def row(name, ratio, status='verified'):
            return dict(environment=name,ratio=ratio,status=status,evidence='report',reason='review')
        rows=[row('A',3),row('B',6),row('C',9,'unverified'),row('D','','missing')]
        self.assertEqual(count(rows),(4,2,1))
        self.assertEqual(count(rows+[row('E',5)]),(5,3,2))
        for bad in ([], rows+[row(' a ',4)], [row('X',float('nan'))]):
            with self.assertRaises(ValueError):
                count(bad)

    def test_comparison_scope(self):
        import comparison as c
        from unittest.mock import patch
        cfg=dict(scene='first',count=64,inputs={'frames':'a'},clock=c.CLOCK,flags={'a':c.FLAGS})
        t=dict(device=c.DEVICE,n=64,mean=2.,power=["from 'AC Power'"]*2)
        header='| Packet | Input digest | Count | Previous automatic | Faster option | Godot 4.7.2 Fast |'
        table='player digest prefix `example`\n'+header+'\n| first | '+c.fingerprint(cfg['inputs'])+' | 64 | 3 | 1 | 4 |'
        with patch.object(c,'adapter_id',return_value='example'), patch.object(Path,'read_text',return_value=table) as read:
            self.assertIn('2.00×',c.context(cfg,t,'a'))
            self.assertIn('2.000 ms (500.0 FPS)',c.context(cfg,t,'a'))
            self.assertIn('3.000 ms (333.3 FPS)',c.context(cfg,t,'a'))
            self.assertIn('4.000 ms (250.0 FPS)',c.context(cfg,t,'a'))
            self.assertIn('Equivalent quality unverified',c.context(dict(cfg,flags={'a':c.AUTO}),t,'a'))
            for profile in ('--hard-rays','--mapped-o1'):
                self.assertIn('older optics',c.context(dict(cfg,flags={'a':profile}),t,'a'))
            self.assertIsNone(c.baseline(dict(cfg,count=48),dict(t,n=48),'a'))
            read.return_value=table.replace('| 64 |','| 48 |')
            self.assertEqual(c.baseline(dict(cfg,count=48),dict(t,n=48),'a'),(3.,1.,4.))
            read.return_value=table
            for bad in (0,-1,float('nan'),float('inf')):
                with self.assertRaises(ValueError): c.rate(bad)
            self.assertEqual(c.ratios(cfg,t,'a'),'1.50× / 0.50× / 2.00×')
            read.return_value=table.replace('| 3 | 1 | 4 |','| 3 | – | 4 |')
            self.assertEqual(c.ratios(cfg,t,'a'),'1.50× / missing / 2.00×')
            self.assertIn('fast option missing',c.context(cfg,t,'a'))
            read.return_value=table
            self.assertIn('scores missing',c.context(cfg,t,'a'))
            read.return_value=table+'\n* first — paired evidence'
            self.assertIn('paired evidence',c.context(cfg,t,'a'))
            for key,value in [('scene','fixture'),('count',63),('inputs',{'frames':'b'}),
                              ('clock','queued'),('flags',{'a':'--near'})]:
                self.assertIn('Godot missing',c.context(dict(cfg,**{key:value}),t,'a'))
            for key,value in [('device','other'),('n',63),('power',[]),('power',[t['power'][0],'battery'])]:
                self.assertIn('Godot missing',c.context(cfg,dict(t,**{key:value}),'a'))
            read.return_value=table.replace('example','changed')
            self.assertIsNone(c.baseline(cfg,t,'a'))
            read.return_value=table.replace('4.7.2','other')
            self.assertIsNone(c.baseline(cfg,t,'a'))

    def test_profile(self):
        from run import verify_profile, MODES
        log=('transport=hard-rays camera_owner=1 binary_visibility=general\n'
             'point_visibility=ray-segments shadow_maps=0 primary=raster nearest=ceiling indirect=approximate-six-lobe-field\n'
             'submitted_map_triangles=0 map_draws=0\n')
        hard=MODES['default'].split()
        packet=dict(materials=[dict(cutoff=.5)])
        verify_profile(hard,log,packet)
        opaque=dict(materials=[dict(cutoff=-1)])
        general=log.replace('owner=1','owner=0')
        verify_profile(hard,general.replace('general','static-opaque'),opaque)
        verify_profile(hard+['--dynamic-mask'],general,opaque)
        with self.assertRaises(ValueError):verify_profile(hard,general,opaque)
        with self.assertRaises(ValueError):verify_profile(hard,log.replace('owner=1','owner=0'),packet)
        with self.assertRaises(ValueError):verify_profile(hard,log.replace('ceiling','ordered'),packet)
        verify_profile(MODES['ordered-hard'].split(),log.replace('ceiling','ordered'))
        verify_profile(['--mapped-o1'],'transport=mapped-o1')
        bounce=hard+['--ordered-landings','--surface-bounce','16']
        profile=general.replace('ceiling','ordered').replace('approximate-six-lobe-field','sampled-first-contact')
        profile+='surface_bounce=16 donor_sky=0\n'
        patch=bounce+['--return-patch','4']
        verify_profile(patch,profile+'return_patch=4',opaque)
        with self.assertRaises(ValueError):verify_profile(patch,profile,opaque)
        with self.assertRaises(ValueError):verify_profile(patch,profile+'return_patch=3',opaque)
        with self.assertRaises(ValueError):verify_profile(bounce,profile+'return_patch=4',opaque)
        signed=bounce+['--return-control','8','--return-seed','23']
        received=profile+'return_control=8 return_seed=23'
        verify_profile(signed,received,opaque)
        with self.assertRaises(ValueError):verify_profile(signed,received.replace('=8','=6'),opaque)
        with self.assertRaises(ValueError):verify_profile(signed,received.replace('=23','=0'),opaque)
        with self.assertRaises(ValueError):verify_profile(bounce,received,opaque)
        emitted=profile+'sphere_samples=16 shared_blocker=0 emitter_opaque=1 aperture=1 emitter_classify=0 aperture_width=32'
        aperture=bounce+['--emitter-opaque','--emitter-aperture']
        verify_profile(aperture,emitted,opaque)
        residual=aperture+['--emitter-method','16','--emitter-coherent','--emitter-seed','37']
        declared=emitted+' source_method=16 source_seed=37 source_coherent=1'
        verify_profile(residual,declared,opaque)
        for field in ('source_method=16','source_seed=37','source_coherent=1'):
            with self.assertRaises(ValueError):verify_profile(residual,declared.replace(field,''),opaque)
        with self.assertRaises(ValueError):verify_profile(aperture,declared,opaque)
        with self.assertRaises(ValueError):verify_profile(residual,declared.replace('seed=37','seed=1'),opaque)
        with self.assertRaises(ValueError):verify_profile(aperture,profile,opaque)
        with self.assertRaises(ValueError):verify_profile(aperture,emitted.replace('aperture=1','aperture=0'),opaque)
        glass=hard+['--glass-interfaces','8']
        family=glass+['--glass-family','4','--glass-packed']
        g=general+'glass_interfaces=8\n'
        linked=g+'glass_plain=1 glass_family=4 glass_packed=1 glass_invalidate=0 glass_only=0 glass_count=0 glass_escape=0\n'
        verify_profile(family,linked,opaque)
        with self.assertRaises(ValueError):verify_profile(glass,linked,opaque)
        with self.assertRaises(ValueError):verify_profile(family,g,opaque)
        with self.assertRaises(ValueError):verify_profile(family,linked.replace('packed=1','packed=0'),opaque)
        for flags,bad in [(hard,''),(hard,log+'map_draws=1'),(hard,log.replace('shadow_maps=0','shadow_maps=1')),
                          (hard,log.replace('submitted_map_triangles=0','')), (hard,log.replace('map_draws=0','map_draws=2')),
                          (hard+['--no-camera-owner'],log),(hard+['--surface-bounce','4'],log),
                          (MODES['ordered-hard'].split(),log),(['--mapped-o1'],log)]:
            with self.assertRaises(ValueError):verify_profile(flags,bad)

    def test_pose_history(self):
        from common import poses
        f=[dict(eye=i,lights=i,power=i,tint=i,offsets=i) for i in range(480)]
        mixed=poses(f,'mixed')
        self.assertEqual([mixed[i]['eye'] for i in (0,1,31,32)],[0,1,2,136])
        self.assertEqual(len({x['eye'] for x in mixed}),33)
        jumps=poses(f,'jumps')
        self.assertEqual(jumps,poses(f,'jumps'))
        for k in f[0]:
            self.assertEqual(sorted(x[k] for x in jumps),list(range(480)))
        self.assertTrue(all(x['lights']==x['power'] for x in jumps))
        self.assertNotEqual(jumps[0]['eye'],jumps[0]['tint'])

    def test_current_reference_adapter(self):
        from reference import adapter
        for aligned in (False,True):
            source=adapter(aligned)
            compile(source,'cycles.py','exec')
            self.assertEqual('flip.operation' in source,aligned)

    def test_signed_extreme_and_motion(self):
        c=np.zeros((2,2160,3840,3),'u1')
        r=np.zeros_like(c)
        c[0,:120,120:240]=255
        r[1,:120,120:240]=255
        q,_=measure(c,[r,r,r])
        self.assertEqual(q['peak'],[255,510])
        self.assertEqual(q['worst'][1],[510.,120,0])
        self.assertAlmostEqual(q['rms'][1],510/24)
        self.assertEqual(q['draws'][0],q['rms'])

    def test_frontier(self):
        q=frontier([('bad change',2,[1,20]),('exact budget',25/6,[4,3]),('late',25/6+1e-8,[0,0])])
        self.assertEqual(q['fastest'][0],'exact budget')
        self.assertEqual(q['best'][0],'exact budget')
        self.assertEqual(q['best'][1],'late')
        self.assertEqual(q['other_matching_both']['exact budget'],'late')
        self.assertIsNone(q['other_matching_both']['late'])
        self.assertEqual(len(q['efficient']),3)
        self.assertTrue(all(x is None for x in frontier([])['best']))

    def test_reject_join(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'x.npy'
            np.save(p,[1])
            put(p.with_suffix('.json'),dict(start=0,events=[dict(inputs={'mesh':'a'})]))
            for i,h in [(31,'a'),(0,'b'),(0,'a')]:
                with self.assertRaises(ValueError):
                    checked(p,{'mesh':h},i)

if __name__=='__main__':
    unittest.main()
