import unittest
import numpy as np
from spikes import fixture, crossing, extract, match, transform, load


class Onsets(unittest.TestCase):
    def test_ramp(self):
        t = np.arange(400)*.025
        v = -55+17*t
        _,_,dv = transform(t,v,1,0)
        np.testing.assert_allclose(dv,17,atol=1e-10,rtol=0)
        self.assertAlmostEqual(crossing(t,v,-20,0,200),35/17,places=11)

    def test_flat(self):
        t,v,epoch,_ = fixture(1)
        self.assertFalse(extract(t,np.zeros_like(v),epoch)['peaks'])
        with self.assertRaises(ValueError):
            extract(t[::-1],v,epoch)

    def test_duplicates(self):
        pairs,miss,extra=match([5],[5,5])
        self.assertEqual((len(pairs),len(miss),len(extra)),(1,0,1))

    def test_artifact(self):
        t,v,epoch,truth=fixture(2)
        r=extract(t,v,epoch)
        for key in ('voltage','slope'):
            peaks=[p['peak_ms'] for p in r['peaks'] if p[key]]
            self.assertTrue(all(x>epoch[0]+3 for x in peaks))
            self.assertTrue(all(d>=1.5 for d in np.diff(peaks)))
            self.assertTrue(match(truth,peaks)[1])

    def test_clip(self):
        t,v,epoch,truth=fixture(1)
        r=extract(t,np.minimum(v,-5),epoch)
        self.assertTrue(any(p['flat_top'] for p in r['peaks']))

    def test_scaling(self):
        import h5py,tempfile
        with tempfile.NamedTemporaryFile(suffix='.nwb', delete_on_close=False) as f:
            with h5py.File(f.name,'w') as h:
                for name,kind,unit,scale in [('r','CurrentClampSeries','volts',.001),
                         ('s','CurrentClampStimulusSeries','amperes',1e-12)]:
                    g=h.create_group(name)
                    g.attrs['neurodata_type']=kind
                    y=g.create_dataset('data',data=np.arange(20))
                    y.attrs.update(unit=unit,conversion=scale,offset=2*scale)
                    g.create_dataset('timestamps',data=np.arange(20)*.0001).attrs['unit']='seconds'
            t,v,i=load(f.name,'r','s')
            np.testing.assert_allclose(v,np.arange(20)+2)
            np.testing.assert_allclose(i,np.arange(20)+2)
            self.assertAlmostEqual(t[1],.1)
            with h5py.File(f.name,'r+') as h:
                h['r/timestamps'].attrs['unit']='milliseconds'
            with self.assertRaises(ValueError):
                load(f.name,'r','s')
            with h5py.File(f.name,'r+') as h:
                h['r/timestamps'].attrs['unit']='seconds'
                h['r/timestamps'][0]=-.01
            with self.assertRaises(ValueError):
                load(f.name,'r','s')
            with self.assertRaises(ValueError):
                load(f.name,'s','r')

    def test_dispute(self):
        t,v,epoch,truth=fixture(2)
        r=extract(t,v,epoch)
        a,b=([p['peak_ms'] for p in r['peaks'] if p[k]] for k in ('voltage','slope'))
        self.assertEqual((len(a),len(b),len(match(a,b)[0])),(6,6,5))
