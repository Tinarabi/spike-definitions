"""Intracellular onsets. Time ms, voltage mV, derivative mV/ms."""
import numpy as np
from scipy.signal import find_peaks,resample_poly
from scipy.ndimage import gaussian_filter1d


def fixture(sweep):
    t = np.arange(4800)/40
    rng = np.random.default_rng(sweep)
    truth = np.array([23,38,53,68,72,76,90,91.1,99])+sweep*.1
    v = -65+rng.normal(0,.27,len(t))
    v[(t>=10)&(t<10.15)] += 100
    for peak,amp,width in zip(truth,[95,42,70,88,84,80,70,65,21],
                              [.28,.32,1.8,.22,.21,.19,.16,.17,.22]):
        v += amp*np.exp(-.5*((t-peak)/width)**2)
    return t,v,(10.,110.),truth


def transform(t,v,factor,sigma):
    if (t.ndim!=1 or t.shape!=v.shape or len(t)<10 or not np.isfinite([t,v]).all()
            or t[1]<=t[0] or not np.allclose(np.diff(t),t[1]-t[0],rtol=1e-6,atol=1e-9)
            or not isinstance(factor,int) or factor<1 or factor*5>len(t)
            or not np.isfinite(sigma) or sigma<0):
        raise ValueError('Check uniform increasing time and filter parameters')
    if factor>1:
        v = resample_poly(v,1,factor,padtype='line')
        t = t[::factor]
    dt = t[1]-t[0]
    smoothed = gaussian_filter1d(v,sigma/dt) if sigma else v
    return t,smoothed,np.gradient(smoothed,dt)


def crossing(t,y,level,start,end):
    hits = np.where((y[start:end]<level)&(y[start+1:end+1]>=level))[0]
    if hits.size:
        j = start+hits[0]
        return t[j]+(t[j+1]-t[j])*(level-y[j])/(y[j+1]-y[j])


def extract(t,v,epoch,voltage=-15,slope=30,sigma=.06,factor=1):
    if (not np.isfinite([*epoch,voltage,slope]).all() or slope<=0
            or not t[0]<=epoch[0]<epoch[1]-3<=t[-1]+(t[1]-t[0])-3+1e-8):
        raise ValueError('Invalid epoch or thresholds')
    t0=t
    t,y,dv = transform(t,v,factor,sigma)
    peaks=[]
    lo,hi = epoch[0]+3,epoch[1]
    prev = 0
    for i in find_peaks(y,height=-40,prominence=12)[0]:
        if not lo<=t[i]<hi:
            continue
        j=max(prev,int(np.searchsorted(t,max(lo,t[i]-3))))
        raw = v[(t0>=t[i]-.4)&(t0<=t[i]+.4)]
        rec = dict(peak_ms=t[i],peak_mv=y[i],flat_top=bool(np.sum(raw==raw.max())>=3))
        for key,z,cut in [('voltage',y,voltage),('slope',dv,slope)]:
            onset=crossing(t,z,cut,j,i)
            if onset is None or any(p[key] and t[i]-p['peak_ms']<1.5-1e-9 for p in peaks):
                rec[key]=None
                continue
            rec[key]=dict(onset_ms=onset,mv=np.interp(onset,t,y))
        peaks.append(rec)
        prev=i
    return dict(peaks=peaks,t=t,dv=dv,smoothed=y)


def match(ref,pred,tol=.5):
    """Chronological one-to-one peak matching in ms."""
    if tol<0 or not np.isfinite(tol) or not np.isfinite([*ref,*pred]).all():
        raise ValueError('Invalid timestamps')
    a,b=sorted(ref),sorted(pred)
    pairs,missing,extra=[],[],[]
    i=j=0
    while i<len(a) and j<len(b):
        if b[j]<a[i]-tol:
            extra.append(b[j])
            j+=1
        elif b[j]>a[i]+tol:
            missing.append(a[i])
            i+=1
        else:
            pairs.append((a[i],b[j]))
            i+=1
            j+=1
    return pairs,missing+a[i:],extra+b[j:]


def load(path,response,stimulus):
    """Aligned NWB 2 current-clamp series with SI units."""
    import h5py
    def series(group,kind,units):
        data = group['data']
        if (group.attrs['neurodata_type']!=kind or data.attrs['unit'] not in units
                or data.ndim!=1 or not 10<=len(data)<=5_000_000):
            raise ValueError('Unexpected series type, size or units')
        y = data[:].astype(float)*float(data.attrs.get('conversion',1))+float(data.attrs.get('offset',0))
        clock=group['timestamps'] if 'timestamps' in group else group['starting_time']
        if str(clock.attrs.get('unit','')).lower() not in ('seconds','second','s'):
            raise ValueError('NWB time axis must declare seconds')
        if 'timestamps' in group:
            t=group['timestamps'][:]
        else:
            start=group['starting_time']
            rate=float(start.attrs['rate'])
            if not np.isfinite(rate) or rate<=0:
                raise ValueError('Nonpositive sample rate')
            t=start[()]+np.arange(len(data))/rate
        if not np.isfinite([y,t]).all():
            raise ValueError('Invalid series')
        return t,y
    with h5py.File(path,'r') as f:
        if f[response].attrs.get('sweep_number')!=f[stimulus].attrs.get('sweep_number'):
            raise ValueError('Mismatched sweep numbers')
        t,v=series(f[response],'CurrentClampSeries',('V','volts'))
        s,i=series(f[stimulus],'CurrentClampStimulusSeries',('A','amperes'))
    if t.shape!=s.shape or not np.allclose(t,s,atol=1e-9,rtol=0):
        raise ValueError('Stimulus clock mismatch')
    transform(t*1000,v*1000,1,0)
    return t*1000,v*1000,i*1e12
