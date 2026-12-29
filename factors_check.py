"""Checks of the factorial study that do not go through its own counting.

Analytic onsets, a second detector written from the definitions, candidate
sample numbers before and after the prominence window changes, a constructed
exact tie, and the sweep clock and scale read from raw HDF5 attributes.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import factors as F
import origins as O
from spikes import crossing, fixture, transform

DT = .025                       # ms, 40 kHz


# ---- second implementation: direct sum, walked prominence, linear search ---
def smooth_by_hand(v, sd):
    r = int(4*sd+.5)
    k = np.exp(-.5*(np.arange(-r, r+1)/sd)**2)
    k /= k.sum()
    w = np.r_[v[r-1::-1], v, v[:-r-1:-1]]
    return np.array([w[i:i+2*r+1]@k for i in range(len(v))])


def walk(y, i, reach):
    """Prominence by walking away from the peak until something is higher."""
    base = []
    for step in (-1, 1):
        j, low = i, y[i]
        while 0 <= j+step < len(y) and abs(j+step-i) <= reach and y[j+step] <= y[i]:
            j += step
            low = min(low, y[j])
        base.append(low)
    return y[i]-max(base)


def by_hand(t, v, epoch, gate, reach):
    step = t[1]-t[0]
    y = smooth_by_hand(v, .06/step)
    d = np.empty_like(y)
    d[1:-1] = (y[2:]-y[:-2])/(2*step)
    d[0], d[-1] = (y[1]-y[0])/step, (y[-1]-y[-2])/step
    out, prev = [], 0
    last = dict(voltage=-9e9, slope=-9e9)
    for i in range(1, len(y)-1):
        if not (y[i] > y[i-1] and y[i] > y[i+1] and epoch[0]+3 <= t[i] < epoch[1]):
            continue
        if y[i] < gate or walk(y, i, reach) < 12:
            continue
        row = dict(sample=i)
        for key, z, cut in (('voltage', y, -15.), ('slope', d, 30.)):
            row[key] = None
            for j in range(prev, i):
                if t[j] >= max(epoch[0]+3, t[i]-3)-1e-9 and z[j] < cut <= z[j+1]:
                    if t[i]-last[key] >= 1.5-1e-9:
                        row[key] = t[j]+(t[j+1]-t[j])*(cut-z[j])/(z[j+1]-z[j])
                        last[key] = t[i]
                    break
        out.append(row)
        prev = i
    return out


def against_second_detector(seeds=range(48000, 48020), heights=(15, 20, 45), offsets=(-15, 0, 15)):
    out = dict(seeds=[seeds[0], seeds[-1]], heights=list(heights), offsets=list(offsets), traces=0, candidates=0,
               candidate_mismatches=0, decision_mismatches=0, largest_onset_difference_ms=0.)
    for seed in seeds:
        for weak in heights:
            t, v, epoch, _ = O.planted(seed, weak=weak)
            for b in offsets:
                tt, y, d = transform(t, v+b, 1, O.SIGMA)
                out['traces'] += 1
                for rule, (gate, local) in F.CANDIDATE_RULES.items():
                    mine = by_hand(t, v+b, epoch, -np.inf if gate is None else gate,
                                   round(5/DT) if local else 10**9)
                    rows = O.onsets(tt, y, d, F.candidates(tt, y, epoch, rule))
                    out['candidates'] += len(mine)
                    if [p['sample'] for p in mine] != [q['sample'] for q in rows]:
                        out['candidate_mismatches'] += 1
                        continue
                    for p, q in zip(mine, rows):
                        for k in O.RULES:
                            if (p[k] is not None) != (q[k]['state'] == 'accepted'):
                                out['decision_mismatches'] += 1
                            elif p[k] is not None:
                                out['largest_onset_difference_ms'] = max(out['largest_onset_difference_ms'],
                                                                         abs(p[k]-q[k]['onset_ms']))
    return out


# ---- analytic cases --------------------------------------------------------
def analytic():
    t = np.arange(800)*DT
    # Linear ramp of 40 mV/ms from -100 mV: -15 mV is reached at 85/40 ms.
    _, y, d = transform(t, -100+40*t, 1, O.SIGMA)
    ramp = dict(largest_derivative_error=float(np.abs(d[20:-20]-40).max()),
                voltage_onset_error_ms=float(abs(crossing(t, y, -15, 20, 700)-85/40)))
    # A quadratic has a slope that rises linearly, 8 mV/ms per ms: 30 at 3.75 ms.
    _, y, d = transform(t, -65+4*t**2, 1, O.SIGMA)
    ramp['slope_onset_error_ms'] = float(abs(crossing(t, d, 30, 20, 700)-3.75))
    peaks = []
    for height, width in ((95, .28), (84, .21), (65, .17)):
        centre = 10.0123                     # off the sample grid
        _, y, d = transform(t, -65+height*np.exp(-.5*((t-centre)/width)**2), 1, O.SIGMA)
        wide = np.hypot(width, O.SIGMA)      # Gaussian smoothed by a Gaussian
        top = height*width/wide
        slope = lambda u: top*u/wide**2*np.exp(-.5*(u/wide)**2)
        want = dict(voltage=centre-wide*np.sqrt(2*np.log(top/50)),
                    slope=centre-brentq(lambda u: slope(u)-30, wide, 9*wide))
        u = t-centre
        exact = -u/wide**2*top*np.exp(-.5*(u/wide)**2)
        got = dict(voltage=crossing(t, y, -15, 200, 400), slope=crossing(t, d, 30, 200, 400))
        peaks.append(dict(height_mV=height, width_ms=width,
                          largest_derivative_error=float(np.abs(d-exact).max()),
                          largest_derivative=float(np.abs(exact).max()),
                          **{k+'_onset_error_ms': float(abs(got[k]-want[k])) for k in want}))
    return dict(ramp=ramp, gaussian_peaks=peaks)


def exact_tie():
    """A slope of exactly 30 mV/ms: rounding then decides, and an offset changes the rounding.

    A 1.5 mV step gives a centred difference of 1.5 / 0.05 = 30 at two samples.
    """
    t = np.arange(400)*DT
    v = -60.1+1.5*(np.arange(400) > 80)
    crossed, flagged = [], 0
    for b in O.OFFSETS:
        _, y, d = transform(t, v+b, 1, 0)
        crossed.append(crossing(t, d, 30, 20, 390) is not None)
        rows = O.onsets(t, y, d, [(100, 20)])
        flagged += F.is_tie(t, y, d, (0., 10.), 'open-global', rows, [(100, 20)], 'slope', shift=b)
    return dict(offsets=len(crossed), crossed=int(sum(crossed)), missed=int(len(crossed)-sum(crossed)),
                flagged_as_tie=int(flagged),
                largest_distance_from_threshold=float(abs(transform(t, v, 1, 0)[2].max()-30)))


# ---- the prominence window -------------------------------------------------
def window_change(traces):
    """Candidate sample numbers with the whole record and with +-5 ms."""
    out = dict(traces=0, changed_traces={'gate on': 0, 'gate off': 0}, only_whole_record=[], only_local=[])
    for name, t, y, epoch in traces:
        out['traces'] += 1
        for label, a, b in (('gate on', 'gate-global', 'gate-local'), ('gate off', 'open-global', 'open-local')):
            before = [i for i, _ in F.candidates(t, y, epoch, a)]
            after = [i for i, _ in F.candidates(t, y, epoch, b)]
            out['changed_traces'][label] += before != after
            out['only_whole_record'] += [[name, label, i] for i in sorted(set(before)-set(after))]
            out['only_local'] += [[name, label, i] for i in sorted(set(after)-set(before))]
    return out


def simulated_traces():
    for weak in F.WEAK:
        for seed in F.SEEDS:
            t, v, epoch, _ = O.planted(seed, weak=weak)
            t, y, _ = transform(t, v, 1, O.SIGMA)
            yield f'{seed} at {weak} mV', t, y, epoch


def measured_traces(path):
    for sweeps in O.SOURCE['sweeps'].values():
        for sweep in sweeps:
            t, v, epoch, _ = O.read(path, sweep)
            t, y, _ = transform(t, v, 1, O.SIGMA)
            yield f'sweep {sweep}', t, y, epoch


# ---- clock and scale from the raw file -------------------------------------
def clock(path):
    import h5py
    O.verify(path)
    out = []
    for sweeps in O.SOURCE['sweeps'].values():
        for sweep in sweeps:
            names = dict(response=f'acquisition/data_{sweep:05}_AD0',
                         stimulus=f'stimulus/presentation/data_{sweep:05}_DA0')
            row, raw = dict(sweep=sweep), {}
            with h5py.File(path, 'r') as f:
                for key, name in names.items():
                    g = f[name]
                    a = g['data'].attrs
                    start = g['starting_time']
                    rate = float(start.attrs['rate'])
                    raw[key] = g['data'][:].astype(float)*float(a['conversion'])+float(a.get('offset', 0))
                    row[key] = dict(unit=str(a['unit']), conversion=float(a['conversion']),
                                    offset=float(a.get('offset', 0)), dtype=str(g['data'].dtype),
                                    rate_Hz=rate, start_s=float(np.ravel(start[()])[0]), time_unit=str(start.attrs['unit']),
                                    sweep_number=int(g.attrs['sweep_number']), samples=len(raw[key]))
            t, v, epoch, current = O.read(path, sweep)
            row['step_ms_from_rate'] = 1000/row['response']['rate_Hz']
            row['largest_clock_difference_ms'] = float(np.abs(t-np.arange(len(t))*row['step_ms_from_rate']).max())
            row['largest_voltage_difference_mV'] = float(np.abs(v-raw['response']*1000).max())
            row['median_voltage_before_step_mV'] = float(np.median(raw['response'][t < epoch[0]])*1000)
            row['highest_voltage_mV'] = float(raw['response'].max()*1000)
            step = raw['stimulus'][int(round(epoch[1]/row['step_ms_from_rate']))-1]*1e12
            row['step_current_pA_raw'] = float(step)
            row['step_current_pA_loaded'] = current
            row['step_duration_ms'] = epoch[1]-epoch[0]
            out.append(row)
    return out


def run(nwb=None):
    out = dict(analytic=analytic(), second_detector=against_second_detector(), exact_tie=exact_tie(),
               window=dict(simulated=window_change(simulated_traces()),
                           fixture_sweep_2=window_change([('sweep 2', *transform(*fixture(2)[:2], 1, O.SIGMA)[:2],
                                                           fixture(2)[2])])))
    if nwb:
        out['window']['measured'] = window_change(measured_traces(nwb))
        out['clock'] = clock(nwb)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('nwb', nargs='?', type=Path, help='the mouse recording, optional')
    p.add_argument('--out', type=Path, default=F.OUT/'checks.json')
    a = p.parse_args()
    data = run(a.nwb)
    if not a.nwb and a.out.exists():
        old = json.loads(a.out.read_text())
        if 'clock' in old:
            data['clock'], data['window']['measured'] = old['clock'], old['window']['measured']
            print('No recording given. Stored clock and measured window results are kept, not recomputed.')
    F.save_json(a.out, data)
    print({k: data[k] for k in ('analytic', 'second_detector', 'exact_tie')})
    print({k: (v['traces'], v['changed_traces'], len(v['only_whole_record']), len(v['only_local']))
           for k, v in data['window'].items()})
