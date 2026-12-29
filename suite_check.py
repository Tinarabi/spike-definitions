"""Recompute the suite event by event with separate code and compare with suite/events.csv.gz.

Shared with the analysis: the planted traces (origins.planted) and the settings file.
Written again here: inserted waveforms, smoothing, derivative, prominence, gate,
window, onset crossing, refractory rule, planted and artifact matching.
"""
import csv
import gzip
import io
import json
import math
from pathlib import Path
import numpy as np
import origins as O

OUT = Path('suite')
DT = .025
RULES = {'gate-global': (-40., None), 'gate-local': (-40., 5.), 'open-global': (None, None), 'open-local': (None, 5.)}
ROLE = {'voltage': -15., 'slope': 30.}


def on(t, a, b):
    return np.array([1. if a <= x < b else 0. for x in t])


def inserted(t, c, seed):
    """(waveform, spans) of one inserted component, from the meaning of its settings."""
    p, kind = c['parameters'], c['kind']
    if kind == 'plateau':
        return p['A_mV']/2*np.array([math.tanh((x-p['start'])/p['tau'])-math.tanh((x-p['stop'])/p['tau']) for x in t]), []
    if kind == 'hump':
        return np.array([p['A_mV']*math.exp(-((x-p['centre'])/p['s'])**2/2) for x in t]), []
    if kind == 'sinusoid':
        theta = np.random.default_rng([seed, 1]).uniform(0, 2*math.pi)
        return np.array([p['A_mV']*math.sin(2*math.pi*p['f_Hz']*x/1000+theta) for x in t]), []
    if kind == 'noise':
        return p['s_mV']*np.random.default_rng([seed, 2]).standard_normal(len(t)), []
    total, spans = np.zeros(len(t)), []
    for at in c['times_ms']:
        if kind == 'rectangle':
            x = p['A_mV']*on(t, at, at+p['w'])
        elif kind == 'biphasic':
            x = p['A_mV']*(on(t, at, at+p['w'])-on(t, at+p['w'], at+2*p['w']))
        elif kind == 'exponential':
            x = np.array([p['A_mV']*(1-math.exp(-(q-at)/p['tr']))*math.exp(-(q-at)/p['td']) if q >= at else 0. for q in t])
        else:
            raise ValueError(f'unknown waveform {kind}')
        total += x
        top = np.abs(x).max()
        big = [q for q, a in zip(t, x) if abs(a) >= .1*top]
        spans.append((big[0], big[-1]))
    return total, spans


def control_wave(t, name):
    if name.startswith('control-rectangle'):
        height = float(name.rsplit('-', 1)[1])
        return sum(height*on(t, a, a+.15) for a in (31, 45, 84)), [(a, a+.125) for a in (31, 45, 84)]
    if name == 'control-plateau':
        x = np.array([30*min(max((q-27)/.3, 0), 1)*(q < 35)+8*math.exp(-((q-27.35)/.15)**2/2) for q in t])
        big = [q for q, a in zip(t, x) if a >= .1*x.max()]
        return x, [(big[0], big[-1])]
    return np.zeros(len(t)), []


def smooth(v, sigma=.06):
    s = sigma/DT
    half = int(4*s+.5)
    k = np.array([math.exp(-.5*(i/s)**2) for i in range(-half, half+1)])
    padded = np.concatenate((v[:half][::-1], v, v[-half:][::-1]))
    y = np.convolve(padded, k/k.sum(), 'valid')
    d = np.empty_like(y)
    d[1:-1] = (y[2:]-y[:-2])/(2*DT)
    d[0], d[-1] = (y[1]-y[0])/DT, (y[-1]-y[-2])/DT
    return y, d


def prominent(y, i, half):
    """Height of sample i above the higher of its two bases."""
    lo, hi = 0, len(y)-1
    if half is not None:
        n = round(half/DT)
        lo, hi = max(0, i-n), min(hi, i+n)
    bases = []
    for part in (y[lo:i+1][::-1], y[i:hi+1]):
        above = np.flatnonzero(part > y[i])
        bases.append(part[:above[0] if above.size else len(part)].min())
    return y[i]-max(bases)


def peaks(y):
    """Local maxima, the middle sample of a flat top."""
    out, i = [], 1
    while i < len(y)-1:
        j = i
        while j < len(y)-1 and y[j+1] == y[i]:
            j += 1
        if y[i-1] < y[i] and j < len(y)-1 and y[j+1] < y[i]:
            out.append((i+j)//2)
        i = j+1
    return out


def detect(y, d, found, rule, key):
    gate, half = RULES[rule]
    t = np.arange(len(y))*DT
    rows, prev, last = [], 0, -1e9
    for i, p in found:
        if (gate is not None and y[i] < gate) or p[half] < 12 or not 13 <= i*DT < 110:
            continue
        start = max(prev, int(np.searchsorted(t, max(13., t[i]-3.))))
        prev = i
        z, level = (y, ROLE[key]) if key == 'voltage' else (d, ROLE[key])
        onset = None
        for j in range(start, i):
            if z[j] < level <= z[j+1]:
                onset = t[j]+DT*(level-z[j])/(z[j+1]-z[j])
                break
        if onset is None:
            rows.append((i, 'threshold not reached', None))
        elif t[i]-last < 1.5-1e-9:
            rows.append((i, 'refractory', onset))
        else:
            rows.append((i, 'accepted', onset))
            last = t[i]
    return rows


def main():
    settings = json.loads((OUT/'settings.json').read_text())
    table = json.loads((OUT/'table.json').read_text())
    saved = {}
    with gzip.open(OUT/'events.csv.gz', 'rt') as f:
        for r in csv.DictReader(f):
            saved[r['condition'], int(r['seed']), r['variant'], r['candidate_rule'], r['onset_rule']] = r['candidates']
    totals, compared, different, worst = {}, 0, [], 0.
    conditions = [(c, settings['seeds']) for c in settings['conditions']]
    conditions += [(dict(id=c['id'], weak_mV=c['weak_mV'], components=None,
                         variants=[dict(offset_mV=b, gain=1) for b in (0, 15, -15)]), range(61000, 61100))
                   for c in table['controls']]
    for c, seeds in conditions:
        for seed in seeds:
            if c['id'] == 'control-noise':
                v, truth = -65+np.random.default_rng(seed).normal(0, .27, 4800), []
                t = np.arange(4800)/40
            else:
                t, v, _, truth = O.planted(seed, weak=c['weak_mV'])
            spans = []
            if c['components'] is None:
                x, spans = control_wave(t, c['id'])
                v = v+x
            else:
                for component in c['components']:
                    x, s = inserted(t, component, seed)
                    v, spans = v+x, spans+s
            for variant in c['variants']:
                offset, gain = variant['offset_mV'], variant['gain']
                name = f'offset {offset:+g} gain {gain:g}'
                y, d = smooth(v*gain+offset)
                low = y.min()
                found = [(i, {h: prominent(y, i, h) for h in (None, 5.)}) for i in peaks(y) if y[i]-low >= 12]
                for rule in RULES:
                    for key in ROLE:
                        mine = detect(y, d, found, rule, key)
                        theirs = [s.split(':') for s in saved[c['id'], seed, name, rule, key].split(';') if s]
                        compared += 1
                        same = [(i, s) for i, s, _ in mine] == [(int(i), s) for i, s, _ in theirs]
                        if same:
                            for (_, _, a), (_, _, b) in zip(mine, theirs):
                                if (a is None) != (b == ''):
                                    same = False
                                elif a is not None:
                                    worst = max(worst, abs(a-float(b)))
                        if not same:
                            different.append([c['id'], seed, name, rule, key])
                        times = [i*DT for i, s, _ in mine if s == 'accepted']
                        unused, hit = list(times), 0
                        for q in truth:            # planted times are in order
                            while unused and unused[0] < q-.5:
                                unused.pop(0)
                            near = next((x for x in times if x in unused and abs(x-q) <= .5), None)
                            if near is not None:
                                unused.remove(near)
                                hit += 1
                        rest = list(times)
                        for q in truth:
                            near = next((x for x in rest if abs(x-q) <= .5), None)
                            if near is not None:
                                rest.remove(near)
                        art = sum(any(a-.5 <= x <= b+.5 for a, b in spans) for x in rest)
                        q = totals.setdefault(f"{c['id']}|{name}|{rule}|{key}",
                                              dict(accepted=0, found=0, artifact_fp=0, other_fp=0))
                        q['accepted'] += len(times)
                        q['found'] += len(times)-len(rest)
                        q['artifact_fp'] += art
                        q['other_fp'] += len(rest)-art
        print('checked', c['id'], flush=True)
    count_differences = []
    for c in [*table['sealed'], *table['controls']]:
        for k, q in c['cells'].items():
            mine = totals[f"{c['id']}|{k}"]
            if any(mine[n] != q[n] for n in ('accepted', 'artifact_fp', 'other_fp')):
                count_differences.append([c['id'], k])
    out = dict(source='simulated', trace_rules_compared=compared, trace_rules_different=different,
               largest_onset_difference_ms=worst, count_cells_compared=len(totals),
               count_cells_different=count_differences, totals=totals)
    (OUT/'check.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')
    print({k: (v if not isinstance(v, (list, dict)) else len(v)) for k, v in out.items()})


if __name__ == '__main__':
    main()
