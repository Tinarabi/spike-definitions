"""Which step changed the spike count, choosing candidates or finding onsets?

Time in ms, voltage in mV, derivative in mV/ms.
"""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import warnings
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from spikes import crossing, fixture, load, match, transform

RULES = ('voltage', 'slope')
GATE, PROMINENCE, POOL, SPAN = -40., 12., 3., 10.     # mV, mV, mV, ms
VOLTAGE, SLOPE, SIGMA, BACK, REFRACTORY = -15., 30., .06, 3., 1.5
CLASSES = ('below -40 mV', 'small prominence', 'threshold not reached', 'refractory', 'accepted',
           'not in the frozen list')
LOST = (CLASSES[0], CLASSES[1], CLASSES[5])     # never reached the onset step
OFFSETS = [float(b) for b in range(-30, 31, 5)]
OUT = Path('origins')
HEIGHTS = [95, 42, 70, 88, 84, 80, 70, 65, 21]
WIDTHS = [.28, .32, 1.8, .22, .21, .19, .16, .17, .22]
PLACES = [23, 38, 53, 68, 72, 76, 90, 91.1, 99]
NAMES = ['regular', 'small and fast', 'broad', 'second', 'burst 1', 'burst 2', 'close pair 1', 'close pair 2', 'weak']


# ---- detection in two separate steps ---------------------------------------
def candidates(t, y, epoch, rule):
    """Sample number and search start of each candidate. Rule 'A' or 'B'."""
    if rule == 'A':
        found = find_peaks(y, height=GATE, prominence=PROMINENCE)[0]
    elif rule == 'B':
        with warnings.catch_warnings():
            # Tiny ripples on a slope can have zero prominence in a short window.
            warnings.filterwarnings('ignore', message='some peaks have a prominence of 0')
            found = find_peaks(y, prominence=PROMINENCE, wlen=2*round(SPAN/2/(t[1]-t[0]))+1)[0]
    else:
        raise ValueError(f'unknown candidate rule {rule}')
    lo, hi = epoch[0]+3, epoch[1]
    out, prev = [], 0
    for i in found:
        if lo <= t[i] < hi:
            out.append((int(i), max(prev, int(np.searchsorted(t, max(lo, t[i]-BACK))))))
            prev = int(i)
    return out


def onsets(t, y, dv, chosen, voltage=VOLTAGE, slope=SLOPE):
    """Onset step only. Takes candidates as given and never looks for peaks."""
    rows, last = [], dict.fromkeys(RULES, -np.inf)
    for i, start in chosen:
        row = dict(sample=i, peak_ms=float(t[i]))
        for key, z, cut in (('voltage', y, voltage), ('slope', dv, slope)):
            at = crossing(t, z, cut, start, i)
            if at is None:
                row[key] = dict(state='threshold not reached')
            elif t[i]-last[key] < REFRACTORY-1e-9:
                row[key] = dict(state='refractory', onset_ms=float(at))
            else:
                row[key] = dict(state='accepted', onset_ms=float(at), mv=float(np.interp(at, t, y)))
                last[key] = t[i]
        rows.append(row)
    return rows


def pool(t, y, epoch):
    """Every local maximum worth explaining, with its height and prominence."""
    i, info = find_peaks(y, prominence=POOL)
    keep = (t[i] >= epoch[0]+3) & (t[i] < epoch[1])
    return [(int(a), float(p)) for a, p in zip(i[keep], info['prominences'][keep])]


def account(t, y, dv, epoch, rule, chosen=None, **cuts):
    """One final class per pool member and threshold rule."""
    if chosen is None:
        chosen = candidates(t, y, epoch, rule)
    done = {r['sample']: r for r in onsets(t, y, dv, chosen, **cuts)}
    rows = []
    members = {i: p for i, p in pool(t, y, epoch)}
    for i in sorted(members.keys() | done.keys()):
        if i in done:
            row = done[i]
        else:
            why = CLASSES[5] if rule == 'frozen' else CLASSES[0] if rule == 'A' and y[i] < GATE else CLASSES[1]
            row = dict(sample=i, peak_ms=float(t[i]), **{k: dict(state=why) for k in RULES})
        rows.append(dict(row, peak_mv=float(y[i]), prominence_mv=members.get(i)))
    return rows


def accepted(rows, key):
    return [r for r in rows if r[key]['state'] == 'accepted']


def summary(rows, truth=None):
    """Counts by class. With planted times, also by planted event."""
    out = dict(pool=len(rows), candidates=sum(r['slope']['state'] not in LOST for r in rows))
    for key in RULES:
        out[key] = {c: sum(r[key]['state'] == c for r in rows) for c in CLASSES}
    both = [r for r in rows if all(r[k]['state'] == 'accepted' for k in RULES)]
    out['shared'] = len(both)
    out['voltage_minus_slope_ms'] = [r['voltage']['onset_ms']-r['slope']['onset_ms'] for r in both]
    if truth is not None:
        named = {}
        pairs = match(truth, [r['peak_ms'] for r in rows])[0]
        for a, b in pairs:
            named[round(a, 6)] = next(r for r in rows if r['peak_ms'] == b)
        for key in RULES:
            out[key]['events'] = [named[round(q, 6)][key]['state'] if round(q, 6) in named else 'no peak' for q in truth]
            pred = [r['peak_ms'] for r in accepted(rows, key)]
            hit, miss, extra = match(truth, pred)
            out[key].update(found=len(hit), missed=len(miss), extra=len(extra),
                            peak_error_ms=[b-a for a, b in hit])
    return out


def moves(before, after):
    """Events that enter or leave the accepted set, with the class they came from.

    Peaks are matched by time, one to one. Both lists must hold the same events.
    """
    out = {}
    pairs, lost, new = match([r['peak_ms'] for r in before], [r['peak_ms'] for r in after])
    a, b = ({r['peak_ms']: r for r in rows} for rows in (before, after))
    for key in RULES:
        rows = [dict(peak_ms=q, was=a[p][key]['state'], now=b[q][key]['state']) for p, q in pairs]
        rows += [dict(peak_ms=p, was=a[p][key]['state'], now='no peak') for p in lost]
        rows += [dict(peak_ms=q, was='no peak', now=b[q][key]['state']) for q in new]
        out[key] = [r for r in rows if (r['was'] == 'accepted') != (r['now'] == 'accepted')]
    return out


# ---- traces ----------------------------------------------------------------
def planted(seed, extra=0., bumps=0, glitches=0, weak=HEIGHTS[-1]):
    """Nine planted events with varied height and width. `extra` broadens them (ms).

    `weak` is the mean height of the last event in mV above rest.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(4800)/40
    truth = np.array(PLACES)+rng.uniform(0, 2)
    v = np.full(len(t), -65.)
    v[(t >= 10) & (t < 10.15)] += 100
    for at, amp, width in zip(truth, [*HEIGHTS[:-1], weak]*rng.normal(1, .1, 9), WIDTHS*rng.normal(1, .1, 9)):
        v += amp*np.exp(-.5*((t-at)/width)**2)
    for at in np.linspace(30, 105, bumps) if bumps else []:
        v += 15*np.exp(-.5*((t-at)/3)**2)
    for at in (31., 45., 84.)[:glitches]:                # quiet stretches
        v[(t >= at) & (t < at+.15)] += 20       # electrical, not a spike
    if extra:
        v = gaussian_filter1d(v, extra*40)
    return t, v+rng.normal(0, .27, len(t)), (10., 110.), truth


def study_case(t, v, epoch, *, offset=0., drift=0., gain=1., factor=1, slope=SLOPE):
    v = v*gain+offset+drift*np.clip(t-epoch[0], 0, 100)      # a drift lasts 100 ms at most
    return (*transform(t, v, factor, SIGMA), epoch, dict(slope=slope))


CASES = {
    'as recorded': {}, 'offset -15 mV': dict(offset=-15.), 'offset +15 mV': dict(offset=15.),
    'drift -0.2 mV/ms': dict(drift=-.2), 'drift +0.2 mV/ms': dict(drift=.2),
    'slope threshold 20': dict(slope=20.), 'slope threshold 40': dict(slope=40.),
    'broadened 0.15 ms': dict(extra=.15), 'broadened 0.3 ms': dict(extra=.3),
    'sampling / 2': dict(factor=2), 'sampling / 4': dict(factor=4), 'slow bumps': dict(bumps=3), 'glitches at rest': dict(glitches=3),
    'glitches, offset +15 mV': dict(glitches=3, offset=15.),
    'gain 0.9': dict(gain=.9), 'gain 1.1': dict(gain=1.1)}
WEAK = (10, 15, 21, 27, 35)         # other heights for the event planted near the gate


# ---- summaries over traces -------------------------------------------------
def spread(values):
    """Mean over traces with a 95% bootstrap interval. Undefined when empty."""
    x = np.asarray(values, float)
    if not len(x):
        return dict(mean=None, low=None, high=None, traces=0)
    rng = np.random.default_rng(1)
    m = x[rng.integers(len(x), size=(2000, len(x)))].mean(1)
    return dict(mean=x.mean(), low=np.quantile(m, .025), high=np.quantile(m, .975), traces=len(x))


def collect(items):
    """Mean counts per trace and classes per planted event."""
    out = dict(candidates=spread([s['candidates'] for s in items]), shared=spread([s['shared'] for s in items]))
    lag = [q for s in items for q in s['voltage_minus_slope_ms']]
    out['voltage_minus_slope_ms'] = dict(median=float(np.median(lag)) if lag else None,
                                         q05=float(np.quantile(lag, .05)) if lag else None,
                                         q95=float(np.quantile(lag, .95)) if lag else None, pairs=len(lag))
    for key in RULES:
        err = [abs(e) for s in items for e in s[key]['peak_error_ms']]
        out[key] = {q: spread([s[key][q] for s in items]) for q in ('accepted', 'found', 'missed', 'extra')}
        out[key]['classes'] = {c: sum(s[key][c] for s in items) for c in CLASSES}
        out[key]['largest_peak_error_ms'] = max(err) if err else None
        out[key]['events'] = {n: {c: sum(s[key]['events'][i] == c for s in items)
                                  for c in (*CLASSES, 'no peak') if any(s[key]['events'][i] == c for s in items)}
                              for i, n in enumerate(NAMES)}
    return out


def simulated(seeds):
    data = {}
    counts = {}
    for name, case in CASES.items():
        case = dict(case)
        make = {k: case.pop(k) for k in ('extra', 'bumps', 'glitches') if k in case}
        got = {r: [] for r in ('A', 'B')}
        for seed in seeds:
            t, v, epoch, truth = planted(seed, **make)
            t, y, dv, epoch, cuts = study_case(t, v, epoch, **case)
            for r in got:
                got[r].append(summary(account(t, y, dv, epoch, r, **cuts), truth))
        data[name] = {r: collect(s) for r, s in got.items()}
        counts[name] = {(r, k): np.array([s[k]['accepted'] for s in got[r]]) for r in got for k in RULES}
    for name in CASES:
        for r in ('A', 'B'):
            for k in RULES:
                data[name][r][k]['traces_with_changed_count'] = int((counts[name][r, k] != counts['as recorded'][r, k]).sum())
    height = {}
    for weak in WEAK:
        more = {r: [] for r in ('A', 'B')}
        for seed in seeds:
            t, v, epoch, _ = planted(seed, weak=weak)
            t, y, d = transform(t, v, 1, SIGMA)
            _, y2, d2 = transform(t, v+15, 1, SIGMA)
            for r in more:
                a, b = (len(accepted(account(t, *z, epoch, r), 'slope')) for z in ((y, d), (y2, d2)))
                more[r].append(b-a)
        height[str(weak)] = {r: spread(q) for r, q in more.items()}
    # Every offset, with the frozen list next to both rules.
    sweep, origin = {}, {r: {k: {} for k in RULES} for r in ('A', 'B', 'frozen')}
    worst = dict(derivative=0., slope_onset_ms=0.)
    changed = dict.fromkeys(('A', 'B', 'frozen'), 0)
    total = {b: {r: {k: [] for k in RULES} for r in ('A', 'B', 'frozen')} for b in OFFSETS}
    for seed in seeds:
        t, v, epoch, truth = planted(seed)
        t0, y0, d0 = transform(t, v, 1, SIGMA)
        keep = candidates(t0, y0, epoch, 'A')
        start = {r: account(t0, y0, d0, epoch, r, keep if r == 'frozen' else None) for r in changed}
        for b in OFFSETS:
            _, y, d = transform(t, v+b, 1, SIGMA)
            worst['derivative'] = max(worst['derivative'], abs(d-d0).max())
            for r in changed:
                rows = account(t0, y, d, epoch, r, keep if r == 'frozen' else None)
                m = moves(start[r], rows)
                changed[r] += bool(m['slope'])
                for k in RULES:
                    total[b][r][k].append(len(accepted(rows, k)))
                    if b == 15:
                        for q in m[k]:
                            i = int(np.argmin(abs(truth-q['peak_ms'])))
                            label = f"{NAMES[i]}: {q['was']} -> {q['now']}"
                            origin[r][k][label] = origin[r][k].get(label, 0)+1
                if r != 'A':
                    for p, q in zip(accepted(start[r], 'slope'), accepted(rows, 'slope')):
                        worst['slope_onset_ms'] = max(worst['slope_onset_ms'],
                                                      abs(p['slope']['onset_ms']-q['slope']['onset_ms']))
    for b in OFFSETS:
        sweep[str(int(b))] = {r: {k: spread(total[b][r][k]) for k in RULES} for r in changed}
    gain = {r: {k: np.array(total[15.][r][k])-np.array(total[0.][r][k]) for k in RULES} for r in changed}
    return dict(seeds=[seeds[0], seeds[-1]], traces=len(seeds), planted_per_trace=9, cases=data, offsets=sweep,
                added_by_15_mV={r: {k: spread(gain[r][k]) for k in RULES} for r in gain},
                slope_added_by_15_mV_against_weak_height_mV=height,
                A_minus_B_added_slope=spread(gain['A']['slope']-gain['B']['slope']),
                origin_of_change_at_15_mV=origin,
                trace_offset_pairs=len(seeds)*(len(OFFSETS)-1), pairs_with_changed_slope_events=changed,
                largest_derivative_change_mV_per_ms=worst['derivative'],
                largest_slope_onset_change_ms=worst['slope_onset_ms'])


# ---- one trace in full, for the page and the tables ------------------------
def full(t, v, epoch):
    """All pool members under each candidate rule and offset."""
    t0, y0, d0 = transform(t, v, 1, SIGMA)
    keep = candidates(t0, y0, epoch, 'A')
    grid = {}
    for b in OFFSETS:
        _, y, d = transform(t, v+b, 1, SIGMA)
        grid[str(int(b))] = {r: account(t0, y, d, epoch, r, keep if r == 'frozen' else None)
                             for r in ('A', 'B', 'frozen')}
    return t0, y0, d0, grid


def sweep_two():
    """The original observation, event by event."""
    t, v, epoch, truth = fixture(2)
    *_, grid = full(t, v, epoch)
    out = dict(planted_ms=truth.tolist(), counts={}, changes={})
    for r in ('A', 'B', 'frozen'):
        out['counts'][r] = {b: {k: len(accepted(rows[r], k)) for k in RULES} | dict(candidates=summary(rows[r])['candidates'])
                            for b, rows in grid.items()}
        out['changes'][r] = moves(grid['0'][r], grid['15'][r])
    return out


def view(t, v, epoch, label, kind):
    """Compact copy of one trace for the page: overview, windows and every outcome."""
    t0, _, d0, grid = full(t, v, epoch)
    dt = t[1]-t[0]
    samples = sorted({r['sample'] for g in grid.values() for rows in g.values() for r in rows})
    back, ahead = round(4/dt), round(2.5/dt)
    events = [dict(peak_ms=round(float(t[i]), 4), first_ms=round(float(t[i-back]), 4),
                   raw=np.round(v[i-back:i+ahead+1], 2).tolist(), slope=np.round(d0[i-back:i+ahead+1], 1).tolist())
              for i in samples]
    states = {}
    for b, g in grid.items():
        states[b] = {}
        for r, rows in g.items():
            by = {q['sample']: q for q in rows}
            states[b][r] = [[x for k in RULES for x in (CLASSES.index(by[i][k]['state']), by[i][k].get('onset_ms'))]
                            if i in by else None for i in samples]
    a, b = (int(np.searchsorted(t, q)) for q in epoch)
    step = max(1, (b-a)//500)
    parts = [v[i:i+step] for i in range(a, b-step+1, step)]
    return dict(label=label, kind=kind, epoch_ms=list(epoch), step_ms=float(dt), events=events, states=states,
                overview=dict(first_ms=float(t[a]), step_ms=float(step*dt),
                              low=[round(float(p.min()), 1) for p in parts], high=[round(float(p.max()), 1) for p in parts]))


# ---- the measured cell -----------------------------------------------------
SOURCE = json.loads(Path(__file__).with_name('source.json').read_text())


def read(path, sweep):
    t, v, i = load(path, f'acquisition/data_{sweep:05}_AD0', f'stimulus/presentation/data_{sweep:05}_DA0')
    t = np.round(t-t[0], 7)
    change = np.flatnonzero(np.diff(i))+1
    first = change[2] if len(change) > 2 else change[0]      # skip the short test pulse
    epoch = (float(t[first]), float(t[change[-1]]))
    return t, v, epoch, float(i[change[-1]-1])


def verify(path):
    path = Path(path)
    with path.open('rb') as f:
        if path.stat().st_size != SOURCE['bytes'] or file_digest(f, 'sha256').hexdigest() != SOURCE['sha256']:
            raise ValueError('This is not the recorded file. Check size and SHA-256 in source.json')


def measured(path):
    verify(path)
    out = dict(source=SOURCE, sweeps=[])
    lags = {str(int(b)): [] for b in OFFSETS}       # original sweeps, rule A
    for role, sweeps in SOURCE['sweeps'].items():
        for sweep in sweeps:
            t, v, epoch, current = read(path, sweep)
            t0, y0, d0, grid = full(t, v, epoch)
            if role == 'original':
                for b, g in grid.items():
                    lags[b] += summary(g['A'])['voltage_minus_slope_ms']
            row = dict(sweep=sweep, role=role, epoch_ms=epoch, last_current_pA=current, sampling_kHz=1/(t[1]-t[0]),
                       highest_smoothed_mV=float(y0[(t0 >= epoch[0]+3) & (t0 < epoch[1])].max()))
            brief = lambda rows: {k: v for k, v in summary(rows).items() if k != 'voltage_minus_slope_ms'}
            row['offsets'] = {b: {r: brief(rows) for r, rows in g.items()} for b, g in grid.items()}
            row['changes_at_15_mV'] = {r: moves(grid['0'][r], grid['15'][r]) for r in ('A', 'B', 'frozen')}
            a, b = ([r['peak_ms'] for r in accepted(grid['0'][q], 'slope')] for q in ('A', 'B'))
            pairs, only_a, only_b = match(a, b)
            row['slope_rule_A_against_B'] = dict(shared=len(pairs), only_A=only_a, only_B=only_b)
            row['cases'] = {}
            for name, case in CASES.items():
                case = dict(case)
                if 'bumps' in case or 'glitches' in case:
                    continue
                w = gaussian_filter1d(v, case.pop('extra')/(t[1]-t[0])) if 'extra' in case else v
                tt, y, d, ep, cuts = study_case(t, w, epoch, **case)
                res = {}
                for r in ('A', 'B'):
                    s = summary(account(tt, y, d, ep, r, **cuts))
                    lag = s.pop('voltage_minus_slope_ms')
                    s['median_voltage_minus_slope_ms'] = float(np.median(lag)) if lag else None
                    res[r] = s
                row['cases'][name] = res
            out['sweeps'].append(row)
            print(sweep, role, epoch, {r: brief(rows)['slope']['accepted'] for r, rows in grid['0'].items()}, flush=True)
    out['onset_differences_original_sweeps_ms'] = {
        b: dict(pairs=len(q), median=float(np.median(q)) if q else None, least=min(q, default=None),
                most=max(q, default=None), voltage_first=sum(x < 0 for x in q)) for b, q in lags.items()}
    return out


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1, allow_nan=False)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('nwb', nargs='?', type=Path, help='the mouse recording, optional')
    p.add_argument('--traces', type=int, default=200)
    p.add_argument('--out', type=Path, default=OUT)
    a = p.parse_args()
    data = dict(source='simulated', original_sweep_2=sweep_two(), new=simulated(range(1000, 1000+a.traces)))
    save(a.out/'simulated.json', data)
    print(json.dumps(data['original_sweep_2']['changes'], indent=1))
    print(json.dumps(data['new']['added_by_15_mV'], indent=1))
    if a.nwb:
        save(a.out/'measured.json', measured(a.nwb))
        cell = [view(*read(a.nwb, s)[:3], f'Mouse sweep {s}', 'measured') for s in SOURCE['sweeps']['original']]
    else:
        old = OUT/'view.json'
        cell = [q for q in json.loads(old.read_text())['traces'] if q['kind'] == 'measured'] if old.exists() else []
        print('No recording given. The stored view of the mouse sweeps is kept.' if cell else 'No mouse sweeps in the page.')
    t, v, epoch, _ = fixture(2)
    shown = dict(classes=CLASSES, offsets=OFFSETS, traces=[view(t, v, epoch, 'Simulated sweep 2', 'simulated'), *cell])
    (a.out/'view.json').write_text(json.dumps(shown, separators=(',', ':'), allow_nan=False)+'\n')
