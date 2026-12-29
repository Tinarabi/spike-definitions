"""Absolute height gate, prominence window and onset rule, one at a time.

Time in ms, voltage in mV, derivative in mV/ms. Smoothing is offline: a symmetric
Gaussian of 0.06 ms standard deviation and centred differences look ahead.
"""
import argparse
import csv
import gzip
import io
import json
from multiprocessing import get_context
import os
from pathlib import Path
import warnings
import numpy as np
from scipy.signal import find_peaks
import origins as O
from spikes import match, transform

OUT = Path('factors')
# key: (absolute height gate in mV or None, prominence window +-5 ms)
CANDIDATE_RULES = {'gate-global': (O.GATE, False), 'gate-local': (O.GATE, True),
                   'open-global': (None, False), 'open-local': (None, True)}
WEAK = tuple(range(10, 61, 5))              # mV above rest, before smoothing
SEEDS = range(48000, 48200)
BOOTSTRAP_SEED, RESAMPLES = 48900, 2000
ARTIFACTS_MS, ARTIFACT_WIDTH = (31., 45., 84.), .15
QUIET_ARTIFACTS_MS = (200., 500., 800.)     # after step onset, quiet sweeps only
# name: (offset mV, gain, artifact height mV)
VARIANTS = {'unaltered': (0., 1., 0.), 'offset -15 mV': (-15., 1., 0.), 'offset +15 mV': (15., 1., 0.),
            'gain 0.9': (0., .9, 0.), 'gain 1.1': (0., 1.1, 0.),
            'artifacts 20 mV': (0., 1., 20.), 'artifacts 40 mV': (0., 1., 40.),
            'artifacts 20 mV, offset +15 mV': (15., 1., 20.), 'artifacts 40 mV, offset +15 mV': (15., 1., 40.)}
TIE = 1e-9
MATCH_MS = .5
OUTCOMES = ('accepted', 'below gate', 'small prominence', 'threshold not reached', 'refractory', 'no peak')
CHANGES = ('retained', 'moved', 'replaced', 'lost', 'added')
EVENT_FIELDS = ['above_baseline_mV', 'peak_mV', 'sample', 'peak_ms', 'voltage_state', 'voltage_onset_ms',
                'slope_state', 'slope_onset_ms']
CHANGE_FIELDS = ['seed', 'weak_mV', 'variant', 'candidate_rule', 'onset_rule', 'change', 'planted_event',
                 'reference_sample', 'reference_peak_ms', 'reference_onset_ms',
                 'sample', 'peak_ms', 'onset_ms']


# ---- candidates and onsets -------------------------------------------------
def candidates(t, y, epoch, rule, shift=0.):
    """(sample, search start) per candidate. `shift` moves the gate with the voltage."""
    gate, local = CANDIDATE_RULES[rule]
    options = dict(prominence=O.PROMINENCE)
    if gate is not None:
        options['height'] = gate+shift
    if local:
        options['wlen'] = 2*round(O.SPAN/2/(t[1]-t[0]))+1
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='some peaks have a prominence of 0')
        found = find_peaks(y, **options)[0]
    lo, hi = epoch[0]+3, epoch[1]
    out, prev = [], 0
    for i in found:
        if lo <= t[i] < hi:
            out.append((int(i), max(prev, int(np.searchsorted(t, max(lo, t[i]-O.BACK))))))
            prev = int(i)
    return out


def is_tie(t, y, dv, epoch, rule, rows, chosen, key, voltage=O.VOLTAGE, slope=O.SLOPE, shift=0.):
    """True when any comparison that decides `key` calls is within TIE of its limit."""
    z, cut = (y, voltage) if key == 'voltage' else (dv, slope)
    if any(np.abs(z[start:i+1]-cut).min() <= TIE for i, start in chosen):
        return True
    gate, local = CANDIDATE_RULES[rule]
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='some peaks have a prominence of 0')
        options = dict(prominence=0)
        if local:
            options['wlen'] = 2*round(O.SPAN/2/(t[1]-t[0]))+1
        peaks, info = find_peaks(y, **options)
    inside = (t[peaks] >= epoch[0]+3) & (t[peaks] < epoch[1])
    if np.any(np.abs(info['prominences'][inside]-O.PROMINENCE) <= TIE):
        return True
    if gate is not None and np.any(np.abs(y[peaks[inside]]-gate-shift) <= TIE):
        return True
    took = [r['peak_ms'] for r in rows if r[key]['state'] == 'accepted']
    return any(abs(r['peak_ms']-p-O.REFRACTORY) <= TIE for r in rows for p in took)


def decisions(rows, key):
    return [(r['sample'], r[key]['state']) for r in rows]


def onset_change(a, b, key):
    """Largest onset difference over candidates that have an onset in both."""
    return max((abs(p[key]['onset_ms']-q[key]['onset_ms']) for p, q in zip(a, b)
                if 'onset_ms' in p[key] and 'onset_ms' in q[key] and p['sample'] == q['sample']), default=0.)


# ---- events ----------------------------------------------------------------
def outcomes(t, y, epoch, rule, rows, key, truth):
    """One outcome per planted event, and the accepted row that found it, if any."""
    took = [r for r in rows if r[key]['state'] == 'accepted']
    pairs = match(truth, [r['peak_ms'] for r in took], MATCH_MS)[0]
    found = {a: next(r for r in took if r['peak_ms'] == b) for a, b in pairs}
    used = {r['sample'] for r in found.values()}
    listed = {r['sample']: r for r in rows}
    spare = [i for i, _ in O.pool(t, y, epoch) if i not in used]
    gate = CANDIDATE_RULES[rule][0]
    out = []
    for q in truth:
        if q in found:
            out.append(('accepted', found[q]))
            continue
        near = [i for i in set(spare) | (set(listed)-used) if abs(t[i]-q) <= MATCH_MS]
        if not near:
            out.append(('no peak', None))
            continue
        i = min(near, key=lambda j: (j not in listed, abs(t[j]-q)))
        used.add(i)
        spare = [j for j in spare if j != i]
        if i in listed:
            state = listed[i][key]['state']
            if state == 'accepted':
                raise AssertionError('an accepted peak near a planted event was left unmatched')
        else:
            state = 'below gate' if gate is not None and y[i] < gate else 'small prominence'
        out.append((state, None))
    return out


def extras(rows, key, truth, artifacts):
    """Accepted events that match no planted time: (artifact rows, other rows)."""
    took = [r for r in rows if r[key]['state'] == 'accepted']
    hit = {b for _, b in match(truth, [r['peak_ms'] for r in took], MATCH_MS)[0]}
    rest = [r for r in took if r['peak_ms'] not in hit]
    art = [r for r in rest if any(abs(r['peak_ms']-a-ARTIFACT_WIDTH/2) <= MATCH_MS for a in artifacts)]
    return art, [r for r in rest if r not in art]


def compare(before, after, key):
    """(change, reference row or None, variant row or None) for every accepted event of either."""
    a = {r['peak_ms']: r for r in before if r[key]['state'] == 'accepted'}
    b = {r['peak_ms']: r for r in after if r[key]['state'] == 'accepted'}
    pairs, lost, new = match(list(a), list(b), MATCH_MS)
    out = [('retained' if a[p]['sample'] == b[q]['sample'] else 'moved', a[p], b[q]) for p, q in pairs]
    for p in lost:
        near = [q for q in new if abs(q-p) <= O.REFRACTORY+TIE]
        if near:
            q = min(near, key=lambda x: abs(x-p))
            new = [x for x in new if x != q]
            out.append(('replaced', a[p], b[q]))
        else:
            out.append(('lost', a[p], None))
    return out+[('added', None, b[q]) for q in new]


def baseline_mv(t, y, epoch):
    """Median of the smoothed trace before the step, at most 100 ms of it."""
    return float(np.median(y[(t < epoch[0]) & (t >= epoch[0]-100)]))


def add_artifacts(t, v, times, height):
    v = v.copy()
    for at in times:
        v[(t >= at) & (t < at+ARTIFACT_WIDTH)] += height
    return v


def altered(t, v, variant, times):
    offset, gain, height = VARIANTS[variant]
    if height:
        v = add_artifacts(t, v, times, height)
    return transform(t, v*gain+offset, 1, O.SIGMA)


def analyze(t, v, epoch, variant, times=ARTIFACTS_MS, rules=tuple(CANDIDATE_RULES)):
    """Candidates chosen afresh on the altered trace."""
    tt, y, dv = altered(t, v, variant, times)
    return tt, y, dv, {r: O.onsets(tt, y, dv, candidates(tt, y, epoch, r)) for r in rules}


def identity(t, v, epoch):
    """Fixed candidates under offsets, and co-shifted threshold and gate."""
    t, y, dv = transform(t, v, 1, O.SIGMA)
    out = {}
    for rule in CANDIDATE_RULES:
        keep = candidates(t, y, epoch, rule)
        ref = O.onsets(t, y, dv, keep)
        s = dict(comparisons=0, candidates=len(keep), ties=0, slope_changed=0, slope_changed_without_tie=0,
                 slope_onset_ms=0., voltage_changed=0, coshift_changed=0, coshift_changed_without_tie=0,
                 coshift_onset_ms=0., free_slope_changed=0, derivative=0.)
        tied = {k: is_tie(t, y, dv, epoch, rule, ref, keep, k) for k in O.RULES}
        for b in O.OFFSETS:
            if not b:
                continue
            _, y2, d2 = transform(t, v+b, 1, O.SIGMA)
            s['comparisons'] += 1
            s['derivative'] = max(s['derivative'], float(np.abs(d2-dv).max()))
            rows = O.onsets(t, y2, d2, keep)
            tie = tied['slope'] or is_tie(t, y2, d2, epoch, rule, rows, keep, 'slope', shift=b)
            changed = decisions(rows, 'slope') != decisions(ref, 'slope')
            s['slope_changed'] += changed
            if not tie:
                s['slope_changed_without_tie'] += changed
                s['slope_onset_ms'] = max(s['slope_onset_ms'], onset_change(ref, rows, 'slope'))
            s['voltage_changed'] += decisions(rows, 'voltage') != decisions(ref, 'voltage')
            moved = candidates(t, y2, epoch, rule, shift=b)
            rows2 = O.onsets(t, y2, d2, moved, voltage=O.VOLTAGE+b)
            tie2 = tied['voltage'] or is_tie(t, y2, d2, epoch, rule, rows2, moved, 'voltage', O.VOLTAGE+b, shift=b)
            changed = decisions(rows2, 'voltage') != decisions(ref, 'voltage')
            s['ties'] += bool(tie or tie2)
            s['coshift_changed'] += changed
            if not tie2:
                s['coshift_changed_without_tie'] += changed
                s['coshift_onset_ms'] = max(s['coshift_onset_ms'], onset_change(ref, rows2, 'voltage'))
            free = O.onsets(t, y2, d2, candidates(t, y2, epoch, rule))
            s['free_slope_changed'] += ([x for x in decisions(free, 'slope') if x[1] == 'accepted']
                                        != [x for x in decisions(ref, 'slope') if x[1] == 'accepted'])
        out[rule] = s
    return out


def merge(total, one):
    for rule, s in one.items():
        q = total.setdefault(rule, dict.fromkeys(s, 0))
        for k, v in s.items():
            q[k] = max(q[k], v) if k in ('slope_onset_ms', 'coshift_onset_ms', 'derivative') else q[k]+v


def event_values(t, r, base):
    return [f"{r['peak_mv']-base:.3f}", f"{r['peak_mv']:.3f}", r['sample'], f"{r['peak_ms']:.4f}",
            r['voltage']['state'], '' if 'onset_ms' not in r['voltage'] else f"{r['voltage']['onset_ms']:.6f}",
            r['slope']['state'], '' if 'onset_ms' not in r['slope'] else f"{r['slope']['onset_ms']:.6f}"]


def with_peaks(rows, y):
    for q in rows.values():
        for r in q:
            r['peak_mv'] = float(y[r['sample']])
    return rows


# ---- one amplitude of the simulation ---------------------------------------
def chunk(job):
    weak, seeds = job
    counts, outcome, identical = {}, {}, {}
    changes, weakest = [], []
    for seed in seeds:
        t, v, epoch, truth = O.planted(seed, weak=weak)
        truth = [float(q) for q in truth]
        ref, fixed_ref = {}, {}
        for variant, (_, _, height) in VARIANTS.items():
            tt, y, dv, free = analyze(t, v, epoch, variant)
            with_peaks(free, y)
            base = baseline_mv(tt, y, epoch)
            times = ARTIFACTS_MS if height else ()
            if variant == 'unaltered':
                ref = free
                fixed_ref = {r: candidates(tt, y, epoch, r) for r in CANDIDATE_RULES}
            fixed = {r: O.onsets(tt, y, dv, fixed_ref[r]) for r in CANDIDATE_RULES}
            for rule in CANDIDATE_RULES:
                for k in O.RULES:
                    key = f'{variant}|{rule}|{k}'
                    out = outcomes(tt, y, epoch, rule, free[rule], k, truth)
                    art, other = extras(free[rule], k, truth, times)
                    moved = compare(ref[rule], free[rule], k)
                    onset_only = compare(ref[rule], fixed[rule], k)
                    c = counts.setdefault(key, {})
                    values = dict(accepted=sum(r[k]['state'] == 'accepted' for r in free[rule]),
                                  found=sum(s == 'accepted' for s, _ in out), artifact_fp=len(art),
                                  other_fp=len(other), fixed_accepted=sum(r[k]['state'] == 'accepted' for r in fixed[rule]))
                    for name in CHANGES:
                        values[name] = sum(m[0] == name for m in moved)
                        values['fixed_'+name] = sum(m[0] == name for m in onset_only)
                    for name, value in values.items():
                        c.setdefault(name, []).append(value)
                    o = outcome.setdefault(key, [dict.fromkeys(OUTCOMES, 0) for _ in truth])
                    for j, (state, _) in enumerate(out):
                        o[j][state] += 1
                    for name, p, q in moved:
                        if name == 'retained':
                            continue
                        at = (p or q)['peak_ms']
                        label = next((n for n, x in zip(O.NAMES, truth) if abs(x-at) <= MATCH_MS), '')
                        side = lambda r: ['', '', ''] if r is None else [r['sample'], f"{r['peak_ms']:.4f}",
                                                                        f"{r[k]['onset_ms']:.6f}"]
                        changes.append([seed, weak, variant, rule, k, name, label, *side(p), *side(q)])
                near = [r for r in free[rule] if abs(r['peak_ms']-truth[-1]) <= MATCH_MS]
                if near:
                    r = min(near, key=lambda r: abs(r['peak_ms']-truth[-1]))
                    weakest.append([seed, weak, variant, rule, *event_values(tt, r, base)])
                else:
                    weakest.append([seed, weak, variant, rule, '', '', '', '', 'not a candidate', '',
                                    'not a candidate', ''])
        merge(identical, identity(t, v, epoch))
    return dict(weak=weak, seeds=[seeds[0], seeds[-1]], counts=counts, outcomes=outcome, identity=identical,
                changes=changes, weakest=weakest)


# ---- summaries -------------------------------------------------------------
def interval(x):
    """Mean over traces, 95% bootstrap interval and the number of nonzero traces."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    m = x[rng.integers(len(x), size=(RESAMPLES, len(x)))].mean(1)
    out = dict(mean=float(x.mean()), low=float(np.quantile(m, .025)), high=float(np.quantile(m, .975)),
               sum=int(x.sum()), nonzero_traces=int(np.count_nonzero(x)), traces=len(x))
    if not out['nonzero_traces']:
        out['upper95_changed_fraction'] = float(1-.05**(1/len(x)))
    return out


def summarize(parts):
    out = dict(seeds=parts[0]['seeds'], traces=parts[0]['seeds'][1]-parts[0]['seeds'][0]+1, planted_per_trace=9,
               weak_mV_above_rest=[p['weak'] for p in parts], rest_mV=-65, sigma_ms=O.SIGMA,
               outcomes=list(OUTCOMES), events=list(O.NAMES), amplitudes={}, identity={}, fixture=fixture())
    for p in parts:
        merge(out['identity'], p['identity'])
        c = p['counts']
        row = dict(cells={k: {n: int(sum(v)) for n, v in q.items()} for k, q in c.items()},
                   outcomes={k: q for k, q in p['outcomes'].items()}, contrasts={})
        for variant in VARIANTS:
            if variant == 'unaltered':
                continue
            for k in O.RULES:
                d = {r: np.array(c[f'{variant}|{r}|{k}']['accepted'])-np.array(c[f'unaltered|{r}|{k}']['accepted'])
                     for r in CANDIDATE_RULES}
                q = {r: interval(x) for r, x in d.items()}
                q['gate effect, global window'] = interval(d['gate-global']-d['open-global'])
                q['gate effect, local window'] = interval(d['gate-local']-d['open-local'])
                q['window effect, gate on'] = interval(d['gate-global']-d['gate-local'])
                q['window effect, gate off'] = interval(d['open-global']-d['open-local'])
                q['interaction'] = interval((d['gate-global']-d['open-global'])-(d['gate-local']-d['open-local']))
                row['contrasts'][f'{variant}|{k}'] = q
        peak = [float(w[4]) for w in p['weakest'] if w[2] == 'unaltered' and w[3] == 'open-local' and w[4]]
        high = [float(w[5]) for w in p['weakest'] if w[2] == 'unaltered' and w[3] == 'open-local' and w[5]]
        row['weak_peak'] = dict(listed=len(peak), mean_above_baseline_mV=float(np.mean(peak)) if peak else None,
                                mean_absolute_mV=float(np.mean(high)) if high else None)
        out['amplitudes'][str(p['weak'])] = row
    return out


def fixture():
    """The earlier statement: 100 traces, +15 mV, three heights."""
    out = {}
    for weak in (21, 40, 65):
        total = dict.fromkeys(CANDIDATE_RULES, 0)
        for seed in range(46000, 46100):
            t, v, epoch, _ = O.planted(seed, weak=weak)
            a, b = (analyze(t, v, epoch, q)[3] for q in ('unaltered', 'offset +15 mV'))
            for r in total:
                total[r] += sum(x['slope']['state'] == 'accepted' for x in b[r])-sum(
                    x['slope']['state'] == 'accepted' for x in a[r])
        out[str(weak)] = total
    return out


# ---- the measured cell -----------------------------------------------------
def measured(path):
    O.verify(path)
    out = dict(source=O.SOURCE, cells_analyzed=1, sigma_ms=O.SIGMA, sweeps=[], identity={})
    events = []
    for role, sweeps in O.SOURCE['sweeps'].items():
        for sweep in sweeps:
            t, v, epoch, current = O.read(path, sweep)
            quiet = role == 'quiet control'
            times = tuple(epoch[0]+a for a in QUIET_ARTIFACTS_MS) if quiet else ()
            row = dict(sweep=sweep, role=role, epoch_ms=list(epoch), sampling_kHz=float(1/(t[1]-t[0])),
                       step_current_pA=current, cells={})
            ref, fixed_ref = None, None
            for variant, (_, _, height) in VARIANTS.items():
                if height and not quiet:
                    continue
                tt, y, dv, free = analyze(t, v, epoch, variant, times)
                with_peaks(free, y)
                base = baseline_mv(tt, y, epoch)
                if variant == 'unaltered':
                    ref, fixed_ref = free, {r: candidates(tt, y, epoch, r) for r in CANDIDATE_RULES}
                    row['baseline_mV'] = base
                fixed = {r: O.onsets(tt, y, dv, fixed_ref[r]) for r in CANDIDATE_RULES}
                for rule in CANDIDATE_RULES:
                    label = {}
                    for k in O.RULES:
                        moved = compare(ref[rule], free[rule], k)
                        art = extras(free[rule], k, [], times if height else ())[0]
                        only = compare(ref[rule], fixed[rule], k)
                        row['cells'][f'{variant}|{rule}|{k}'] = dict(
                            candidates=len(free[rule]), accepted=sum(r[k]['state'] == 'accepted' for r in free[rule]),
                            artifact_fp=len(art), fixed_accepted=sum(r[k]['state'] == 'accepted' for r in fixed[rule]),
                            **{n: sum(m[0] == n for m in moved) for n in CHANGES},
                            **{'fixed_'+n: sum(m[0] == n for m in only) for n in CHANGES})
                        for name, p, q in moved:
                            r = q or p
                            label.setdefault(r['sample'], {})[k] = (name, p, q)
                    listed = {r['sample']: r for r in free[rule]}
                    before = {r['sample']: r for r in ref[rule]}
                    for i in sorted({s for s, r in listed.items() if any(r[k]['state'] == 'accepted' for k in O.RULES)}
                                    | set(label)):
                        r = listed.get(i) or before[i]
                        changes = [label.get(i, {}).get(k, ('',))[0] for k in O.RULES]
                        values = event_values(tt, r, base)
                        if i not in listed:       # a lost candidate: show it as gone, not as it was
                            values = [values[0], values[1], i, values[3], 'not a candidate', '', 'not a candidate', '']
                        was = [label.get(i, {}).get(k, ('', None, None))[1] for k in O.RULES]
                        events.append([sweep, role, variant, rule, f's{sweep}-{i}', *values, *changes,
                                       *['' if p is None else p['sample'] for p in was]])
            merge(out['identity'], identity(t, v, epoch))
            out['sweeps'].append(row)
            print('sweep', sweep, role, flush=True)
    header = ['sweep', 'role', 'variant', 'candidate_rule', 'event_id', *EVENT_FIELDS, 'voltage_change',
              'slope_change', 'voltage_reference_sample', 'slope_reference_sample']
    return out, [header, *events]


# ---- files -----------------------------------------------------------------
def plain(x):
    """NumPy scalars to Python ones."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    return x.item() if isinstance(x, np.generic) else x


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name+'.part')
    part.write_bytes(data)
    os.replace(part, path)


def save_json(path, data):
    write(path, (json.dumps(plain(data), indent=1, allow_nan=False)+'\n').encode())


def table(rows):
    s = io.StringIO()
    csv.writer(s, lineterminator='\n').writerows(rows)
    return s.getvalue().encode()


def pack(data):
    b = io.BytesIO()
    with gzip.GzipFile(filename='', fileobj=b, mode='wb', mtime=0) as f:
        f.write(data)
    return b.getvalue()


def figure(summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    x = summary['weak_mV_above_rest']
    plt.rcParams.update({'font.size': 12})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    fig.subplots_adjust(left=.075, right=.98, bottom=.14, top=.77, wspace=.08)
    styles = {'gate-global': ('#a62f13', '-', 'o', 'gate on, whole record', 8),
              'gate-local': ('#d9822b', '--', 's', 'gate on, ±5 ms', 4),
              'open-global': ('#263f5a', '-', '^', 'gate off, whole record', 8),
              'open-local': ('#2a9d8f', '--', 'v', 'gate off, ±5 ms', 4)}
    for ax, k in zip(axes, ('slope', 'voltage')):
        for rule, (color, line, mark, label, size) in styles.items():
            q = [summary['amplitudes'][str(a)]['contrasts'][f'offset +15 mV|{k}'][rule] for a in x]
            ax.errorbar(x, [c['mean'] for c in q], color=color, ls=line, marker=mark, ms=size, label=label,
                        yerr=[[c['mean']-c['low'] for c in q], [c['high']-c['mean'] for c in q]])
        ax.axhline(0, color='#888', lw=.8, zorder=0)
        ax.set_title(f'{k.title()} rule', loc='left')
        ax.set_xlabel('Ninth event: height above rest before smoothing (mV)')
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_xticks(x)
    axes[0].set_ylabel('Extra spikes per trace at +15 mV')
    fig.suptitle('Simulated. What adding 15 mV does to the count, by candidate rule', x=.075, ha='left', y=.975)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(.068, .915), ncol=4,
               frameon=False, fontsize=11)
    b = io.BytesIO()
    fig.savefig(b, format='png', dpi=140, metadata={'Software': None})
    plt.close(fig)
    write(OUT/'sweep.png', b.getvalue())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('nwb', nargs='?', type=Path, help='the mouse recording, optional')
    p.add_argument('--traces', type=int, default=len(SEEDS))
    p.add_argument('--first-seed', type=int, default=SEEDS[0])
    p.add_argument('--weak', type=int, nargs='+', default=list(WEAK))
    p.add_argument('--out', type=Path, default=OUT)
    p.add_argument('--jobs', type=int, default=1, help='processes, one amplitude each')
    a = p.parse_args()
    OUT = a.out
    seeds = list(range(a.first_seed, a.first_seed+a.traces))
    jobs = [(w, seeds) for w in a.weak]
    if a.jobs > 1:
        with get_context('spawn').Pool(a.jobs) as pool:
            parts = pool.map(chunk, jobs, chunksize=1)
    else:
        parts = [chunk(j) for j in jobs]
    summary = summarize(parts)
    save_json(OUT/'summary.json', summary)
    write(OUT/'changes.csv.gz', pack(table([CHANGE_FIELDS, *(r for q in parts for r in q['changes'])])))
    write(OUT/'weak.csv.gz', pack(table([['seed', 'weak_mV', 'variant', 'candidate_rule', *EVENT_FIELDS],
                                         *(r for q in parts for r in q['weakest'])])))
    figure(summary)
    if a.nwb:
        data, events = measured(a.nwb)
        save_json(OUT/'measured.json', data)
        write(OUT/'measured_events.csv', table(events))
    print(json.dumps(plain(dict(fixture=summary['fixture'], identity=summary['identity'])), indent=1))
