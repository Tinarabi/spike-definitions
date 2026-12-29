"""Gate, prominence window and onset rule on an artifact suite chosen by someone else.

The settings file is read from suite/settings.json. The spike rules are those of
origins.py and factors.py and are not changed here. Time in ms, voltage in mV.
Everything here is simulated.
"""
import argparse
import json
from pathlib import Path
import warnings
import numpy as np
from scipy.signal import find_peaks
import factors as F
import origins as O
from spikes import match, transform

OUT = Path('suite')
MAIN = tuple(F.CANDIDATE_RULES)          # gate-global, gate-local, open-global, open-local
EXTRA_OFFSETS = (-15., 15.)              # always added for the offset identity
CONTROL_SEEDS = range(61000, 61100)
CONTROL_VARIANTS = [dict(offset_mV=b, gain=1.) for b in (0., 15., -15.)]
RECTANGLES = [31., 45., 84.]


# ---- traces ----------------------------------------------------------------
# The settings write each waveform as a sentence, not as an expression. Each is transcribed
# here and tied to that exact sentence, so a changed sentence stops the run.
def _pulse(t, a, b):
    return ((t >= a) & (t < b)).astype(float)


def _decay(t, p, at, seed):
    d = np.maximum(t-at, 0.)
    return np.where(t >= at, p['A_mV']*(1-np.exp(-d/p['tr']))*np.exp(-d/p['td']), 0.)


WRITTEN = {
    'plateau': ('add A*0.5*(tanh((t-start)/tau)-tanh((t-stop)/tau))',
                lambda t, p, at, seed: p['A_mV']*.5*(np.tanh((t-p['start'])/p['tau'])-np.tanh((t-p['stop'])/p['tau']))),
    'hump': ('add A*exp(-0.5*((t-centre)/s)^2)',
             lambda t, p, at, seed: p['A_mV']*np.exp(-.5*((t-p['centre'])/p['s'])**2)),
    'biphasic': ('at each time t0: add +A on [t0,t0+w) and -A on [t0+w,t0+2w)',
                 lambda t, p, at, seed: p['A_mV']*(_pulse(t, at, at+p['w'])-_pulse(t, at+p['w'], at+2*p['w']))),
    'exponential': ('at each time t0: add A*(1-exp(-(t-t0)/tr))*exp(-(t-t0)/td) for t>=t0', _decay),
    'rectangle': ('at each time t0: add A on [t0,t0+w)',
                  lambda t, p, at, seed: p['A_mV']*_pulse(t, at, at+p['w'])),
    'sinusoid': ('add A*sin(2*pi*f*t/1000+theta), theta = uniform(0,2*pi) from default_rng([seed,1])',
                 lambda t, p, at, seed: p['A_mV']*np.sin(
                     2*np.pi*p['f_Hz']*t/1000+np.random.default_rng([seed, 1]).uniform(0, 2*np.pi))),
    'noise': ('add s*e, e~N(0,1) per sample from default_rng([seed,2])',
              lambda t, p, at, seed: p['s_mV']*np.random.default_rng([seed, 2]).standard_normal(len(t))),
}


def written(t, component, at, seed):
    """One inserted waveform from the settings. Fails on anything not understood."""
    sentence, wave = WRITTEN[component['kind']]
    if component['formula'] != sentence:
        raise ValueError(f"unknown wording for {component['kind']}: {component['formula']}")
    out = np.asarray(wave(t, component['parameters'], at, seed), float)
    if out.shape != t.shape or not np.isfinite(out).all():
        raise ValueError(f"waveform {component['kind']} is not finite")
    return out


def waves(t, component, seed):
    """(total waveform, [(first, last) ms of each timed insertion])."""
    total, spans = np.zeros_like(t), []
    for at in component.get('times_ms') or [None]:
        if 'wave' in component:
            x = component['wave'](t, None, component.get('parameters', {}), at)
        else:
            x = written(t, component, at, seed)
        total = total+x
        if at is not None:
            big = np.flatnonzero(np.abs(x) >= .1*np.abs(x).max())
            if not np.abs(x).max() > 0:
                raise ValueError('a timed component added nothing to the trace')
            spans.append((float(t[big[0]]), float(t[big[-1]])))
    return total, spans


def build(seed, weak, components, noise_only=False):
    """Raw trace before gain and offset, epoch, planted times and inserted spans."""
    if noise_only:
        t = np.arange(4800)/40
        v, epoch, truth = -65+np.random.default_rng(seed).normal(0, .27, len(t)), (10., 110.), []
    else:
        t, v, epoch, truth = O.planted(seed, weak=weak)
        truth = [float(q) for q in truth]
    spans = []
    for c in components:
        x, s = waves(t, c, seed)
        v = v+x
        spans += s
    if not np.isfinite(v).all():
        raise ValueError('trace is not finite')
    return t, v, epoch, truth, spans


def rectangle(height):
    return dict(kind=f'rectangle {height:g} mV', times_ms=RECTANGLES, parameters=dict(height=height),
                wave=lambda t, _, p, at: p['height']*((t >= at) & (t < at+.15)))


def plateau_wave(t, _, p, at):
    """Fast rise, short overshoot, long flat top. Built so that the two windows disagree."""
    step = 30*np.clip((t-at)/.3, 0, 1)*(t < at+8)
    return step+8*np.exp(-.5*((t-at-.35)/.15)**2)


def controls():
    base = dict(weak_mV=20., variants=CONTROL_VARIANTS)
    return [dict(base, id='control-clean', components=[]),
            dict(base, id='control-noise', components=[], noise_only=True),
            dict(base, id='control-rectangle-20', components=[rectangle(20.)]),
            dict(base, id='control-rectangle-40', components=[rectangle(40.)]),
            dict(base, id='control-plateau', components=[dict(kind='plateau', times_ms=[27.], parameters={},
                                                             wave=plateau_wave)])]


# ---- candidate rules -------------------------------------------------------
def rule_name(gate, half):
    return f"gate {'off' if gate is None else f'{gate:g}'}|window {'whole' if half is None else f'{half:g}'}"


def candidates(t, y, epoch, gate, half):
    """As factors.candidates, with the gate and the half window free."""
    options = dict(prominence=O.PROMINENCE)
    if gate is not None:
        options['height'] = gate
    if half is not None:
        options['wlen'] = 2*round(half/(t[1]-t[0]))+1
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


def grid(settings):
    s = settings.get('sensitivity', {})
    gates = [None, *sorted({O.GATE, *map(float, s.get('gate_mV') or [])})]
    halves = [None, *sorted({O.SPAN/2, *map(float, s.get('prominence_half_window_ms') or [])})]
    return [(g, h) for g in gates for h in halves]


# ---- one trace -------------------------------------------------------------
def took(rows, key):
    return [r for r in rows if r[key]['state'] == 'accepted']


def split_extras(rows, key, truth, spans, tol):
    """Accepted events matching no planted time: (inside an inserted span, the rest)."""
    a = took(rows, key)
    hit = {b for _, b in match(truth, [r['peak_ms'] for r in a], tol)[0]}
    rest = [r for r in a if r['peak_ms'] not in hit]
    art = [r for r in rest if any(lo-tol <= r['peak_ms'] <= hi+tol for lo, hi in spans)]
    return art, [r for r in rest if r not in art]


def signature(rows, key):
    return [r['sample'] for r in took(rows, key)]


def compact(rows):
    return {k: ';'.join(f"{r['sample']}:{r[k]['onset_ms']:.6f}" for r in took(rows, k)) for k in O.RULES}


# ---- one condition ---------------------------------------------------------
def condition(c, seeds, rules, tol, events):
    """Counts for one condition over all seeds. `events` collects per trace rows."""
    F.MATCH_MS = tol
    cid, noise = c['id'], c.get('noise_only', False)
    variants = {f"offset {v['offset_mV']:+g} gain {v['gain']:g}": (float(v['offset_mV']), float(v['gain']))
                for v in c['variants']}
    table, grid_table, window, outcome, identity = {}, {}, {}, {}, {}
    offsets = sorted({b for b, g in variants.values() if g == 1 and b} | set(EXTRA_OFFSETS))
    for seed in seeds:
        t, v, epoch, truth, spans = build(seed, c['weak_mV'], c['components'], noise)
        clean_v = v if noise else build(seed, c['weak_mV'], [])[1]
        t, y, dv = transform(t, v, 1, O.SIGMA)
        _, clean_y, clean_dv = transform(t, clean_v, 1, O.SIGMA)
        clean = {r: O.onsets(t, clean_y, clean_dv, F.candidates(t, clean_y, epoch, r)) for r in MAIN}
        keep = {r: F.candidates(t, y, epoch, r) for r in MAIN}
        self_ref = {r: O.onsets(t, y, dv, keep[r]) for r in MAIN}
        for name, (offset, gain) in variants.items():
            _, y2, dv2 = transform(t, v*gain+offset, 1, O.SIGMA)
            cache, got = {}, {}
            for gate, half in rules:
                chosen = candidates(t, y2, epoch, gate, half)
                sig = tuple(chosen)
                if sig not in cache:
                    cache[sig] = O.onsets(t, y2, dv2, chosen)
                got[gate, half] = sig, cache[sig]
                for k in O.RULES:
                    art, other = split_extras(cache[sig], k, truth, spans, tol)
                    a = took(cache[sig], k)
                    q = grid_table.setdefault(f'{name}|{rule_name(gate, half)}|{k}',
                                              dict(accepted=0, found=0, artifact_fp=0, other_fp=0))
                    q['accepted'] += len(a)
                    q['found'] += len(a)-len(art)-len(other)
                    q['artifact_fp'] += len(art)
                    q['other_fp'] += len(other)
            for (gate, half), (sig, rows) in got.items():
                if half is None:
                    continue
                whole_sig, whole = got[gate, None]
                key = f'{name}|{rule_name(gate, half)}'
                q = window.setdefault(key, dict(traces_candidates_differ=0, voltage_traces_differ=0,
                                                slope_traces_differ=0, traces=0))
                q['traces'] += 1
                q['traces_candidates_differ'] += [i for i, _ in sig] != [i for i, _ in whole_sig]
                for k in O.RULES:
                    q[k+'_traces_differ'] += signature(rows, k) != signature(whole, k)
            for rule in MAIN:
                gate, local = F.CANDIDATE_RULES[rule]
                free = got[gate, O.SPAN/2 if local else None][1]
                fixed = O.onsets(t, y2, dv2, keep[rule])
                for k in O.RULES:
                    key = f'{name}|{rule}|{k}'
                    art, other = split_extras(free, k, truth, spans, tol)
                    values = dict(accepted=len(took(free, k)), artifact_fp=len(art), other_fp=len(other),
                                  fixed_accepted=len(took(fixed, k)))
                    tables = dict(clean=F.compare(clean[rule], free, k), self=F.compare(self_ref[rule], free, k),
                                  fixed=F.compare(self_ref[rule], fixed, k))
                    for ref, moves in tables.items():
                        for change in F.CHANGES:
                            values[f'{ref}_{change}'] = sum(m[0] == change for m in moves)
                    total = table.setdefault(key, {})
                    for n, x in values.items():
                        total.setdefault(n, []).append(x)
                    peaks = y2
                    out = F.outcomes(t, peaks, epoch, rule, free, k, truth)
                    o = outcome.setdefault(key, [dict.fromkeys(F.OUTCOMES, 0) for _ in truth])
                    for j, (state, _) in enumerate(out):
                        o[j][state] += 1
                    events.append([cid, seed, name, rule, k,
                                   ';'.join(f"{r['sample']}:{r[k]['state']}:"
                                            f"{'' if 'onset_ms' not in r[k] else format(r[k]['onset_ms'], '.6f')}"
                                            for r in free),
                                   '|'.join(s for s, _ in out)])
        offset_identity(t, v, epoch, keep, self_ref, offsets, identity)
    n = len(seeds)
    cells = {}
    for key, q in table.items():
        name, rule, k = key.split('|')
        row = {m: int(sum(x)) for m, x in q.items()}
        base = table.get(f'offset +0 gain 1|{rule}|{k}')
        if base:
            row['added_per_trace_vs_offset_0'] = F.interval(np.array(q['accepted'])-np.array(base['accepted']))
        cells[key] = row
    return dict(id=cid, weak_mV=c['weak_mV'], traces=n, planted_per_trace=0 if noise else 9,
                variants=list(variants), cells=cells, grid=grid_table, window=window, outcomes=outcome,
                identity=identity)


def offset_identity(t, v, epoch, keep, self_ref, offsets, total):
    """Fixed candidates under offsets, and threshold and gate shifted with the voltage."""
    t0, y, dv = transform(t, v, 1, O.SIGMA)
    for rule in MAIN:
        ref = self_ref[rule]
        tied = {k: F.is_tie(t0, y, dv, epoch, rule, ref, keep[rule], k) for k in O.RULES}
        s = total.setdefault(rule, dict(comparisons=0, ties=0, slope_changed=0, slope_changed_without_tie=0,
                                        slope_onset_ms=0., coshift_changed=0, coshift_changed_without_tie=0,
                                        coshift_onset_ms=0.))
        for b in offsets:
            _, y2, dv2 = transform(t0, v+b, 1, O.SIGMA)
            rows = O.onsets(t0, y2, dv2, keep[rule])
            tie = tied['slope'] or F.is_tie(t0, y2, dv2, epoch, rule, rows, keep[rule], 'slope', shift=b)
            changed = F.decisions(rows, 'slope') != F.decisions(ref, 'slope')
            moved = F.candidates(t0, y2, epoch, rule, shift=b)
            rows2 = O.onsets(t0, y2, dv2, moved, voltage=O.VOLTAGE+b)
            tie2 = tied['voltage'] or F.is_tie(t0, y2, dv2, epoch, rule, rows2, moved, 'voltage',
                                               O.VOLTAGE+b, shift=b)
            changed2 = F.decisions(rows2, 'voltage') != F.decisions(ref, 'voltage')
            s['comparisons'] += 1
            s['ties'] += bool(tie or tie2)
            s['slope_changed'] += changed
            s['coshift_changed'] += changed2
            if not tie:
                s['slope_changed_without_tie'] += changed
                s['slope_onset_ms'] = max(s['slope_onset_ms'], F.onset_change(ref, rows, 'slope'))
            if not tie2:
                s['coshift_changed_without_tie'] += changed2
                s['coshift_onset_ms'] = max(s['coshift_onset_ms'], F.onset_change(ref, rows2, 'voltage'))


# ---- predeclared checks ----------------------------------------------------
def control_checks(done):
    """Each control must behave as written in SUITE.md, or the suite is not interpretable."""
    by = {c['id']: c for c in done}
    zero = 'offset +0 gain 1'
    out = {}
    out['noise gives nothing'] = all(q['accepted'] == 0 for q in by['control-noise']['grid'].values())
    out['clean trace has no extra'] = all(by['control-clean']['cells'][f'{zero}|{r}|{k}']['other_fp'] == 0
                                          for r in MAIN for k in O.RULES)
    c = by['control-rectangle-20']
    n = 3*c['traces']
    out['gate rejects 20 mV rectangles at rest'] = all(
        c['cells'][f'{zero}|{r}|slope']['artifact_fp'] == 0 for r in ('gate-global', 'gate-local'))
    out['no gate accepts 20 mV rectangles'] = all(
        c['cells'][f'{zero}|{r}|slope']['artifact_fp'] >= .99*n for r in ('open-global', 'open-local'))
    c = by['control-rectangle-40']
    out['40 mV rectangles pass every rule'] = all(
        c['cells'][f'{zero}|{r}|slope']['artifact_fp'] >= .99*n for r in MAIN)
    c = by['control-plateau']
    n = c['traces']
    out['whole record accepts the plateau event'] = all(
        c['cells'][f'{zero}|{r}|slope']['artifact_fp'] >= .95*n for r in ('gate-global', 'open-global'))
    out['5 ms window rejects the plateau event'] = all(
        c['cells'][f'{zero}|{r}|slope']['artifact_fp'] <= .05*n for r in ('gate-local', 'open-local'))
    return out


def verdicts(sealed):
    """The predictions of SUITE.md on the sealed conditions."""
    ids = [s for c in sealed for s in c['identity'].values()]
    if not ids or not all(s['comparisons'] > 0 for s in ids):
        raise ValueError('no offset comparisons were made')
    p1 = all(s['slope_changed_without_tie'] == 0 and s['slope_onset_ms'] <= 1e-6 for s in ids)
    p2 = all(s['coshift_changed_without_tie'] == 0 and s['coshift_onset_ms'] <= 1e-6 for s in ids)
    p3 = True
    for c in sealed:
        for name in c['variants']:
            gain = float(name.split()[-1])
            for rule in ('open-global', 'open-local'):
                q = c['cells'][f'{name}|{rule}|slope']
                if gain == 1:
                    p3 &= not any(q[f'self_{x}'] for x in ('replaced', 'lost', 'added'))
    differ = sum(q['traces_candidates_differ'] for c in sealed for q in c['window'].values())
    total = sum(q['traces'] for c in sealed for q in c['window'].values())
    return {'P1 fixed candidates keep slope decisions under offsets': p1,
            'P2 shifted threshold and gate keep voltage decisions': p2,
            'P3 without a gate an offset changes no slope event': bool(p3),
            'window_tested_by_sealed_suite': differ > 0,
            'window_candidate_differences': differ, 'window_comparisons': total}


def run(settings, seeds=None, control_seeds=CONTROL_SEEDS):
    seeds = list(seeds or settings['seeds'])
    tol = float(settings['match_ms'])
    if not seeds or len(set(seeds)) != len(seeds) or not tol > 0:
        raise ValueError('check seeds and match tolerance')
    if len({c['id'] for c in settings['conditions']}) != len(settings['conditions']):
        raise ValueError('condition ids repeat')
    rules, events, sealed, ctl = grid(settings), [], [], []
    for c in settings['conditions']:
        sealed.append(condition(c, seeds, rules, tol, events))
        print('condition', c['id'], flush=True)
    for c in controls():
        ctl.append(condition(c, list(control_seeds), rules, tol, events))
        print('condition', c['id'], flush=True)
    return dict(source='simulated', match_ms=tol, seeds=[seeds[0], seeds[-1], len(seeds)],
                control_seeds=[control_seeds[0], control_seeds[-1], len(control_seeds)],
                events=list(O.NAMES), rules=[rule_name(g, h) for g, h in rules], sealed=sealed, controls=ctl,
                control_checks=control_checks(ctl), predictions=verdicts(sealed),
                phase3_fixture=F.fixture()), events


EVENT_HEADER = ['condition', 'seed', 'variant', 'candidate_rule', 'onset_rule', 'candidates', 'planted_outcomes']

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--settings', type=Path, default=OUT/'settings.json')
    p.add_argument('--out', type=Path, default=OUT)
    a = p.parse_args()
    result, events = run(json.loads(a.settings.read_text()))
    F.save_json(a.out/'table.json', result)
    F.write(a.out/'events.csv.gz', F.pack(F.table([EVENT_HEADER, *events])))
    print(json.dumps(result['control_checks'], indent=1))
    print(json.dumps(result['predictions'], indent=1))
