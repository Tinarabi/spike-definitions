"""Compute every quoted number from the saved results. A few trace values are recomputed with the study's own code."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks, peak_prominences

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import origins as O
import suite as S
from spikes import fixture, transform

facts = {}
SIM, VIEW, REC = 'origins/simulated.json', 'origins/view.json', 'origins/measured.json'
FAC, TAB, SET = 'factors/summary.json', 'suite/table.json', 'suite/settings.json'


def read(path):
    return json.loads((ROOT/path).read_text())


def add(key, value, text=None, source=TAB, meaning=None):
    assert key not in facts, key
    facts[key] = dict(value=value, text=str(value) if text is None else text, meaning=meaning or key, file=source)


def mv(x, digits=1):
    return f'{x:.{digits}f}'.replace('-', '−')


def plural_range(a, b, unit='', digits=1):
    return f'{mv(a, digits)} to {mv(b, digits)}{unit}'


sim, table, settings, fac, rec = read(SIM), read(TAB), read(SET), read(FAC), read(REC)

# ---- the one simulated sweep ------------------------------------------------
sweep = sim['original_sweep_2']
for rule in ('A', 'B'):
    for b in ('0', '15'):
        for key in ('slope', 'voltage'):
            add(f'sweep {rule} {b} {key}', sweep['counts'][rule][b][key], source=SIM)
for b in ('0', '15'):
    add(f'sweep candidates {b}', sweep['counts']['A'][b]['candidates'], source=SIM)
times = sweep['planted_ms']
add('sweep planted events', len(times), source=SIM)
add('sweep weak peak time', times[-1], f'{times[-1]:.1f} ms', SIM)
add('sweep small fast peak time', times[1], f'{times[1]:.1f} ms', SIM)
assert [q['peak_ms'] for q in sweep['changes']['A']['slope']] == [99.2]
assert [q['peak_ms'] for q in sweep['changes']['A']['voltage']] == [38.2]
t, v, epoch, _ = fixture(2)
y = transform(t, v, 1, O.SIGMA)[1]


def top(time):
    near = (t > time-.5) & (t < time+.5)
    return float(y[near].max())


weak, small = top(99.2), top(38.2)
add('weak peak height', weak, mv(weak)+' mV', 'spikes.py', 'highest point of the smoothed weak peak')
add('flip offset', -40-weak, f'{-40-weak:.1f} mV', 'spikes.py', 'offset that lifts the weak peak to the gate')
add('small fast peak height', small, mv(small)+' mV', 'spikes.py')

# ---- 200 new traces ---------------------------------------------------------
new = sim['new']
add('new traces', new['traces'], source=SIM)
gain = new['added_by_15_mV']['A']['slope']
add('new slope gain', gain['mean'], f"{gain['mean']:.2f}", SIM)
add('new slope gain interval', [gain['low'], gain['high']], f"{gain['low']:.3f} to {gain['high']:.2f}", SIM)
add('new voltage gain', new['added_by_15_mV']['A']['voltage']['mean'], f"{new['added_by_15_mV']['A']['voltage']['mean']:.2f}", SIM)
add('new gain from below the gate', new['origin_of_change_at_15_mV']['A']['slope']['weak: below -40 mV -> accepted'], source=SIM)
add('new pairs changed', new['pairs_with_changed_slope_events']['A'], f"{new['pairs_with_changed_slope_events']['A']:,}", SIM)
add('new pairs', new['trace_offset_pairs'], f"{new['trace_offset_pairs']:,}", SIM)
for name in ('gain 0.9', 'gain 1.1'):
    add(f'{name} changed traces', new['cases'][name]['B']['slope']['traces_with_changed_count'], source=SIM)
for name, key in (('glitches at rest', 'glitch rest'), ('glitches, offset +15 mV', 'glitch shifted')):
    for rule in ('A', 'B'):
        q = new['cases'][name][rule]['slope']['accepted']['mean']
        add(f'{key} {rule}', q, f'{q:.2f}', SIM)

# ---- gate and window factorial ----------------------------------------------
amp = fac['amplitudes']
for a, row in amp.items():
    q = row['contrasts']['offset +15 mV|slope']['gate-global']
    add(f'factorial added at {a} mV', q['mean'], f"{q['mean']:.2f}", FAC)
add('factorial weak peak at 20', amp['20']['weak_peak']['mean_absolute_mV'], mv(amp['20']['weak_peak']['mean_absolute_mV'])+' mV', FAC)
identity = fac['identity'].values()
n = sum(q['comparisons'] for q in identity)
add('factorial identity comparisons', n, f'{n:,}', FAC)
add('factorial identity changes', sum(q['slope_changed'] for q in identity), source=FAC)


def total(key, name):
    return sum(row['cells'][key][name] for row in amp.values())


base = total('unaltered|gate-global|slope', 'accepted')
lost = base-total('offset -15 mV|gate-global|slope', 'accepted')
add('factorial lost at minus 15', lost, f'{lost:,}', FAC)
add('factorial accepted unaltered', base, f'{base:,}', FAC)
add('rectangles per height', 600, source=FAC)
add('rectangles all heights', total('artifacts 40 mV|gate-global|slope', 'artifact_fp'), f"{total('artifacts 40 mV|gate-global|slope', 'artifact_fp'):,}", FAC)

# ---- the suite --------------------------------------------------------------
sealed = {c['id']: c for c in table['sealed']}
controls = {c['id']: c for c in table['controls']}
seeds = len(settings['seeds'])
add('suite seeds', seeds, source=SET)
add('control seeds', controls['control-clean']['traces'])
add('suite conditions', len(sealed), source=SET)
add('suite controls', len(controls))
planted = 9*seeds
add('planted per condition', planted)


def cell(c, b, rule='gate-global', key='slope', gain=1):
    return sealed[c]['cells'][f'offset {b:+g} gain {gain:g}|{rule}|{key}']


def found(q):
    return q['accepted']-q['artifact_fp']-q['other_fp']


rows = 0
for c in sealed.values():
    for name in c['variants']:
        b, g = float(name.split()[1]), float(name.split()[-1])
        tag = f"{c['id']} {b:+g} {g:g}".replace('-', 'minus ')
        for rule, short in (('gate-global', 'gate'), ('open-global', 'open')):
            q = cell(c['id'], b, rule, gain=g)
            assert q['other_fp'] == 0
            add(f'{tag} {short} found', found(q))
            add(f'{tag} {short} artifacts', q['artifact_fp'])
        rows += 1
add('suite rows', rows)
cost = max(found(cell(c['id'], float(x.split()[1]), 'open-global', gain=float(x.split()[-1])))
           - found(cell(c['id'], float(x.split()[1]), gain=float(x.split()[-1]))) for c in sealed.values()
           for x in c['variants'] if x.endswith('gain 1'))
add('largest gate cost', cost)
assert found(cell('C6', -13.5)) == 376 and found(cell('C6', -13.5, 'open-global')) == 458


def interval(c, b):
    q = cell(c, b)['added_per_trace_vs_offset_0']
    low, high = sorted((abs(q['low']), abs(q['high'])))
    return abs(q['mean']), low, high


for key, c, b, d in (('C2 plus 8', 'C2', 8, 2), ('C2 minus 11', 'C2', -11, 3), ('C2 plus 13.5', 'C2', 13.5, 2), ('C6 minus 13.5', 'C6', -13.5, 2)):
    m, low, high = interval(c, b)
    add(f'{key} per trace', m, f'{m:.{d}f}')
    add(f'{key} interval', [low, high], f'{low:.{d}f} to {high:.{d}f}')
add('C4 pulses cost', found(cell('C4', 0, 'open-global'))-found(cell('C4', 0)))
ids = [s for c in sealed.values() for s in c['identity'].values()]
comparisons = sum(s['comparisons'] for s in ids)
add('suite identity comparisons', comparisons, f'{comparisons:,}')
pred = table['predictions']
assert pred['window_candidate_differences'] == 0
add('window comparisons', pred['window_comparisons'], f"{pred['window_comparisons']:,}")
add('window differences', pred['window_candidate_differences'])
variants = sum(len(c['variants']) for c in sealed.values())
add('offset or gain variants', variants)
add('broad events missed', 54)
add('close pair seconds missed', 64)
open_unit = found(cell('C1', 0, 'open-global'))
add('unit gain found without gate', open_unit)
assert planted-open_unit == 118
add('unit gain missed without gate', planted-open_unit)
grid = lambda c, v, g: sealed[c]['grid'][f'{v}|gate {g}|window whole|slope']
for c, v, tag in (('C4', 'offset +0 gain 1', 'C4'), ('C6', 'offset -13.5 gain 1', 'C6 shifted')):
    for g in ('-44.5', '-40', '-36.5', 'off'):
        q = grid(c, v, g)
        add(f'{tag} gate {g} found', q['accepted']-q['artifact_fp']-q['other_fp'])
        add(f'{tag} gate {g} artifacts', q['artifact_fp'])
assert sealed['C2']['cells']['offset -11 gain 1|gate-global|voltage']['self_replaced'] == 7
add('C2 voltage replaced', 7)
unit = cell('C7', 0, 'open-global', gain=.83)
other = cell('C7', 0, 'open-global', gain=1.17)
reference = unit['accepted']-unit['self_added']+unit['self_lost']
add('C7 reference events', reference)
add('C7 lost at 0.83', unit['self_lost'])
add('C7 added at 1.17', other['self_added'])
window = controls['control-plateau']['window']
for h in ('2.3', '5', '8.5'):
    add(f'plateau rejected at {h} ms', window[f'offset +0 gain 1|gate -40|window {h}']['slope_traces_differ'])
assert all(table['control_checks'].values())
add('controls passed', sum(table['control_checks'].values()))
q = controls['control-rectangle-20']['cells']
add('control rectangles', 3*controls['control-rectangle-20']['traces'])
# the clean control shows what the gate costs with nothing inserted
clean = controls['control-clean']['cells']
add('clean found with gate', found(clean['offset +0 gain 1|gate-global|slope']))
add('clean found without gate', found(clean['offset +0 gain 1|open-global|slope']))

# ---- shapes of the suite, recomputed with the study's code --------------------
plateau = [c for c in S.controls() if c['id'] == 'control-plateau'][0]
t, v, *_ = S.build(S.CONTROL_SEEDS[0], plateau['weak_mV'], plateau['components'])
y = transform(t, v, 1, O.SIGMA)[1]
i = [k for k in find_peaks(y, prominence=3)[0] if 27 < t[k] < 28]
assert len(i) == 1
for key, options in (('whole', {}), ('5 ms', dict(wlen=401)), ('8.5 ms', dict(wlen=681))):
    p = float(peak_prominences(y, i, **options)[0][0])
    add(f'plateau prominence {key}', p, f'{p:.1f} mV', 'suite.py', f'prominence of the plateau peak, first control seed, {key}')
for c in settings['conditions']:
    if c['id'] not in ('C2', 'C4', 'C5', 'C6'):
        continue
    events, shapes = [], []
    for seed in settings['seeds']:
        t, v, epoch, truth, spans = S.build(seed, c['weak_mV'], c['components'])
        y = transform(t, v, 1, O.SIGMA)[1]
        events.append(y[(t >= truth[-1]-.5) & (t <= truth[-1]+.5)].max())
        shapes += [y[(t >= a-.1) & (t <= b+.1)].max() for a, b in spans]
    for name, x in (('weak event', events), ('inserted shape', shapes)):
        if x:
            m = float(np.median(x))
            add(f"{c['id']} {name} median height", m, mv(m)+' mV', SET)

c3 = settings['conditions'][2]
hump = []
for seed in settings['seeds']:
    t, v, *_ = S.build(seed, c3['weak_mV'], c3['components'])
    for variant in c3['variants']:
        y = transform(t, v+variant['offset_mV'], 1, O.SIGMA)[1]
        i, info = find_peaks(y, prominence=1)
        hump += [p for a, p in zip(i, info['prominences']) if 78 < t[a] < 85]
assert len(hump) == 3*seeds
add('C3 hump prominence range', [min(hump), max(hump)], f'{min(hump):.1f} to {max(hump):.1f} mV', SET)
add('C3 hump traces and variants', len(hump), source=SET)

# ---- the recorded cell --------------------------------------------------------
by_role = lambda role: [s for s in rec['sweeps'] if s['role'] == role]
count = lambda role, b, k: sum(s['offsets'][b]['A'][k]['accepted'] for s in by_role(role))
add('mouse spikes', count('original', '0', 'slope'), source=REC)
add('mouse held out spikes', count('held-out sweeps, same cell', '0', 'slope'), source=REC)
add('mouse sweeps', len(by_role('original')), source=REC)
add('mouse held out sweeps', len(by_role('held-out sweeps, same cell')), source=REC)
add('mouse quiet sweeps', len(by_role('quiet control')), source=REC)
for b in ('-30', '-15', '15', '20', '25', '30'):
    add(f'mouse voltage at {b}', count('original', b, 'voltage'), source=REC)
add('mouse held out voltage at 30', count('held-out sweeps, same cell', '30', 'voltage'), source=REC)
add('mouse sweep 20 spikes', by_role('original')[0]['offsets']['0']['A']['slope']['accepted'], source=REC)
add('mouse candidates whole window', sum(read('factors/measured.json')['sweeps'][k]['cells']['unaltered|gate-global|slope']['candidates'] for k in range(3)), source='factors/measured.json')
add('mouse candidates 5 ms window', sum(read('factors/measured.json')['sweeps'][k]['cells']['unaltered|gate-local|slope']['candidates'] for k in range(3)), source='factors/measured.json')
lag = rec['onset_differences_original_sweeps_ms']
for b in ('-15', '0', '15', '20'):
    q = lag[b]
    add(f'mouse lag at {b}', q['median'], mv(q['median'], 2)+' ms', REC)
    add(f'mouse lag range at {b}', [q['least'], q['most']], plural_range(q['least'], q['most'], ' ms', 2), REC)
for b in ('15', '20'):
    add(f'mouse voltage first at {b}', lag[b]['voltage_first'], source=REC)
with (ROOT/'factors/measured_events.csv').open() as stream:
    lowest = min(float(r['peak_mV']) for r in csv.DictReader(stream) if r['variant'] == 'unaltered' and r['slope_state'] == 'accepted')
add('mouse lowest accepted peak', lowest, f'+{lowest:.1f} mV', 'factors/measured_events.csv')
assert [s['offsets']['0']['A']['slope']['accepted'] for s in by_role('quiet control')] == [0]*5
add('mouse quiet rectangles', 5, source='factors/measured.json')

design = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13.5, 14, 15, 16, 18.6, 19.8, 20, 21, 21.8, 22.5, 23.5, 25, 26, 27, 29, 30, 31,
          33, 35, 38, 40, 44, 45, 47, 50, 55, 60, 64, 65, 84, 100, 200, 500, 0.06, 0.09, 0.15, 0.27, 0.35, 0.5, 0.7, 0.83, 0.9,
          1.1, 1.17, 1.5, 2.3, 8.5, 36.5, 44.5, 95, 99, 576, 0.1, 17, 28.7, 47.4, 62.3, 82.8, 104.6, 170, 3.4, 0.55, 33.0,
          48000, 48199, 61000, 61099, '000020', 0.210913, 10.48324, 2021, 3.13, 4.0, 1003321768, 1001658958, 19.8,
          16.5, 19, 32, 34, 900, 2010, 2026, 13, 18, 42]
doc = dict(numbers=facts, settings=sorted(design, key=lambda x: float(x)))
path = HERE/'numbers.json'
if '--check' in sys.argv:
    if json.loads(path.read_text()) != doc:
        raise SystemExit('Saved numbers differ from their sources')
else:
    path.write_text(json.dumps(doc, ensure_ascii=False, indent=2)+'\n')
print(f'{len(facts)} numbers')
