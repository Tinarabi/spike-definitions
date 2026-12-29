"""Checks for the gate, window and onset factorial. Seeds 47000 and up are for tests."""
import csv
import gzip
import io
import json
import unittest
from pathlib import Path
import numpy as np
import factors as F
import factors_check as C
import origins as O
from spikes import fixture, transform

HERE = Path(__file__).parent
RULES = tuple(F.CANDIDATE_RULES)


def stored(name):
    return json.loads((HERE/'factors'/name).read_text())


def rows(name):
    raw = (HERE/'factors'/name).read_bytes()
    text = (gzip.decompress(raw) if name.endswith('gz') else raw).decode()
    return list(csv.DictReader(io.StringIO(text)))


def smooth_trace(seed, weak=20, offset=0.):
    t, v, epoch, truth = O.planted(seed, weak=weak)
    return (*transform(t, v+offset, 1, O.SIGMA), epoch, [float(q) for q in truth])


def humps():
    """A broad hump and a narrow spike: only the window decides about the hump."""
    t = np.arange(4800)/40
    v = -65+60*np.exp(-.5*((t-40)/12)**2)+90*np.exp(-.5*((t-90)/.25)**2)
    return t, v, (10., 110.)


class Settings(unittest.TestCase):
    def test_frozen_design(self):
        self.assertEqual(F.CANDIDATE_RULES, {'gate-global': (-40, False), 'gate-local': (-40, True),
                                             'open-global': (None, False), 'open-local': (None, True)})
        self.assertEqual((F.WEAK, F.SEEDS), (tuple(range(10, 61, 5)), range(48000, 48200)))
        self.assertEqual((F.BOOTSTRAP_SEED, F.RESAMPLES, F.MATCH_MS, F.TIE), (48900, 2000, .5, 1e-9))
        self.assertEqual((F.ARTIFACTS_MS, F.ARTIFACT_WIDTH, F.QUIET_ARTIFACTS_MS), ((31, 45, 84), .15, (200, 500, 800)))
        self.assertEqual(F.VARIANTS, {
            'unaltered': (0, 1, 0), 'offset -15 mV': (-15, 1, 0), 'offset +15 mV': (15, 1, 0),
            'gain 0.9': (0, .9, 0), 'gain 1.1': (0, 1.1, 0), 'artifacts 20 mV': (0, 1, 20),
            'artifacts 40 mV': (0, 1, 40), 'artifacts 20 mV, offset +15 mV': (15, 1, 20),
            'artifacts 40 mV, offset +15 mV': (15, 1, 40)})

    def test_variants_change_the_trace_as_named(self):
        t = np.arange(4800)/40
        v = np.full(len(t), -60.)
        for name, rest, peak in (('offset +15 mV', -45, -45), ('gain 0.9', -54, -54), ('gain 1.1', -66, -66),
                                 ('artifacts 40 mV', -60, -20), ('artifacts 20 mV, offset +15 mV', -45, -25)):
            a = F.add_artifacts(t, v, F.ARTIFACTS_MS, F.VARIANTS[name][2])
            raw = a*F.VARIANTS[name][1]+F.VARIANTS[name][0]
            y = F.altered(t, v, name, F.ARTIFACTS_MS)[1]
            self.assertAlmostEqual(raw.max(), peak)
            self.assertAlmostEqual(y[2000], rest)
            self.assertEqual(int((raw > raw[0]+1).sum()), 18 if F.VARIANTS[name][2] else 0)


class Candidates(unittest.TestCase):
    def test_two_of_the_four_rules_are_the_earlier_ones(self):
        traces = [fixture(s)[:3] for s in (1, 2, 3, 4)]+[O.planted(s)[:3] for s in (47001, 47002)]+[humps()]
        for t, v, epoch in traces:
            t, y, _ = transform(t, v, 1, O.SIGMA)
            self.assertEqual(F.candidates(t, y, epoch, 'gate-global'), O.candidates(t, y, epoch, 'A'))
            self.assertEqual(F.candidates(t, y, epoch, 'open-local'), O.candidates(t, y, epoch, 'B'))

    def test_window_and_gate_each_do_something(self):
        t, v, epoch = humps()
        t, y, _ = transform(t, v, 1, O.SIGMA)
        at = {r: [round(float(t[i])) for i, _ in F.candidates(t, y, epoch, r)] for r in RULES}
        self.assertEqual(at, {'gate-global': [40, 90], 'gate-local': [90],
                              'open-global': [40, 90], 'open-local': [90]})
        shifted = {r: len(F.candidates(t, y-40, epoch, r)) for r in RULES}
        self.assertEqual(shifted, {'gate-global': 1, 'gate-local': 1, 'open-global': 2, 'open-local': 1})

    def test_second_detector(self):
        out = C.against_second_detector(range(47010, 47012), (20,), (0, 15))
        self.assertEqual((out['traces'], out['candidate_mismatches'], out['decision_mismatches']), (4, 0, 0))
        self.assertGreater(out['candidates'], 100)
        self.assertLess(out['largest_onset_difference_ms'], 1e-6)
        t, v, epoch = humps()
        tt, y, d = transform(t, v, 1, O.SIGMA)
        for rule, gate, reach in (('gate-global', -40, 10**9), ('gate-local', -40, 200)):
            self.assertEqual([p['sample'] for p in C.by_hand(t, v, epoch, gate, reach)],
                             [i for i, _ in F.candidates(tt, y, epoch, rule)])


class Offsets(unittest.TestCase):
    def test_fixed_candidates_and_co_shift(self):
        total = {}
        for seed in (47020, 47021):
            F.merge(total, F.identity(*O.planted(seed, weak=20)[:3]))
        for rule, s in total.items():
            self.assertEqual((s['comparisons'], s['slope_changed'], s['coshift_changed'], s['ties']), (24, 0, 0, 0))
            self.assertLess(s['slope_onset_ms'], 1e-6)
            self.assertLess(s['coshift_onset_ms'], 1e-6)
            self.assertLess(s['derivative'], 1e-9)
            self.assertGreater(s['voltage_changed'], 0)                 # positive control
            self.assertEqual(s['free_slope_changed'] > 0, rule.startswith('gate'))

    def test_gate_has_to_move_with_the_threshold(self):
        t, y, _, epoch, _ = smooth_trace(47020)
        for rule in RULES:
            base = F.candidates(t, y, epoch, rule)
            self.assertEqual(F.candidates(t, y+15, epoch, rule, shift=15), base)
            self.assertEqual(F.candidates(t, y+15, epoch, rule) != base, rule.startswith('gate'))

    def test_exact_tie_is_seen(self):
        s = C.exact_tie()
        self.assertEqual((s['offsets'], s['flagged_as_tie']), (13, 13))
        self.assertEqual((s['crossed'], s['missed']), (12, 1))
        t, y, d, epoch, _ = smooth_trace(47020)
        keep = F.candidates(t, y, epoch, 'open-local')
        ref = O.onsets(t, y, d, keep)
        for k in O.RULES:
            self.assertFalse(F.is_tie(t, y, d, epoch, 'open-local', ref, keep, k))

    def test_analytic_onsets(self):
        a = C.analytic()
        self.assertLess(max(a['ramp'].values()), 1e-9)
        for p in a['gaussian_peaks']:
            self.assertLess(p['voltage_onset_error_ms'], .005)
            self.assertLess(p['slope_onset_error_ms'], .005)
            self.assertLess(p['largest_derivative_error'], .01*p['largest_derivative'])

    def test_fixture(self):
        self.assertEqual(F.fixture(), {
            '21': dict(zip(RULES, (99, 99, 0, 0))), '40': dict.fromkeys(RULES, 0), '65': dict.fromkeys(RULES, 0)})


def peak(ms, sample=None, state='accepted'):
    sample = int(round(ms*40)) if sample is None else sample
    return dict(sample=sample, peak_ms=ms, voltage=dict(state=state), slope=dict(state=state, onset_ms=ms-1))


class Events(unittest.TestCase):
    def test_hand_table_of_changes(self):
        before = [peak(20), peak(30), peak(40), peak(50), peak(60, state='refractory')]
        after = [peak(20), peak(30.1), peak(41.2), peak(60)]
        got = [(name, p and p['peak_ms'], q and q['peak_ms']) for name, p, q in F.compare(before, after, 'slope')]
        self.assertEqual(sorted(got, key=str), sorted([('retained', 20, 20), ('moved', 30, 30.1), ('replaced', 40, 41.2),
                                                      ('lost', 50, None), ('added', None, 60)], key=str))

    def test_each_planted_event_once_and_artifacts_apart(self):
        for seed in (47030, 47031):
            t, v, epoch, truth = O.planted(seed, weak=20)
            truth = [float(q) for q in truth]
            tt, y, dv, free = F.analyze(t, v, epoch, 'artifacts 40 mV')
            for rule in RULES:
                for k in O.RULES:
                    out = F.outcomes(tt, y, epoch, rule, free[rule], k, truth)
                    art, other = F.extras(free[rule], k, truth, F.ARTIFACTS_MS)
                    took = sum(r[k]['state'] == 'accepted' for r in free[rule])
                    self.assertEqual(len(out), 9)
                    self.assertTrue({s for s, _ in out} <= set(F.OUTCOMES))
                    found = [r['sample'] for s, r in out if s == 'accepted']
                    self.assertEqual(len(found), len(set(found)))
                    self.assertEqual(len(found)+len(art)+len(other), took)
                    if k == 'slope':
                        self.assertEqual((len(art), len(other)), (3, 0))
                        self.assertEqual(out[8][0], 'below gate' if rule.startswith('gate') else 'accepted')

    def test_zero_interval_states_its_bound(self):
        s = F.interval(np.zeros(200))
        self.assertEqual((s['low'], s['high'], s['nonzero_traces']), (0, 0, 0))
        self.assertAlmostEqual(s['upper95_changed_fraction'], .0149, places=4)
        x = np.random.default_rng(47040).normal(3, 1, 400)
        s = F.interval(x)
        self.assertAlmostEqual((s['high']-s['low'])/2, 1.96*x.std()/20, delta=.01)

    def test_clean_values_for_files(self):
        self.assertEqual(json.dumps(F.plain({'a': np.int64(2), 'b': [np.float32(.5)]})), '{"a": 2, "b": [0.5]}')


class Saved(unittest.TestCase):
    def test_stored_rows_come_from_the_code(self):
        part = F.chunk((20, [48000, 48001]))
        for name, fresh, header in (('weak.csv.gz', part['weakest'], ['seed', 'weak_mV', 'variant', 'candidate_rule',
                                                                     *F.EVENT_FIELDS]),
                                    ('changes.csv.gz', part['changes'], F.CHANGE_FIELDS)):
            old = [list(r.values()) for r in rows(name) if r['weak_mV'] == '20' and r['seed'] in ('48000', '48001')]
            self.assertEqual(old, [[str(x) for x in r] for r in fresh], name)

    def test_counts_agree_with_the_event_tables(self):
        s = stored('summary.json')
        self.assertEqual((s['seeds'], s['traces'], s['weak_mV_above_rest']), ([48000, 48199], 200, list(F.WEAK)))
        tally = {}
        for r in rows('changes.csv.gz'):
            key = (r['weak_mV'], f"{r['variant']}|{r['candidate_rule']}|{r['onset_rule']}", r['change'])
            tally[key] = tally.get(key, 0)+1
        weak = {}
        for r in rows('weak.csv.gz'):
            for k in O.RULES:
                key = (r['weak_mV'], f"{r['variant']}|{r['candidate_rule']}|{k}")
                weak[key] = weak.get(key, 0)+(r[k+'_state'] == 'accepted')
        for a, row in s['amplitudes'].items():
            self.assertEqual(len(row['cells']), 72)
            for key, c in row['cells'].items():
                for name in F.CHANGES[1:]:
                    self.assertEqual(c[name], tally.get((a, key, name), 0), (a, key, name))
                variant, rule, k = key.split('|')
                base = row['cells'][f'unaltered|{rule}|{k}']['accepted']
                self.assertEqual(c['accepted']-base, c['added']-c['lost'])
                self.assertEqual(c['accepted'], c['found']+c['artifact_fp']+c['other_fp'])
                self.assertEqual(row['outcomes'][key][8]['accepted'], weak[a, key])
                for event in row['outcomes'][key]:
                    self.assertEqual(sum(event.values()), 200)
                self.assertEqual(sum(e['accepted'] for e in row['outcomes'][key]), c['found'])
                if variant != 'unaltered':
                    self.assertEqual(row['contrasts'][f'{variant}|{k}'][rule]['sum'], c['accepted']-base)

    def test_identity_and_checks(self):
        s = stored('summary.json')['identity']
        for rule, q in s.items():
            self.assertEqual((q['comparisons'], q['slope_changed'], q['coshift_changed'], q['ties']), (26400, 0, 0, 0))
        c = stored('checks.json')
        self.assertEqual((c['second_detector']['traces'], c['second_detector']['candidate_mismatches'],
                          c['second_detector']['decision_mismatches']), (180, 0, 0))
        self.assertEqual(c['window']['simulated']['changed_traces'], {'gate on': 0, 'gate off': 0})
        self.assertEqual(len(c['clock']), 12)
        for row in c['clock']:
            self.assertEqual(row['step_ms_from_rate'], .02)
            self.assertLess(row['largest_voltage_difference_mV'], 1e-9)
            self.assertLess(row['largest_clock_difference_ms'], 1e-6)

    def test_measured_tables(self):
        m, events = stored('measured.json'), rows('measured_events.csv')
        earlier = json.loads((HERE/'origins/measured.json').read_text())
        self.assertEqual(m['cells_analyzed'], 1)
        self.assertEqual(m['source']['sha256'], O.SOURCE['sha256'])
        for sweep in m['sweeps']:
            old = next(r for r in earlier['sweeps'] if r['sweep'] == sweep['sweep'])
            for key, c in sweep['cells'].items():
                variant, rule, k = key.split('|')
                took = [e for e in events if e['sweep'] == str(sweep['sweep']) and e['variant'] == variant
                        and e['candidate_rule'] == rule and e[k+'_state'] == 'accepted']
                self.assertEqual(len(took), c['accepted'], (sweep['sweep'], key))
                offset = {'unaltered': '0', 'offset -15 mV': '-15', 'offset +15 mV': '15'}.get(variant)
                letter = {'gate-global': 'A', 'open-local': 'B'}.get(rule)
                if offset and letter:
                    self.assertEqual(c['accepted'], old['offsets'][offset][letter][k]['accepted'])

    def test_page_states_the_frozen_thresholds_and_exports_the_id(self):
        page = (HERE/'origins/index.html').read_text(encoding='utf8')
        self.assertIn(f'const GATE={int(O.GATE)},VOLTAGE={int(O.VOLTAGE)},SLOPE={int(O.SLOPE)},SIGMA={str(O.SIGMA)[1:]};', page)
        for part in ('id="strip"', 'row:row(),', 'event_id:id(e)', "const before=T.states['0'][r],E=",
                     "when==='before'?'lost':'added'", "q[a&&z?'retained':a?'lost':'added']"):
            self.assertEqual(page.count(part), 1, part)

    def test_quoted_numbers(self):
        s, m = stored('summary.json'), stored('measured.json')
        readme = ' '.join((HERE/'NOTES.md').read_text().split())
        note = ' '.join((HERE/'FACTORS.md').read_text().split())
        at = s['amplitudes']

        def added(a, rule, variant='offset +15 mV', k='slope'):
            return at[str(a)]['contrasts'][f'{variant}|{k}'][rule]

        def total(key, name):
            return sum(row['cells'][key][name] for row in at.values())

        for rule, window in (('gate-global', 'gate-local'), ('open-global', 'open-local')):
            for a in F.WEAK:
                self.assertEqual(added(a, rule), added(a, window))
        for a in F.WEAK:
            self.assertEqual(added(a, 'open-local')['nonzero_traces'], 0)
            means = [f"{added(a, r)['mean']:.2f}" for r in ('gate-global', 'gate-local', 'open-global', 'open-local')]
            self.assertIn(f"| {a} | "+' | '.join(means)+' |', note)
        top = added(20, 'gate-global')
        self.assertIn(f"15 mV adds {top['mean']:.2f} slope spikes per trace with the gate and "
                      f"{added(20, 'open-global')['mean']:.0f} without it", readme)
        peak20 = at['20']['weak_peak']
        self.assertIn(f"{peak20['mean_absolute_mV']:.1f}".replace('-', '−')+' mV', readme)
        q = s['identity']
        n = sum(x['comparisons'] for x in q.values())
        self.assertIn(f"0 of {n:,} comparisons", readme)
        self.assertLess(max(x['slope_onset_ms'] for x in q.values()), 2e-14)
        lost = -total('offset -15 mV|gate-global|slope', 'accepted')+total('unaltered|gate-global|slope', 'accepted')
        self.assertIn(f"loses {lost:,} of {total('unaltered|gate-global|slope', 'accepted'):,}", note)
        self.assertEqual(total('artifacts 20 mV|gate-global|slope', 'artifact_fp'), 0)
        for key in ('artifacts 20 mV|open-local|slope', 'artifacts 40 mV|gate-global|slope'):
            self.assertEqual(total(key, 'artifact_fp'), 6600)
        self.assertIn('rejects all 600 inserted 20 mV rectangles, and the slope rule without it accepts all 600', readme)
        self.assertEqual(6600, 600*len(F.WEAK))

        def cell(role, key, name):
            return sum(w['cells'][key][name] for w in m['sweeps'] if w['role'] == role)

        for rule in RULES:
            for variant in ('unaltered', 'offset -15 mV', 'offset +15 mV', 'gain 0.9', 'gain 1.1'):
                for k in O.RULES:
                    self.assertEqual(cell('original', f'{variant}|{rule}|{k}', 'accepted'), 105)
                    self.assertEqual(cell('held-out sweeps, same cell', f'{variant}|{rule}|{k}', 'accepted'), 24)
                    if variant != 'gain 1.1':
                        self.assertEqual(cell('quiet control', f'{variant}|{rule}|{k}', 'accepted'), 0)
            self.assertEqual(cell('quiet control', f'artifacts 20 mV|{rule}|slope', 'artifact_fp'), 5)
        self.assertIn('all 5 scored 20 mV rectangles', readme)
        self.assertEqual([cell('original', f'unaltered|{r}|slope', 'candidates') for r in RULES], [107, 105, 107, 105])
        self.assertIn('107 candidates with the whole-record window and 105 with the ±5 ms window', note)


class FixedCandidates(unittest.TestCase):
    def test_fixed_arm_keeps_the_first_candidates(self):
        """The gate adds the weak event at +15 mV only when candidates are chosen again."""
        got = F.chunk((20, [47000, 47001, 47002]))['counts']['offset +15 mV|gate-global|slope']
        self.assertGreater(sum(got['added']), 0)
        self.assertEqual(sum(got['fixed_added']), 0)
        self.assertLess(sum(got['fixed_accepted']), sum(got['accepted']))


if __name__ == '__main__':
    unittest.main()
