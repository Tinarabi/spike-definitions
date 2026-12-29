import copy
import csv
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
import unittest
import numpy as np
from scipy.signal import find_peaks
import factors as F
import origins as O
import suite as S
import suite_check as C
from spikes import transform

OUT = Path('suite')
SETTINGS = json.loads((OUT/'settings.json').read_text())
TABLE = json.loads((OUT/'table.json').read_text())
SEALED = {c['id']: c for c in TABLE['sealed']}
CONTROLS = {c['id']: c for c in TABLE['controls']}
with gzip.open(OUT/'events.csv.gz', 'rt') as f:
    EVENTS = {(r['condition'], int(r['seed']), r['variant'], r['candidate_rule'], r['onset_rule']): r
              for r in csv.DictReader(f)}


def parsed(row):
    return [(int(a), b, float(c) if c else None) for a, b, c in
            (s.split(':') for s in row['candidates'].split(';') if s)]


def cell(condition, offset, rule='gate-global', key='slope', gain=1):
    return SEALED[condition]['cells'][f'offset {offset:+g} gain {gain:g}|{rule}|{key}']


def found(q):
    return q['accepted']-q['artifact_fp']-q['other_fp']


class Loader(unittest.TestCase):
    def test_waveforms_agree_with_a_second_transcription(self):
        t = np.arange(4800)/40
        for c in SETTINGS['conditions']:
            for part in c['components']:
                total, spans = S.waves(t, part, 317934)
                again, spans2 = C.inserted(t, part, 317934)
                np.testing.assert_allclose(total, again, atol=1e-9, err_msg=c['id'])
                np.testing.assert_allclose(spans, spans2, atol=1e-9) if spans else self.assertFalse(spans2)

    def test_changed_wording_or_nan_stops_the_run(self):
        t = np.arange(4800)/40
        part = copy.deepcopy(SETTINGS['conditions'][3]['components'][0])
        part['formula'] += ' twice'
        with self.assertRaises(ValueError):
            S.waves(t, part, 1)
        part = copy.deepcopy(SETTINGS['conditions'][3]['components'][0])
        part['parameters']['A_mV'] = float('nan')
        with self.assertRaises(ValueError):
            S.waves(t, part, 1)

    def test_free_candidate_function_equals_the_four_frozen_rules(self):
        t, v, epoch, _ = O.planted(7)
        t, y, _ = transform(t, v, 1, O.SIGMA)
        for rule, (gate, local) in F.CANDIDATE_RULES.items():
            self.assertEqual(S.candidates(t, y, epoch, gate, 5. if local else None),
                             F.candidates(t, y, epoch, rule))


class Results(unittest.TestCase):
    def test_saved_events_are_reproduced_for_two_seeds(self):
        rules = S.grid(SETTINGS)
        for c in SETTINGS['conditions']:
            events = []
            S.condition(c, SETTINGS['seeds'][-2:], rules, SETTINGS['match_ms'], events)
            for e in events:
                self.assertEqual(e[5], EVENTS[c['id'], e[1], e[2], e[3], e[4]]['candidates'])

    def test_separate_code_agrees_everywhere(self):
        q = json.loads((OUT/'check.json').read_text())
        self.assertEqual(q['trace_rules_different'], [])
        self.assertEqual(q['count_cells_different'], [])
        self.assertEqual(q['trace_rules_compared'], len(EVENTS))
        self.assertLess(q['largest_onset_difference_ms'], 1e-5)

    def test_headline_counts_recomputed_from_raw_traces(self):
        c = SETTINGS['conditions'][1]
        self.assertEqual(c['id'], 'C2')
        extra = {'gate-global': 0, 'open-global': 0}
        for seed in SETTINGS['seeds']:
            t, v, _, _ = O.planted(seed, weak=c['weak_mV'])
            for offset, sign in ((0, -1), (13.5, 1)):
                y, d = C.smooth(v+offset)
                maxima = [(i, {None: C.prominent(y, i, None)}) for i in C.peaks(y) if y[i]-y.min() >= 12]
                for rule in extra:
                    rows = C.detect(y, d, maxima, rule, 'slope')
                    extra[rule] += sign*sum(s == 'accepted' for _, s, _ in rows)
        self.assertEqual(extra, {'gate-global': 64, 'open-global': 0})

    def test_controls_pass_and_a_broken_control_fails(self):
        self.assertTrue(all(S.control_checks(TABLE['controls']).values()))
        broken = copy.deepcopy(TABLE['controls'])
        for c in broken:
            for q in c['cells'].values():
                q['artifact_fp'] = q['other_fp'] = 50
            for q in c['grid'].values():
                q['accepted'] = 1
        self.assertFalse(any(S.control_checks(broken).values()))

    def test_predictions_and_window(self):
        v = S.verdicts(TABLE['sealed'])
        self.assertEqual(v, TABLE['predictions'])
        self.assertEqual((v['window_tested_by_sealed_suite'], v['window_candidate_differences'],
                          v['window_comparisons']), (False, 0, 16128))
        broken = copy.deepcopy(TABLE['sealed'])
        broken[0]['identity']['gate-global']['slope_changed_without_tie'] = 1
        self.assertFalse(S.verdicts(broken)['P1 fixed candidates keep slope decisions under offsets'])
        with self.assertRaises(ValueError):
            S.verdicts([])

    def test_voltage_counts_do_not_depend_on_the_gate(self):
        for c in TABLE['sealed']:
            for k, q in c['cells'].items():
                if k.endswith('voltage') and '|open' in k:
                    g = c['cells'][k.replace('|open', '|gate')]
                    for n in ('accepted', 'artifact_fp', 'other_fp'):
                        self.assertEqual(q[n], g[n], (c['id'], k))


class Text(unittest.TestCase):
    def test_every_row_of_the_article_table(self):
        article = Path('SUITE_RESULTS.md').read_text()
        rows = re.findall(r'^\| (C\d) \| ([+−]?[\d.]+) \| ([\d.]+) \| (\d+) / (\d+) \| (\d+) / (\d+) \|$', article, re.M)
        self.assertEqual(len(rows), sum(len(c['variants']) for c in TABLE['sealed']))
        for cid, offset, gain, gf, ga, of, oa in rows:
            b, g = float(offset.replace('−', '-')), float(gain)
            for rule, f_, a in (('gate-global', gf, ga), ('open-global', of, oa)):
                q = cell(cid, b, rule, gain=g)
                self.assertEqual((found(q), q['artifact_fp'], q['other_fp']), (int(f_), int(a), 0), (cid, b, g))

    def test_quoted_numbers(self):
        """Each result sentence is rebuilt from saved data and must appear exactly once."""
        article = Path('SUITE_RESULTS.md').read_text()
        top = Path('NOTES.md').read_text().split('## The offset observation')[0]
        minus = lambda x: f'{x:g}'.replace('-', '−')
        gate, none = cell('C6', -13.5), cell('C6', -13.5, 'open-global')
        zero = [found(cell(c, 0)) for c in ('C5', 'C6')]
        self.assertEqual(found(cell('C5', 0, 'open-global')), found(cell('C6', 0, 'open-global')))
        worst = min(found(q) for c in TABLE['sealed'] for k, q in c['cells'].items()
                    if k.endswith('gate-global|slope'))
        self.assertEqual(worst, found(gate))
        for c in ('C5', 'C6'):
            self.assertEqual(cell(c, 0)['artifact_fp'], cell(c, 0, 'open-global')['artifact_fp'])
        n = 9*SEALED['C6']['traces']
        differ, total = (TABLE['predictions'][k] for k in ('window_candidate_differences', 'window_comparisons'))
        self.assertEqual(differ, 0)
        extra = cell('C2', 13.5)['added_per_trace_vs_offset_0']['mean']
        both = [f'(C6, {minus(-13.5)} mV) {found(gate)} of {n} are found with the gate and '
                f'{found(none)} without it; the same gate rejects all {none["artifact_fp"]-gate["artifact_fp"]} inserted rectangles',
                f'({zero[0]} and {zero[1]} of {n}, against {found(cell("C5", 0, "open-global"))})']
        for phrase in both:
            self.assertEqual(top.count(phrase), 1, phrase)
            self.assertEqual(article.count(phrase), 1, phrase)
        for phrase in ('The prominence window is untested by the suite. No second recorded cell was available, and '
                       'the one recorded cell has no human labels.',):
            self.assertEqual(top.count(phrase), 1)
            self.assertEqual(article.count(phrase), 1)
        for phrase in (f'+13.5 mV adds {extra:.2f} slope spikes per trace',
                       f'In {total:,} comparisons a windowed rule and the whole-record rule chose the same candidates',
                       'plateau control, built by hand to split them, does split them'):
            self.assertEqual(top.count(phrase), 1, phrase)

        def interval(c, offset):
            q = cell(c, offset)['added_per_trace_vs_offset_0']
            return abs(q['mean']), *sorted((abs(q['low']), abs(q['high'])))

        a, b, c = interval('C2', 8), interval('C2', -11), interval('C6', -13.5)
        ids = [s for q in TABLE['sealed'] for s in q['identity'].values()]
        unit = cell('C7', 0, 'open-global', gain=.83)
        reference = unit['accepted']-unit['self_added']+unit['self_lost']
        other = cell('C7', 0, 'open-global', gain=1.17)
        self.assertEqual(reference, other['accepted']-other['self_added']+other['self_lost'])
        open_c4, gate_c4 = cell('C4', 0, 'open-global'), cell('C4', 0)
        grid = lambda cid, v, g: SEALED[cid]['grid'][f'{v}|gate {g}|window whole|slope']
        low4, low6 = grid('C4', 'offset +0 gain 1', '-44.5'), grid('C6', 'offset -13.5 gain 1', '-44.5')
        variants = sum(len(q['variants']) for q in TABLE['sealed'])
        seeds = len(SETTINGS['seeds'])
        self.assertEqual(total, variants*seeds*4*3)
        plateau = CONTROLS['control-plateau']['window']
        split = {h: plateau[f'offset +0 gain 1|gate -40|window {h}']['slope_traces_differ'] for h in ('2.3', '5', '8.5')}
        self.assertEqual((split['2.3'], split['8.5']), (split['5'], 0))
        for phrase in (
                f'changed no slope decision in {sum(s["comparisons"] for s in ids):,} comparisons',
                f'repeated comparisons on the same {seeds} seeds',
                f'+13.5 mV adds {extra:.2f} slope spikes per trace with the gate',
                f'+8 mV adds {a[0]:.2f} per trace (95% bootstrap interval over the {seeds} seeds, {a[1]:.2f} to {a[2]:.2f})',
                f'removes {b[0]:.3f} ({b[1]:.3f} to {b[2]:.3f})',
                f'removes {c[0]:.2f} accepted events per trace ({c[1]:.2f} to {c[2]:.2f})',
                f'finds {found(cell("C1", 0, "open-global"))} of {n} at unit gain',
                f'the other {n-found(cell("C1", 0, "open-global"))} are 64 second members',
                'and 54 broad events',
                f'rejects all {open_c4["artifact_fp"]} pulses, at the price of '
                f'{found(open_c4)-found(gate_c4)} planted events',
                f'it lets {cell("C4", 12)["artifact_fp"]} pulses through',
                f'rejects all pulses and finds {found(low4)} planted events',
                f'the same gate lets {low6["artifact_fp"]} rectangles through',
                f'{cell("C2", -11, key="voltage")["self_replaced"]} voltage events are replaced',
                f'give {reference} slope events',
                f'loses {unit["self_lost"]} of them and 1.17 adds {other["self_added"]}',
                f'In all {total:,} comparisons',
                f'These are {variants} offset or gain variants, {seeds} seeds',
                f'rejected in {split["5"]} of {CONTROLS["control-plateau"]["traces"]} traces',
                f'all {seeds*3} traces and variants',
                'its prominence is 2.3 to 7.2 mV'):
            self.assertEqual(article.count(phrase), 1, phrase)
        self.assertEqual(low4['artifact_fp'], 0)
        for text_ in (article, top):
            self.assertNotIn('still tested', text_)

    def test_hump_prominence_and_figure_caption(self):
        c = SETTINGS['conditions'][2]
        values = []
        for seed in SETTINGS['seeds']:
            t, v, _, _, _ = S.build(seed, c['weak_mV'], c['components'])
            for variant in c['variants']:
                y = transform(t, v+variant['offset_mV'], 1, O.SIGMA)[1]
                i, info = find_peaks(y, prominence=1)
                q = [p for a, p in zip(i, info['prominences']) if 78 < t[a] < 85]
                self.assertEqual(len(q), 1)
                values += q
        self.assertEqual((f'{min(values):.1f}', f'{max(values):.1f}'), ('2.3', '7.2'))
        c = SETTINGS['conditions'][5]
        t, v, epoch, truth, spans = S.build(SETTINGS['seeds'][0], c['weak_mV'], c['components'])
        runs = [F.analyze(t, v+b, epoch, 'unaltered', rules=('gate-global',))[3]['gate-global'] for b in (0, -13.5)]
        lost = [p['peak_ms'] for name, p, _ in F.compare(*runs, 'slope') if name == 'lost']
        inside = [x for x in lost if any(a <= x <= b for a, b in spans)]
        self.assertEqual((len(lost), len(inside), sum(abs(x-truth[-1]) <= .5 for x in lost)), (6, 5, 1))
        self.assertIn('Five of the six lost crosses are inserted rectangles and one is the weak planted event',
                      Path('SUITE_RESULTS.md').read_text())


class Code(unittest.TestCase):
    """Edits to suite.py that reading the saved table alone would not notice."""
    def test_spans_have_a_margin_and_other_extras_are_not_artifacts(self):
        row = lambda t: dict(sample=int(t*40), peak_ms=t, slope=dict(state='accepted', onset_ms=t))
        art, other = S.split_extras([row(t) for t in (20., 30.4, 40.)], 'slope', [20.], [(30.6, 31.)], .5)
        self.assertEqual(([r['peak_ms'] for r in art], [r['peak_ms'] for r in other]), ([30.4], [40.]))

    def test_window_counter_and_window_length(self):
        plateau = [c for c in S.controls() if c['id'] == 'control-plateau'][0]
        got = S.condition(plateau, list(S.CONTROL_SEEDS)[:2], S.grid(SETTINGS), .5, [])['window']
        differ = {h: got[f'offset +0 gain 1|gate -40|window {h}']['traces_candidates_differ'] for h in ('2.3', '5', '8.5')}
        self.assertEqual(differ, {'2.3': 2, '5': 2, '8.5': 0})

    def test_fixed_candidates_are_not_chosen_again(self):
        got = S.condition(SETTINGS['conditions'][1], SETTINGS['seeds'][:3], S.grid(SETTINGS), .5, [])
        q = got['cells']['offset +13.5 gain 1|gate-global|slope']
        self.assertEqual((q['self_added'], q['fixed_added']), (3, 0))

    def test_broken_tables_fail_p2_and_p3(self):
        broken = copy.deepcopy(TABLE['sealed'])
        broken[0]['cells']['offset +7 gain 1|open-global|slope']['self_lost'] = 1
        broken[0]['identity']['gate-global']['coshift_changed_without_tie'] = 1
        v = S.verdicts(broken)
        self.assertFalse(v['P2 shifted threshold and gate keep voltage decisions'])
        self.assertFalse(v['P3 without a gate an offset changes no slope event'])

    def test_offset_identity_notices_a_different_reference(self):
        t, v, epoch, _ = O.planted(3)
        tt, y, dv = transform(t, v, 1, O.SIGMA)
        keep = {r: F.candidates(tt, y, epoch, r) for r in S.MAIN}
        ref = {r: O.onsets(tt, y, dv, keep[r]) for r in S.MAIN}
        ref['gate-global'][0]['slope'] = dict(state='refractory', onset_ms=0.)
        total = {}
        S.offset_identity(t, v, epoch, keep, ref, [15.], total)
        self.assertEqual(total['gate-global']['slope_changed'], 1)


    def test_recorded_cell_numbers(self):
        cell_ = json.loads(Path('factors/measured.json').read_text())
        for variant in ('unaltered', 'offset -15 mV', 'offset +15 mV'):
            for role, want in (('original', 105), ('held-out sweeps, same cell', 24), ('quiet control', 0)):
                for rule in S.MAIN:
                    self.assertEqual(sum(s['cells'][f'{variant}|{rule}|slope']['accepted']
                                         for s in cell_['sweeps'] if s['role'] == role), want)

        article = Path('SUITE_RESULTS.md').read_text()
        for phrase in ('accept the same 105 slope events', 'they accept 24;', 'is at +11.9 mV'):
            self.assertEqual(article.count(phrase), 1, phrase)

    def test_other_sentences_of_the_article(self):
        for c in TABLE['sealed']:
            for k, q in c['cells'].items():
                self.assertEqual(q['other_fp'], 0, (c['id'], k))
                name, rule, key = k.split('|')
                if rule == 'open-global' and key == 'slope' and name.endswith('gain 1') and c['id'] != 'C7':
                    self.assertEqual(found(q), 458)
        for c in TABLE['sealed']:
            if c['id'] == 'C7':
                continue
            for name in c['variants']:
                states = {}
                for event, counts in zip(TABLE['events'], c['outcomes'][f'{name}|open-global|slope']):
                    states.update({(event, k): n for k, n in counts.items() if n and k != 'accepted'})
                self.assertEqual(states, {('broad', 'threshold not reached'): 54, ('close pair 2', 'refractory'): 64})
        with Path('factors/measured_events.csv').open() as f:
            lowest = min(float(r['peak_mV']) for r in csv.DictReader(f)
                         if r['variant'] == 'unaltered' and r['slope_state'] == 'accepted')
        self.assertAlmostEqual(lowest, 11.9, delta=.05)
        self.assertEqual(cell('C2', -11, key='voltage')['self_replaced'], 7)
        self.assertEqual(cell('C7', 0, 'open-global', gain=.83)['self_lost'], 28)
        self.assertEqual(cell('C7', 0, 'open-global', gain=1.17)['self_added'], 21)
        grid = lambda c, v, g: SEALED[c]['grid'][f'{v}|gate {g}|window whole|slope']
        q = grid('C4', 'offset +0 gain 1', '-44.5')
        self.assertEqual((found(q), q['artifact_fp']), (439, 0))
        self.assertEqual(grid('C6', 'offset -13.5 gain 1', '-44.5')['artifact_fp'], 4)
        hump = [s for (c, *_), r in EVENTS.items() if c == 'C3' for s, _, _ in parsed(r) if 78*40 < s < 85*40]
        self.assertEqual(hump, [])


@unittest.skipUnless(shutil.which('node'), 'node is not installed, so the page code is not run')
class Page(unittest.TestCase):
    def test_page_code_gives_the_study_events(self):
        html = (OUT/'index.html').read_text()
        self.assertIn(Path('suite_core.js').read_text(), html)
        data = json.loads(re.search(r'^const D = (\{.*\});$', html, re.M).group(1))
        run = subprocess.run(['node', 'suite_node.js'], input=json.dumps(data), capture_output=True, text=True,
                             check=True)
        got = json.loads(run.stdout)
        compared = 0
        for r in got:
            if r['condition'].startswith('control'):
                seeds = list(S.CONTROL_SEEDS)
                self.assertIn(r['seed'], seeds)
            name = f"offset {r['offset']:+g} gain {r['gain']:g}"
            saved = EVENTS.get((r['condition'], r['seed'], name, r['rule'], r['key']))
            if saved is None:
                continue
            want = parsed(saved)
            self.assertEqual([(q['sample'], q['state']) for q in r['rows']], [(a, b) for a, b, _ in want],
                             (r['condition'], r['seed'], name, r['rule'], r['key']))
            for q, (_, _, onset) in zip(r['rows'], want):
                if onset is not None:
                    self.assertAlmostEqual(q['onset'], onset, delta=2e-4)
            compared += 1
        self.assertGreater(compared, 400)


if __name__ == '__main__':
    unittest.main()
