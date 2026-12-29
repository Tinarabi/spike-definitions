"""Checks for the two-step account. The reference below shares no code with the detector."""
import json
import unittest
from pathlib import Path
import numpy as np
import origins as O
from spikes import extract, fixture, match, transform

HERE = Path(__file__).parent


def smooth_by_hand(v, sd):
    """Direct sum with mirrored edges and the same 4 sd cut-off."""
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
    y = smooth_by_hand(v, .06/(t[1]-t[0]))
    d = np.empty_like(y)
    d[1:-1] = (y[2:]-y[:-2])/(2*(t[1]-t[0]))
    d[0], d[-1] = (y[1]-y[0])/(t[1]-t[0]), (y[-1]-y[-2])/(t[1]-t[0])
    out, prev = [], -1
    last = dict(voltage=-9., slope=-9.)
    for i in range(1, len(y)-1):
        if not (y[i] > y[i-1] and y[i] > y[i+1] and epoch[0]+3 <= t[i] < epoch[1]):
            continue
        if y[i] < gate or walk(y, i, reach) < 12:
            continue
        row = dict(peak_ms=t[i])
        for key, z, cut in (('voltage', y, -15.), ('slope', d, 30.)):
            row[key] = None
            for j in range(max(prev, 0), i):
                if t[j] >= max(epoch[0]+3, t[i]-3)-1e-9 and z[j] < cut <= z[j+1]:
                    if t[i]-last[key] >= 1.5-1e-9:
                        row[key] = t[j]+(t[j+1]-t[j])*(cut-z[j])/(z[j+1]-z[j])
                        last[key] = t[i]
                    break
        out.append(row)
        prev = i
    return out


class SameAsBefore(unittest.TestCase):
    def test_rule_A_is_the_original_detector(self):
        for sweep in (1, 2, 3, 4):
            for shift in (-15, 0, 15):
                t, v, epoch, _ = fixture(sweep)
                old = extract(t, v+shift, epoch)['peaks']
                a, y, d = transform(t, v+shift, 1, .06)
                new = O.onsets(a, y, d, O.candidates(a, y, epoch, 'A'))
                self.assertEqual([p['peak_ms'] for p in old], [p['peak_ms'] for p in new])
                for p, q in zip(old, new):
                    for k in O.RULES:
                        self.assertEqual(p[k] is not None, q[k]['state'] == 'accepted')
                        if p[k]:
                            self.assertEqual(p[k]['onset_ms'], q[k]['onset_ms'])


class Reference(unittest.TestCase):
    def test_separate_implementation(self):
        for seed in range(5000, 5006):
            for shift in (0, 15):
                t, v, epoch, _ = O.planted(seed)
                t, y, d = transform(t, v+shift, 1, O.SIGMA)
                for rule, gate, reach in (('A', -40, 10**9), ('B', -np.inf, 200)):
                    mine = by_hand(t, v+shift, epoch, gate, reach)
                    rows = O.onsets(t, y, d, O.candidates(t, y, epoch, rule))
                    self.assertEqual([p['peak_ms'] for p in mine], [q['peak_ms'] for q in rows])
                    for p, q in zip(mine, rows):
                        for k in O.RULES:
                            self.assertEqual(p[k] is not None, q[k]['state'] == 'accepted')
                            if p[k] is not None:
                                self.assertAlmostEqual(p[k], q[k]['onset_ms'], delta=1e-6)

    def test_analytic_onsets(self):
        # Triangle: 40 mV/ms up from -60 mV. Crosses -15 mV after 45/40 ms.
        t = np.arange(4000)*.025
        y = -60+40*np.clip(np.minimum(t-50, 54-t), 0, None)
        d = np.gradient(y, .025)
        i = O.candidates(t, y, (10., 90.), 'B')
        self.assertEqual(len(i), 1)
        row = O.onsets(t, y, d, i)[0]
        self.assertAlmostEqual(row['voltage']['onset_ms'], 51.125, places=9)
        self.assertAlmostEqual(row['slope']['onset_ms'], 50.0125, places=9)


class Offsets(unittest.TestCase):
    def test_the_two_new_events_have_different_causes(self):
        s = O.sweep_two()['changes']
        slope, voltage = s['A']['slope'], s['A']['voltage']
        self.assertEqual(len(slope), 1)
        self.assertEqual(len(voltage), 1)
        self.assertEqual(slope[0]['was'], 'below -40 mV')
        self.assertEqual(voltage[0]['was'], 'threshold not reached')
        self.assertGreater(abs(slope[0]['peak_ms']-voltage[0]['peak_ms']), 1)
        for rule in ('B', 'frozen'):
            self.assertEqual(s[rule]['slope'], [])
            self.assertEqual(len(s[rule]['voltage']), 1)      # the voltage rule still moves

    def test_derivative_and_slope_events_do_not_move(self):
        for seed in (5010, 5011):
            t, v, epoch, _ = O.planted(seed)
            t, y, d = transform(t, v, 1, O.SIGMA)
            base = O.accepted(O.account(t, y, d, epoch, 'B'), 'slope')
            for b in (-30., -7.3, 30.):
                _, y2, d2 = transform(t, v+b, 1, O.SIGMA)
                self.assertLess(abs(d2-d).max(), 1e-9)
                rows = O.accepted(O.account(t, y2, d2, epoch, 'B'), 'slope')
                self.assertEqual([r['sample'] for r in rows], [r['sample'] for r in base])
                for p, q in zip(base, rows):
                    self.assertAlmostEqual(p['slope']['onset_ms'], q['slope']['onset_ms'], delta=1e-6)

    def test_an_offset_is_not_a_drift(self):
        # A steep enough drift does move slope onsets, so the check above can fail.
        t, v, epoch, _ = O.planted(5010)
        rows = []
        for drift in (0., .2):
            a, y, d, ep, cuts = O.study_case(t, v, epoch, drift=drift)
            rows.append(O.accepted(O.account(a, y, d, ep, 'B', **cuts), 'slope')[0]['slope']['onset_ms'])
        self.assertGreater(abs(rows[0]-rows[1]), 1e-5)


class Accounting(unittest.TestCase):
    def test_every_member_has_one_class(self):
        for seed in range(5020, 5030):
            t, v, epoch, truth = O.planted(seed)
            t, y, d = transform(t, v, 1, O.SIGMA)
            for rule in ('A', 'B'):
                s = O.summary(O.account(t, y, d, epoch, rule), truth)
                for k in O.RULES:
                    self.assertEqual(sum(s[k][c] for c in O.CLASSES), s['pool'])
                    self.assertEqual(len(s[k]['events']), 9)
                    self.assertEqual(s[k]['found']+s[k]['missed'], 9)
                    self.assertEqual(s[k]['events'].count('accepted'), s[k]['found'])

    def test_noise_and_flat_traces(self):
        t = np.arange(4800)/40
        for v in (np.zeros(4800), np.random.default_rng(5040).normal(-65, .27, 4800)):
            a, y, d = transform(t, v, 1, O.SIGMA)
            for rule in ('A', 'B'):
                self.assertEqual(O.candidates(a, y, (10., 110.), rule), [])

    def test_slow_bumps_and_glitches(self):
        def both(**make):
            t, v, epoch, truth = O.planted(5041, **make)
            t, y, d = transform(t, v, 1, O.SIGMA)
            return [O.summary(O.account(t, y, d, epoch, r), truth) for r in ('A', 'B')]
        a, b = both(bumps=3)
        self.assertEqual((a['slope']['extra'], b['slope']['extra']), (0, 0))
        # The price of rule B: a brief artifact at rest looks like a spike.
        a, b = both(glitches=3)
        self.assertEqual((a['slope']['extra'], b['slope']['extra']), (0, 3))

    def test_bad_input(self):
        t, v, epoch, _ = O.planted(5042)
        with self.assertRaises(ValueError):
            O.candidates(t, v, epoch, 'C')
        with self.assertRaises(ValueError):
            transform(t, np.where(t > 50, np.nan, v), 1, .06)
        with self.assertRaisesRegex(ValueError, 'recorded file'):
            O.verify(HERE/'spikes.py')


class Settings(unittest.TestCase):
    def test_fixed_parameters(self):
        self.assertEqual((O.GATE, O.PROMINENCE, O.POOL, O.SPAN), (-40, 12, 3, 10))
        self.assertEqual((O.VOLTAGE, O.SLOPE, O.SIGMA, O.BACK, O.REFRACTORY), (-15, 30, .06, 3, 1.5))

    def test_cases_change_the_trace_as_named(self):
        t, v, epoch, truth = O.planted(5050)
        flat = lambda **k: O.study_case(t, np.full(len(t), -60.), epoch, **k)[1]
        self.assertAlmostEqual(flat(drift=.2)[-1], -40, places=9)
        self.assertAlmostEqual(flat(drift=.2)[0], -60, places=9)
        self.assertAlmostEqual(flat(offset=15.)[2000], -45, places=9)
        self.assertAlmostEqual(flat(gain=.9)[2000], -54, places=9)
        # A Gaussian of width s and height h blurred by b keeps h s / √(s² + b²).
        tall = v[abs(t-truth[2]) < 1].max()+65
        blur = O.planted(5050, extra=.3)[1]
        self.assertLess(blur[abs(t-truth[1]) < 1].max(), v[abs(t-truth[1]) < 1].max()-8)
        self.assertAlmostEqual((blur[abs(t-truth[2]) < 1].max()+65)/tall, 1, delta=.04)
        weak = O.planted(5050, weak=35)[1]
        self.assertAlmostEqual((weak[abs(t-truth[8]) < .05].max()+65)/(v[abs(t-truth[8]) < .05].max()+65), 35/21, delta=.05)

    def test_interval_is_95(self):
        x = np.random.default_rng(6).normal(3, 1, 400)
        s = O.spread(x)
        half = 1.96*x.std()/20
        self.assertAlmostEqual((s['high']-s['low'])/2, half, delta=.1*half)

    def test_frozen_list_has_its_own_class(self):
        t, v, epoch, _ = fixture(2)
        t, y, d = transform(t, v, 1, O.SIGMA)
        keep = O.candidates(t, y, epoch, 'A')
        for b in (0, 5, 15):
            rows = O.account(t, y+b, d, epoch, 'frozen', keep)
            outside = [r for r in rows if r['sample'] not in dict(keep)]
            self.assertTrue(any(abs(r['peak_ms']-99.2) < .1 for r in outside))
            self.assertEqual({r[k]['state'] for r in outside for k in O.RULES}, {'not in the frozen list'})
            self.assertEqual(O.summary(rows)['candidates'], len(keep))


class Saved(unittest.TestCase):
    def test_reported_numbers(self):
        # These numbers stand in the README and methods.
        s = json.loads((HERE/'origins/simulated.json').read_text())['new']
        self.assertEqual((s['traces'], s['trace_offset_pairs']), (200, 2400))
        self.assertEqual(s['pairs_with_changed_slope_events'], dict(A=1748, B=0, frozen=0))
        self.assertEqual(s['origin_of_change_at_15_mV']['A']['slope'], {'weak: below -40 mV -> accepted': 198})
        near = lambda x, y: self.assertAlmostEqual(x, y, delta=.0051)
        for b, row in {'-30': (5.09, 7.11, 6.12, 2.65), '-15': (5.72, 7.11, 6.12, 5.31), '0': (6.12, 7.11, 6.12, 6.04),
                       '15': (7.11, 7.11, 6.12, 6.92), '30': (7.11, 7.11, 6.12, 7.20)}.items():
            q = s['offsets'][b]
            for got, want in zip((q['A']['slope'], q['B']['slope'], q['frozen']['slope'], q['A']['voltage']), row):
                near(got['mean'], want)
        for name, a, b in (('drift -0.2 mV/ms', 6.09, 7.09), ('drift +0.2 mV/ms', 7.11, 7.11), ('broadened 0.3 ms', 6.04, 6.08),
                           ('glitches at rest', 6.12, 10.11), ('glitches, offset +15 mV', 10.11, 10.11)):
            near(s['cases'][name]['A']['slope']['accepted']['mean'], a)
            near(s['cases'][name]['B']['slope']['accepted']['mean'], b)
        self.assertEqual([s['cases'][g]['B']['slope']['traces_with_changed_count'] for g in ('gain 0.9', 'gain 1.1')], [17, 41])
        cell = json.loads((HERE/'origins/measured.json').read_text())
        for role, table in (('original', {'-15': (105, 105), '0': (105, 105), '15': (105, 105), '20': (105, 75), '30': (105, 0)}),
                            ('held-out sweeps, same cell', {'0': (24, 24), '30': (24, 0)}), ('quiet control', {'0': (0, 0)})):
            rows = [r for r in cell['sweeps'] if r['role'] == role]
            for b, want in table.items():
                self.assertEqual(tuple(sum(r['offsets'][b]['A'][k]['accepted'] for r in rows) for k in ('slope', 'voltage')), want)
        lag = cell['onset_differences_original_sweeps_ms']
        self.assertEqual([lag[b]['pairs'] for b in ('15', '20', '30')], [105, 75, 0])
        self.assertEqual([lag[b]['voltage_first'] for b in ('15', '20')], [36, 74])

    def test_view_and_page(self):
        view = json.loads((HERE/'origins/view.json').read_text())
        cell = json.loads((HERE/'origins/measured.json').read_text())
        for trace in view['traces'][1:]:
            row = next(r for r in cell['sweeps'] if f"Mouse sweep {r['sweep']}" == trace['label'])
            for b, g in trace['states'].items():
                for r, states in g.items():
                    for j, k in enumerate(O.RULES):
                        for c, name in enumerate(view['classes']):
                            self.assertEqual(sum(s is not None and s[2*j] == c for s in states), row['offsets'][b][r][k][name])
        page = (HERE/'origins/index.html').read_text(encoding='utf8')
        head, tail = (HERE/'origins.in').read_text(encoding='utf8').split('/*VIEW*/null')
        self.assertTrue(page.startswith(head) and page.endswith(tail))
        # Position 4 means accepted. Filled marks, onset dots and exported counts rely on it.
        self.assertEqual(view['classes'][4], 'accepted')
        for part in ('g&&g.state===4?`var(--${COL[k]})`:', 'g&&g.state===4?`<circle', 'at(k,i).state===c)'):
            self.assertEqual(page.count(part), 1, part)

    def test_saved_files(self):
        sim = json.loads((HERE/'origins/simulated.json').read_text())
        self.assertEqual(sim['original_sweep_2'], json.loads(json.dumps(O.sweep_two())))
        page = (HERE/'origins/index.html').read_text()
        view = json.loads((HERE/'origins/view.json').read_text())
        self.assertIn(json.dumps(view, separators=(',', ':')), page)
        cell = json.loads((HERE/'origins/measured.json').read_text())
        old = json.loads((HERE/'measured.json').read_text())
        self.assertEqual(cell['source']['sha256'], old['sha256'])
        for s in old['sweeps']:
            new = next(r for r in cell['sweeps'] if r['sweep'] == s['sweep'])
            for k in O.RULES:
                self.assertEqual(new['offsets']['0']['A'][k]['accepted'], len(s[k]['times_ms']))
            self.assertAlmostEqual(new['cases']['as recorded']['A']['median_voltage_minus_slope_ms'], s['median_lag_ms'], places=9)


if __name__ == '__main__':
    unittest.main()
