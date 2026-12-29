"""Draw every chart of the report and the article from the saved results, and save the exact values beside them.

Traces are rebuilt with the study's own code, so run this with the study's requirements installed."""
import json
import sys
from pathlib import Path
import numpy as np
from matplotlib.lines import Line2D
from scipy.signal import find_peaks, peak_prominences
import plotstyle
from hand import GREY, PALE, calm, heading, note, save, words
from plotstyle import HERE, INK, MARK, MODEL, RUN, SOFT, figure, table

ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import origins as O
import suite as S
from spikes import fixture, match, transform


def read(path):
    return json.loads((ROOT/path).read_text())


sim, table_, settings, fac, rec, view = (read(p) for p in (
    'origins/simulated.json', 'suite/table.json', 'suite/settings.json', 'factors/summary.json', 'origins/measured.json', 'origins/view.json'))
sealed = {c['id']: c for c in table_['sealed']}
conditions = {c['id']: c for c in settings['conditions']}
minus = lambda x: f'{x:g}'.replace('-', '−')
signed = lambda x: ('+' if x > 0 else '') + minus(x)
FOUND = dict(marker='^', color=MARK, ms=10, ls='none', mec=MARK)
MISSED = dict(marker='o', mfc='white', mec=INK, mew=1.4, ms=9, ls='none')
FALSE = dict(marker='x', color=MODEL, mew=2.2, ms=9, ls='none')


def found(q):
    return q['accepted']-q['artifact_fp']-q['other_fp']


def cell(c, b, rule='gate-global', key='slope', gain=1):
    return sealed[c]['cells'][f'offset {b:+g} gain {gain:g}|{rule}|{key}']


def traced(t, v, epoch, truth, shift, rule='A'):
    """Smoothed trace after a shift, and the fate of every planted event and every extra detection under the slope rule."""
    _, y, dv = transform(t, v+shift, 1, O.SIGMA)
    rows = O.onsets(t, y, dv, O.candidates(t, y, epoch, rule))
    took = [r['peak_ms'] for r in rows if r['slope']['state'] == 'accepted']
    pairs, missed, extra = match(truth, took)
    marks = [(b, 'found') for _, b in pairs] + [(a, 'missed') for a in missed] + [(b, 'false') for b in extra]
    out = []
    for time, what in sorted(marks):
        near = (t > time-.5) & (t < time+.5)
        out.append((float(time), float(y[near].max()), what))
    return y, dv, out


def mark(ax, marks, lift):
    for time, height, what in marks:
        ax.plot(time, height+lift, **dict(found=FOUND, missed=MISSED, false=FALSE)[what])


def key(ax, false=False, **options):
    handles = [Line2D([], [], label='planted, found', **FOUND), Line2D([], [], label='planted, missed', **MISSED)]
    if false:
        handles.append(Line2D([], [], label='inserted shape, counted', **FALSE))
    ax.legend(handles=handles, **options)


def mouse():
    return [s for s in rec['sweeps'] if s['role'] == 'original']


# ---- 03: one trace, two counts --------------------------------------------------
def scene(article=False):
    t, v, epoch, truth = fixture(2)
    keep = (t >= 13) & (t <= 108)
    if article:
        fig, axes = calm(7.4, 4.4, rows=2, sharex=True, sharey=True)
    else:
        fig, axes = figure(9.2, 6.2, rows=2, sharex=True, sharey=True)
    data, counts = [], []
    for ax, shift in zip(axes, (0, 15)):
        y, _, marks = traced(t, v, epoch, truth, shift)
        ax.plot([13, 107.5], [O.GATE]*2, color=INK if article else MODEL, ls='--', lw=1)
        ax.plot(t[keep], y[keep], color=RUN, lw=1.1 if article else 1.4)
        mark(ax, marks, 9)
        count = sum(m[2] == 'found' for m in marks)
        counts.append(count)
        ax.set(ylim=(-72, 68), xlim=(13, 121), ylabel='Voltage (mV)', yticks=(-60, -40, 0, 40), xticks=range(20, 101, 20))
        label = 'as built' if not shift else '15 mV added'
        ax.text(108.6, 18, f'{label}\n{count} counted', fontsize=11 if article else 12, color=INK, va='center')
        ax.text(108.6, O.GATE, 'gate, −40 mV', fontsize=10.5 if article else 12, color=INK if article else MODEL, va='center')
        data += [dict(shift_mV=shift, kind='trace', time_ms=round(float(a), 3), voltage_mV=round(float(b), 3), fate='') for a, b in zip(t[keep][::4], y[keep][::4])]
        data += [dict(shift_mV=shift, kind='event', time_ms=a, voltage_mV=round(b, 3), fate=c) for a, b, c in marks]
    assert counts == [6, 7]
    axes[1].set_xlabel('Time (ms)')
    if article:
        for ax in axes:
            ax.spines['bottom'].set_bounds(20, 100)
        axes[0].spines['bottom'].set_visible(False)
        axes[0].tick_params(bottom=False)
        key(axes[0], loc='upper center', bbox_to_anchor=(.42, 1.2), ncol=2, fontsize=10)
        axes[1].annotate('new', (99.2, -12), (99.2, 14), fontsize=10, ha='center', arrowprops=dict(arrowstyle='-', lw=.7, color=INK))
        save_plain(fig, 'a03-scene')
    else:
        axes[0].set_title('Six spikes in this trace, or seven? (nine were planted)')
        key(axes[1], loc='upper right', bbox_to_anchor=(.86, 1.13), ncol=2, fontsize=12)
        note(axes[0], 'this peak stays under\nthe gate', (.66, .86), (99.2, -44.73+13), SOFT, bend=-.18)
        note(axes[1], 'now above it,\nand counted', (.68, .84), (99.2, -29.7+13), MARK, bend=-.18)
        save(fig, '03-scene')
        table('03-scene', data)


def save_plain(fig, name):
    plotstyle.save(fig, name)


# ---- 05: the slope is untouched ------------------------------------------------
def slope():
    t, v, epoch, _ = fixture(2)
    keep = (t >= 96) & (t <= 102.5)
    fig, (a, b) = figure(9.2, 4.2, cols=2)
    y0, d0 = transform(t, v, 1, O.SIGMA)[1:]
    y1, d1 = transform(t, v+15, 1, O.SIGMA)[1:]
    a.axhline(O.GATE, color=MODEL, ls='--', lw=1.3)
    a.plot(t[keep], y0[keep], color=RUN)
    a.plot(t[keep], y1[keep], color=INK)
    b.axhline(O.SLOPE, color=MODEL, ls=':', lw=1.6)
    b.plot(t[keep], d0[keep], color=RUN, lw=4.5)
    b.plot(t[keep], d1[keep], color=INK, lw=1.4, ls='--')
    a.set(title='Voltage: the peak moves', xlabel='Time (ms)', ylabel='Voltage (mV)', ylim=(-72, -8), xlim=(96, 102.5))
    b.set(title='Slope: nothing moves', xlabel='Time (ms)', ylabel='Slope (mV per ms)', ylim=(-115, 135), xlim=(96, 102.5))
    note(a, 'as built', (.17, .24), (98.75, -53), RUN, bend=.15)
    note(a, '15 mV added', (.2, .7), (98.7, -37.6), INK, bend=-.2)
    a.text(101.3, O.GATE+1.5, 'gate', fontsize=12, color=MODEL, va='bottom')
    note(b, 'both runs,\none curve', (.79, .83), (99.0, 79), INK, bend=.2)
    note(b, 'onset level,\n30 mV per ms', (.2, .86), (97.2, 30), MODEL, bend=.15)
    save(fig, '05-slope')
    table('05-slope', [dict(time_ms=round(float(p), 3), voltage_mV=round(float(q), 4), voltage_plus_15_mV=round(float(r), 4),
                            slope=round(float(s), 4), slope_plus_15=round(float(u), 4))
                       for p, q, r, s, u in zip(t[keep], y0[keep], y1[keep], d0[keep], d1[keep])])


# ---- 07: count against offset ----------------------------------------------------
def counts_data():
    t, v, epoch, _ = fixture(2)
    t0 = transform(t, v, 1, O.SIGMA)[0]
    out = []
    for shift in np.arange(-30, 30.01, .5):
        _, y, dv = transform(t, v+shift, 1, O.SIGMA)
        row = dict(shift_mV=float(shift))
        for name, rule in (('gate', 'A'), ('no_gate', 'B')):
            rows = O.onsets(t0, y, dv, O.candidates(t0, y, epoch, rule))
            for k in O.RULES:
                row[f'{k}_{name}'] = sum(r[k]['state'] == 'accepted' for r in rows)
        out.append(row)
    for row in out:
        b = str(int(row['shift_mV']))
        if row['shift_mV'] == int(row['shift_mV']) and b in sim['original_sweep_2']['counts']['A']:
            for rule, name in (('A', 'gate'), ('B', 'no_gate')):
                for k in O.RULES:
                    assert row[f'{k}_{name}'] == sim['original_sweep_2']['counts'][rule][b][k], (b, rule, k)
    return out


def counts(article=False):
    data = counts_data()
    x = [r['shift_mV'] for r in data]
    fig, (a, b) = calm(7.4, 3.3, cols=2, sharey=True) if article else figure(9.2, 4.3, cols=2, sharey=True)
    a.step(x, [r['slope_no_gate'] for r in data], where='mid', color=GREY if article else INK, ls='--', lw=1.4)
    a.step(x, [r['slope_gate'] for r in data], where='mid', color=RUN)
    b.step(x, [r['voltage_gate'] for r in data], where='mid', color=RUN)
    for ax in (a, b):
        ax.set(xlim=(-32, 32), ylim=(1.5, 9.4), xticks=(-30, -15, 0, 15, 30), xlabel='Added to the voltage (mV)', yticks=range(2, 10))
        ax.set_xticklabels(['−30', '−15', '0', '+15', '+30'])
    a.set_ylabel('Spikes counted')
    if article:
        heading(a, 'Slope rule')
        heading(b, 'Voltage rule')
        words(a, -28, 7.45, 'no gate', color='#59657a', ha='left', va='bottom')
        words(a, -28, 4.7, 'with the gate', color=RUN, ha='left', va='top')
        save_plain(fig, 'a07-counts')
    else:
        a.set_title('Slope rule: the gate makes the step')
        b.set_title('Voltage rule: its own line makes steps')
        note(a, 'no gate:\nflat at 7', (.2, .91), (-17, 7), INK, bend=.2)
        note(a, 'with the gate: 7 only\nfrom about +5 mV', (.66, .3), (5.2, 6.6), RUN, bend=-.25)
        note(b, 'the gate plays no\npart in this panel', (.28, .86), None, SOFT)
        save(fig, '07-counts')
        table('07-counts', data)


# ---- 08: the height of the weak event -----------------------------------------
def height():
    fig, ax = figure(8.8, 4.3)
    xs = sorted(map(int, fac['amplitudes']))
    data = []
    for rule in ('gate-global', 'open-global'):
        q = [fac['amplitudes'][str(a)]['contrasts']['offset +15 mV|slope'][rule] for a in xs]
        data += [dict(height_above_rest_mV=a, rule=rule, added_per_trace=r['mean'], low=r['low'], high=r['high']) for a, r in zip(xs, q)]
        ys = [r['mean'] for r in q]
        if rule == 'gate-global':
            ax.errorbar(xs, ys, [[y-r['low'] for y, r in zip(ys, q)], [r['high']-y for y, r in zip(ys, q)]], color=RUN, marker='o', capsize=3)
        else:
            ax.plot(xs, ys, color=INK, ls='--', marker='o', mfc='white', ms=6)
    ax.set(xlim=(8, 62), ylim=(-.1, 1.22), xlabel='Height of the ninth planted event above rest (mV)', ylabel='Slope spikes added per trace\nby +15 mV',
           title='Only a peak near the gate can be moved across it')
    note(ax, 'with the gate', (.47, .76), (23.2, .76), RUN, bend=.15)
    note(ax, 'without it: nothing\nadded at any height', (.68, .3), (45, 0), INK, bend=-.2)
    note(ax, 'too low: it stays\nunder either way', (.25, .3), (10.3, .03), SOFT, size=12, bend=.2)
    note(ax, 'high enough: already\nover the gate', (.66, .62), (35.4, .03), SOFT, size=12, bend=.2)
    save(fig, '08-height')
    table('08-height', data)


# ---- 10: the suite, row by row ------------------------------------------------
def suite_rows():
    out = []
    for c in table_['sealed']:
        for name in c['variants']:
            b, g = float(name.split()[1]), float(name.split()[-1])
            gate, none = cell(c['id'], b, gain=g), cell(c['id'], b, 'open-global', gain=g)
            out.append(dict(condition=c['id'], offset_mV=b, gain=g, found_gate=found(gate), found_no_gate=found(none),
                            artifacts_gate=gate['artifact_fp'], artifacts_no_gate=none['artifact_fp']))
    return out


def rows_figure(article=False):
    data = suite_rows()
    ys, y, last = [], 0, None
    for r in data:
        y += .6 if last and r['condition'] != last else 0
        ys.append(y)
        y += 1
        last = r['condition']
    options = dict(cols=2, sharey=True, width_ratios=(2.4, 1))
    fig, (a, b) = calm(7.4, 6.2, **options) if article else figure(9.2, 7.4, **options)
    labels = [f"{r['condition']}   {signed(r['offset_mV'])} mV" + ('' if r['gain'] == 1 else f", ×{r['gain']:g}") for r in data]
    for ax, key_, lim in ((a, 'found', (362, 510)), (b, 'artifacts', (-25, 345))):
        for r, at in zip(data, ys):
            gate, none = r[key_+'_gate'], r[key_+'_no_gate']
            ax.hlines(at, min(gate, none), max(gate, none), color=PALE, lw=2.5)
            ax.plot(none, at, 'o', mfc='white', mec=INK, mew=1.3, ms=10, zorder=3)
            ax.plot(gate, at, 'o', color=RUN, ms=5.5, zorder=4)
        ax.set_xlim(*lim)
        ax.grid(axis='y', visible=False)
    a.set_yticks(ys, labels, fontsize=9.5 if article else 11)
    a.set_ylim(ys[-1]+.8, -1)
    a.set_xticks((376, 400, 426, 458, 498))
    b.set_xticks((0, 320))
    a.set_xlabel('Planted events found, of 576')
    b.set_xlabel('Inserted shapes counted')
    handles = [Line2D([], [], marker='o', color=RUN, ls='none', ms=6, label='with the gate'),
               Line2D([], [], marker='o', mfc='white', mec=INK, ls='none', ms=9, label='without')]
    fig.legend(handles=handles, loc='outside upper right', ncol=2, fontsize=10 if article else 12, frameon=False)
    if article:
        save_plain(fig, 'a10-suite')
    else:
        a.set_title('The gate costs events and sometimes buys nothing')
        rows = {(r['condition'], r['offset_mV'], r['gain']): at for r, at in zip(data, ys)}
        note(a, 'C6 shifted down:\n376 found,\n458 without', (.2, .125), (376.5, rows['C6', -13.5, 1]+.45), MODEL, size=12, bend=.15)
        note(b, 'gate lets\nno pulse in', (.5, .72), (8, rows['C4', 0, 1]), MARK, size=12, bend=.2)
        note(b, 'gate keeps\nnone out', (.6, .07), (316, rows['C6', 6, 1]+.45), MODEL, size=12, bend=.15)
        save(fig, '10-suite')
        table('10-suite', data)


# ---- 11: which side of the gate each shape lands on ------------------------------
def heights():
    out = []
    for cid in ('C2', 'C4', 'C5', 'C6'):
        c = conditions[cid]
        for seed in settings['seeds']:
            t, v, epoch, truth, spans = S.build(seed, c['weak_mV'], c['components'])
            y = transform(t, v, 1, O.SIGMA)[1]
            peak = y[(t >= truth[-1]-.5) & (t <= truth[-1]+.5)].max()
            shapes = [y[(t >= a-.1) & (t <= b+.1)].max() for a, b in spans]
            for variant in c['variants']:
                b = variant['offset_mV']
                out.append(dict(condition=cid, offset_mV=b, seed=seed, kind='weak event', peak_mV=round(float(peak+b), 3)))
                out += [dict(condition=cid, offset_mV=b, seed=seed, kind='inserted shape', peak_mV=round(float(p+b), 3)) for p in shapes]
    return out


def margins(article=False):
    data = heights()
    order = [('C2', 0), ('C2', 13.5), ('C4', 0), ('C4', 12), ('C5', 0), ('C5', -12), ('C6', 0), ('C6', -13.5), ('C6', 6)]
    fig, ax = calm(7.4, 4.4) if article else figure(9.2, 5.6)
    rng = np.random.default_rng(5)
    ys = []
    y, last = 0, None
    for c, b in order:
        y += .55 if last and c != last else 0
        ys.append(y)
        y += 1
        last = c
    for (c, b), at in zip(order, ys):
        for kind, color, shift in (('weak event', RUN, -.17), ('inserted shape', MODEL, .19)):
            x = [r['peak_mV'] for r in data if r['condition'] == c and r['offset_mV'] == b and r['kind'] == kind]
            if x:
                ax.plot(x, at+shift+rng.uniform(-.12, .12, len(x)), 'o', ms=3.2, mew=0, alpha=.65, color=color)
    ax.axvline(O.GATE, color=INK, ls='--', lw=1.1)
    ax.set_yticks(ys, [f'{c}   {signed(b)} mV' for c, b in order])
    ax.set(ylim=(ys[-1]+.7, -1.9), xlim=(-68, -16), xlabel='Highest point of the smoothed shape after the offset (mV)')
    ax.grid(axis='y', visible=False)
    words(ax, -40.8, -1.25, 'rejected by the gate', size=10 if article else 12, ha='right')
    words(ax, -39.2, -1.25, 'goes on to the next test', size=10 if article else 12, ha='left')
    handles = [Line2D([], [], marker='o', color=RUN, ls='none', label='ninth planted event'), Line2D([], [], marker='o', color=MODEL, ls='none', label='inserted shape')]
    ax.legend(handles=handles, loc='upper right', bbox_to_anchor=(1.0, .93), fontsize=10 if article else 12)
    if article:
        save_plain(fig, 'a11-margins')
    else:
        ax.set_title('Which side of −40 mV a shape lands on decides its fate')
        note(ax, 'C6: the event straddles\nthe gate, so some pass', (.13, .22), (-46, ys[6]-.17), SOFT, size=12, bend=.15)
        note(ax, 'pulses at rest:\nall under', (.12, .65), (-54.5, ys[2]+.2), MODEL, size=12, bend=-.2)
        save(fig, '11-margins')
        table('11-margins', data)


# ---- 13: one trace of C6 ----------------------------------------------------------
def c6():
    c = conditions['C6']
    t, v, epoch, truth, spans = S.build(settings['seeds'][0], c['weak_mV'], c['components'])
    keep = (t >= 14) & (t <= 108)
    fig, axes = figure(9.2, 6.0, rows=2, sharex=True, sharey=True)
    data, tally = [], []
    for ax, b in zip(axes, (0, -13.5)):
        y, _, marks = traced(t, v, epoch, truth, b)
        ax.plot([14, 107.5], [O.GATE]*2, color=INK, ls='--', lw=1)
        ax.plot(t[keep], y[keep], color=RUN, lw=1.3)
        mark(ax, marks, 9)
        tally.append([sum(m[2] == w for m in marks) for w in ('found', 'missed', 'false')])
        ax.set(ylim=(-85, 62), xlim=(14, 121), ylabel='Voltage (mV)', yticks=(-80, -40, 0, 40), xticks=range(20, 101, 20))
        ax.text(108.6, 8, f"{'no offset' if not b else '13.5 mV taken off'}\n{tally[-1][0]} found\n{tally[-1][2]} false", fontsize=12, va='center')
        ax.text(108.6, O.GATE, 'gate', fontsize=12, va='center')
        data += [dict(offset_mV=b, kind='trace', time_ms=round(float(p), 3), voltage_mV=round(float(q), 3), fate='') for p, q in zip(t[keep][::4], y[keep][::4])]
        data += [dict(offset_mV=b, kind='event', time_ms=p, voltage_mV=round(q, 3), fate=w) for p, q, w in marks]
    assert tally[0][0]-tally[1][0] == 1 and tally[0][2]-tally[1][2] == 5, tally
    axes[0].set_title('Shifted down, five rectangles and one planted event drop out')
    axes[1].set_xlabel('Time (ms)')
    key(axes[0], false=True, loc='lower left', bbox_to_anchor=(0, -.19), ncol=3, fontsize=12)
    save(fig, '13-c6')
    table('13-c6', data)


# ---- 14: other gate values --------------------------------------------------------
def gates():
    grid = lambda c, v, g: sealed[c]['grid'][f'{v}|gate {g}|window whole|slope']
    values = ('-44.5', '-40', '-36.5', 'off')
    fig, (a, b) = figure(9.2, 4.2, cols=2)
    data = []
    for c, v, label, color, shift in (('C4', 'offset +0 gain 1', 'C4, no offset', RUN, -.06), ('C6', 'offset -13.5 gain 1', 'C6, −13.5 mV', INK, .06)):
        q = [grid(c, v, g) for g in values]
        x = np.arange(4)+shift
        ya, yb = [found(r) for r in q], [r['artifact_fp'] for r in q]
        style = dict(marker='o' if c == 'C4' else 's', color=color, lw=1.6)
        a.plot(x, ya, label=label, **style)
        b.plot(x, yb, label=label, **style)
        data += [dict(condition=c, variant=v, gate_mV=g, found=p, artifacts=r) for g, p, r in zip(values, ya, yb)]
    for ax in (a, b):
        ax.set_xticks(range(4), ['−44.5', '−40', '−36.5', 'no gate'])
        ax.set_xlabel('Gate (mV)')
        ax.set_xlim(-.3, 3.3)
    a.set(title='Planted events found, of 576', ylim=(345, 505))
    b.set(title='Inserted shapes counted', ylim=(-35, 420))
    a.legend(loc='upper left', fontsize=12)
    note(a, 'most events found\nwithout a gate', (.62, .9), (2.95, 459), MARK, size=12, bend=-.2)
    note(b, 'and then every\npulse counts', (.5, .72), (2.85, 318), MODEL, size=12, bend=-.2)
    save(fig, '14-gates')
    table('14-gates', data)


# ---- 15: gain ---------------------------------------------------------------------
def gain():
    fig, ax = figure(8.8, 4.3)
    data = []
    x = 0
    ticks, labels = [], []
    for g in (.83, 1.17):
        for rule, name in (('open-global', 'no gate'), ('gate-global', 'with gate')):
            q = cell('C7', 0, rule, gain=g)
            lost, added = q['self_lost'], q['self_added']
            ax.bar(x, -lost, color=MODEL, width=.6)
            ax.bar(x, added, color=RUN, width=.6)
            if lost:
                ax.text(x, -lost-2.5, f'−{lost}', ha='center', va='top', fontsize=12)
            if added:
                ax.text(x, added+2.5, f'+{added}', ha='center', va='bottom', fontsize=12)
            ticks.append(x)
            labels.append(f'gain {g:g}\n{name}')
            data.append(dict(gain=g, rule=name, lost=lost, added=added, replaced=q['self_replaced'], accepted=q['accepted'],
                             accepted_at_unit_gain=q['accepted']-added+lost))
            x += 1
        x += .5
    ax.axhline(0, color=INK, lw=1)
    top = max(max(r['added'] for r in data), max(r['lost'] for r in data))
    ax.set_xticks(ticks, labels)
    ax.set(ylim=(-top-22, top+26), ylabel='Slope events changed\nagainst unit gain', title='A wrong gain changes the count with or without a gate')
    ax.grid(axis='x', visible=False)
    note(ax, 'blue: events gained', (.72, .9), None, RUN)
    note(ax, 'orange: events lost', (.66, .09), None, MODEL)
    save(fig, '15-gain')
    table('15-gain', data)


# ---- 17: the plateau and its two bases ----------------------------------------
def plateau(article=False):
    p = [c for c in S.controls() if c['id'] == 'control-plateau'][0]
    t, v, *_ = S.build(S.CONTROL_SEEDS[0], p['weak_mV'], p['components'])
    y = transform(t, v, 1, O.SIGMA)[1]
    i = [k for k in find_peaks(y, prominence=3)[0] if 27 < t[k] < 28]
    whole = peak_prominences(y, i)[0][0]
    local = peak_prominences(y, i, wlen=401)[0][0]
    peak, at = float(y[i[0]]), float(t[i[0]])
    keep = (t >= 24) & (t <= 37)
    fig, ax = calm(7.4, 3.8) if article else figure(9.2, 4.8)
    ax.axvspan(at-5, at+5, color='#eef1f6', lw=0)
    ax.plot(t[keep], y[keep], color=RUN, lw=1.4)
    ax.plot(at, peak, 'o', color=INK, ms=6)
    for x, base in ((25.9, peak-whole), (at+3.2, peak-local)):
        ax.plot([x, at], [peak, peak], color=GREY, lw=.8, ls=':')
        ax.annotate('', (x, peak), (x, base), arrowprops=dict(arrowstyle='<|-|>', color=INK, lw=1.2, shrinkA=0, shrinkB=0))
    size = 10.5 if article else 12
    words(ax, 25.7, -46, f'whole record\n{whole:.1f} mV', size=size, ha='right')
    words(ax, at+3.2, -26, f'inside ±5 ms\n{local:.1f} mV', size=size, va='bottom')
    words(ax, at, -71.5, 'the ±5 ms window', size=size, color='#59657a')
    ax.set(xlim=(24, 37), ylim=(-76, -10), xlabel='Time (ms)', ylabel='Voltage (mV)')
    if article:
        save_plain(fig, 'a17-plateau')
    else:
        ax.set_title('One plateau, two heights above its surroundings')
        note(ax, 'the peak needs\n12 mV to be kept', (.14, .9), (at-.1, peak+1), INK, size=12, bend=.15)
        note(ax, 'the trace falls\nback after 8 ms', (.75, .25), (34.9, -47), SOFT, size=12, bend=.15)
        save(fig, '17-plateau')
        table('17-plateau', [dict(time_ms=round(float(a), 3), voltage_mV=round(float(b), 4), peak_mV=round(peak, 4),
                                  base_whole_mV=round(float(peak-whole), 4), base_5ms_mV=round(float(peak-local), 4))
                             for a, b in zip(t[keep][::2], y[keep][::2])])


# ---- 18: the recorded sweep -------------------------------------------------------
def recorded():
    q = view['traces'][1]
    assert q['label'] == 'Mouse sweep 20'
    o = q['overview']
    x = o['first_ms']+o['step_ms']*np.arange(len(o['low']))
    peaks = []
    for e, state in zip(q['events'], q['states']['0']['A']):
        if state is not None and view['classes'][state[2]] == 'accepted':
            top = max(e['raw'])
            peaks.append((e['peak_ms'], top))
    assert len(peaks) == mouse()[0]['offsets']['0']['A']['slope']['accepted']
    fig, ax = figure(9.2, 4.0)
    ax.fill_between(x, o['low'], o['high'], color=RUN, lw=.6)
    ax.plot(*zip(*[(a, b+6) for a, b in peaks]), 'v', color=INK, ms=6)
    ax.plot([590, 1615], [O.GATE, O.GATE], color=MODEL, ls='--', lw=1.3)
    ax.set(xlim=(590, 1720), ylim=(-82, 62), xticks=range(600, 1601, 200), xlabel='Time in the sweep (ms)', ylabel='Voltage (mV)',
           title=f'In the recorded sweep all {len(peaks)} spikes peak far above the gate')
    ax.text(1630, O.GATE, 'gate\n−40 mV', fontsize=12, va='center', color=MODEL)
    note(ax, 'each mark is one\ncounted spike', (.62, .88), (peaks[-1][0]+4, peaks[-1][1]+7), INK, size=12, bend=.2)
    save(fig, '18-recorded')
    table('18-recorded', [dict(kind='envelope', time_ms=round(float(a), 2), low_mV=b, high_mV=c) for a, b, c in zip(x, o['low'], o['high'])]
          + [dict(kind='spike', time_ms=a, low_mV=b, high_mV=b) for a, b in peaks])


# ---- 19, 20: the recorded cell under offsets --------------------------------
def cell_counts(article=False):
    offsets = sorted(map(int, mouse()[0]['offsets']))
    data = [dict(offset_mV=b, **{k: sum(s['offsets'][str(b)]['A'][k]['accepted'] for s in mouse()) for k in O.RULES}) for b in offsets]
    fig, ax = calm(7.4, 3.4) if article else figure(8.8, 4.3)
    ax.plot(offsets, [r['slope'] for r in data], color=RUN, marker='o', ms=5)
    ax.plot(offsets, [r['voltage'] for r in data], color=INK, marker='s', ms=5, mfc='white')
    ax.set(xlim=(-32, 33), ylim=(-6, 132), xlabel='Added to the voltage (mV)', ylabel='Spikes counted in three sweeps', yticks=(0, 50, 75, 105))
    ax.set_xticks(offsets[::3], [signed(b) for b in offsets[::3]])
    if article:
        ax.grid(False)
        words(ax, -30, 113, 'slope rule: 105 at every offset', color=RUN, ha='left', va='bottom')
        words(ax, 21.5, 40, 'voltage rule', ha='right')
        save_plain(fig, 'a19-cell')
    else:
        ax.set_title('On the recording the voltage rule loses its spikes')
        note(ax, 'slope rule: 105 at every offset', (.3, .93), color=RUN)
        note(ax, '75 at +20 mV', (.62, .55), (20, 75), INK, bend=-.2)
        note(ax, 'none at +30 mV', (.71, .1), (29.7, 1), MODEL, bend=-.2)
        save(fig, '19-cell')
        table('19-cell', data)


def lag():
    q = rec['onset_differences_original_sweeps_ms']
    offsets = [b for b in sorted(map(int, q)) if q[str(b)]['pairs']]
    fig, ax = figure(8.8, 4.4)
    ax.axhline(0, color=INK, lw=1)
    data = []
    for b in offsets:
        r = q[str(b)]
        ax.vlines(b, r['least'], r['most'], color=PALE, lw=5)
        ax.plot(b, r['median'], 'o', color=RUN if r['pairs'] > 100 else MODEL)
        data.append(dict(offset_mV=b, **{k: r[k] for k in ('pairs', 'median', 'least', 'most', 'voltage_first')}))
    ax.set(xlim=(-32, 33), ylim=(-2.9, 1.15), xlabel='Added to the voltage (mV)', ylabel='Voltage onset minus\nslope onset (ms)',
           title='Which rule fires first depends on where zero is set')
    ax.set_xticks(range(-30, 31, 10), [signed(b) for b in range(-30, 31, 10)])
    note(ax, 'above the line: the\nslope rule fires first', (.24, .86), None, RUN, size=12)
    note(ax, 'below: the voltage\nrule fires first', (.44, .28), (19.3, -1.1), INK, size=12, bend=.15)
    note(ax, 'orange: only 75 and\nthen 2 spikes have both', (.57, .1), (24.6, -1.28), MODEL, size=12, bend=.25)
    note(ax, 'no spike has both at +30', (.74, .9), None, SOFT, size=12)
    save(fig, '20-lag')
    table('20-lag', data)


if __name__ == '__main__':
    scene(); slope(); counts(); height(); suite_rows(); rows_figure(); margins(); c6(); gates(); gain(); plateau(); recorded(); cell_counts(); lag()
    scene(True); counts(True); rows_figure(True); margins(True); plateau(True); cell_counts(True)
