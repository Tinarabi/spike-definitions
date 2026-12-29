"""Figures and the offline page for the artifact suite. Reads suite/table.json and settings."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import factors as F
import origins as O
import suite as S
from spikes import transform

OUT = Path('suite')
PAGE_SEEDS = 3          # the first ones in the settings file
# What each condition turned out to do. The role text in the settings states what was intended.
NOTES = {
    'C1': 'No inserted waveform. The weak event is far above the gate.',
    'C2': 'No inserted waveform. The weak event is near the gate.',
    'C3': 'A raised background and a broad hump. The background lifts the weak event over the −40 mV gate. '
          'The hump was never a candidate, so the prominence window was not exercised.',
    'C4': 'Biphasic pulses inserted at five times.',
    'C5': 'Fast rise and exponential decay waveforms inserted at five times.',
    'C6': 'A simulated trace with 0.35 ms rectangles of 33 mV inserted at five times.',
    'C7': 'Periodic pickup, added noise and a gain error.',
    'control-plateau': 'A control built by hand so that the two windows disagree.'}


def traces(settings, table):
    """Smoothed traces at offset 0 and gain 1, with and without the inserted waveforms."""
    tol = settings['match_ms']
    plateau = [c for c in S.controls() if c['id'] == 'control-plateau'][0]
    listed = [(c, settings['seeds'][:PAGE_SEEDS]) for c in settings['conditions']]
    listed.append((plateau, list(S.CONTROL_SEEDS)[:PAGE_SEEDS]))
    out = []
    for c, seeds in listed:
        row = dict(id=c['id'], weak_mV=c['weak_mV'], traces=[],
                   note=NOTES[c['id']],
                   variants=[[v['offset_mV'], v['gain']] for v in c['variants']])
        for seed in seeds:
            t, v, epoch, truth, spans = S.build(seed, c['weak_mV'], c['components'])
            clean = S.build(seed, c['weak_mV'], [])[1]
            y, w = (np.round(transform(t, q, 1, O.SIGMA)[1], 4).tolist() for q in (v, clean))
            row['traces'].append(dict(seed=seed, y=y, clean=w, planted=[round(q, 4) for q in truth],
                                      spans=spans))
        out.append(row)
    return dict(match_ms=tol, names=O.NAMES, conditions=out)


def totals(table):
    return {c['id']: {k: [q['accepted'], q['accepted']-q['artifact_fp']-q['other_fp'], q['artifact_fp'],
                          q['other_fp']] for k, q in c['grid'].items()} | {'planted': c['planted_per_trace']*c['traces']}
            for c in [*table['sealed'], *table['controls']]}


def save(fig, name):
    fig.savefig(OUT/name, dpi=140, metadata={'Software': None})
    plt.close(fig)


def tradeoff(table):
    """Planted events found and artifacts accepted, slope rule, gate at -40 mV or none."""
    rows = [(c['id'], v, c) for c in table['sealed'] for v in c['variants']]
    plt.rcParams.update({'font.size': 12})
    fig, axes = plt.subplots(1, 2, figsize=(10, 8.6), sharey=True)
    fig.subplots_adjust(left=.19, right=.97, bottom=.08, top=.86, wspace=.08)
    y = np.arange(len(rows))
    for ax, part, title in zip(axes, ('found', 'artifact_fp'),
                               ('Planted events found (of 576)', 'Accepted artifacts')):
        for gate, color, mark, size, label in (('-40', '#a62f13', 'o', 10, 'gate at −40 mV'),
                                               ('off', '#263f5a', 'D', 5, 'no gate')):
            q = [c['grid'][f'{v}|gate {gate}|window whole|slope'] for _, v, c in rows]
            x = [e['accepted']-e['artifact_fp']-e['other_fp'] if part == 'found' else e[part] for e in q]
            ax.plot(x, y, mark, color=color, ms=size, label=label, ls='none', fillstyle='none' if mark == 'o' else 'full', mew=2)
        ax.set_title(title, loc='left', fontsize=13)
        ax.grid(axis='x', color='#ddd')
        ax.spines[['top', 'right']].set_visible(False)
    axes[0].set_yticks(y, [f"{i}  {v.replace(' gain 1', '').replace('offset', '').replace('gain', '×').strip()} mV"
                           if v.endswith(' gain 1') else f"{i}  {v.split()[1]} mV, ×{v.split()[-1]}" for i, v, _ in rows])
    axes[0].invert_yaxis()
    fig.suptitle('Simulated suite. Slope rule, 64 traces per row, whole-record window', x=.02, ha='left', y=.975)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(.015, .945), ncol=2,
               frameon=False)
    save(fig, 'tradeoff.png')


def example(settings):
    """One trace of condition C6 before and after its lowest offset, with each event's fate."""
    c = [q for q in settings['conditions'] if q['id'] == 'C6'][0]
    offset = min(v['offset_mV'] for v in c['variants'])
    seed = settings['seeds'][0]
    t, v, epoch, _, _ = S.build(seed, c['weak_mV'], c['components'])
    fig, axes = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
    fig.subplots_adjust(left=.08, right=.98, bottom=.1, top=.85, hspace=.32)
    runs = [F.analyze(t, v+b, epoch, 'unaltered', rules=('gate-global',)) for b in (0, offset)]
    moves = F.compare(runs[0][3]['gate-global'], runs[1][3]['gate-global'], 'slope')
    for ax, (tt, y, dv, got), title, side in zip(axes, runs, ('Offset 0', f'Offset {offset:g} mV'), (1, 2)):
        ax.plot(tt, y, color='#444', lw=.8)
        ax.axhline(O.GATE, color='#a62f13', ls='--', lw=1)
        for name, color, mark in (('retained', '#006d6e', 'o'), ('lost', '#a62f13', 'x')):
            at = [r[1]['sample'] if side == 1 else (r[2] or r[1])['sample'] for r in moves if r[0] == name]
            ax.plot(tt[at], y[at], mark, color=color, ms=8, ls='none', mew=2,
                    label=f'{name} ({len(at)})' if side == 2 else None)
        ax.set_title(title, loc='left', fontsize=12)
        ax.set_ylabel('mV')
        ax.spines[['top', 'right']].set_visible(False)
    axes[1].set_xlabel('Time (ms)')
    axes[1].set_xlim(13, 110)
    fig.legend(frameon=False, ncol=2, loc='upper right', bbox_to_anchor=(.985, .935))
    fig.suptitle(f'Simulated, condition C6, seed {seed}. Slope rule with the −40 mV gate (dashed)', x=.02,
                 ha='left', y=.97)
    save(fig, 'events.png')


def main():
    settings = json.loads((OUT/'settings.json').read_text())
    table = json.loads((OUT/'table.json').read_text())
    data = traces(settings, table) | dict(totals=totals(table))
    text = lambda x: json.dumps(x, separators=(',', ':'), allow_nan=False).replace('<', '\\u003c')
    page = Path('suite.in').read_text().replace('CORE', Path('suite_core.js').read_text()).replace('DATA', text(data))
    (OUT/'index.html').write_text(page)
    tradeoff(table)
    example(settings)
    print('page bytes', len(page))


if __name__ == '__main__':
    main()
