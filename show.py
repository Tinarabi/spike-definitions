"""Draw origins/offset.png and build origins/index.html from the saved view."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from origins import CLASSES, GATE, OUT, SLOPE, VOLTAGE


def figure(view):
    trace = view['traces'][0]
    before, after = (trace['states'][b]['A'] for b in ('0', '15'))
    done = CLASSES.index('accepted')
    gained = [next(i for i, (p, q) in enumerate(zip(before, after)) if p[k] != done and q[k] == done) for k in (2, 0)]
    navy, green, red = '#263f5a', '#006d6e', '#a62f13'
    plt.rcParams.update({'font.size': 12})
    fig, axes = plt.subplots(2, 2, figsize=(11, 6), sharex='col', sharey='row')
    fig.subplots_adjust(left=.075, right=.975, bottom=.1, top=.9, hspace=.12, wspace=.08)
    title = ['Slope rule gains this peak.\nIt was below the −40 mV candidate gate.',
             'Voltage rule gains this peak.\nIt was a candidate, but stayed below −15 mV.']
    for j, i in enumerate(gained):
        e = trace['events'][i]
        x = e['first_ms']+np.arange(len(e['raw']))*trace['step_ms']-e['peak_ms']
        v, s = np.array(e['raw']), np.array(e['slope'])
        a, b = axes[:, j]
        a.plot(x, v, color=navy, lw=1.6)
        a.plot(x, v+15, color=navy, lw=1.6, ls=(0, (4, 1.5)))
        a.axhline(GATE, color=navy, lw=1, ls=':')
        a.axhline(VOLTAGE, color=green, lw=1.2, ls=':')
        b.plot(x, s, color=navy, lw=1.6)
        b.plot(x, s, color='#f0b48f', lw=4.5, alpha=.55, zorder=1)
        b.axhline(SLOPE, color=red, lw=1.2, ls=':')
        if j == 0:
            b.plot(after[i][3]-e['peak_ms'], SLOPE, 'o', color=red, ms=8, zorder=4)
        else:
            a.plot(after[i][1]-e['peak_ms'], VOLTAGE, 'o', color=green, ms=8, zorder=4)
        a.set_title(title[j], loc='left', fontsize=12.5, color=red if j == 0 else green)
        a.set(xlim=(-2, 1.5), ylim=(-72, 8), xticks=np.arange(-1.5, 1.6, .5))
        b.set(ylim=(-150, 150), xlabel=f"Time from the peak at {e['peak_ms']:.1f} ms (ms)")
        for ax in (a, b):
            ax.spines[['top', 'right']].set_visible(False)
    a, b = axes[:, 0]
    a.text(-1.95, GATE+1.5, 'candidate gate, −40 mV', color=navy, fontsize=10.5)
    a.text(-1.95, VOLTAGE+1.5, 'voltage threshold, −15 mV', color=green, fontsize=10.5)
    a.text(1.48, -48.5, '+15 mV', color=navy, ha='right', fontsize=10.5)
    a.text(1.48, -63.5, 'original', color=navy, ha='right', fontsize=10.5)
    b.text(-1.95, SLOPE+6, 'slope threshold, 30 mV/ms', color=red, fontsize=10.5)
    b.text(1.48, -60, 'both slopes coincide', color=navy, ha='right', fontsize=10.5)
    a.set_ylabel('Voltage (mV)')
    b.set_ylabel('Slope (mV/ms)')
    fig.savefig(OUT/'offset.png', dpi=140, metadata={'Software': None})
    plt.close(fig)


def page(view):
    text, mark = Path('origins.in').read_text(encoding='utf8'), '/*VIEW*/null'
    if text.count(mark) != 1:
        raise ValueError('template needs one data mark')
    (OUT/'index.html').write_text(text.replace(mark, json.dumps(view, separators=(',', ':'))), encoding='utf8')


if __name__ == '__main__':
    view = json.loads((OUT/'view.json').read_text())
    figure(view)
    page(view)
