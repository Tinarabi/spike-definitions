"""Generate offline benchmark and blinded annotation sheet."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from spikes import extract, fixture, match

RULES=('voltage','slope')
PRESETS=[(-15,30),(-28,30),(-15,18),(-28,18)]


def analyze(sweep,factor=1,sigma=.06,voltage=-15,slope=30):
    t,v,epoch,truth=fixture(sweep)
    r=extract(t,v,epoch,voltage,slope,sigma,factor)
    peaks=r['peaks']
    result=dict(specimen='synthetic-A',sweep=sweep,stimulus_ms=epoch,sampling_khz=40/factor,
                sigma_ms=sigma,threshold_mv=voltage,threshold_mv_per_ms=slope,peaks=peaks)
    for rule in RULES:
        found=[p for p in peaks if p[rule]]
        pred=[p['peak_ms'] for p in found]
        pairs,missing,extra=match(truth,pred)
        onsets=[p[rule]['onset_ms'] for p in found]
        result[rule]=dict(times_ms=pred,isi_ms=np.diff(onsets).tolist(),pairs_ms=pairs,
                          missing_ms=missing,extra_ms=extra)
    a,b=[result[rule]['times_ms'] for rule in RULES]
    result['agreement_ms'],result['voltage_only_ms'],result['slope_only_ms']=match(a,b)
    return result,r


def draw(index,data,r):
    t,v,_,_=fixture(data['sweep'])
    fig,axes=plt.subplots(2,2,figsize=(10,5),sharex='col',sharey='row',width_ratios=[2,1])
    fig.subplots_adjust(left=.085,right=.97,bottom=.14,top=.81,hspace=.12,wspace=.06)
    green,red,navy='#006d6e','#a62f13','#263f5a'
    focus=next((p for p in r['peaks'] if bool(p['voltage'])!=bool(p['slope'])),r['peaks'][0])
    x=focus['peak_ms']
    fig.text(.085,.91,'Simulated sweep 2    /    Peak agreement and onset',fontsize=17,color=navy)
    fig.text(.085,.846,f"Voltage ≥ {data['threshold_mv']} mV",color=green)
    fig.text(.34,.846,f"Slope ≥ {data['threshold_mv_per_ms']} mV/ms",color=red)
    fig.text(.70,.846,f"Zoom near {x:.2f} ms",color=navy)
    for j in (0,1):
        a,b=axes[:,j]
        a.plot(t,v,color=navy,lw=1)
        b.plot(t,r['dv'],color=navy,lw=1)
        a.axhline(data['threshold_mv'],color=green,ls='--')
        b.axhline(data['threshold_mv_per_ms'],color=red,ls=':')
        for p in r['peaks']:
            if p['voltage']:
                a.scatter(p['voltage']['onset_ms'],p['voltage']['mv'],marker='o',color=green,zorder=3)
            if p['slope']:
                b.scatter(p['slope']['onset_ms'],data['threshold_mv_per_ms'],marker='^',color=red,zorder=3)
        for ax in (a,b):
            ax.spines[['right','top']].set_visible(False)
            if not j:
                ax.axvspan(x-3,x+2,color='#f7debd',alpha=.6)
                ax.set_xlim(13,110)
            else:
                ax.set_xlim(x-3,x+2)
        b.set_xlabel('Time (ms)')
    axes[0,0].set_ylabel('Raw voltage (mV)')
    axes[1,0].set_ylabel('Slope (mV/ms)')
    axes[1,0].set_ylim(-280,280)
    fig.savefig(f'compare{index}.png',dpi=140)
    plt.close(fig)


def run():
    views=[]
    for i,(v,d) in enumerate(PRESETS):
        s,r=analyze(2,voltage=v,slope=d)
        draw(i,s,r)
        views.append(s)
    rows=[]
    for factor,sigma in [(1,.06),(2,.06),(4,.06),(1,.15),(4,.15),(1,.35)]:
        for sweep in (2,3,4):
            s,_=analyze(sweep,factor,sigma)
            rows.append(s)
            print(factor,sigma,sweep,[(len(s[k]['times_ms']),len(s[k]['missing_ms'])) for k in RULES])
    Path('results.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    Path('index.html').write_text(Path('view.in').read_text().replace('VIEWS',json.dumps(views)))
    out=Path('blind')
    out.mkdir(exist_ok=True)
    with (out/'sheet.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['sweep','peak_ms'])
        for sweep in (2,3,4):
            writer.writerow([sweep,''])
            t,y,*_=fixture(sweep)
            np.savetxt(out/f'trace{sweep}.csv',np.c_[t,y],delimiter=',',header='time_ms,voltage_mv',comments='',fmt='%.6f')


if __name__=='__main__':
    run()
