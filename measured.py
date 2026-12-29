"""Reproduce the fixed Allen mouse Patch-seq comparison on a local NWB file."""
from hashlib import file_digest
import json
from pathlib import Path
import sys
import numpy as np
from spikes import load,extract,match

DIGEST='ba152616869854520ea66a3356d5b328f597e972290760e376214ec8fc7eaea9'


def analyze(path):
    if path.stat().st_size!=19842547:
        raise ValueError('Wrong asset size')
    with path.open('rb') as f:
        if file_digest(f,'sha256').hexdigest()!=DIGEST:
            raise ValueError('Wrong asset checksum')
    data=dict(source='Allen Institute for Brain Science (2022), DANDI 000020 draft',
              license='CC BY 4.0',asset='293b402c-2217-4611-8e68-b66a6b7be3a1',
              specimen='sub-1001658958',session='1003321768',sha256=DIGEST,
              threshold_mv=-15,threshold_mv_per_ms=30,sigma_ms=.06,sweeps=[])
    for sweep in (20,21,22):
        resp=f'acquisition/data_{sweep:05}_AD0'
        stim=f'stimulus/presentation/data_{sweep:05}_DA0'
        t,v,i=load(path,resp,stim)
        start=t[0]
        t=np.round(t-start,7)
        changes=np.flatnonzero(np.diff(i))+1
        if not np.array_equal(changes,[2250,2751,30000,80000]):
            raise ValueError('Unexpected current step')
        epoch=t[changes[-2:]]
        r=extract(t,v,epoch)
        row=dict(sweep=sweep,response=resp,stimulus=stim,epoch_ms=epoch.tolist(),
                 start_nwb_s=start/1000,step_ms=t[1],samples=len(v),
                 current_pa=i[30000],peaks=r['peaks'])
        for key in ('voltage','slope'):
            peaks=[p for p in r['peaks'] if p[key]]
            row[key]=dict(times_ms=[p['peak_ms'] for p in peaks],
                          isi_ms=np.diff([p[key]['onset_ms'] for p in peaks]).tolist())
        pairs,va,sa=match(row['voltage']['times_ms'],row['slope']['times_ms'])
        delta=[p['voltage']['onset_ms']-p['slope']['onset_ms'] for p in r['peaks']
               if p['voltage'] and p['slope']]
        row.update(agreement_ms=pairs,voltage_only_ms=va,slope_only_ms=sa,
                   median_lag_ms=np.median(delta) if delta else None)
        data['sweeps'].append(row)
        print(sweep,row['current_pa'],len(pairs),len(va),len(sa),row['median_lag_ms'])
    return data


if __name__=='__main__':
    Path('measured.json').write_text(json.dumps(analyze(Path(sys.argv[1])),indent=2,allow_nan=False)+'\n')
