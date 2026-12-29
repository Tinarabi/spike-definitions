"""Read local, deidentified NWB data or blinded manual labels."""
import argparse
import csv
from hashlib import file_digest
import json
from pathlib import Path
import numpy as np
from spikes import load,match,extract


def labels(path):
    groups={2:[],3:[],4:[]}
    with path.open() as stream:
        r=csv.DictReader(stream)
        if r.fieldnames!=['sweep','peak_ms']:
            raise ValueError('Expected sweep,peak_ms')
        for row in r:
            key=int(row['sweep'])
            t=float(row['peak_ms'])
            if key not in groups or not 13<=t<110 or t in groups[key]:
                raise ValueError('Check sweep, analysis window and duplicates')
            groups[key].append(t)
    if not all(groups.values()):
        raise ValueError('Incomplete annotations')
    results=json.loads(Path('results.json').read_text())
    for s in results[:3]:
        for rule in ('voltage','slope'):
            print(s['sweep'],rule,match(groups[s['sweep']],s[rule]['times_ms']))


def process(path):
    manifest=json.loads(path.read_text())
    file=path.parent/manifest['file']
    if (file.suffix.lower()!='.nwb' or file.stat().st_size>2_000_000_000 or
        not all(manifest.get(k) for k in ('citation','version','terms','specimen'))):
        raise ValueError('Check file and provenance')
    with file.open('rb') as raw:
        if file_digest(raw,'sha256').hexdigest()!=manifest['sha256']:
            raise ValueError('Checksum mismatch')
    out={}
    for row in manifest['sweeps']:
        key=str(row['id'])
        if key in out:
            raise ValueError('Duplicate sweep')
        t,v,i=load(file,row['response'],row['stimulus'])
        start,end=row['epoch_ms']
        inside=(t>=start)&(t<end)
        if not inside.any() or not (t<start).any() or np.isclose(np.median(i[inside]),np.median(i[t<start])):
            raise ValueError('Expected current step relative to baseline')
        peaks=extract(t,v,(start,end))['peaks']
        out[key]=dict(start_ms=t[0],step_ms=t[1]-t[0],samples=len(t),peaks=peaks)
    print(json.dumps(dict(manifest=manifest,results=out),indent=2,allow_nan=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('kind',choices=['labels','nwb'])
    parser.add_argument('path',type=Path)
    args=parser.parse_args()
    (labels if args.kind=='labels' else process)(args.path)
