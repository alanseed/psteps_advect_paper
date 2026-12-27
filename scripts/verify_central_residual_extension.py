"""Independent field-cohort and cell-weight reconstruction for the125km fit."""
import argparse
import json
from pathlib import Path
import shutil
import numpy as np
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write


def verify(out):
    c=json.loads((out/'experiment.json').read_text());parent=Path(c['parent']);source=json.loads((parent/'experiment.json').read_text());s=json.loads((parent/'summary.json').read_text())
    edges=np.asarray(s['lag_edges_km']);old=(edges[:-1]>=20)&(edges[1:]<=100);extended=(edges[:-1]>=20)&(edges[1:]<=125)
    raw=np.full((6,32,6,3,2,2,len(edges)-1),np.nan)
    for job in source['jobs']:
        with np.load(parent/'blocks'/(job['block_id']+'.npz')) as z:
            motions=sorted({(q['beta'],q['amplitude']) for q in job['inputs']})
            for i,q in enumerate(job['inputs']):raw[job['environment'],job['block'],motions.index((q['beta'],q['amplitude'])),['slow','median','fast'].index(q['rate']),['transport','evolving'].index(q['condition'])]=z['curves'][i,2]
    def rebuild(mask,ri,ci,draw=None):
        cells=[];n=0
        for e in range(6):
            blocks=np.arange(32) if draw is None else draw[e]
            for m in range(6):
                values=raw[e,blocks,m,ri,ci][...,mask]
                keep=np.isfinite(values).all(axis=(1,2));n+=int(keep.sum())
                if keep.any():cells.append(values[keep].mean(axis=0))
        return np.mean(cells,axis=0),n,len(cells)
    with np.load(out/'cohort_curves.npz') as z:
        counts=[]
        for ri in range(3):
            for ci in range(2):
                old_mean,_,_=rebuild(old,ri,ci);np.testing.assert_allclose(old_mean,np.asarray(s['fixed_cohort_mean'],float)[ri,ci,2][:,old],rtol=1e-12,atol=1e-12)
                mean,n,ncells=rebuild(extended,ri,ci);np.testing.assert_allclose(mean,z['mean'][ri,ci][:,extended],rtol=1e-12,atol=1e-12)
                counts.append(dict(rate=ri,condition=ci,fields=n,cells=ncells))
                for k in [0,999]:
                    mean,_,_=rebuild(extended,ri,ci,z['draws'][k]);np.testing.assert_allclose(mean,z['bootstrap'][k,ri,ci][:,extended],rtol=1e-12,atol=1e-12)
    write(out/'cohort_verification.json',dict(passed=True,old_fixed_cohort_matches_sealed_parent=True,extended_mean_matches_independent_cell_loop=True,
        first_last_paired_bootstrap_reproduced=True,cell_counts=counts,source_sha256=checksum(__file__)))
    shutil.copyfile(__file__,out/'cohort_verification_source.py');print('Independent cohort means and paired bootstrap reconstruction passed',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();verify(args.output)
