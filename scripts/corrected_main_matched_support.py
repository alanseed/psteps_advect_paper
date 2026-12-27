#!/usr/bin/env python
"""Exact t0-coordinate control/evolving support sensitivity for full E5."""
import argparse
from pathlib import Path
import json
import numpy as np
from psteps_advect.corrected_pilots import vector_stats,write
from psteps_advect.e2_sources import checksum


def analyse(root):
    c=json.loads((root/'experiment.json').read_text());assert json.loads((root/'verification.json').read_text())['passed']
    fields=[]
    for job in c['jobs']:
        for source in job['e5_inputs']:
            for rate in c['rates']:
                arrays=[]
                for condition in ['transport','evolving']:
                    with np.load(root/'pairs/e5'/f'{source["key"]}_{rate}_{condition}.npz') as z:
                        use=z['gaussian8_eligible'];arrays.append((z['xy'][use],z['velocity_m_s'][use],z['predictions'][0,use]))
                a,b=arrays;lookup={tuple(xy):i for i,xy in enumerate(b[0])};pairs=[(i,lookup[tuple(xy)]) for i,xy in enumerate(a[0]) if tuple(xy) in lookup]
                i,j=np.array(pairs,int).reshape(-1,2).T
                np.testing.assert_array_equal(a[0][i],b[0][j]);np.testing.assert_allclose(a[2][i],b[2][j],rtol=0,atol=1e-12)
                fields.append(dict(block_id=job['block_id'],environment=job['environment'],beta=source['beta'],amplitude=source['amplitude'],rate=rate,n=len(i),
                    transport=vector_stats(a[1][i]-a[2][i]),evolving=vector_stats(b[1][j]-b[2][j])))
        if job['block']==31:print('Matched-support environment',job['environment'],'complete',flush=True)
    summary=[]
    for rate in c['rates']:
        rows=[q for q in fields if q['rate']==rate and q['n']>=20]
        cells={}
        for q in rows:cells.setdefault((q['environment'],q['beta'],q['amplitude']),[]).append(q)
        values=np.array([np.mean([[q['transport']['vector_mse'],q['evolving']['vector_mse']] for q in cell],axis=0) for cell in cells.values()])
        summary.append(dict(rate=rate,fields=1152,matched_supported_fields=len(rows),supported_cells=len(cells),
            transport_vector_rmse=float(np.sqrt(values[:,0].mean())) if len(values) else None,evolving_vector_rmse=float(np.sqrt(values[:,1].mean())) if len(values) else None))
    write(root/'e5_matched_support.json',dict(rows=summary,fields=fields,minimum_vectors=20,source_sha256=checksum(__file__),note='Identical t0 detector coordinates and common eligibility; selected feature population, not a replacement for ordinary errors or proof of persistent physical feature identity. Truth at matched coordinates checked identical.'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);args=parser.parse_args();analyse(args.archive)
