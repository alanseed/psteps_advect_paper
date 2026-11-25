#!/usr/bin/env python3
"""Supplement engineering replay with tighter interval-inversion tolerance."""
from pathlib import Path
import argparse
import json
import numpy as np
from psteps_advect.cases_io import atomic_json
from psteps_advect.lk_response_engineering import ARCHIVE,reconstruct_reference
from psteps_advect.transport_reference import invert_transport
from psteps_advect.synthetic_lk import sample
from psteps_advect.transport_inverse import checksum
from psteps_advect.provenance import ensure_writable


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE);a=p.parse_args()
    ensure_writable(a.archive)
    target=a.archive/'precision_refinement.json'
    if target.exists():raise ValueError('Precision supplement already exists')
    results=[]
    for beta in [2.3,2.7,3.1]:
        job=dict(stage='validation',beta=beta,member=5)
        _,images,tracked,backward,_,_=reconstruct_reference(job)
        yy,xx=np.indices((250,250));grid=np.column_stack([xx.ravel(),yy.ravel()]).astype(float)
        dense,audit_dense=invert_transport(backward,grid+375,tolerance=1e-7)
        sparse,audit_sparse=invert_transport(backward,np.asarray(tracked.xy,float)+375,tolerance=1e-7)
        dense=dense.T.reshape(2,250,250)/.3;sparse=sparse/.3
        discrepancy=np.max(abs(sample(dense,tracked.xy)-sparse),initial=0.)
        output=a.archive/f'strict_truth_b{beta:.1f}.npz'
        np.savez_compressed(output,interval_truth=dense,sparse_truth=sparse,xy=tracked.xy)
        results.append(dict(job=job,dense_audit=audit_dense,sparse_audit=audit_sparse,
                            sampled_grid_vs_sparse_max_m_s=float(discrepancy),output_sha256=checksum(output)))
    atomic_json(target,dict(tolerance_pixels=1e-7,results=results,
        source_sha256=checksum(Path(__file__)),reconstruction_source_sha256=checksum(Path(__file__).parents[1]/'src/psteps_advect/lk_response_engineering.py'),
        meaning='New precision control only; original archived truths are not replaced.'))
    print(json.dumps(results,indent=2),flush=True)

if __name__=='__main__':main()
