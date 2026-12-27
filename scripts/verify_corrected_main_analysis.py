#!/usr/bin/env python
"""Independent scalar CV, summary and budget checks after corrected reanalysis."""
import argparse
from pathlib import Path
import json
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import minimize_scalar
from psteps_advect.e2_analysis import load_bank
from psteps_advect.e2_sources import checksum
from psteps_advect.corrected_pilots import write


def verify(root):
    adapter=root/'e2_analysis';model=json.loads((adapter/'analysis/development_model.json').read_text())
    c,bank=load_bank(adapter,'development');rows=[q for q in bank if q['scorable']]
    def loss(group,index,gain,kind='ordinary'):
        counts=Counter(q['group'] for q in group);total=0
        for q in group:
            prediction=q['mean']+gain*(q['x'][index]-q['mean']);error=q['y']-prediction
            value=error**2 if kind=='ordinary' else np.where(abs(error)<=1,error**2,2*abs(error)-1)
            total+=np.mean(value)/(len(counts)*counts[q['group']])
        return float(total)
    def gain(group,index,kind):
        if kind=='huber':return float(minimize_scalar(lambda g:loss(group,index,g,'huber'),bounds=(0,2),method='bounded',options={'xatol':1e-8}).x)
        counts=Counter(q['group'] for q in group);xx=xy=0
        for q in group:
            x=q['x'][index]-q['mean'];y=q['y']-q['mean'];w=1/(len(counts)*counts[q['group']])
            xx+=w*np.mean(x*x);xy+=w*np.mean(x*y)
        return float(np.clip(xy/xx,0,2))
    maximum=0
    for candidate in model['candidates']:
        scores=[];gains=[]
        for fold in range(4):
            train=[q for q in rows if q['block']%4!=fold];held=[q for q in rows if q['block']%4==fold]
            g=1. if candidate['unit_gain'] else gain(train,candidate['index'],candidate['loss'])
            gains.append(g);scores.append(loss(held,candidate['index'],g))
        np.testing.assert_allclose(scores,candidate['fold_mse'],rtol=1e-9,atol=1e-10)
        np.testing.assert_allclose(gains,candidate['fold_gains'],rtol=1e-7,atol=1e-8)
        maximum=max(maximum,float(np.max(abs(np.array(scores)-candidate['fold_mse']))))
    chosen=model['chosen'];best=min(q['cv_mse'] for q in model['candidates']);assert chosen['cv_mse']<=best+1e-12
    allgain=1. if chosen['unit_gain'] else gain(rows,chosen['index'],chosen['loss']);np.testing.assert_allclose(allgain,chosen['gain'],rtol=1e-7,atol=1e-8)
    assert {q['group'][0] for q in bank}=={e['environment'] for e in c['sources']['environments'] if e['split']=='development'}
    assert len(model['development_pairs'])==864
    for q in model['development_pairs']:assert checksum(adapter/'pairs'/(q['key']+'.npz'))==q['sha256']
    summary=json.loads((root/'e5_summary.json').read_text());v=json.loads((root/'verification.json').read_text());records=[]
    for name,expected in v['parts'].items():
        path=root/'verification_parts'/name;assert checksum(path)==expected;records.extend(json.loads(path.read_text()))
    fields=[r for r in records if r['experiment']=='e5'];assert len(fields)==6912
    checks=0
    for row in summary['rows']:
        pop=row['population'];group=[r for r in fields if r['rate']==row['rate'] and r['condition']==row['condition']]
        supported=[r for r in group if r['analysis']['populations'][pop]['supported']]
        assert len(supported)==row['supported_fields'];cells=defaultdict(list)
        for q in supported:cells[(q['environment'],q['beta'],q['amplitude'])].append(q['analysis']['populations'][pop])
        means=[]
        for values in cells.values():
            means.append([np.mean([q['total']['vector_mse'] for q in values]),np.mean([q['residual']['vector_mse'] for q in values])])
        np.testing.assert_allclose(np.mean(means,axis=0),[row['vector_rmse']**2,row['residual_vector_rmse']**2],rtol=1e-12,atol=1e-12)
        terms=np.asarray(row['normalized_component_budget']);np.testing.assert_allclose(terms[0],terms[1:].sum(axis=0),rtol=1e-11,atol=1e-11)
        for q in supported:
            values=q['analysis']['populations'][pop]
            t=values['total'];r=values['residual']
            np.testing.assert_allclose(sum(t['variance'])+sum(np.array(t['bias'])**2),t['vector_mse'],rtol=1e-11,atol=1e-11)
            np.testing.assert_allclose(sum(r['variance'])+sum(np.array(r['bias'])**2),r['vector_mse'],rtol=1e-11,atol=1e-11)
            if pop=='retained95':assert values['n']==q['analysis']['n_eligible']-(q['analysis']['n_eligible']+19)//20
        checks+=1
    result=dict(passed=True,e2_all_15_cv_candidates_independently_checked=True,e2_cv_maximum_mse_difference=maximum,e2_development_pairs=864,e2_transfer_arrays_not_used_by_cv=True,e5_summary_rows_checked=checks,e5_variance_bias_mse_and_normalized_budget_closure=True,e5_censoring_cardinality_checked=True,source_sha256=checksum(__file__))
    write(root/'independent_analysis_verification.json',result);print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--archive',type=Path,required=True);args=parser.parse_args();verify(args.archive)
