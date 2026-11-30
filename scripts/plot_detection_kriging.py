#!/usr/bin/env python
"""Readback checks and figures for the frozen kriging comparison."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def checksum(path):return sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--figures',type=Path,required=True)
    args=parser.parse_args();p=args.archive
    config=json.loads((p/'experiment.json').read_text());state=json.loads((p/'execution.json').read_text())
    assert checksum(p/'experiment.json')==state['config_sha256']
    for path,expected in state['sources'].items():assert checksum(Path(path))==expected
    for path,expected in config['model_sources'].items():assert checksum(Path(path))==expected
    parent=Path(config['parent']);assert checksum(parent/'acceptance.json')==config['parent_acceptance_sha256']
    rows=[]
    for source in config['inputs']:
        assert checksum(Path(source['path']))==source['sha256']
        path=p/'members'/f'{source["member"]:03d}.npz';record=json.loads(path.with_suffix('.json').read_text())
        assert checksum(path)==record['sha256']
        with np.load(path) as z,np.load(source['path']) as original:
            np.testing.assert_array_equal(z['evaluation_xy'],original['evaluation_xy'])
            np.testing.assert_array_equal(z['evaluation_truth_m_s'],original['evaluation_truth_m_s'])
            truth=z['evaluation_truth_m_s'];interior=(z['evaluation_clearance_pixels']>=40).all(axis=1)
            for r in record['rows']:
                prefix=r['model']+'__'+r['condition']+'__'
                error=z[prefix+'prediction_m_s']-truth
                oracle=z[prefix+'oracle_prediction_m_s']-truth
                gap=original[r['condition']+'__grid_gap']
                for key,values in [('grid',error),('gaps',error[gap]),('grid40',error[interior]),('oracle',oracle)]:
                    actual=float(np.sqrt(np.mean(np.sum(values**2,axis=1))))
                    assert abs(actual-r[key]['rmse_m_s'])<1e-12
        rows.extend(record['rows'])
    summary=json.loads((p/'summary.json').read_text())['conditions']
    for r in summary:
        group=[x for x in rows if x['model']==r['model'] and x['condition']==r['condition']]
        for key in ['grid','gaps','grid40','oracle']:
            assert abs(np.mean([x[key]['rmse_m_s'] for x in group])-r[key+'_rmse_m_s'])<1e-12
    args.figures.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    lookup={(r['model'],r['condition']):r for r in summary}
    methods=['IDW','Archived\nMatérn','Observed-component\nMatérn']
    baseline_idw=lookup['archived_reconstruction','baseline']['idw_rmse_m_s']
    union_idw=lookup['archived_reconstruction','union_all']['idw_rmse_m_s']
    baseline=[baseline_idw]+[lookup[m,'baseline']['grid_rmse_m_s'] for m in config['models']]
    union=[union_idw]+[lookup[m,'union_all']['grid_rmse_m_s'] for m in config['models']]
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.5),layout='constrained')
    x=np.arange(3)
    axes[0].bar(x-.18,baseline,width=.35,color='#777777',label='Original detections')
    axes[0].bar(x+.18,union,width=.35,color='#0072B2',label='Original + all detectors')
    axes[0].set(xticks=x,xticklabels=methods,ylabel='Fixed-rain-grid vector RMSE (m/s)')
    axes[0].set_ylim(0,.76)
    axes[0].legend(frameon=False,fontsize=9,loc='upper center')
    names=['union_dbr_t1_d10','union_binary_t1','union_binary_all','union_all']
    labels=['Original + enhanced 1 / 10','Original + binary 1','Original + all binary','Original + all detectors']
    y=np.arange(len(names))
    for model,offset,color,label in [('archived_reconstruction',-.12,'#D55E00','Archived Matérn'),('observed_component_fits',.12,'#0072B2','Observed-component Matérn')]:
        delta=np.array([lookup[model,n]['grid_change_m_s'] for n in names])
        interval=np.array([lookup[model,n]['grid_change_ci95'] for n in names])
        axes[1].errorbar(delta,y+offset,xerr=np.array([delta-interval[:,0],interval[:,1]-delta]),fmt='o',color=color,capsize=3,label=label)
    axes[1].axvline(0,color='#999999',linestyle='--',linewidth=.8)
    axes[1].set(yticks=y,yticklabels=labels,xlabel='Paired reconstruction RMSE change (m/s)')
    axes[1].invert_yaxis();axes[1].legend(frameon=False,fontsize=8,loc='center left',bbox_to_anchor=(.02,.50))
    for suffix in ['png','pdf']:fig.savefig(args.figures/f'detection_kriging_comparison.{suffix}',dpi=200)
    plt.close(fig)
    shutil.copyfile(__file__,p/'readback_plot_source.py')
    (p/'readback_verification.json').write_text(json.dumps(dict(passed=True,all_grid_gap_interior_oracle_metrics_verified=True,
        member_results=len(rows),source_and_parent_hashes_verified=True),indent=2)+'\n')
    print('Readback passed:',len(rows),'member/model/condition results')


if __name__=='__main__':main()
