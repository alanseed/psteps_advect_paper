#!/usr/bin/env python
"""Paper figure using only the regenerated, audited OK-moment E2 experiment."""
import argparse
import csv
import json
from pathlib import Path
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from psteps_advect.e2_analysis import grid_variogram
from psteps_advect.e2_numerics import smooth
from psteps_advect.e2_sources import checksum
from psteps_advect.spatial_structure import EDGES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root, output = args.archive, args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    if any(output.with_suffix('.'+ext).exists() for ext in ['pdf','png']):
        raise ValueError('Use a new figure destination to preserve existing artifacts')
    experiment = json.loads((root/'experiment.json').read_text())
    audit = json.loads((root/'verification.json').read_text())
    assert audit['passed'] and audit['experiment_sha256'] == checksum(root/'experiment.json')
    model = json.loads((root/'analysis/development_model.json').read_text())
    summary = json.loads((root/'analysis/summary.json').read_text())
    fields = json.loads((root/'analysis/per_field_scores.json').read_text())
    transfer = {e['environment'] for e in experiment['sources']['environments'] if e['split']=='transfer'}
    amplitude = min(experiment['amplitudes'], key=lambda a: abs(a-1.))
    selected = [r for r in fields if r['environment'] in transfer and r['beta']==2.7
                and r['amplitude']==amplitude and 'gaussian8_curves' in r]
    dense, sparse, payloads = [], [], {}
    for r in selected:
        path = root/'pairs'/(r['key']+'.npz')
        record = json.loads(path.with_suffix('.json').read_text())
        payloads[r['key']] = checksum(path)
        assert payloads[r['key']] == record['payload_sha256']
        variance = np.asarray(r['variance_truth'])
        with np.load(path, allow_pickle=False) as z:
            truth = z['interval_velocity']
            filtered, valid = smooth(truth, 8.)
            matched = truth.copy(); matched[:,~valid] = np.nan
            curves = [grid_variogram(a)[0] for a in [matched, filtered, filtered-matched]]
        dense.append(np.mean(np.array(curves)/variance[None,:,None], axis=1))
        sparse.append(np.mean(np.array([r['gaussian8_curves'][k] for k in ['t','y','p']],dtype=float)
                              /variance[None,:,None], axis=1))
    dense, sparse = np.asarray(dense), np.asarray(sparse)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        medians = [np.nanmedian(a,axis=0) for a in [dense,sparse]]
    counts = [np.isfinite(a).sum(axis=0) for a in [dense,sparse]]
    widths = experiment['widths']
    scores = {}
    for unit in [True,False]:
        candidates = [r for r in model['candidates'] if r['loss']=='ordinary' and r['unit_gain']==unit]
        scores[unit] = [next(r['cv_mse'] for r in candidates if r['width']==w) for w in widths]
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig, axes = plt.subplots(1,3,figsize=(10.8,3.3),layout='constrained')
    ax = axes[0]
    ax.plot(widths,scores[True],'o-',color='black',label='Unit gain')
    ax.plot(widths,scores[False],'s--',color='.5',label='Fitted gain')
    ax.axvline(8,color='.8',lw=1,zorder=0)
    ax.set(xlabel='Gaussian standard deviation (km)',ylabel='LK prediction MSE ((m/s)²)',
           xticks=widths,title='(a) Response selection')
    ax.legend(frameon=False,fontsize=8)
    h = (EDGES[:-1]+EDGES[1:])/2
    labels = [('Truth','Filtered truth','Difference'),('Truth','LK estimates','Filtered truth')]
    rows = []
    for panel, ax, curves, count, names, title in zip(
            ['b','c'],axes[1:],medians,counts,labels,
            ['(b) Grid response, beta = 2.7','(c) Matched LK locations']):
        for series, n, label, style in zip(curves,count,names,['-','--',':']):
            ax.plot(h,series,style,color='black',lw=1.5,label=label)
            rows.extend(dict(panel=panel,series=label,separation_km=float(x),
                             normalized_semivariance=float(y),fields=int(k)) for x,y,k in zip(h,series,n))
        ax.set(xscale='log',yscale='log',xlim=(5,100),xlabel='Separation (km)',
               ylabel='Semivariance / truth variance',title=title)
        ax.legend(frameon=False,fontsize=8,loc='lower right')
    for ext in ['pdf','png']:
        fig.savefig(output.with_suffix('.'+ext),dpi=400)
    plt.close(fig)
    with output.with_name(output.name+'_curves.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    chosen=model['chosen']
    caption=(
        'Gaussian response selection and distortion using synthetic advection based on observed OK-grid moments. '
        'Prescribed component means are (-0.1, 1.7) m/s; component SDs are 0.7, 1.1 and 1.9 m/s. '
        '(a) Four-fold development cross-validation prediction MSE on identical accepted LK locations for '
        'unit-gain and ordinary-loss fitted non-DC-gain Gaussian responses. The design uses three development '
        'rainfall environments, beta 2.3/2.7/3.1 and all three SD settings, with 32 independent blocks per environment. '
        f'The selected model has width {chosen["width"]:g} km, gain {chosen["gain"]:.4f} and {chosen["loss"]} loss. '
        f'(b,c) Median component-normalized semivariograms across {len(selected)} supported held-out fields '
        'at beta 2.7 and component SD 1.1 m/s. Components are divided by their own full-grid interval-truth '
        'variance and averaged before taking field medians. (b) Interval truth, unit-gain Gaussian8-filtered '
        'truth and their difference use identical complete-kernel grid support. Filtering uses a finite '
        'four-sigma kernel, without wrapping or variance renormalization; variograms use ordinary non-wrapping pairs. '
        '(c) Truth, LK and unit-gain Gaussian8 predictions use the same accepted common-support locations, '
        'at least 20 vectors per field and 30 pairs per separation bin. Bin-specific field counts accompany '
        'the curves. Panels (b,c) use the same supported field set; unsupported planned fields are retained '
        'in the experiment ledger. Curves are descriptive; formal support is assessed separately within each '
        'environment/beta/SD condition. Independently aggregated medians need not satisfy additive identities. '
        'Rainfall evolves by advection alone. These results assess an effective LK response for the tested '
        'reconstructed-motion settings, not unique physical-kernel identification.')
    output.with_name(output.name+'_caption.txt').write_text(caption+'\n')
    provenance=dict(archive=str(root),figure_source_sha256=checksum(__file__),
        input_sha256={name:checksum(root/name) for name in ['experiment.json','verification.json',
            'analysis/development_model.json','analysis/summary.json','analysis/per_field_scores.json']},
        payload_sha256=payloads,selected_fields=len(selected),
        sparse_bin_field_counts=counts[1].tolist(),dense_bin_field_counts=counts[0].tolist(),
        motion_means_m_s=experiment['sources']['mean_velocity_m_s'],
        component_sd_levels_m_s=experiment['sources']['component_sd_levels_m_s'],
        selected_model=chosen,vector_outcome=summary['vector_outcome'])
    output.with_name(output.name+'_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps(dict(output=str(output),selected_fields=len(selected),selected_model=chosen),indent=2))


if __name__ == '__main__':
    main()
