#!/usr/bin/env python
"""Audit the completed inverse sweep and present held-out recovery separately."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from psteps_advect.lk_inverse import ARCHIVE, ROOT, BINS, jobs, job_key
from psteps_advect.spatial_structure import EDGES
from psteps_advect.cases_io import atomic_json
from psteps_advect.provenance import ensure_writable
from psteps_advect.lk_variograms import clean


def direct_structure(xy, velocity):
    """Independent direct index-pair calculation, without the production kernel."""
    xy=np.asarray(xy,dtype=np.float64);velocity=np.asarray(velocity,dtype=np.float64)
    n=len(xy);result=np.full(len(EDGES)-1,np.nan)
    if n<20:return result
    first,second=np.triu_indices(n,1)
    distances=np.sqrt(np.sum((xy[first]-xy[second])**2,axis=1))
    counts=np.histogram(distances,EDGES)[0];components=[]
    for c in range(2):
        sd=np.sqrt(np.mean((velocity[:,c]-np.mean(velocity[:,c]))**2))
        if sd==0:return result
        increments=((velocity[first,c]-velocity[second,c])/sd)**2
        sums=np.histogram(distances,EDGES,weights=increments)[0]
        components.append(np.divide(sums,counts,out=result.copy(),where=counts>=30))
    return np.mean(components,axis=0)


def main(archive):
    ensure_writable(archive)
    c=json.loads((archive/'experiment.json').read_text());s=json.loads((archive/'summary.json').read_text())
    status=json.loads((archive/'status.json').read_text());assert status['status']=='complete' and not c['engineering_smoke']
    inventory=jobs(c);assert len(inventory)==162
    assert len(list((archive/'trials').glob('*.npz')))==len(inventory)
    assert len(list((archive/'trials').glob('*.json')))==len(inventory)
    samples=defaultdict(list);seed_map={};outcomes=Counter();truth_exclusions=0;trial_hashes={};max_difference=0.
    factor=c['base']['model']['generator']['timestep']/c['base']['domain']['p_size']
    pixel_km=c['base']['domain']['p_size']/1000
    for job in inventory:
        key=job_key(job);path=archive/'trials'/f'{key}.npz';meta=json.loads(path.with_suffix('.json').read_text())
        checksum=sha256(path.read_bytes()).hexdigest();assert checksum==meta['sha256'] and job==meta['job']
        trial_hashes[key]=checksum
        with np.load(path,allow_pickle=False) as z:
            r=json.loads(str(z['report_json']));assert r==meta['report']
            keep=~z['outlier_mask'];xy=z['xy'][keep]*pixel_km;velocity=z['uv'][keep]/factor
            independent=direct_structure(xy,velocity)
            np.testing.assert_allclose(independent,z['s2'],rtol=1e-6,atol=1e-8,equal_nan=True)
            max_difference=max(max_difference,float(np.nanmax(abs(independent-z['s2']))))
            assert np.isfinite(independent[BINS]).all()
            assert abs(r['actual_chi30']-job['chi30'])<1e-12
            expected=np.random.SeedSequence([c['master_seed'],0 if job['stage']=='calibration' else 1,job['member']]).generate_state(2).tolist()
            assert r['seeds']==expected
            seed_map[job['stage'],job['member']]=tuple(expected)
            outcomes[r['outcome']]+=1;truth_exclusions+=r['nonconverged_transport_truth']
            samples[job['stage'],job['stratum'],job['beta']].append(z['s2'].copy())
    assert set(v for (stage,_),v in seed_map.items() if stage=='calibration').isdisjoint(
        v for (stage,_),v in seed_map.items() if stage=='validation')
    beta=np.asarray(c['beta_grid']);target=np.asarray(c['observed_target'],float)
    with np.load(archive/'forward_curves.npz') as z:
        for label in c['chi30_targets']:
            mean=np.array([np.mean(samples['calibration',label,b],axis=0) for b in beta])
            np.testing.assert_allclose(mean,z[label+'_curves'],rtol=1e-10,atol=1e-10,equal_nan=True)
            # Independent dense-grid minimisation checks the analytic bracket solver.
            x=np.linspace(beta[0],beta[-1],12001);log_mean=np.log(mean[:,BINS])
            interp=np.column_stack([np.interp(x,beta,log_mean[:,b]) for b in range(log_mean.shape[1])])
            loss=np.mean((interp-np.log(target[BINS]))**2,axis=1)
            fit=next(p['fit'] for p in s['conditional_fits'] if p['stratum']==label)
            assert abs(x[np.argmin(loss)]-fit['beta'])<=.000101
            assert abs(np.min(loss)-fit['loss'])<1e-7
    rows=[];observed=[]
    for label in c['chi30_targets']:
        v=[r for r in s['validation'] if r['stratum']==label];errors=np.array([r['error'] for r in v])
        rows.append(dict(stratum=label,bias=float(errors.mean()),mae=float(abs(errors).mean()),rmse=float(np.sqrt(np.mean(errors**2))),
            boundary_ensemble_fits=sum(r['ensemble_fit']['boundary'] for r in v),
            cases=[dict(true_beta=r['true_beta'],estimated_beta=r['ensemble_fit']['beta'],error=r['error']) for r in v]))
        p=next(r for r in s['conditional_fits'] if r['stratum']==label)
        boot=next(r for r in s['bootstrap_forward_mc'] if r['stratum']==label)
        draws=np.array([v for v in boot['beta_estimates'] if v is not None]);q=np.quantile(draws,[.025,.5,.975])
        observed.append(dict(stratum=label,chi30=p['chi30'],beta=p['fit']['beta'],log_rmse=p['fit']['log_rmse'],
            boundary=p['fit']['boundary'],forward_mc_quantiles=q,
            boundary_mc_fraction=float(np.mean((draws<=beta[0]+1e-6)|(draws>=beta[-1]-1e-6))),
            unavailable_bootstraps=boot['unavailable_resamples']))
    errors=np.array([r['error'] for r in s['validation']])
    audit=dict(status='passed',trials=len(inventory),calibration_pairs=126,validation_pairs=36,
        outcomes=dict(outcomes),all_fixed_bins_supported=True,maximum_recomputed_s2_difference=max_difference,
        independent_q2_precision='Direct float64 accumulation compared at rtol1e-6/atol1e-8 against native float32 component standardisation',
        source_checksums=trial_hashes,exact_temporal_targets=True,paired_seeds_verified=True,validation_seeds_disjoint=True,
        nonconverged_sampled_transport_references=truth_exclusions,analytic_fit_checked_against_dense_grid=True)
    result=dict(observed_conditional_fits=observed,validation_by_stratum=rows,
        validation_overall=dict(bias=float(errors.mean()),mae=float(abs(errors).mean()),rmse=float(np.sqrt(np.mean(errors**2)))),
        interpretation='Poor held-out recovery under this finite-ensemble conditional protocol; not proof of structural non-identifiability.')
    atomic_json(archive/'review_verification.json',clean(audit));atomic_json(archive/'review_findings.json',clean(result))
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,axes=plt.subplots(1,3,figsize=(7.1,2.8),sharex=True,sharey=True,layout='constrained')
    for ax,(label,chi) in zip(axes,c['chi30_targets'].items()):
        v=sorted([r for r in s['validation'] if r['stratum']==label],key=lambda r:r['true_beta'])
        ax.plot([2.2,3.4],[2.2,3.4],ls='--',color='.6',lw=.8,label='Identity')
        for r in v:
            values=[x for x in r['member_estimates'] if x is not None]
            ax.plot([r['true_beta']]*len(values),values,'o',mfc='none',mec='.55',ms=4,ls='none')
        ax.plot([r['true_beta'] for r in v],[r['ensemble_fit']['beta'] for r in v],'o-',color='black',ms=4,label='Four-member target')
        ax.plot([],[],'o',mfc='none',mec='.55',ms=4,ls='none',label='Individual target')
        ax.set_title(r'$\chi_{30}=$'+f'{chi:.3f}');ax.set_xlabel(r'Prescribed $\beta$')
        ax.set_xlim(2.15,3.45);ax.set_ylim(2.15,3.45);ax.set_xticks([2.3,2.7,3.1]);ax.set_yticks([2.2,2.6,3.,3.4]);ax.grid(alpha=.15)
    axes[0].set_ylabel(r'Recovered $\beta$')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,frameon=False,fontsize=7,ncol=3,loc='outside upper center')
    name=ROOT/'figs/lk_inverse_q2_recovery'
    for ext in ['pdf','png']:fig.savefig(str(name)+'.'+ext,dpi=400)
    plt.close(fig)
    Path(str(name)+'_caption.txt').write_text(
        'Independent off-grid recovery of the prescribed motion spectral exponent after fixed Lucas–Kanade processing. Columns condition on cadence divided by the Lagrangian rainfall timescale at 30 km. Filled black points fit the mean standardised q=2 structure function of four held-out realisations; open grey points fit the corresponding individual realisations. The dashed line is exact recovery. The forward calibration uses six independent members at each of seven input exponents from 2.2 to 3.4, at each temporal condition. Validation inputs 2.3, 2.7 and 3.1 are absent from that grid and use independent calibration/validation seed namespaces. The same member seeds are paired across input exponents and temporal settings, so the nine condition/input checks are correlated; they are not nine independent experiments. All fits minimise equal-bin squared log discrepancies over 5–100 km with piecewise-linear log forward curves, without amplitude fitting or extrapolation. Points at 2.2 or 3.4 reach the calibration boundary; interior grid-node concentrations also occur. Individual-point spread is not a confidence interval. Rainfall parameters and physical motion amplitudes are fixed to the selected Sydney environment; temporal conditions are transferred from the earlier WRNZ work. The results demonstrate poor recovery under this finite-ensemble model and sampling protocol, not mathematical impossibility of inference or a validated estimate of observed latent motion. Motion concerns apparent rainfall patterns, including growth and decay, rather than wind velocity.\n')
    atomic_json(Path(str(name)+'_provenance.json'),dict(archive=str(archive),script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        summary_sha256=sha256((archive/'summary.json').read_bytes()).hexdigest(),
        review_verification_sha256=sha256((archive/'review_verification.json').read_bytes()).hexdigest()))
    print(json.dumps(clean(result),indent=2));print('All 162 trial checksums, q2 curves, temporal targets and seed identities verified.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=ARCHIVE);main(p.parse_args().archive)
