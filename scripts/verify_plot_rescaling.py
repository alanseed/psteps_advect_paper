#!/usr/bin/env python
"""Independent readback, OpenCV reruns and compact rescaling-pilot figures."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil

import cv2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from pysteps_param.advection.sparse import prepare_lk_images
from pysteps.utils.cleansing import detect_outliers


def checksum(path):return sha256(path.read_bytes()).hexdigest()


def verify_metric(error,expected):
    assert len(error)==expected['n']
    if not len(error):return
    norm=np.sqrt(np.sum(error**2,axis=1))
    np.testing.assert_allclose(error.mean(axis=0),expected['bias_m_s'],atol=1e-12)
    np.testing.assert_allclose(error.var(axis=0),expected['variance_m2_s2'],atol=1e-10)
    np.testing.assert_allclose(np.mean(np.sum(error**2,axis=1)),expected['vector_mse'],atol=1e-10)
    np.testing.assert_allclose(np.quantile(norm,[.5,.9,.95,.99,1.]),expected['norm_quantiles_m_s'],atol=1e-10)
    counts=[int((norm>t).sum()) for t in [2.,5.,10.]]
    assert counts==expected['exceed_counts']
    np.testing.assert_allclose(np.array(counts)/len(error),expected['exceed_probabilities'],atol=1e-15)


def clearance(valid,xy):
    ny,nx=valid.shape
    distance=np.min(np.column_stack([xy[:,0],nx-1-xy[:,0],xy[:,1],ny-1-xy[:,1]]),axis=1)
    finite=np.isfinite(xy).all(axis=1);distance[~finite]=-np.inf
    missing=np.column_stack(np.nonzero(~valid)[::-1])
    if len(missing) and finite.any():distance[finite]=np.minimum(distance[finite],cKDTree(missing).query(xy[finite])[0])
    return distance


def verify(archive):
    config=json.loads((archive/'experiment.json').read_text());state=json.loads((archive/'execution.json').read_text())
    assert checksum(archive/'experiment.json')==state['config_sha256']
    for path,expected in state['sources'].items():assert checksum(Path(path))==expected
    parent=Path(config['parent'])
    assert checksum(parent/'experiment.json')==config['parent_config_sha256']
    assert checksum(parent/'verification.json')==config['parent_audit_sha256']
    rows=[];native_reruns=0;outlier_reruns=0;lower_clip=0.;high_clip=0.
    for index,source in enumerate(config['inputs']):
        path=archive/'pairs'/f'{source["key"]}.npz';cp=json.loads(path.with_suffix('.json').read_text())
        assert checksum(path)==cp['sha256'] and checksum(Path(source['path']))==source['sha256']
        assert checksum(Path(source['path']).with_suffix('.json'))==source['record_sha256']
        with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        with np.load(source['path'],allow_pickle=False) as z:raw={k:z[k] for k in z.files}
        xy=data['detected_xy'];success=data['independent__success']
        np.testing.assert_array_equal(xy,raw['detected_xy'])
        np.testing.assert_array_equal(xy[success],raw['xy'])
        np.testing.assert_array_equal(data['independent__uv_pixels'][success],raw['tracked_uv_pixels'])
        np.testing.assert_array_equal(data['independent__outlier'][success],raw['outlier_mask'])
        np.testing.assert_array_equal(data['independent__accepted'][success],raw['gaussian8_eligible'])
        # Direct archive-reference checks, independent of the pilot's smoothing.
        np.testing.assert_allclose(data['truth_m_s'][success],raw['predictions'][0],atol=1e-12,equal_nan=True)
        np.testing.assert_allclose(data['gaussian8_m_s'][success],raw['predictions'][3],atol=1e-12,equal_nan=True)
        for population in ['pre','accepted']:
            common=np.logical_and.reduce([data[m+'__'+population] for m in config['methods']])
            for method in config['methods']:np.testing.assert_array_equal(common,data[method+'__common_'+population])
        selected=index in [0,15,29,37,50,65]
        if selected:
            prepared=prepare_lk_images(np.stack([raw['after_dbr'],raw['before_dbr']]),parameters=config['lk_parameters'])
        for method in config['methods']:
            tag=method+'__';uv=data[tag+'uv_pixels'];ok=data[tag+'success']
            assert np.isnan(uv[~ok]).all()
            clear=np.column_stack([clearance(data['first_valid'],xy.astype(float)),
                                    clearance(data['second_valid'],xy.astype(float)+uv)])
            np.testing.assert_array_equal((clear>=10).all(axis=1)&ok,data[tag+'boundary_valid'])
            expected_pre=ok & data[tag+'endpoint_valid'] & data[tag+'boundary_valid'] & np.isfinite(data['truth_m_s']).all(axis=1) & np.isfinite(data['gaussian8_m_s']).all(axis=1)
            np.testing.assert_array_equal(expected_pre,data[tag+'pre'])
            np.testing.assert_array_equal(expected_pre&~data[tag+'outlier'],data[tag+'accepted'])
            error=uv.astype(float)*1000/300-data['truth_m_s'];residual=uv.astype(float)*1000/300-data['gaussian8_m_s']
            np.testing.assert_allclose(error,data[tag+'total_error_m_s'],atol=1e-12,equal_nan=True)
            np.testing.assert_allclose(residual,data[tag+'residual_m_s'],atol=1e-12,equal_nan=True)
            for row in [r for r in cp['rows'] if r['method']==method]:
                mask=data[tag+row['population']]
                verify_metric(error[mask],row['total']);verify_metric(residual[mask],row['residual'])
                lower_clip=max(lower_clip,max(d['below_fraction'] for d in row['scaling']))
                high_clip=max(high_clip,max(d['above_fraction'] for d in row['scaling']))
            if selected:
                minima=[float(image.min()) for image in prepared];maxima=[float(image.max()) for image in prepared]
                if method=='independent':bounds=list(zip(minima,maxima))
                elif method=='shared_pair':bounds=[(min(minima),max(maxima))]*2
                else:bounds=[(config['fixed_lower_dbr'],float(method.split('_')[1]))]*2
                encoded=[]
                for image,minimum,(lo,hi) in zip(prepared,minima,bounds):
                    values=np.where(np.ma.getmaskarray(image),minimum,np.asarray(image))
                    scaled=(values-lo)/(hi-lo)*255 if hi-lo>1e-8 else values-lo
                    if method.startswith('fixed_'):scaled=np.clip(scaled,0,255)
                    encoded.append(scaled.astype(np.uint8))
                kw=config['lk_parameters']['lk_kwargs']
                destination,status,err=cv2.calcOpticalFlowPyrLK(encoded[0],encoded[1],xy.copy(),None,
                    winSize=tuple(kw['winsize']),maxLevel=kw['nr_levels'],criteria=(3,10,0),flags=0,minEigThreshold=kw['min_eig_thr'])
                fresh=status.reshape(-1).astype(bool)
                np.testing.assert_array_equal(fresh,ok)
                np.testing.assert_array_equal((destination-xy)[fresh],uv[fresh]);native_reruns+=1
                outlier=detect_outliers(uv[ok],config['lk_parameters']['nr_std_outlier'],xy[ok],config['lk_parameters']['k_outlier'],False)
                np.testing.assert_array_equal(outlier,data[tag+'outlier'][ok]);outlier_reruns+=1
        rows.extend(cp['rows'])
    # Independently verify equal-block aggregate moments and paired contrasts.
    summary=json.loads((archive/'summary.json').read_text())
    for entry in summary['conditions']:
        group=[r for r in rows if all(r[k]==entry[k] for k in ['rate','condition','population','method'])]
        baseline=[next(r for r in rows if r['block']==g['block'] and r['rate']==g['rate'] and r['condition']==g['condition'] and r['population']==g['population'] and r['method']=='independent') for g in group]
        assert len(group)==12
        for key in ['total','residual']:
            np.testing.assert_allclose(np.mean([r[key]['variance_m2_s2'] for r in group],axis=0),entry[key]['mean_component_variance'],atol=1e-10)
            np.testing.assert_allclose(np.sqrt(np.mean([r[key]['vector_mse'] for r in group])),entry[key]['vector_rmse_of_mean_mse'],atol=1e-10)
            np.testing.assert_allclose(np.mean([r[key]['exceed_probabilities'] for r in group],axis=0),entry[key]['mean_exceedance_probabilities'],atol=1e-15)
            np.testing.assert_allclose(np.mean([r[key]['vector_mse']-b[key]['vector_mse'] for r,b in zip(group,baseline)]),entry[key]['paired_mse_change'],atol=1e-10)
    report=dict(passed=True,pairs=len(config['inputs']),mappings=5,tracking_runs=360,metric_rows=len(rows),
        archived_baseline_tracks_outliers_and_support_exact=True,archived_truth_and_gaussian8_references_verified=True,
        independent_opencv_reruns=native_reruns,independent_outlier_reruns=outlier_reruns,
        error_bias_variance_tails_and_common_masks_verified=True,aggregate_moments_and_contrasts_verified=True,
        maximum_lower_clip_fraction=lower_clip,maximum_upper_clip_fraction=high_clip,
        source_parent_and_payload_hashes_verified=True)
    (archive/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    influence=[]
    for rate in ['slow','median','fast']:
        for condition in ['transport','evolving']:
            for population in config['populations']:
                group=[r for r in rows if r['rate']==rate and r['condition']==condition and r['population']==population]
                baseline={r['block']:r for r in group if r['method']=='independent'}
                for method in config['methods'][1:]:
                    chosen=[r for r in group if r['method']==method]
                    delta=np.array([r['total']['vector_mse']-baseline[r['block']]['total']['vector_mse'] for r in chosen])
                    leave_one=(delta.sum()-delta)/(len(delta)-1)
                    influence.append(dict(rate=rate,condition=condition,population=population,method=method,
                        blocks_improved=int((delta<0).sum()),paired_mse_change=float(delta.mean()),
                        leave_one_block_out_change_range=[float(leave_one.min()),float(leave_one.max())],
                        block_changes=[dict(block=r['block'],mse_change=float(d)) for r,d in zip(chosen,delta)]))
    (archive/'block_influence.json').write_text(json.dumps(influence,indent=2)+'\n')
    # A fixed reference-geometry margin, independent of any method's estimated
    # displacement, probes edge sensitivity without selectively dropping its
    # bad estimates. Sparse tracking eligibility itself stays at E5's 10 km.
    margin_rows=[]
    for source in config['inputs']:
        with np.load(archive/'pairs'/f'{source["key"]}.npz') as z:
            xy=z['detected_xy'].astype(float);truth=z['truth_m_s']
            fixed=(clearance(z['first_valid'],xy)>=40)&(clearance(z['second_valid'],xy+truth*.3)>=40)
            mask=fixed & z['independent__common_pre']
            for method in config['methods']:
                error=z[method+'__total_error_m_s'][mask]
                margin_rows.append(dict(block=source['block'],rate=source['rate'],condition=source['condition'],method=method,
                    n=len(error),vector_mse=float(np.mean(np.sum(error**2,axis=1))) if len(error) else None,
                    exceedance_probabilities=[float((np.linalg.norm(error,axis=1)>t).mean()) for t in [2.,5.,10.]] if len(error) else None))
    (archive/'reference_margin40.json').write_text(json.dumps(margin_rows,indent=2)+'\n')
    return config,summary,rows,report


def plot(output,config,summary):
    output.mkdir(parents=True,exist_ok=True)
    methods=config['methods'];labels=['Independent','Shared pair','Fixed −25 / 20','Fixed −25 / 30','Fixed −25 / 40']
    colours=['#777777','#0072B2','#D55E00','#009E73','#CC79A7']
    lookup={(r['rate'],r['condition'],r['population'],r['method']):r for r in summary['conditions']}
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    for population in ['common_pre','accepted']:
        fig,axes=plt.subplots(2,3,figsize=(11.5,7),layout='constrained')
        x=np.arange(5)
        for j,rate in enumerate(['slow','median','fast']):
            group=[lookup[rate,'evolving',population,m] for m in methods]
            axes[0,j].bar(x,[r['total']['vector_rmse_of_mean_mse'] for r in group],color=colours)
            axes[0,j].set(title=rate.capitalize()+' evolution',ylabel='Vector RMSE (m/s)',xticks=x,xticklabels=labels)
            for ax in [axes[0,j],axes[1,j]]:ax.tick_params(axis='x',labelrotation=35)
            for threshold,marker in [(0,'o'),(1,'s'),(2,'^')]:
                axes[1,j].plot(x,[100*r['total']['mean_exceedance_probabilities'][threshold] for r in group],'-'+marker,label=f'>{[2,5,10][threshold]} m/s',color=['#333333','#0072B2','#D55E00'][threshold])
            axes[1,j].set(ylabel='Mean exceedance probability (%)',xticks=x,xticklabels=labels)
        axes[1,0].legend(frameon=False)
        save(fig,output/f'rescaling_{population}')
    fig,axes=plt.subplots(1,3,figsize=(11.5,3.8),layout='constrained')
    for ax,rate in zip(axes,['slow','median','fast']):
        for condition,style in [('transport','--'),('evolving','-')]:
            group=[lookup[rate,condition,'common_pre',m] for m in methods]
            ax.plot(np.arange(5),[r['total']['median_field_rmse'] for r in group],style+'o',color='#0072B2' if condition=='evolving' else '#777777',label=condition)
        ax.set(title=rate.capitalize(),ylabel='Median field vector RMSE (m/s)',xticks=np.arange(5),xticklabels=labels)
        ax.tick_params(axis='x',labelrotation=35)
    axes[0].legend(frameon=False);save(fig,output/'rescaling_typical_fields')


def save(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=200);fig.savefig(path.with_suffix('.pdf'));plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--figures',type=Path,required=True)
    args=parser.parse_args();cv2.setNumThreads(1)
    config,summary,rows,report=verify(args.archive);plot(args.figures,config,summary)
    columns=['rate','condition','population','method','mean_eligible','vector_rmse','median_field_rmse','variance_u','variance_v','p_gt2','p_gt5','p_gt10','count_gt2','count_gt5','count_gt10','clip_below','clip_above']
    with (args.archive/'summary.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns);writer.writeheader()
        for row in summary['conditions']:
            t=row['total']
            writer.writerow({k:row[k] for k in columns[:5]}|dict(vector_rmse=t['vector_rmse_of_mean_mse'],median_field_rmse=t['median_field_rmse'],
                variance_u=t['mean_component_variance'][0],variance_v=t['mean_component_variance'][1],
                p_gt2=t['mean_exceedance_probabilities'][0],p_gt5=t['mean_exceedance_probabilities'][1],p_gt10=t['mean_exceedance_probabilities'][2],
                count_gt2=t['pooled_exceedance_counts'][0],count_gt5=t['pooled_exceedance_counts'][1],count_gt10=t['pooled_exceedance_counts'][2],
                clip_below=row['mean_clip_below_fraction'],clip_above=row['mean_clip_above_fraction']))
    shutil.copyfile(__file__,args.archive/'verification_plot_source.py')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
