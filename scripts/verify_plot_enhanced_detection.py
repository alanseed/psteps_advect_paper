#!/usr/bin/env python
"""Independent experiment-2 readback, native reruns, and review figures."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from pysteps import feature
from pysteps.tracking.lucaskanade import track_features
from pysteps.utils.cleansing import detect_outliers
from pysteps_param.advection.sparse import prepare_lk_images


def checksum(path): return sha256(path.read_bytes()).hexdigest()


def rmse(error):
    return float(np.sqrt(np.sum(error**2,axis=1).mean())) if len(error) else None


def make_image(rain,threshold=1.,contrast=.1,binary=False):
    image=np.full(rain.shape,0. if binary else 10*np.log10(threshold)-contrast)
    wet=rain>threshold
    image[wet]=1. if binary else 10*np.log10(rain[wet])
    image[~np.isfinite(rain)]=np.nan
    return image


def interpolation(xy,values,query,brute=False):
    distance,index=cKDTree(xy).query(query,k=min(8,len(xy)))
    distance,index=distance.reshape(len(query),-1),index.reshape(len(query),-1)
    if brute:
        exact=cdist(query,xy)
        np.testing.assert_allclose(np.sort(distance,axis=1),np.sort(exact,axis=1)[:,:index.shape[1]],atol=1e-12)
    weights=1./np.maximum(distance,1e-6)**1.25
    return np.einsum('ijk,ij->ik',values[index],weights)/weights.sum(axis=1)[:,None]


def clearance(valid,xy):
    ny,nx=valid.shape
    out=np.min(np.column_stack([xy[:,0],nx-1-xy[:,0],xy[:,1],ny-1-xy[:,1]]),axis=1)
    finite=np.isfinite(xy).all(axis=1);out[~finite]=-np.inf
    missing=np.column_stack(np.nonzero(~valid)[::-1])
    if len(missing) and finite.any():out[finite]=np.minimum(out[finite],cKDTree(missing).query(xy[finite])[0])
    return out


def verify(archive):
    c=json.loads((archive/'experiment.json').read_text())
    state=json.loads((archive/'execution.json').read_text())
    summary=json.loads((archive/'summary.json').read_text())
    assert checksum(archive/'experiment.json')==state['config_sha256']
    for name,expected in state['sources'].items():assert checksum(Path(name))==expected
    assert [checksum(p) for p in sorted((archive/'frozen_source').iterdir())]==[state['sources'][p] for p in sorted(state['sources'])]
    parent=Path(c['parent']);assert checksum(parent/'experiment.json')==c['parent_config_sha256']
    assert checksum(parent/'acceptance.json')==c['parent_acceptance_sha256']
    all_rows=[];reruns=0;maximum_closure=0.;maximum_shared=0.;example=None
    for source in c['inputs']:
        member=source['member'];path=archive/'members'/f'{member:03d}.npz'
        checkpoint=json.loads(path.with_suffix('.json').read_text())
        assert checksum(path)==checkpoint['sha256'] and checksum(Path(source['path']))==source['sha256']
        with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        with np.load(source['path'],allow_pickle=False) as z:
            raw={k:z[k] for k in ['before_mm_h','after_mm_h','backward']}
            for k in ['xy','uv','outlier','eligible','truth_pixels','detected_xy']:
                np.testing.assert_array_equal(data['baseline__'+k],z['t1_d0.1__'+k])
        query=data['evaluation_xy'];truth=data['evaluation_truth_m_s']
        assert (raw['before_mm_h'][query[:,1].astype(int),query[:,0].astype(int)]>1).all()
        assert len(query)==len(set(map(tuple,query)))
        clear=np.column_stack([clearance(np.isfinite(raw['before_mm_h']),query),
                               clearance(np.isfinite(raw['after_mm_h']),query+truth*.3)])
        np.testing.assert_allclose(clear,data['evaluation_clearance_pixels'],atol=1e-12)
        assert (clear>=20).all()
        interpolators=[RegularGridInterpolator((np.arange(250),np.arange(250)),field,bounds_error=False,fill_value=np.nan) for field in raw['backward']]
        def close(xy,forward):
            destination=xy+forward
            back=np.column_stack([f(destination[:,::-1]) for f in interpolators])
            residual=abs(destination+back-xy).max(axis=1)
            assert (residual<1e-4).all()
            return float(residual.max(initial=0.))
        maximum_closure=max(maximum_closure,close(query,truth*.3))
        if member==0:
            for spec in c['detector_specs']:
                image=make_image(raw['before_mm_h'],spec['threshold'],spec.get('contrast',.1),spec['kind']=='binary')
                prepared=prepare_lk_images(np.stack([image,image]),parameters=c['lk_parameters'])
                found=feature.get_method(c['lk_parameters']['fd_method'])(prepared[0],**c['lk_parameters']['fd_kwargs'])
                np.testing.assert_array_equal(found,data['detections__'+spec['name']])
        base_xy=data['baseline__xy'][data['baseline__eligible']]
        base_uv=data['baseline__uv'][data['baseline__eligible']]/.3
        gap=cdist(query,base_xy).min(axis=1)>10.
        for condition,row in zip(c['conditions'],checkpoint['rows']):
            name=condition['name'];tag=name+'__'
            assert row['condition']==name and row['member']==member
            result={k[len(tag):]:v for k,v in data.items() if k.startswith(tag)}
            xy=result['xy'];use=result['eligible'];uv=result['uv'];t=result['truth_pixels']
            endpoint_clear=np.column_stack([clearance(np.isfinite(raw['before_mm_h']),xy),
                clearance(np.isfinite(raw['after_mm_h']),xy+uv),
                clearance(np.isfinite(raw['after_mm_h']),xy+t)])
            np.testing.assert_allclose(endpoint_clear,result['clearance_pixels'],atol=1e-12)
            np.testing.assert_array_equal(use,~result['outlier'] & np.isfinite(t).all(axis=1) & (endpoint_clear>=20).all(axis=1))
            error=(uv-t)*1000/300
            np.testing.assert_allclose(error,result['error_m_s'],atol=1e-12,equal_nan=True)
            maximum_closure=max(maximum_closure,close(xy[use],t[use]))
            assert row['eligible']==int(use.sum())
            assert abs(row['sparse']['rmse_m_s']-rmse(error[use]))<1e-12
            distances=cdist(xy,base_xy).min(axis=1)
            gained=use & (distances>2.)
            np.testing.assert_array_equal(gained,result['gained'])
            np.testing.assert_array_equal(gap,result['grid_gap'])
            if gained.any():
                inferred=interpolation(base_xy,base_uv,xy[gained],brute=member==0)-t[gained]/.3
                np.testing.assert_allclose(inferred,result['gained_baseline_prediction_error_m_s'],atol=1e-10)
            prediction=interpolation(xy[use],uv[use]/.3,query,brute=member==0)
            oracle=interpolation(xy[use],t[use]/.3,query)
            np.testing.assert_allclose(prediction,result['grid_prediction_m_s'],atol=1e-10)
            np.testing.assert_allclose(prediction-truth,result['grid_error_m_s'],atol=1e-10)
            np.testing.assert_allclose(oracle-truth,result['grid_oracle_error_m_s'],atol=1e-10)
            assert abs(row['grid']['rmse_m_s']-rmse(prediction-truth))<1e-12
            if gap.any():assert abs(row['grid_gaps']['rmse_m_s']-rmse((prediction-truth)[gap]))<1e-12
            if len(condition['sources'])>1:
                initial=data['detections__baseline'];points=result['detected_xy']
                np.testing.assert_array_equal(points[:len(initial)],initial)
                assert len(points)<=1000
                distances=cdist(points,points);np.fill_diagonal(distances,np.inf)
                assert distances.min()>=5.
                for point,origin in zip(points,result['detected_origin']):
                    assert tuple(point) in set(map(tuple,data['detections__'+str(origin)]))
            if member==0:
                images=np.stack([make_image(raw['before_mm_h']),make_image(raw['after_mm_h'])])
                prepared=prepare_lk_images(images,parameters=c['lk_parameters'])
                fresh_xy,fresh_uv=track_features(*prepared,result['detected_xy'],**c['lk_parameters']['lk_kwargs'])
                np.testing.assert_array_equal(fresh_xy,xy);np.testing.assert_array_equal(fresh_uv,uv)
                fresh_rejected=detect_outliers(fresh_uv,c['lk_parameters']['nr_std_outlier'],fresh_xy,c['lk_parameters']['k_outlier'],False)
                np.testing.assert_array_equal(fresh_rejected,result['outlier']);reruns+=1
            maximum_shared=max(maximum_shared,row['common_max_velocity_difference_m_s'])
        all_rows.extend(checkpoint['rows'])
        if member==0:example=(raw,data)
    # Independently check all member means and paired differences.
    baselines={r['member']:r for r in all_rows if r['condition']=='baseline'}
    for condition in summary['conditions']:
        group=[r for r in all_rows if r['condition']==condition['condition']]
        np.testing.assert_allclose(np.mean([r['grid']['rmse_m_s'] for r in group]),condition['means']['grid_rmse_m_s'],atol=1e-12)
        np.testing.assert_allclose(np.mean([r['grid']['rmse_m_s']-baselines[r['member']]['grid']['rmse_m_s'] for r in group]),condition['paired_grid']['mean_change_m_s'],atol=1e-12)
    report=dict(passed=True,members=c['members'],conditions=len(c['conditions']),evaluations=len(all_rows),
        native_detector_reruns=10,native_tracking_and_outlier_reruns=reruns,baseline_matches_experiment1_exactly=True,
        max_transport_closure_pixels=maximum_closure,max_shared_track_velocity_difference_m_s=maximum_shared,
        frozen_grid_and_gap_subsets_verified=True,independent_idw_and_grid_error_readback=True,
        source_and_payload_hashes_verified=True)
    (archive/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    return c,summary,all_rows,example,report


MAIN=['baseline','dbr_t1_d3','dbr_t1_d10','binary_t1','union_dbr_t1_d3','union_dbr_t1_d10',
      'union_binary_t1','union_dbr_all','union_binary_all','union_all']
LABELS=['Original','Enhanced 1 / 3','Enhanced 1 / 10','Binary 1',
        'Original + enhanced 1 / 3','Original + enhanced 1 / 10','Original + binary 1',
        'Original + all enhanced','Original + all binary','Original + all detectors']


def figures(folder,summary,example):
    folder.mkdir(parents=True,exist_ok=True)
    lookup={r['condition']:r for r in summary['conditions']}
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,3,figsize=(13,5.5),layout='constrained',sharey=True)
    y=np.arange(len(MAIN));colors=['#888888']+['#0072B2']*3+['#D55E00']*6
    axes[0].barh(y,[lookup[n]['means']['eligible'] for n in MAIN],color=colors)
    axes[1].barh(y,[lookup[n]['means']['sparse_rmse_m_s'] for n in MAIN],color=colors)
    changes=np.array([lookup[n]['paired_grid']['mean_change_m_s'] for n in MAIN])
    bounds=np.array([lookup[n]['paired_grid']['bootstrap95'] for n in MAIN])
    axes[2].errorbar(changes,y,xerr=np.array([changes-bounds[:,0],bounds[:,1]-changes]),fmt='o',color='#333333',capsize=3)
    axes[2].axvline(0,color='#999999',linestyle='--',linewidth=.8)
    axes[0].set_yticks(y,LABELS);axes[0].invert_yaxis()
    for ax,label in zip(axes,['Eligible tracks','Sparse vector RMSE (m/s)','Fixed-rain-grid RMSE change (m/s)']):ax.set_xlabel(label)
    save(fig,folder/'enhanced_detection_summary')
    raw,data=example;rain=raw['before_mm_h'];extent=[-.5,249.5,-.5,249.5]
    fig,axes=plt.subplots(1,2,figsize=(10,5),layout='constrained')
    for ax,name,title in zip(axes,['baseline','union_all'],['Original detection','Original + all detectors']):
        tag=name+'__';xy=data[tag+'xy'];use=data[tag+'eligible'];gained=data[tag+'gained']
        ax.imshow(np.log10(np.maximum(rain,.1)),origin='lower',extent=extent,cmap='Greys',vmin=-1,vmax=1.5)
        ax.scatter(*xy[use & ~gained].T,s=13,facecolors='none',edgecolors='#0072B2',linewidths=.8,label='Existing locations')
        ax.scatter(*xy[gained].T,s=20,color='#D55E00',marker='+',label='Gained locations')
        ax.set(title=title,xlabel='x (km)',ylabel='y (km)',xlim=(0,249),ylim=(0,249),aspect='equal')
    axes[1].legend(frameon=False,loc='lower left');save(fig,folder/'enhanced_detection_locations')
    fig,axes=plt.subplots(1,3,figsize=(12,4),layout='constrained',sharex=True,sharey=True)
    query=data['evaluation_xy']
    original=np.linalg.norm(data['baseline__grid_error_m_s'],axis=1)
    enhanced=np.linalg.norm(data['union_all__grid_error_m_s'],axis=1)
    for ax,value,title in zip(axes,[original,enhanced,enhanced-original],['Original IDW error','Union IDW error','Union minus original']):
        difference='minus' in title
        plot=ax.scatter(*query.T,c=value,s=4,cmap='RdBu_r' if difference else 'viridis',
                        vmin=-.3 if difference else 0,vmax=.3 if difference else 1.5)
        ax.set(title=title,xlabel='x (km)',ylabel='y (km)',xlim=(0,249),ylim=(0,249),aspect='equal')
        fig.colorbar(plot,ax=ax,label='Vector error change (m/s)' if difference else 'Vector error (m/s)',shrink=.75)
    save(fig,folder/'enhanced_detection_grid_errors')


def save(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=200);fig.savefig(path.with_suffix('.pdf'));plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True);parser.add_argument('--figures',type=Path,required=True)
    args=parser.parse_args()
    c,summary,rows,example,report=verify(args.archive)
    figures(args.figures,summary,example)
    columns=['condition','eligible','sparse_rmse_m_s','grid_rmse_m_s','grid_gaps_rmse_m_s','grid_oracle_rmse_m_s','occupied_boxes','added_boxes','lost_boxes','gained_n','gained_rmse_m_s','grid_change_m_s','grid_change_ci_lower','grid_change_ci_upper']
    with (args.archive/'summary.csv').open('w') as h:
        writer=csv.DictWriter(h,fieldnames=columns);writer.writeheader()
        for r in summary['conditions']:
            writer.writerow(dict(condition=r['condition'],**{k:r['means'][k] for k in columns[1:9]},
                gained_n=r['gained']['n'],gained_rmse_m_s=r['gained']['rmse_m_s'],grid_change_m_s=r['paired_grid']['mean_change_m_s'],
                grid_change_ci_lower=r['paired_grid']['bootstrap95'][0],grid_change_ci_upper=r['paired_grid']['bootstrap95'][1]))
    shutil.copyfile(__file__,args.archive/'verification_plot_source.py')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
