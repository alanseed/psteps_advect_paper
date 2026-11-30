#!/usr/bin/env python
"""Independent payload readback, numerical controls and PoC figures."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import bson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import binary_erosion, map_coordinates
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from pysteps.tracking.lucaskanade import track_features
from pysteps_param.advection.sparse import prepare_lk_images
from pysteps_param.rain_stats_compute import power_spectrum_1D

from psteps_advect.perimeter_experiment import evaluate


def hash_file(path):
    return sha256(path.read_bytes()).hexdigest()


def norm_rmse(errors):
    return float(np.sqrt(np.sum(errors**2, axis=1).mean())) if len(errors) else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--figures',type=Path,required=True)
    args = parser.parse_args(); archive=args.archive
    c=json.loads((archive/'experiment.json').read_text())
    summary=json.loads((archive/'summary.json').read_text())
    state=json.loads((archive/'execution.json').read_text())
    assert hash_file(archive/'experiment.json') == state['config_sha256']
    for name, expected in state['inputs'].items(): assert hash_file(archive/name)==expected
    for name, expected in state['sources'].items(): assert hash_file(Path(name))==expected
    assert hash_file(archive/'observed_dense_motion.npz')==c['source_motion_sha256']
    with np.load(archive/'observed_dense_motion.npz') as z: dense=z['oflow']*.01
    np.testing.assert_allclose(dense.mean(axis=(1,2)),c['mean_velocity_m_s'],atol=1e-12)
    np.testing.assert_allclose(dense.std(axis=(1,2)),c['sd_velocity_m_s'],atol=1e-12)
    selection=json.loads((archive/'selection_candidates.json').read_text())
    field=bson.decode_all((archive/'selected_field.bson').read_bytes())[0]
    values=np.array([field[k] for k in selection['descriptors']])
    assert np.all(values>=selection['tercile_lower']) and np.all(values<=selection['tercile_upper'])
    assert field['source']['filename']==c['source_filename']
    source_root=Path(next(p for p in c['source_files'] if p.endswith('manifest.json'))).parent
    catalogue=(source_root/'source_catalogue.bson').read_bytes()
    manifest=json.loads((source_root/'manifest.json').read_text())
    assert sha256(catalogue).hexdigest()==manifest['source_catalogue_sha256']
    motion_doc=next(z for z in bson.decode_all(catalogue) if str(z['_id'])==c['source_motion_key'])
    assert motion_doc['filename']==c['source_filename']
    assert str(motion_doc['metadata']['archive']['storm_id'])==c['storm_id']
    for name,expected in c['source_files'].items(): assert hash_file(Path(name))==expected
    frozen_files=sorted((archive/'frozen_source').iterdir())
    assert [hash_file(p) for p in frozen_files]==[state['sources'][p] for p in sorted(state['sources'])]
    yy,xx=np.indices(c['shape']); grid=np.stack([xx,yy])
    max_render=0.; max_inverse=0.; min_jacobian=np.inf; conditions=0; reruns=0
    collected={}; sensitivity={}; sample=None; rainfall=[]
    for member in range(c['members']):
        path=archive/'members'/f'{member:03d}.npz'
        rows=json.loads(path.with_suffix('.json').read_text())
        assert hash_file(path)==rows['sha256']
        with np.load(path,allow_pickle=False) as z: data={k:z[k] for k in z.files}
        raw=data['raw_generator_dbr']; transformed=np.where(raw>0,raw,-.1)
        _,spectrum=power_spectrum_1D(transformed,c['scale_break_km'])
        wet=transformed[transformed>0]
        rainfall.append(dict(member=member,rain_fraction=float((transformed>0).mean()),
            wet_mean_dbr=float(wet.mean()),wet_sd_dbr=float(wet.std()),
            beta_1=float(spectrum['beta_1']),beta_2=float(spectrum['beta_2'])))
        motion=data['motion_m_s']
        np.testing.assert_allclose(motion.mean(axis=(1,2)),c['mean_velocity_m_s'],atol=1e-12)
        np.testing.assert_allclose(motion.std(axis=(1,2)),c['sd_velocity_m_s'],atol=1e-12)
        source=grid+data['backward']
        render=map_coordinates(data['before_mm_h'],[source[1],source[0]],order=1,
                               mode='constant',cval=np.nan,prefilter=False)
        np.testing.assert_allclose(render,data['after_mm_h'],equal_nan=True,atol=1e-12)
        max_render=max(max_render,float(np.nanmax(abs(render-data['after_mm_h']))))
        ax,ay=np.gradient(source[0],axis=1),np.gradient(source[0],axis=0)
        bx,by=np.gradient(source[1],axis=1),np.gradient(source[1],axis=0)
        min_jacobian=min(min_jacobian,float((ax*by-ay*bx).min()))
        interpolators=[RegularGridInterpolator((np.arange(250),np.arange(250)),a,bounds_error=False,fill_value=np.nan) for a in data['backward']]
        for row in rows['rows']:
            t,d=row['threshold_mm_h'],row['contrast_dbr']; tag=f't{t:g}_d{d:g}__'
            result={k[len(tag):]:v for k,v in data.items() if k.startswith(tag)}
            xy=result['xy']; use=result['eligible']; truth=result['truth_pixels']
            destination=xy+truth
            back=np.column_stack([f(destination[:,::-1]) for f in interpolators])
            residual=np.max(abs(destination+back-xy),axis=1)
            assert (residual[use] < 1e-4).all()
            if use.any(): max_inverse=max(max_inverse,float(residual[use].max()))
            np.testing.assert_allclose(result['error_m_s'],(result['uv']-truth)*1000/300,equal_nan=True,atol=1e-12)
            assert row['eligible']==int(use.sum())
            assert abs(row['rmse_m_s']-norm_rmse(result['error_m_s'][use]))<1e-12
            weak=f't{t:g}_d0.1__'; ref=data[weak+'xy'][data[weak+'eligible']]
            nearest=cdist(xy,ref).min(axis=1) if len(ref) else np.full(len(xy),np.inf)
            gained=use & result['perimeter'] & (nearest>2.)
            np.testing.assert_array_equal(gained,result['gained_perimeter'])
            assert row['gained_metrics']['n']==int(gained.sum())
            if gained.any():
                assert abs(row['gained_metrics']['rmse_m_s']-norm_rmse(result['error_m_s'][gained]))<1e-12
                # Independently reconstruct the weak-control IDW estimate.
                pair_distance=cdist(xy[gained],ref)
                # Integer source coordinates give equal-distance neighbour ties.
                # Reuse the declared tree tie convention, checking all selected
                # distances against a brute-force sorted distance matrix.
                _,ix=cKDTree(ref).query(xy[gained],k=min(8,len(ref)))
                ix=ix.reshape(int(gained.sum()),-1)
                dist=np.take_along_axis(pair_distance,ix,axis=1)
                np.testing.assert_allclose(np.sort(dist,axis=1),np.sort(pair_distance,axis=1)[:,:ix.shape[1]],atol=1e-12)
                weights=np.maximum(dist,1e-6)**-1.25
                values=data[weak+'uv'][data[weak+'eligible']]/.3
                prediction=(values[ix]*weights[...,None]).sum(axis=1)/weights.sum(axis=1)[:,None]
                np.testing.assert_allclose(prediction-truth[gained]/.3,result['gained_control_idw_error_m_s'],atol=1e-10)
            # Independent boundary support and stronger 40-km sensitivity.
            assert np.isfinite(data['before_mm_h'][xy[use,1].astype(int),xy[use,0].astype(int)]).all()
            use40=use & (result['clearance_pixels']>=40.).all(axis=1)
            sensitivity.setdefault((t,d),[]).append(dict(n=int(use40.sum()),rmse=norm_rmse(result['error_m_s'][use40])))
            collected.setdefault((t,d),[]).append(result)
            if member==0:
                fresh=evaluate(data,c,t,d)
                for key in fresh: np.testing.assert_allclose(fresh[key],result[key],equal_nan=True,atol=0,rtol=0)
                if gained.any():
                    def weak_image(rain):
                        image=np.full(rain.shape,10*np.log10(t)-.1)
                        mask=rain>t; image[mask]=10*np.log10(rain[mask]); image[~np.isfinite(rain)]=np.nan
                        return image
                    images=np.stack([weak_image(data['before_mm_h']),weak_image(data['after_mm_h'])])
                    prepared=prepare_lk_images(images,parameters=c['lk_parameters'])
                    cx,cu=track_features(*prepared,xy[gained].astype('f4'),**c['lk_parameters']['lk_kwargs'])
                    np.testing.assert_array_equal(cx,result['counterfactual_xy'])
                    source_index={tuple(p):i for i,p in enumerate(xy)}
                    ix=np.array([source_index[tuple(p)] for p in cx])
                    np.testing.assert_allclose((cu-truth[ix])/.3,result['counterfactual_error_m_s'],atol=1e-12)
                reruns+=1
            conditions+=1
        if member==0: sample=data
    # Recompute all aggregate mean errors, gains, and pooled subset RMSE.
    for r in summary['conditions']:
        key=(r['threshold_mm_h'],r['contrast_dbr']); group=collected[key]
        np.testing.assert_allclose(np.mean([norm_rmse(z['error_m_s'][z['eligible']]) for z in group]),r['means']['rmse_m_s'],atol=1e-12)
        if r['gained']['n']:
            errors=np.concatenate([z['error_m_s'][z['gained_perimeter']] for z in group])
            assert len(errors)==r['gained']['n']
            np.testing.assert_allclose(norm_rmse(errors),r['gained']['rmse_m_s'],atol=1e-12)
        z40=sensitivity[key]
        r['boundary40_sensitivity']=dict(mean_count=float(np.mean([z['n'] for z in z40])),
            mean_rmse_m_s=float(np.mean([z['rmse'] for z in z40 if z['rmse'] is not None])))
    report=dict(passed=True, members=c['members'],conditions=conditions, full_lk_reruns=reruns,
        max_renderer_readback_error_mm_h=max_render, max_transport_inversion_residual_pixels=max_inverse,
        minimum_pullback_map_jacobian_determinant=min_jacobian,
        observed_moments_and_joint_middle_tercile_verified=True, payload_hashes_verified=True,
        limitations='Positive sampled Jacobian is a local diagnostic, not a global injectivity proof; 20/40-km buffers are sensitivity checks, not full-pyramid support guarantees.')
    (archive/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    (archive/'realized_rainfall.json').write_text(json.dumps(rainfall,indent=2)+'\n')
    (archive/'boundary_sensitivity.json').write_text(json.dumps([dict(threshold_mm_h=r['threshold_mm_h'],contrast_dbr=r['contrast_dbr'],**r['boundary40_sensitivity']) for r in summary['conditions']],indent=2)+'\n')
    args.figures.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,3,figsize=(12.5,3.7),layout='constrained')
    for t,color in zip(c['thresholds_mm_h'],['#0072B2','#D55E00','#009E73']):
        group=[r for r in summary['conditions'] if r['threshold_mm_h']==t]
        for ax,field,label in zip(axes,['eligible','rmse_m_s','occupied_boxes'],['Eligible tracks','Vector RMSE (m/s)','Occupied 10-km boxes']):
            ax.plot(c['contrasts_dbr'],[r['means'][field] for r in group],'-o',color=color,label=f'{t:g} mm/h')
            ax.set_xlabel('Below-threshold contrast (dBR)'); ax.set_ylabel(label)
            ax.set_xticks(c['contrasts_dbr'],['0.1','3','10'])
    axes[0].legend(frameon=False,loc='center right'); savefig(fig,args.figures/'perimeter_summary')
    # One fixed member chosen before inspecting performance, each threshold.
    fig,axes=plt.subplots(2,3,figsize=(12,7),layout='constrained')
    for j,t in enumerate(c['thresholds_mm_h']):
        weak=f't{t:g}_d0.1__'; strong=f't{t:g}_d10__'
        rain=sample['before_mm_h']; extent=[-.5,249.5,-.5,249.5]
        for i,tag in enumerate([weak,strong]):
            ax=axes[i,j]; ax.imshow(np.log10(np.maximum(rain,.1)),origin='lower',extent=extent,cmap='Greys',vmin=-1,vmax=1.5)
            ax.contour(rain,levels=[t],colors='#0072B2',linewidths=.45)
            xy=sample[tag+'xy']; use=sample[tag+'eligible']; gained=sample[tag+'gained_perimeter']
            ax.scatter(*xy[use & ~gained].T,s=12,facecolors='none',edgecolors='#0072B2',linewidths=.7)
            ax.scatter(*xy[gained].T,s=18,color='#D55E00',marker='+')
            ax.set(xlim=(0,249),ylim=(0,249),title=f'T={t:g} mm/h; contrast={.1 if i==0 else 10:g} dBR',xlabel='x (km)',ylabel='y (km)',aspect='equal')
    savefig(fig,args.figures/'perimeter_locations')
    fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained')
    labels=[]; gained=[]; weak=[]; inferred=[]
    for r in summary['conditions']:
        if r['contrast_dbr']==.1: continue
        labels.append(f'{r["threshold_mm_h"]:g} / {r["contrast_dbr"]:g}')
        gained.append(r['gained']['rmse_m_s']); weak.append(r['counterfactual_weak']['rmse_m_s']); inferred.append(r['gained_control_idw']['rmse_m_s'])
    x=np.arange(len(labels))
    for values,offset,color,label in [(gained,-.25,'#D55E00','Strong-contrast tracks'),(weak,0,'#0072B2','Same points, weak-contrast tracking'),(inferred,.25,'#999999','Weak-control IDW at new points')]:
        axes[0].bar(x+offset,values,width=.24,color=color,label=label)
    axes[0].set(xticks=x,xticklabels=labels,ylabel='Pooled gained-track RMSE (m/s)',xlabel='Threshold (mm/h) / contrast (dBR)')
    axes[0].legend(frameon=False,fontsize=8)
    for t,color in zip(c['thresholds_mm_h'],['#0072B2','#D55E00','#009E73']):
        group=[r for r in summary['conditions'] if r['threshold_mm_h']==t and r['contrast_dbr']>.1]
        axes[1].plot([r['contrast_dbr'] for r in group],[r['means']['gained_perimeter_new_boxes'] for r in group],'-o',color=color,label=f'{t:g} mm/h')
    axes[1].set(xlabel='Below-threshold contrast (dBR)',ylabel='New boxes containing gained perimeter tracks')
    axes[1].legend(frameon=False)
    savefig(fig,args.figures/'perimeter_gained_errors')
    frozen=archive/'analysis_source.py'; frozen.write_bytes(Path(__file__).read_bytes())
    manifest={p.name:hash_file(p) for p in args.figures.iterdir() if p.is_file()}
    (archive/'figure_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    print(json.dumps([dict(T=r['threshold_mm_h'],D=r['contrast_dbr'],**r['boundary40_sensitivity']) for r in summary['conditions']],indent=2))


def savefig(fig,path):
    fig.savefig(path.with_suffix('.png'),dpi=200)
    fig.savefig(path.with_suffix('.pdf'))
    plt.close(fig)


if __name__=='__main__': main()
