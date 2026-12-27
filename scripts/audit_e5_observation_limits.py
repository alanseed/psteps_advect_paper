#!/usr/bin/env python
"""Bounded diagnostic of E5 observation limits and two severe slow cases.

No E5 payload or pilot result is changed. This is not a corrected E5 rerun.
"""
import argparse
from datetime import datetime,timezone
import inspect
from importlib.metadata import version
import json
from pathlib import Path
import shutil

import cv2
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.stats import norm
from pysteps import feature
from pysteps.utils.cleansing import detect_outliers
from pysteps_param.advection.sparse import prepare_lk_images
from pysteps_param.transformer import DBTransformer

from psteps_advect.uint8_tracking import encode_pair,track_uint8
from psteps_advect.e2_backward import endpoint_clearance
from psteps_advect.e2_numerics import sample
from psteps_advect.e2_sources import checksum,serial
from psteps_advect.rescaling_pilot import error_metrics
from psteps_advect.perimeter_experiment import save_npz


def write(path,value):path.write_text(json.dumps(serial(value),indent=2)+'\n')


def rainfall_image(raw):
    transformer=DBTransformer(threshold=1.)
    return transformer.transform(transformer.inverse_transform(raw))


def values_at(field,xy):
    return map_coordinates(field,[xy[:,1],xy[:,0]],order=1,mode='constant',cval=np.nan,prefilter=False)


def image_stats(field):
    finite=np.isfinite(field);values=field[finite]
    return dict(minimum_dbr=float(values.min()),maximum_dbr=float(values.max()),
        maximum_mm_h=float(10**(values.max()/10)),nan_pixels=int((~finite).sum()),
        below_zero_fraction=float((values<0).mean()),zero_code_fraction=float((values==-.1).mean()),
        maximum_plateau_pixels=int((values==values.max()).sum()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pilot',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();p=args.pilot;out=args.output
    out.mkdir(parents=True,exist_ok=False);cv2.setNumThreads(1)
    pilot=json.loads((p/'experiment.json').read_text());parent=Path(pilot['parent'])
    e5=json.loads((parent/'experiment.json').read_text());settings=pilot['lk_parameters']
    cases=[];summaries=[];arrays={};native_reproductions=0
    for block in ['e1_m000','e3_m000']:
        for condition in ['evolving','transport']:
            key=block+'_b2.7_a0.75_slow_'+condition
            source=next(s for s in pilot['inputs'] if s['key']==key)
            assert checksum(Path(source['path']))==source['sha256']
            with np.load(source['path']) as z:raw={k:z[k] for k in ['before_dbr','after_dbr','interval_velocity','detected_xy']}
            with np.load(p/'pairs'/f'{key}.npz') as z:previous={k:z[k] for k in z.files}
            environment=next(e for e in e5['sources']['environments'] if e['environment']==source['environment'])
            params=environment['rain_parameters']
            cap=float(norm.ppf(.999,loc=params['mean_db'],scale=params['stdev_db']))
            native_images=np.stack([raw['after_dbr'],raw['before_dbr']])
            observed_images=np.stack([rainfall_image(im) for im in native_images])
            native_prepared=prepare_lk_images(native_images,parameters=settings)
            observed_prepared=prepare_lk_images(observed_images,parameters=settings)
            detected=raw['detected_xy'].astype('f4')
            wet=values_at(raw['after_dbr'],detected)>=0
            common=previous['independent__common_pre']
            diagnosis=dict(key=key,normal_quantile_upper_dbr=cap,
                native_image_statistics=[image_stats(im) for im in native_images],
                observed_image_statistics=[image_stats(im) for im in observed_images],
                detected=len(detected),detected_wet_fraction=float(wet.mean()),
                common_sources=int(common.sum()),common_wet_fraction=float(wet[common].mean()),
                methods={})
            for method in ['independent','shared_pair']:
                error=previous[method+'__total_error_m_s'];norms=np.linalg.norm(error,axis=1)
                use=previous[method+'__common_pre']
                squared=np.sum(error[use]**2,axis=1)
                dry_share=float(squared[~wet[use]].sum()/squared.sum())
                largest=np.flatnonzero(use);largest=largest[np.argsort(norms[largest])[-10:][::-1]]
                diagnosis['methods'][method]=dict(subthreshold_fraction_of_squared_error=dry_share,
                    wet_metrics=error_metrics(error[use&wet]),subthreshold_metrics=error_metrics(error[use&~wet]),
                    largest_tracks=[dict(index=int(i),xy=detected[i],source_dbr=float(values_at(raw['after_dbr'],detected[i:i+1])[0]),
                        estimate_pixels=previous[method+'__uv_pixels'][i],truth_m_s=previous['truth_m_s'][i],
                        error_m_s=float(norms[i]),rejected=bool(previous[method+'__outlier'][i])) for i in largest])
            for representation,prepared in [('native',native_prepared),('rainfall',observed_prepared)]:
                for selection in ['frozen','redetected']:
                    points=detected if selection=='frozen' else np.asarray(feature.get_method(settings['fd_method'])(prepared[0],**settings['fd_kwargs']),dtype='f4').reshape(-1,2)
                    truth=sample(raw['interval_velocity'],points)
                    image0=native_images[0] if representation=='native' else observed_images[0]
                    source_value=values_at(image0,points)
                    for method in ['independent','shared_pair']:
                        encoded,scaling=encode_pair(prepared,method)
                        for level in [0,1,2,3]:
                            kw=dict(settings['lk_kwargs'],nr_levels=level)
                            uv,success,cv_error=track_uint8(encoded,points,kw)
                            xy=points.astype(float)
                            available=np.isfinite(truth).all(axis=1)&success
                            clear=np.column_stack([endpoint_clearance(np.isfinite(native_images[0]),xy),
                                                   endpoint_clearance(np.isfinite(native_images[1]),xy+uv)])
                            eligible=available&(clear>=10).all(axis=1)
                            rejected=np.zeros(len(points),bool)
                            if success.any():rejected[success]=detect_outliers(uv[success],settings['nr_std_outlier'],points[success],settings['k_outlier'],False)
                            error=uv.astype(float)*(1000/300)-truth
                            if representation=='native' and selection=='frozen' and level==3:
                                np.testing.assert_array_equal(uv,previous[method+'__uv_pixels'])
                                np.testing.assert_array_equal(success,previous[method+'__success']);native_reproductions+=1
                            row=dict(key=key,representation=representation,selection=selection,method=method,max_level=level,
                                detected=len(points),successful=int(success.sum()),eligible=int(eligible.sum()),
                                source_wet_fraction=float((source_value>=0).mean()) if len(points) else None,
                                total=error_metrics(error[eligible]),accepted=error_metrics(error[eligible&~rejected]),
                                wet=error_metrics(error[eligible&(source_value>=0)]),scaling=scaling)
                            summaries.append(row)
                            tag=f'{key}__{representation}__{selection}__{method}__l{level}__'
                            arrays.update({tag+'xy':points,tag+'uv':uv,tag+'success':success,tag+'eligible':eligible,
                                tag+'outlier':rejected,tag+'error_m_s':error,tag+'source_dbr':source_value})
            cases.append(diagnosis)
    save_npz(out/'diagnostics.npz',arrays)
    write(out/'cases.json',cases);write(out/'counterfactuals.json',summaries)
    functions=[DBTransformer,encode_pair,track_uint8,prepare_lk_images,detect_outliers]
    paths=sorted({Path(__file__).resolve()}|{Path(inspect.getfile(f)).resolve() for f in functions})
    frozen=out/'frozen_source';frozen.mkdir()
    for i,path in enumerate(paths):shutil.copyfile(path,frozen/f'{i:02d}_{path.name}')
    write(out/'experiment.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),pilot=str(p),
        pilot_config_sha256=checksum(p/'experiment.json'),native_tracking_reproductions=native_reproductions,
        source_hashes={str(path):checksum(path) for path in paths},
        packages={name:version(name) for name in ['numpy','scipy','pysteps','pysteps-param','opencv-python']},
        cases=[c['key'] for c in cases],conditions=len(summaries),
        purpose='Four-case diagnostic, selected because two evolving cases worsen slow mean error; outcome-selected, not validation',
        observation_operator='Exact DBTransformer(threshold=1).inverse_transform then transform. Preserve NaNs. Internal evolution histories untouched.',
        interpretation='Thresholding only saved scored images is an observation sensitivity, not a regenerated rainfall-constrained E5 experiment. Pyramid-depth counterfactuals are diagnostics, not new validated settings.',
        eligibility='Finite interval truth and 10km endpoints; NO Gaussian8 completeness requirement for newly detected points. Counts/errors are not directly interchangeable with prior Gaussian8 populations.',
        payload_sha256=checksum(out/'diagnostics.npz')))
    print('Completed',len(summaries),'diagnostic tracking runs;',native_reproductions,'native reproductions')


if __name__=='__main__':main()
