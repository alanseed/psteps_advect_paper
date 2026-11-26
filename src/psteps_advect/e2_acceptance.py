"""Development-pilot review, including invertibility of the renderer map."""
from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from .cases_io import atomic_json
from .e2_sources import checksum, serial
from .e2_numerics import sample


def real_support_controls(output):
    """Recover exact known Gaussian responses on every supported pilot geometry."""
    from .e2_numerics import smooth
    from scipy.signal import fftconvolve
    from .e2_numerics import gaussian_kernel
    output=Path(output); rows=[]
    for path in sorted((output/'pairs').glob('*.npz')):
        record=json.loads(path.with_suffix('.json').read_text())
        if checksum(path)!=record['payload_sha256']:
            raise ValueError('Pilot field changed')
        with np.load(path) as z:
            use=z['eligible'];xy=z['xy'][use];field=z['interval_velocity']
        if len(xy)<20:
            continue
        candidates=[smooth(field,w)[0] for w in [6.,8.,10.]]
        predictions=[sample(v,xy) for v in candidates]
        for i,width in enumerate([6.,8.,10.]):
            loss=[float(np.mean((p-predictions[i])**2)) for p in predictions]
            recovered=[6.,8.,10.][np.argmin(loss)]
            assert recovered==width
            kernel=gaussian_kernel(width)
            explicit=np.array([fftconvolve(np.nan_to_num(v),np.outer(kernel,kernel),mode='same') for v in field])
            error=float(np.max(abs(sample(explicit,xy)-predictions[i])))
            assert error<1e-10
            rows.append(dict(key=path.stem,n=len(xy),known_sigma_km=width,recovered_sigma_km=recovered,
                             maximum_independent_convolution_error=error))
    report=dict(passed=bool(rows),geometries=len(rows)//3,controls=len(rows),records=rows,
                maximum_error=max((r['maximum_independent_convolution_error'] for r in rows),default=None),
                interpretation='Known synthetic filter outputs on unchanged actual accepted/eligible pilot locations; not fresh LK evidence for a Gaussian kernel.')
    atomic_json(output/'real_support_controls.json',serial(report))
    return report


def map_diagnostic(output):
    """Exact Jacobian corner checks for the bilinear map used by the inverse."""
    rows=[]; example=None
    for path in sorted((Path(output)/'pairs').glob('*.npz')):
        with np.load(path) as z:
            back=z['backward_displacement']
        yy,xx=np.indices(back.shape[1:]); source=back+np.stack([xx,yy])
        b=source[:,:-1,1:]-source[:,:-1,:-1]
        c=source[:,1:,:-1]-source[:,:-1,:-1]
        d=source[:,1:,1:]-source[:,1:,:-1]-source[:,:-1,1:]+source[:,:-1,:-1]
        det=lambda a,b:a[0]*b[1]-a[1]*b[0]
        corners=np.stack([det(b,c),det(b,c+d),det(b+d,c),det(b+d,c+d)])
        centre=det(b+d/2,c+d/2)
        rows.append(dict(key=path.stem,minimum_determinant=float(corners.min()),
                         folded_cells=int((corners.min(axis=0)<=0).sum())))
        if example is None and np.any(centre<0):
            points=sorted(np.argwhere(centre<0),key=lambda a:np.linalg.norm(a-[125,125]))
            for row,col in points[:20]:
                origin=np.array([col+.5,row+.5]); target=origin+sample(back,origin[None])[0]
                residual=lambda p:p+sample(back,np.array(p)[None])[0]-target
                solutions=[]
                for dx in [-2.,-1.,0.,1.,2.]:
                    for dy in [-2.,-1.,0.,1.,2.]:
                        answer=root(residual,origin+[dx,dy])
                        if answer.success and np.max(abs(residual(answer.x)))<1e-8 and all(np.linalg.norm(answer.x-v)>1e-4 for v in solutions):
                            solutions.append(answer.x)
                if len(solutions)>1:
                    example=dict(key=path.stem,source_xy=target,destination_roots=solutions,
                                 maximum_composition_error=max(np.max(abs(residual(v))) for v in solutions))
                    break
    return dict(pairs=len(rows),pairs_with_folded_cells=sum(r['folded_cells']>0 for r in rows),
                maximum_folded_cells=max(r['folded_cells'] for r in rows),example=example,records=rows)


def review(output):
    from .e2_experiment import validate
    output=Path(output); validate(output)
    if json.loads((output/'experiment.json').read_text()).get('tracking_direction')=='backward':
        from .e2_backward import report
        return report(output)
    verification=json.loads((output/'verification.json').read_text())
    if not verification['passed']:
        raise ValueError('Archive audit did not pass')
    diagnostic=map_diagnostic(output)
    atomic_json(output/'renderer_map_review.json',serial(diagnostic))
    report=json.loads((output/'pilot_report.json').read_text())
    report['renderer_unique_map_check_passed']=diagnostic['pairs_with_folded_cells']==0
    report['numerical_checks_passed'] &= report['renderer_unique_map_check_passed']
    report['accepted_for_main']=report['numerical_checks_passed']
    report['renderer_map_review_sha256']=checksum(output/'renderer_map_review.json')
    report['review_source_sha256']=checksum(__file__)
    groups=defaultdict(list)
    for path in (output/'pairs').glob('*.json'):
        row=json.loads(path.read_text()); groups[(row['job']['environment'],row['beta'],row['amplitude'])].append(row)
    report['condition_support']=[dict(environment=e,beta=b,amplitude=a,pairs=len(rows),
        common_scorable=sum(r['counts']['common_eligible']>=20 for r in rows),
        h8_scorable=sum(r['counts']['gaussian8_eligible']>=20 for r in rows),
        common_counts=[r['counts']['common_eligible'] for r in sorted(rows,key=lambda r:r['job']['block'])])
        for (e,b,a),rows in sorted(groups.items())]
    all_rows=[r for rows in groups.values() for r in rows]
    failures=sum(r['numerical_failures'] for r in all_rows)
    failed_pairs=sum(r['numerical_failures']>0 for r in all_rows)
    findings=[]
    if failures:
        findings.append(f"{failures} source points in {failed_pairs} pairs did not converge under the frozen solver. Recorded truth is not silently replaced by solver-diagnostic roots.")
    if diagnostic['pairs_with_folded_cells']:
        findings.append(f"{diagnostic['pairs_with_folded_cells']}/{len(all_rows)} interpolated renderer maps have locally folded cells. Low residual alone cannot certify unique finite-interval truth.")
    report['blocking_findings']=findings
    report['support_findings']=[
        f"Only {report['scorable_pairs']}/{len(all_rows)} pairs have >=20 vectors on broad common-kernel support; Gaussian8-specific eligibility must not silently replace paired-method support.",
        f"Conservative full-pyramid interior margin: {report['interior_margin_pixels']} pixels; any resulting empty interior must remain explicit."]
    report['next_step']='Review renderer/truth definition and comparison/interior support before a new pilot version or main freeze. Preserve the agreed beta range, motion amplitudes, source environments, and original random streams during numerical diagnosis.'
    atomic_json(output/'pilot_report.json',serial(report))
    return report


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    print(json.dumps(serial(review(parser.parse_args().output)),indent=2))
