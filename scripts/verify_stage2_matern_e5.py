"""Independent readback of pair support, error labels, motion and aggregate rates."""
import json
import shutil
import cv2
import numpy as np
import pandas as pd
from stage2_matern_e5 import OUT, PARENT, AMPS, BLOCKS
from psteps_advect.e2_sources import checksum
from psteps_advect.e2_backward import measure

def main():
    cv2.setNumThreads(1)
    c=json.loads((PARENT/"experiment.json").read_text())
    roots=json.loads((OUT/"manifest.json").read_text())
    for p,h in roots["sources"].items():
        assert checksum(p)==h
    fields=pd.read_csv(OUT/"field_statistics.csv").query('generator=="Matern"').set_index("key")
    inputs={}; fresh=[]; pairs=0
    for env in range(6):
        for block in BLOCKS:
            for amp in AMPS:
                for rate in c["rates"]:
                    prefix=f"e{env}_m{block:03d}_a{amp:.2f}_{rate}"
                    original=None
                    for condition in ("transport","evolving"):
                        key=f"{prefix}_{condition}"
                        r=json.loads((OUT/"pairs"/(key+".json")).read_text())
                        p=OUT/"pairs"/(key+".npz"); inputs[key]=checksum(p)
                        assert inputs[key]==r["payload_sha256"] and r["missing_mask_preserved"]
                        with np.load(p) as z:
                            before,after,back=(z[k] for k in ("before_dbr","after_dbr","backward_displacement"))
                            if original is None:
                                original=(before,back,np.isfinite(after))
                            else:
                                for a,b in zip(original,(before,back,np.isfinite(after))):
                                    np.testing.assert_array_equal(a,b)
                            valid=z["gaussian8_eligible"]
                            np.testing.assert_array_equal(valid,(~z["outlier_mask"]) & z["endpoint_valid"] &
                                z["boundary_valid"] & np.isfinite(z["predictions"][[0,3]]).all(axis=(0,2)))
                            dif=z["velocity_m_s"][valid]-z["predictions"][3,valid]
                            pct=np.count_nonzero((dif*dif).sum(axis=1)>100)/valid.sum()
                            np.testing.assert_allclose(pct,fields.loc[key,"exceed10"],atol=1e-14)
                            for i,comp in enumerate("UV"):
                                np.testing.assert_allclose(dif[:,i].mean(),fields.loc[key,"bias8_"+comp],atol=1e-12)
                            if block==0 and amp==.75 and rate==list(c["rates"])[env%3]:
                                replay,rec=measure(before,after,back,c["sources"]["lk_parameters"])
                                for k in ("xy","tracked_uv_pixels","outlier_mask","gaussian8_eligible","predictions"):
                                    np.testing.assert_array_equal(replay[k],z[k])
                                fresh.append(key)
                        pairs+=1
    assert pairs==len(fields)==288 and len(fresh)==12
    for name in ("summarise_stage2_matern_e5.py","verify_stage2_matern_e5.py"):
        shutil.copyfile(__file__.replace("verify_stage2_matern_e5.py",name),OUT/name)
    checks=dict(pairs=pairs,paired_histories=144,independent_blocks=24,
        replayed_native_lk=fresh,all_pair_hashes_and_labels_verified=True,
        archived_comparators_verified_in_analysis=288,payload_sha256=inputs,
        result_sha256={p.name:checksum(p) for p in OUT.iterdir() if p.suffix in (".csv",".gz",".pdf",".png",".py")})
    (OUT/"verification.json").write_text(json.dumps(checks,indent=2)+"\n")
    print("Verified",pairs,"Matérn pairs and",len(fresh),"fresh LK replays")

if __name__=="__main__":main()
