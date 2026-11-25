"""Independent checks of paired-vector inference and signed error accounting."""
import numpy as np
from psteps_advect.joint_response import basis, fit_coefficients, error_budget
from psteps_advect.response_filters import pair_indices


def test_refined_basis_preserves_all_non_dc_modes():
    b=basis((12,14),[250,128,64,32,16,8,4,2])
    s=b.sum(0);s[0,0]=1
    np.testing.assert_allclose(s,1,atol=1e-15)
    assert np.all(b[:,0,0]==0)


def test_discrete_disk_includes_all_integer_boundary_pixels():
    from psteps_advect.response_filters import disk_response
    y,x=np.indices((250,250))
    distance_squared=np.minimum(y,250-y)**2+np.minimum(x,250-x)**2
    mask=distance_squared<=15**2
    assert mask.sum()==709
    kernel=np.fft.ifft2(disk_response((250,250),15)).real
    np.testing.assert_allclose(kernel,mask/709,atol=1e-17)


def test_physical_huber_fit_limits_large_error_influence_without_deletion():
    x=np.ones((100,1));y=np.full(100,.6);y[0]=50
    w=np.full(100,.01)
    ordinary=fit_coefficients(x,y,w,'ordinary')
    robust=fit_coefficients(x,y,w,'huber')
    np.testing.assert_allclose(ordinary,[y.mean()],atol=1e-8)
    np.testing.assert_allclose(robust,[.6+1/99],atol=1e-6)
    assert len(y)==100


def test_error_budget_retains_negative_cross_term_and_bias():
    rng=np.random.default_rng(7);xy=rng.uniform(0,100,(40,2))
    truth=rng.normal(size=(40,2))+[4,3];filtered=.6*truth+[1,1]
    observed=.9*truth+rng.normal(0,.1,truth.shape)+[.5,.3]
    result=error_budget(truth,filtered,observed,pair_indices(xy))
    assert result['checks'].max()<1e-12
    assert np.all(result['mse'][3]<0)
    expected=np.mean((observed-truth)**2,axis=0)
    np.testing.assert_allclose(result['mse'][0],expected)
    np.testing.assert_allclose(result['variance'][0]+result['bias'][0]**2,expected)


def test_weights_balance_fields_components_and_beta():
    from psteps_advect.joint_response import field_data
    counts=np.array([20,40,25]);offsets=np.r_[0,np.cumsum(counts)]
    bank=dict(support=counts,offsets=offsets,beta=np.array([2.3,2.3,3.1]),
        means=np.zeros((3,2)),lk=np.zeros((sum(counts),2)),
        refined=np.ones((sum(counts),2,2)))
    _,_,weights=field_data(bank,np.arange(3),'refined')
    chunks=np.split(weights,np.cumsum(counts[:-1])*2)
    np.testing.assert_allclose([w.sum() for w in chunks],[.25,.25,.5])
    np.testing.assert_allclose(weights.sum(),1.)


def test_fitted_models_are_unchanged_by_test_cohort_targets(tmp_path,monkeypatch):
    from psteps_advect import joint_response as module
    rng=np.random.default_rng(31);nfields=12;n=20
    x=rng.normal(size=(nfields*n,2,2));y=x@np.array([.4,.7])
    bank=dict(support=np.full(nfields,n),offsets=np.arange(nfields+1)*n,
        beta=np.tile([2.3,3.1],6),cohort=np.r_[np.zeros(8,int),np.ones(4,int)],
        member=np.repeat(np.arange(6),2),means=np.zeros((nfields,2)),
        truth=x.sum(-1),lk=y,refined=x,original=x,analytic=x)
    specs=[dict(name='identity',kind='identity',loss='ordinary',penalty=0.)]
    for kind in ('refined','original','gaussian','disk'):
        for loss in module.LOSSES:
            row=dict(name=kind+'_'+loss,kind=kind,loss=loss,penalty=0.)
            if kind in ('gaussian','disk'):row.update(column=0,width_km=8.)
            specs.append(row)
    monkeypatch.setattr(module,'candidate_specifications',lambda:specs)
    snapshots=[]
    for run in range(2):
        archive=tmp_path/str(run);archive.mkdir();(archive/'bank.npz').write_bytes(b'unit-test fixture')
        models,primary=module.fit_models(bank,archive)
        snapshots.append((models,primary['name']))
        bank['lk'][8*n:]+=10000
    assert snapshots[0][1]==snapshots[1][1]
    for a,b in zip(snapshots[0][0],snapshots[1][0]):
        np.testing.assert_array_equal(a['gains'],b['gains'])
        assert a['cv_mse']==b['cv_mse']
