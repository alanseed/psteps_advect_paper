"""Experiment 1: current-origin backward LK with optional global compensation."""
import numpy as np
from scipy.ndimage import map_coordinates, minimum_filter
from pysteps_param.advection.sparse import extract_sparse_vectors
from pysteps_param.advection.kriged_lk import interpolate_accepted_lk


def pullback(image, xy):
    """Bilinear sampling with complete observed source support; no wrap or dry fill."""
    image = np.asarray(image, float)
    xy = np.asarray(xy, float)
    shape = xy.shape[1:]
    coords = xy[::-1].reshape(2,-1)
    valid = np.isfinite(image)
    coverage = map_coordinates(valid.astype(float), coords, order=1, mode='constant', cval=0., prefilter=False)
    values = map_coordinates(np.where(valid,image,0.), coords, order=1, mode='constant', cval=0., prefilter=False)
    values[coverage < 1.-1e-10] = np.nan
    return values.reshape(shape)


def lattice(shape):
    yy,xx = np.indices(shape,dtype=float)
    return np.stack([xx,yy])


def align_previous(previous, global_displacement):
    g = np.asarray(global_displacement,float)
    if g.shape != (2,) or not np.isfinite(g).all():
        raise ValueError('Finite two-component global displacement required')
    return pullback(previous,lattice(previous.shape)-g[:,None,None])


def observed_at(mask, xy, radius=0):
    if radius:
        mask = minimum_filter(mask.astype(np.uint8),size=2*radius+1,mode='constant',cval=0).astype(bool)
    if not len(xy):
        return np.zeros(0,bool)
    # Strict bilinear support, including fractional endpoint coordinates.
    sampled = pullback(np.where(mask,1.,np.nan),np.asarray(xy).T)
    return np.isfinite(sampled)


def track(previous, current, g, seconds, pixel_metres, lk, *, compensated):
    """Native uv points from current to previous (aligned previous if compensated)."""
    if seconds <= 0 or pixel_metres <= 0:
        raise ValueError('Positive actual interval and pixel size required')
    target = align_previous(previous,g) if compensated else np.asarray(previous,float)
    sparse = extract_sparse_vectors(np.stack([current,target]),parameters=lk)
    xy = np.asarray(sparse.xy,float)
    uv = np.asarray(sparse.uv,float)
    radius = int(lk['lk_kwargs']['winsize'][0])//2
    endpoints = observed_at(np.isfinite(current),xy)&observed_at(np.isfinite(target),xy+uv)
    patches = observed_at(np.isfinite(current),xy,radius)&observed_at(np.isfinite(target),xy+uv,radius)
    accepted = ~sparse.outlier_mask & endpoints & patches
    total_backward = uv-np.asarray(g) if compensated else uv.copy()
    residual_backward = uv if compensated else uv+np.asarray(g)
    scale = pixel_metres/seconds
    arrays = dict(detected_xy=sparse.detected_xy,xy=xy,native_backward_pixels=uv,
        total_backward_pixels=total_backward,residual_backward_pixels=residual_backward,
        residual_forward_equivalent_m_s=-residual_backward*scale,
        total_forward_equivalent_m_s=-total_backward*scale,
        outlier_mask=sparse.outlier_mask,endpoint_valid=endpoints,base_patch_valid=patches,
        accepted_mask=accepted)
    summary = dict(counts={**sparse.counts,'accepted_supported':int(accepted.sum()),
        'accepted_outlier_but_unsupported':int((~sparse.outlier_mask&~(endpoints&patches)).sum())},
        base_patch_radius_pixels=radius,full_pyramid_support_certified=False,
        tracking_direction='current_to_previous',target='aligned_previous' if compensated else 'previous',
        status='vectors' if accepted.any() else 'no_supported_vectors')
    return arrays,summary


def reconstruct(arrays, shape, pixel_metres, seconds, g, settings):
    accepted = arrays['accepted_mask']
    residual = interpolate_accepted_lk(arrays['xy'][accepted],
        arrays['residual_forward_equivalent_m_s'][accepted],shape,
        pixel_size_metres=pixel_metres,**settings)
    if residual is None:
        return None
    total = residual+np.asarray(g)[:,None,None]*pixel_metres/seconds
    return dict(residual_forward_equivalent_m_s=residual,
                total_forward_equivalent_m_s=total,
                total_backward_pixels=-total*seconds/pixel_metres)
