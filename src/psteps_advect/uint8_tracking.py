"""Explicit image quantisation and a small OpenCV LK adapter.

Call after native morphological preparation. Masks remain separate from the
uint8 images: filled pixels never certify observation availability.
"""
import cv2
import numpy as np


METHODS=('independent','shared_pair','fixed_20','fixed_30','fixed_40')
FIXED_LOW_DBR=-25.


def encode_pair(prepared,method):
    if method not in METHODS:raise ValueError(f'Unknown mapping: {method}')
    images=[np.ma.masked_invalid(image).copy() for image in prepared]
    if len(images)!=2 or any(image.count()==0 for image in images):
        raise ValueError('Two images with finite pixels are required')
    minima=[float(image.min()) for image in images]
    maxima=[float(image.max()) for image in images]
    if method=='independent':bounds=list(zip(minima,maxima))
    elif method=='shared_pair':bounds=[(min(minima),max(maxima))]*2
    else:bounds=[(FIXED_LOW_DBR,float(method.split('_')[1]))]*2
    output=[];diagnostics=[]
    for image,minimum,(low,high) in zip(images,minima,bounds):
        np.ma.set_fill_value(image,minimum)
        values=image.filled()
        # The baseline arithmetic and truncation match pySTEPS exactly.
        if high-low>1e-8:scaled=(values-low)/(high-low)*255
        else:scaled=values-low
        if method.startswith('fixed_'):scaled=np.clip(scaled,0,255)
        encoded=np.ndarray.astype(scaled,'uint8')
        valid=~np.ma.getmaskarray(image)
        output.append(encoded)
        diagnostics.append(dict(low_dbr=low,high_dbr=high,
            gain_codes_per_dbr=255/(high-low) if high-low>1e-8 else None,
            below_fraction=float((image.compressed()<low).mean()),
            above_fraction=float((image.compressed()>high).mean()),
            used_codes=int(len(np.unique(encoded[valid]))),valid_pixels=int(valid.sum())))
    return output,diagnostics


def track_uint8(images,points,lk_kwargs):
    if len(images)!=2 or any(image.dtype!=np.uint8 for image in images):
        raise ValueError('OpenCV adapter requires two uint8 images')
    points=np.asarray(points,dtype=np.float32).reshape(-1,2)
    if not np.isfinite(points).all():raise ValueError('Nonfinite source coordinates')
    if not len(points):
        return np.empty((0,2),dtype='f4'),np.zeros(0,bool),np.empty(0,dtype='f4')
    allowed={'winsize','nr_levels','criteria','flags','min_eig_thr','verbose'}
    if set(lk_kwargs)-allowed:raise ValueError('Unknown LK parameter')
    params=dict(winSize=tuple(lk_kwargs.get('winsize',(50,50))),
        maxLevel=lk_kwargs.get('nr_levels',3),criteria=tuple(lk_kwargs.get('criteria',(3,10,0))),
        flags=lk_kwargs.get('flags',0),minEigThreshold=lk_kwargs.get('min_eig_thr',1e-4))
    destination,status,error=cv2.calcOpticalFlowPyrLK(images[0],images[1],points.copy(),None,**params)
    success=status.reshape(-1).astype(bool)
    displacement=destination-points
    displacement[~success]=np.nan
    error=error.reshape(-1);error[~success]=np.nan
    return displacement,success,error
