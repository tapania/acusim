"""Shared timing reference for complex room transfer columns."""
from itertools import product

import numpy as np
from .system import db


def images(hz, dimensions, seats, sources, reflection=.78, order=6):
    """Rigid rectangular room approximation, scalar amplitude per bounce.
    Unit monopoles, relative to 1 m. Returns [source, seat, frequency].
    """
    dims = np.asarray(dimensions)
    pts, src = np.asarray(seats),np.asarray(sources)
    f = np.asarray(hz)
    if (not 0<=reflection<=1 or not 0<=order<=16 or np.any(f<=0)
            or not np.isfinite(f).all() or not np.isfinite(dims).all()
            or any(not np.isfinite(x).all() or np.any(x<=0) or np.any(x>=dims)
                   for x in (pts,src))):
        raise ValueError("invalid room or points")
    grid = np.array([v for v in product(range(-order,order+1),repeat=3)
                     if sum(map(abs,v))<=order])
    weights = reflection**abs(grid).sum(axis=1)
    result = []
    for pos in src:
        mirror = (grid+grid%2)*dims + (1-2*(grid%2))*pos
        distance = np.linalg.norm(mirror[:,None]-pts,axis=2)
        if np.any(distance<1e-6):
            raise ValueError("source coincident with seat")
        delay = distance[:,:,None]/343
        result.append(np.sum(weights[:,None,None]*np.exp(-2j*np.pi*f*delay)
                             /distance[:,:,None],axis=0))
    return np.asarray(result)


def auxiliary(hz, mains, options, *, gains=(.25,.5,.75,1.), delays_ms=range(0,21,2)):
    """Mains and each optional sub transfer include the actual protective filters.
    Inputs are complex pressure per common stimulus at every seat, with calibrated
    source levels. Include silence and penalize spatial spread and lost output.
    """
    f = np.asarray(hz)
    p = np.asarray(mains)
    if p.ndim!=2 or p.shape[1]!=len(f) or not np.isfinite(p).all() or np.any(abs(p)<1e-12):
        raise ValueError("invalid main speaker data")
    ref = db(p).mean(axis=0)

    def cost(y):
        z = db(y)
        mean = z.mean(axis=0)
        return dict(spatial_db=float(z.std(axis=0).mean()),ripple_db=float(np.std(mean)),
                    lost_db=float(np.maximum(0,ref-mean).mean()))

    def assess(y,index=None,gain=0.,delay=0.):
        q = cost(y)
        return dict(index=index,gain=gain,delay_ms=delay,**q,
                    score=q['spatial_db']+.25*q['ripple_db']+.75*q['lost_db']+.08*gain**2)

    original = best = assess(p)
    for index,col in enumerate(options):
        if np.shape(col)!=p.shape or not np.isfinite(col).all():
            raise ValueError("auxiliary transfer shape mismatch")
        for g,sign,delay in product(gains,[1,-1],delays_ms):
            candidate = assess(p+sign*g*col*np.exp(-2j*np.pi*f*delay*.001),index,sign*g,delay)
            if candidate['score'] < best['score']:
                best = candidate
    return dict(original=original,best=best)


def excess_loss(hz, transmitted, reference, length_m):
    """Convert calibrated matched-line amplitude ratios into a loss curve.
    The reference already includes all explicitly modelled wall/slit losses.
    """
    f, p, q = map(np.asarray,(hz,transmitted,reference))
    if (f.ndim!=1 or len(f)<2 or p.shape!=q.shape or p.shape!=f.shape
            or not np.isfinite([p,q,f]).all() or np.any(f<=0) or np.any(np.diff(f)<=0)
            or length_m<=0 or np.any(abs(p)<=0) or np.any(abs(q)<abs(p))):
        raise ValueError("invalid insertion loss or apparent gain")
    return np.column_stack((f,np.log(abs(q/p))/length_m)).tolist()
