"""Passive pattern cartridges and replaceable coaxial waveguide experiments."""
from itertools import product
from math import pi, sqrt

import numpy as np
import acusim as ac
from acusim.design import piston_mass_g
from .geometry import rectangular_bem, path, cell
from .system import db, response, lr4


def chamber(hz, *, gap=None, length=22, slots=18, depth=40, pitch=75,
            cavities=(), cloth=0.):
    """190 × 190 × 160 test head, finite baffle, front and two side patches.
    Cavity volumes are deducted from the available 2.25 L net chamber.
    """
    d = dict(name="Coax chamber surrogate", hz=list(map(float,hz)),
             nodes=dict(front=0, rear=2.25), outlets=dict(front=dict(area_cm2=82)), ducts={},
             angles_deg=[[a,0] for a in (0,30,60,90,135,180)], threads=3)
    d['drivers'] = dict(mid=dict(front='front',back='rear',sd_cm2=82,
        mmd_g=9.1-2*piston_mass_g(82), cms_mm_N=1.51,rms_Ns_m=1.1,
        re_ohm=3.2,le_mH=.30,bl_Tm=5.1,volts=1,xmax_mm=4.65))
    patches = {'front':('+z',0,0,sqrt(8200),sqrt(8200))}
    for j,c in enumerate(cavities):
        cell(d,'cell'+str(j),'rear',**c)
        d['nodes']['rear'] -= c['volume_l'] + c['length_mm']*c['gap_mm']*c['width_mm']*1e-6
    if gap is not None:
        if gap <= 0 or slots*(gap+0.6)>50 or length > 80:
            raise ValueError("unprintable side stack")
        for key,sign in zip(('left','right'),'-+'):
            area = slots*gap*60/100
            path(d,key,'rear',key,length,area,gap=gap)
            d['ducts'][key]['sheet_Pa_s_m'] = cloth
            # Plenum at outer face of screen, distinct open neck and gross aperture.
            d['outlets'][key] = dict(area_cm2=30)
            d['nodes']['rear'] -= 50*60*length*1e-6
            patches[key]=(sign+'x',0,80-depth,60,50)
    if d['nodes']['rear'] <= 0:
        raise ValueError("cartridges exceed chamber volume")
    return rectangular_bem(d,(190,190,160),patches,pitch)


def pattern(d):
    ac.validate(d)
    sim = ac.simulate(d)
    spl = np.array([[v['spl_db'] for v in s['fields']] for s in sim['samples']])
    mid = np.array([s['drivers']['mid']['peak_mm'] for s in sim['samples']])
    relative = spl-spl[:,0,None]
    return dict(front_min_db=float(min(spl[:,0])),rear_mean_db=float(relative[:,-1].mean()),
                rear_worst_db=float(relative[:,-1].max()),mid90_mm=float(max(mid*10**((90-spl[:,0])/20))),
                pattern_rms_db=float(np.mean((np.maximum(-25,relative)-[0,-.6,-2.5,-6,-15,-20])**2)**.5),
                angles_db=relative.tolist())


def cartridge_search():
    tones = [300,450,600,750,900]
    sealed = pattern(chamber(tones))
    rows = []
    for gap,length,depth,cloth in product([.5,.75,1.2,1.75],[4,12,24],[50,90,125],[0,30,70,120,190]):
        spec = dict(gap=gap,length=length,depth=depth,cloth=cloth)
        r = pattern(chamber(tones,**spec))
        penalty = 2*max(0,sealed['front_min_db']-5-r['front_min_db']) + 4*max(0,r['mid90_mm']-1)
        rows.append((penalty+r['pattern_rms_db'],spec))
    best = min(rows,key=lambda a:a[0])[1]
    f = list(range(300,901,50))
    checks = []
    for error,pitch in [(0,75),(0,42),(-.1,55),(.1,55)]:
        spec = {**best,'gap':best['gap']+error}
        checks.append(dict(error=error,pitch=pitch,**pattern(chamber(f,pitch=pitch,**spec))))
    ref = pattern(chamber(f,pitch=42))
    passed = all(r['front_min_db'] >= ref['front_min_db']-5 and r['mid90_mm'] <= 1
                 and r['rear_worst_db']<=-12 for r in checks)
    return dict(best=best,checked=len(rows),hz=f,checks=checks,sealed=ref,passed=passed)


def contour(radius, height, power, n):
    # Fixed surrogate cone and flange, followed by removable ring.
    wall = [[0.,10.],[20.,71.]]
    if radius > 71:
        wall.extend([[20.+height*(1-(1-u)**power),71+(radius-71)*u]
                     for u in np.linspace(0,1,n+1)[1:]])
    return wall


def guide(spec, hz, *, fine=False, spatial=0):
    """Uniform 20 mm source. Only relative far-field patterns are meaningful."""
    wall = contour(**spec,n=20 if fine else 8)
    d = ac.example('horn')
    del d['sweep'], d['goal']
    d.update(hz=list(map(float,hz)),name='Coax polar proxy, no absolute sensitivity',
             angles_deg=[[a,0] for a in (0,15,30,45,60,75)])
    d['drivers']['mid']['sd_cm2'] = pi
    d['outlets']['throat']['area_cm2'] = pi
    if spatial:
        del d['horn']
        # Subdivide the surrogate cone, maintaining the same inlet and mouth.
        cone = [[20*u,10+61*u] for u in np.linspace(0,1,spatial+1)[:-1]]
        d['horn3d'] = dict(sections_mm=[[z,2*r,2*r,2] for z,r in cone+wall[1:]],cells=spatial)
    else:
        d['horn'] = dict(wall_mm=wall,modes=18 if fine else 10,elements=96 if fine else 42)
    return d


def cut(d):
    ac.validate(d)
    data = ac.simulate(d)['samples']
    level = np.array([[v['spl_db'] for v in s['fields']] for s in data])
    return level-level[:,0,None]


def waveguide_search():
    train = np.array([3000,3500,4000,5000,6500,8000])
    target = np.array([0,-.4,-1.5,-3.3,-6,-10])
    def error(pattern):
        return float(np.mean((pattern-target)**2)**.5)
    options = [dict(radius=r,height=h,power=p) for r,h,p in
               product((81,90,100),(3,7,12,16),(1.,1.5,2.))]
    control = dict(radius=71,height=0,power=1.)
    best = min(options,key=lambda s:error(cut(guide(s,train))))
    hz = np.arange(3000,8100,100)
    held = ~np.isin(hz,train)
    results = {}
    for name,spec in [('plain',control),('ring',best)]:
        coarse = cut(guide(spec,hz))
        fine = cut(guide(spec,hz,fine=True))
        results[name] = dict(held_rms_db=error(fine[held]),
                             mesh_rms_db=float(np.mean((fine-coarse)**2)**.5),
                             cuts=fine.tolist())
    return dict(best=best,hz=hz.tolist(),checked=len(options),**results)


def upper_split(hz, mid, tweeter, crossovers=(3000,3300,3600,3900,4200), max_delay=12):
    """Fit complex polar pressures [frequency, angle] at a common reference.
    Do not infer the final HF transfer function from normalized polar cuts.
    """
    f = np.asarray(hz)
    m, t = np.asarray(mid),np.asarray(tweeter)
    if (m.shape!=t.shape or m.ndim!=2 or len(f)!=len(m) or not np.isfinite([m,t]).all()
            or np.any(np.diff(f)<=0) or min(crossovers)<3000):
        raise ValueError("invalid input data or test crossover")
    best = None
    for fc in crossovers:
        if not (f[0]<=.75*fc and f[-1]>=1.4*fc):
            raise ValueError("missing crossover overlap")
        region = (f>=.75*fc)&(f<=1.4*fc)
        j = np.argmin(abs(f-fc))
        if min(abs(m[j,0]),abs(t[j,0]))<1e-10:
            continue
        gain = abs(m[j,0]/t[j,0])
        if not .25 <= gain <= 4:
            continue
        lo,hi = lr4(fc,'lowpass'),lr4(fc,'highpass')
        a,b = m*response(lo,f)[:,None],t*response(hi,f)[:,None]*gain
        for sign,delay in product((1,-1), range(-max_delay,max_delay+1)):
            y = a+sign*b*np.exp(-2j*pi*f[:,None]*delay/48000)
            axis = db(y[region,0])
            ratio = db(y[region])-axis[:,None]
            cost = np.std(axis)+np.mean(np.std(ratio,axis=0))+.5*np.mean(np.maximum(0,ratio))
            if best is None or cost < best['cost']:
                best = dict(hz=fc,gain_db=float(db(gain)),polarity=sign,cost=float(cost),
                            mid_samples=max(0,-delay),hf_samples=max(0,delay),
                            low_sos=lo.tolist(),high_sos=hi.tolist())
    if best is None:
        raise ValueError("no achievable crossover")
    return best
