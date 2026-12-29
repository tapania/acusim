"""Independent 3D checks with no geometry search on the verification mesh."""
import numpy as np
import acusim as ac
from .head import chamber, guide, cut
from .geometry import bass, tower_bem
from .system import FS, HELD, REFERENCE, db, lr4
from scipy.signal import butter


def assembly(t,split,hz,pitch):
    """Two rigid obstacles coupled through the exterior. No plinth, no stand."""
    d,_,_ = bass(t,hz)
    # Exterior load replaces the approximate disk and outlet correction.
    # geometry.bass puts this correction immediately downstream of the tap.
    section = next(v for k,v in d['ducts'].items()
                   if k.startswith('vent') and v['from']=='tap')
    section['length_mm'] += (8/(3*np.pi)-.61)*(45+t.exit)
    tower_bem(d,t,pitch)
    head = chamber(hz,pitch=pitch)
    for k in ('drivers','nodes','outlets'):
        if set(head[k]) & set(d[k]):
            raise ValueError("overlapping names")
        d[k].update(head[k])
    a,b = d['bem'],head['bem']
    base, source = len(a['vertices_mm']),len(a['sources'])
    a['vertices_mm'].extend([[x,y+539,z+46] for x,y,z in b['vertices_mm']])
    a['triangles'].extend([[i+base,j+base,k+base,s+source if s>=0 else s]
                           for i,j,k,s in b['triangles']])
    a['sources'].extend(b['sources'])
    d['threads']=3
    for name in 'AB':
        d['drivers'][name].update(volts=10**(split.gain_db/20),fs_hz=FS,
            delay_ms=max(0,-split.head_samples)*1000/FS,
            sos=np.vstack([butter(4,22,'highpass',fs=FS,output='sos'),lr4(split.hz,'lowpass')]).tolist())
    d['drivers']['mid'].update(fs_hz=FS,delay_ms=max(0,split.head_samples)*1000/FS,
                               sos=lr4(split.hz,'highpass').tolist())
    return d


def verify_assembly(t,split,hz,pitch):
    d = assembly(t,split,hz,pitch)
    seats = [REFERENCE]+HELD
    d['points_mm'] = [[0,sign*h*1000-461,126+1000*dist] for dist,h,_ in seats for sign in [1,-1]]
    info = ac.validate(d)
    sim = ac.simulate(d)
    field = np.array([[complex(*v['pa']) for v in s['fields']] for s in sim['samples']])
    r,h,g = np.asarray(seats).T
    p = (field[:,::2]+g*field[:,1::2])*r
    dip = db(p[:,1:]/p[:,:1])[(np.asarray(hz)>=140)&(np.asarray(hz)<=340)].min(axis=0)
    return dict(mesh=info['mesh'],warnings=sim['warnings'],hz=list(hz),
                span_db=float(np.ptp(db(p[:,0]))), median_db=float(np.median(dip)),
                p10_db=float(np.percentile(dip,10)),direct_db=db(p[:,0]/2e-5).tolist())


def polar_check(d):
    ac.validate(d)
    p = ac.polar(d,step_deg=10,sphere_order=12)
    return dict(mesh=p.get('mesh',{}),warnings=p['warnings'],
                worst_power_fraction=max(abs(s['power_error_fraction']) for s in p['samples']),
                values=[{k:s[k] for k in ('hz','listening_window_db','early_reflections_db',
                                         'sound_power_db','spdi_db','power_error_fraction',
                                         'horizontal_norm_db','vertical_norm_db')} for s in p['samples']])


def verify_guide(spec):
    hz=[3000,4000,5000,6500,8000]
    axis=cut(guide(spec,hz,fine=True))
    data = {}
    for cells in (6,10):
        d = guide(spec,hz,spatial=cells)
        pattern = cut(d)
        data[str(cells)] = dict(rms_vs_axisymmetric=float(np.mean((axis-pattern)**2)**.5),
                                **polar_check(d))
    return data
