"""Paired comparisons of crossover, driver and room geometry."""
from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import butter, sosfreqz

import acusim as ac
from .geometry import bass

FS = 48000
TRAIN = list(product([1.8,2.2,2.6], [.9,1,1.1], [.55,.85]))
HELD = list(product([1.95,2.35,2.8], [.85,.95,1.05,1.15], [.4,.7,.95]))
REFERENCE = (2.215,1,0)


def db(x):
    return 20*np.log10(np.maximum(abs(x), 1e-14))


def lr4(fc, kind):
    return np.tile(butter(2, fc, kind, fs=FS, output="sos"), (2,1))


def response(sos, hz):
    return sosfreqz(sos, worN=hz, fs=FS)[1]


def head_table(path):
    data = np.loadtxt(path, delimiter=',', ndmin=2)
    if (data.shape[1] != 4 or len(data)<4 or np.any(data[:,3] < 0)
            or not np.isfinite(data).all()):
        raise ValueError("need increasing Hz, real Pa, imaginary Pa, peak mm")
    return CubicSpline(data[:,0], data[:,1:], extrapolate=False)


def propagation(hz, t, seats):
    d,h,g = np.asarray(seats).T
    def path(y, z, x):
        def direct(height):
            r = np.hypot(np.hypot(d+.126+y,x),h-height)[:,None]
            return d[:,None]/r*np.exp(-2j*np.pi*hz*(r-d[:,None])/343)
        return direct(z)+g[:,None]*direct(-z)
    return (path(t.motor_y*.001,t.height*.001,.112), path(t.pipe_y*.001,.071,0),
            path(-.126,1,0))


@dataclass(frozen=True)
class Split:
    hz: int
    gain_db: float
    head_samples: int


class System:
    def __init__(self, t, hz, head, *, seats=TRAIN, reference=False, **conditions):
        self.f = f = np.asarray(hz)
        if f.min() > 30 or f.max() < 400:
            raise ValueError("include 30 Hz through 400 Hz")
        self.design, self.litres, lid = bass(t, f, **conditions)
        ac.validate(self.design)
        sim = ac.simulate(self.design, reference=reference)
        self.warnings = sim['warnings']
        rows = sim['samples']
        def flow(k):
            return np.array([complex(*s['outlets_m3_s'][k]) for s in rows])
        self.woofer = (flow('A')+flow('B'))*1.204j*f/2
        self.port = flow('V')*1.204j*f/2
        self.top = np.array([complex(*s['nodes_pa'][lid]) for s in rows])
        self.speed = np.array([max(v['peak_m_s'] for k,v in s['ducts'].items()
                                  if k.startswith('vent')) for s in rows])
        self.x = np.array([s['drivers']['A']['peak_mm'] for s in rows])
        self.power = np.array([s['watts'] for s in rows])
        current = np.array([abs(complex(*s['drivers']['A']['current_a'])) for s in rows])
        self.limit = np.minimum.reduce([np.full(len(f),18.),5/current,
                                       np.sqrt(90/self.power),11.5/self.x,17/self.speed])
        self.band = (f>=100)&(f<=400)
        self.mid_f = f[self.band]
        real, imag, self.travel = head(self.mid_f).T
        if not np.isfinite([real,imag,self.travel]).all():
            raise ValueError("head data must cover crossover band")
        self.mid = real+1j*imag
        w,v,self.head_path = propagation(self.mid_f,t,[REFERENCE]+list(seats))
        self.vent = v*self.port[self.band]
        self.low = self.vent + w*self.woofer[self.band]
        self.protect = butter(4,22,'highpass',fs=FS,output='sos')

    def filters(self, fc):
        return np.vstack([self.protect,lr4(fc,'lowpass')]), lr4(fc,'highpass')

    def align(self, fc):
        f = self.mid_f
        lo,hi = self.filters(fc)
        j = np.argmin(abs(f-fc))
        if abs(f[j]-fc)>1e-6:
            raise ValueError("include crossover on frequency grid")
        ratio = (self.mid[j]*self.head_path[0,j]*response(hi,f)[j] /
                 (self.low[0,j]*response(lo,f)[j]))
        return Split(fc,float(db(ratio)),int(np.rint(np.angle(ratio)*FS/(2*np.pi*fc))))

    def evaluate(self, split):
        f = self.mid_f
        lo,hi = self.filters(split.hz)
        lg = 10**(split.gain_db/20)*response(lo,f)
        hg = np.exp(-2j*np.pi*f*split.head_samples/FS)*response(hi,f)
        total = self.low*lg+self.mid*self.head_path*hg
        rel = db(total/total[0])
        dip = rel[1:,(f>=140)&(f<=340)].min(axis=1)
        leak = db(self.vent[0]*lg/total[0])
        raw = self.woofer+self.port
        j = np.argmin(abs(self.f-30))
        lf = (self.f>=30)&(self.f<=120)
        scale = .632455532/np.maximum(abs(raw[lf]),1e-14)
        mask = (self.f>=185)&(self.f<=265)
        metrics = dict(span_db=np.ptp(db(total[0])), median_db=np.median(dip),
                       p10_db=np.percentile(dip,10), port_db=leak[(f>=200)&(f<=350)].max(),
                       mid_mm=max(self.travel*abs(hg)*.632455532/abs(total[0])),
                       lid_db=db(self.top[mask]).max(), litres=self.litres,
                       max30_db=db(raw[j]*self.limit[j]/2e-5),
                       speed90_m_s=max(self.speed[lf]*scale),
                       headroom90_db=min(db(self.limit[lf]/scale)))
        return ({k:float(v) for k,v in metrics.items()},
                np.column_stack((f,db(total[0]/2e-5),np.percentile(rel[1:],[10,50,90],axis=0).T,leak)))

    def dsp(self, split):
        lo, hi = self.filters(split.hz)
        return dict(fs_hz=FS, status='Model alignment only. No high frequency or limiter protection.',
                    bass_each=dict(gain_db=split.gain_db, samples=max(-split.head_samples,0), sos=lo.tolist()),
                    head=dict(gain_db=0, samples=max(split.head_samples,0), sos=hi.tolist()))
