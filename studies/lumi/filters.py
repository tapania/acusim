"""Reproduce the woofer-only DSP candidate. Requires the original Lumi VII archive."""
from copy import deepcopy
import argparse
from pathlib import Path
import json

import acusim
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.signal import sosfreqz

from lumi import archive, build, reduce_head

# Freeze one candidate so changes to the optimizer cannot move the test point.
FROZEN = np.array([18.000160233627135, 27.158438977059145, 24.921209063702864,
    .35000000041982116, .36694332432254395, 1.9486110420505611,
    28.822754746891952, 2.4999946157240536, 5.6376859416967715,
    62.77396776558261, .5802627351993277, -4.041438590453398])
SEED = np.array([18.118383463990394, 24.183041559229743, 26.09115986488562,
    .3500249955380958, .3503359843647986, 2.148135484050258,
    28.741812176954873, 2.131283980449236, 4.679106222788177,
    57.90821832633668, .5449003421756111, -4.52713057005864])


def interpolate(data, hz):
    """Interpolate complex boundary matrices, never total dB. No extrapolation."""
    f = data["f"]
    if min(hz)<min(f) or max(hz)>max(f):
        raise ValueError("outside sampled operator range")
    return {"f":hz, **{k:CubicSpline(f,data[k],axis=0)(hz) for k in ("E","I","O")}}


def coefficients(x):
    w = x[:3]*2*np.pi/48000
    a = np.sin(w)/(2*x[3:6])
    c = np.cos(w)
    b = (1+c)/2
    sos = np.stack((b,-2*b,b,1+a,-2*c,1-a),axis=1)
    for fc,q,gain in x[6:].reshape(2,3):
        w = fc*2*np.pi/48000
        a = np.sin(w)/(2*q)
        factor = 10**(gain/40)
        u = -2*np.cos(w)
        sos = np.vstack((sos,[1+a*factor,u,1-a*factor,1+a/factor,u,1-a/factor]))
    return sos/sos[:,3:4]


def candidate(original, x=FROZEN):
    dsp = deepcopy(original)
    dsp["name"] = "Lumi VII / excursion trial A"
    dsp["nominal_model"] = ("Prototype, one speaker. Unmeasured. Use instead of the original preset. "
                            "Begin at -30 dB relative to full scale. No limiter.")
    he = dsp["channels"][0]
    assert he["name"]=="HE" and dsp["fs_Hz"]==48000
    for i,idx in enumerate((0,1,2,7,8)):
        he["sections"][idx] = coefficients(x)[i].tolist()
        setting = he["settings"][idx]
        if i<3:
            setting.update(frequency_Hz=x[i], Q=x[i+3])
        else:
            fc,q,g = x[6+3*(i-3):9+3*(i-3)]
            setting.update(frequency_Hz=fc,Q=q,dB=g)
    return dsp


def fit(data,dsp):
    # Four bounding cases. Below 100 Hz the original head drive is very
    # small. Use the woofer ratio on the total for screening, then replay
    # the actual two-channel system in verify.py.
    f = np.arange(12,101,.25)
    short = {k:v[:40] for k,v in data.items()}
    data = interpolate(short,f)
    probes = {"one":36,"three":294}
    reduced = reduce_head(data,probes=probes)
    plants = []
    for kw in [{},{"end_mm":12,"delta_l":-1},{"end_mm":44,"delta_l":1},{"warm":1.2,"ql":6}]:
        p = build(data,dsp,probes=probes,reduced=reduced,**kw)
        rows = acusim.simulate(p)["samples"]
        plants.append([[complex(*r["fields"][0]["pa"]),complex(*r["fields"][1]["pa"]),r["drivers"]["HE"]["peak_mm"],
                        r["ducts"]["port"]["peak_m_s"],abs(complex(*r["drivers"]["HE"]["voltage_v"]))]
                       for r in rows])
    plant = np.array(plants)
    s = dsp["channels"][0]["settings"]
    x0 = np.r_[[25]*3,[a["Q"] for a in s[:3]], *[[a["frequency_Hz"],a["Q"],a["dB"]] for a in s[7:9]]]
    lo = [18]*3+[.35,.35,.55,22,.55,-4,36,.40,-11]
    hi = [40]*3+[2.1,2.4,2.4,41,2.5,7,80,2,-4]
    ph = np.arange(130,311,5)
    freq = np.r_[f,ph]
    z = np.exp(-2j*np.pi*freq[:,None]/48000)
    def response(x):
        a,b,c,_,d,e = coefficients(x).T
        return np.prod((a+z*(b+z*c))/(1+z*(d+z*e)),axis=1)
    db = lambda v:20*np.log10(abs(v))
    gd = lambda v:-np.gradient(np.unwrap(np.angle(v)),f)*1000/(2*np.pi)
    initial = response(x0)
    band = f>=30
    spl = db(plant[:,:,0]/2e-5)
    far_offset = db(plant[0,:,1]/plant[0,:,0])+8.69
    delay = gd(plant[0,:,0])
    stop = np.interp(f[~band],[12,20,24,26,28,30],[-58,-24,-10,-6,-2.2,-.75])

    def residual(x):
        ratio, crossover = np.split(response(x)/initial,[len(f)])
        error = spl+db(ratio)-82
        travel,flow,volts = (plant[:,:,2:].real*abs(ratio[None,:,None])).transpose(2,0,1)
        group = delay+gd(ratio)
        pos = lambda v:np.maximum(v,0).ravel()
        return np.r_[error[0,band],error[1:,band].ravel()*.17,
                     pos(error[0,band]-.10)*7,pos(db(ratio)[band]-.04)*3,
                     pos(error[0,band]+far_offset[band])*10,pos(-.72-error[0,band])*16,
                     pos(-.91-error[0,band])*8,
                     pos(travel[0]-1.34)*5,pos(travel[1:]-1.58)*1.7,
                     pos(flow[0]-5.82)*3,pos(flow[1:]-6.2)*2,pos(volts[0]-5)*2,
                     pos(error[0,~band]-stop),pos(group[band]-55)*.55,pos(group-62)*.4,
                     np.angle(crossover)*20,db(crossover)*3,
                     (x-x0)/np.array([6,6,6,1,1,1,6,1.3,4,8,.35,4])*.18]
    return least_squares(residual,SEED,bounds=(lo,hi),max_nfev=170,ftol=1e-7).x


def check_filters(dsp):
    out = {}
    for d in dsp["channels"]:
        sos = np.array(d["sections"])
        quant = sos.astype(np.float32).astype(float)
        radius = max(max(abs(np.roots(row[3:]))) for row in quant)
        f = np.geomspace(5,23900,20000)
        db = lambda h:20*np.log10(abs(h))
        mag = lambda b:db(sosfreqz(b,worN=f,fs=48000)[1]*d["gain_signed"])
        a = mag(sos)
        if radius>=1 or a.max()>=0:
            raise ValueError("unstable filter or zero sine headroom")
        out[d["name"]] = dict(max_pole_radius_float32=float(radius),peak_dbfs=float(a.max()),
            max_db_error_float32=float(abs(a-mag(quant))[a>-40].max()))
    return out


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("output",type=Path)
    parser.add_argument("--refit",action="store_true")
    args = parser.parse_args()
    data,dsp = archive(args.archive)
    result = candidate(dsp,fit(data,dsp) if args.refit else FROZEN)
    print(check_filters(result))
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
