"""Falsifiable follow-ups. Default driver, material and room perturbations are scenarios."""
from dataclasses import replace
from math import pi
import numpy as np
from scipy.signal import butter, bilinear
from scipy.optimize import least_squares

import acusim as ac
from .system import FS, db, response
from .geometry import bass, cell, path
from .panel import plate
from .drive import Motor, tone, balance
from .room import images, auxiliary
from .search import next_experiment


def panel_study(t):
    # Compare coupons of equal footprint, plus the longest clear side bay.
    f = np.arange(60.,1501.,2.)
    materials = {'mdf':([[19,3,740]],.04), 'polymer':([[3,2,1250]],.03),
                 'cast':([[1.5,2,1250],[8,9,1750],[1.5,2,1250]],.025)}
    def summary(w,h,stack,eta,n):
        r = plate(w,h,stack,eta,f,cells=(n,n))
        y = db(r['pressure_pa']/2e-5)
        return dict(mass_kg=float(r['mass_kg']),first_hz=float(r['modes_hz'][0]),
                    peak_db_spl_per_pa=float(max(y)),peak_hz=float(f[y.argmax()]))
    out = {k:summary(180,180,*v,6) for k,v in materials.items()}
    span = max(t.lower-90-9.5,t.upper-t.lower-19,832-t.upper-9.5)
    out['side_bay'] = [summary(280,span,*materials['mdf'],n) for n in (4,8)]
    return out


def cartridge(gap, depths, hz):
    """1D head test fixture with a 120 mm closed back and optional shunt cells."""
    d = ac.example('slit')
    d.pop('goal')
    d.pop('sweep')
    d.update(hz=list(map(float,hz)),ducts={},nodes=dict(front=0,back=0))
    path(d,'body','back','end',120,155,.12)
    for j,depth in enumerate(depths):
        cell(d,'shunt'+str(j),'end',volume_l=depth*.005,length_mm=14,gap_mm=gap,width_mm=480)
    ac.validate(d)
    sim = ac.simulate(d)
    return np.array([db(complex(*s['nodes_pa']['back'])) for s in sim['samples']])


def absorber_study():
    f = np.arange(850,1851,10)
    plain = cartridge(.7,[],f)
    choices = [(g,depths) for g in (.5,.7,.9,1.1) for depths in
               ([6,10,16],[8,12,16],[6,8,12],[12,12,12],[6,6,6])]
    # Each cell covers 50 cm². Include manufacturing spread in selection.
    values = np.array([[cartridge(g+b,d,f) for g,d in choices] for b in (-.1,0,.1)])
    k = values.max(axis=(0,2)).argmin()
    suggested = next_experiment(values[:,:,::10],[sum(d) for _,d in choices],1.5)
    return dict(control_db=float(max(plain)),gap=choices[k][0],depths=choices[k][1],
                worst_peak_db=float(values[:,k].max()),trials=len(choices),
                next_coupon=choices[suggested['next']],predicted_db=values[:,:,::10].tolist(),
                hypotheses_mm=[-.1,0,.1],hz=f[::10].tolist(),options=choices)


def room_study():
    dims=[4.6,6.,2.65]
    seats=[[x,y,1.] for x in (1.55,2.3,3.05) for y in (3.45,3.8,4.15)]
    main=[[1,.8,.46],[3.6,.8,.46]]
    options=[[.35,3.8,.25],[2.3,5.6,.25],[4.3,1.,.25],[2.3,4.6,.25]]
    f = np.arange(30,101,2)
    result = dict(room_m=dims,seats=seats,mains=main,options=options)
    for order in (5,9):
        h = images(f,dims,seats,main+options,order=order)
        result[str(order)] = auxiliary(f,h[0]+h[1],h[2:])
    return result


def vibration_study(t):
    f = np.arange(30.,161.,5.)
    data = []
    for drive in 'AB':
        model,_,_ = bass(t,f)
        model['drivers']['B']['bl_Tm'] *= .95
        model['drivers']['B']['mmd_g'] *= 1.03
        model['drivers']['B' if drive=='A' else 'A']['volts']=0
        ac.validate(model)
        rows = ac.simulate(model)['samples']
        def v(key):
            return np.array([complex(*q['drivers'][key]['velocity_m_s']) for q in rows])
        vent = np.array([complex(*q['outlets_m3_s']['V']) for q in rows])
        # Moving-mass reaction only. Replace with an actual accelerometer transfer.
        data.append([2j*pi*f*(v('A')-1.03*v('B')),2j*pi*f*(.014*(v('A')+v('B'))+vent)])
    return balance(f,*np.asarray(data).transpose(1,0,2))


def stress_study(t,litres,split):
    m = Motor(3.6,.00047,8.47,.00059898,3.08,.03991,.014,.0115)
    hot = replace(m,bl_drop=.25,stiffness_rise=.5,rise_c=30.)
    results = []
    for motor,k,label in [(m,0.,'linear'),(hot,1.,'assumed_hot')]:
        for f in (20,25,30,35,45,65,90):
            hp = butter(4,22,'highpass',fs=FS,output='sos')
            volts = 12*abs(response(hp,[f])[0])*10**(split.gain_db/20)
            stats = tone(motor,litres,f,volts,count=2,
                         vent=(pi*.045**2,.001*t.length+1.41*.045,7.,k))
            results.append(dict(scenario=label,hz=f,volts=volts,**stats))
    return results


def shelf(f, levels):
    """One common cut-only shelf. Fit alternate bins and report unused bins."""
    f,y = np.asarray(f),np.asarray(levels)
    def sos(pair):
        gain,fc=pair
        a = 10**(gain/40)
        w = 2*FS*np.tan(np.pi*fc/FS)
        b = a*np.array([a,w*np.sqrt(2*a),w*w])
        den = [1,w*np.sqrt(2*a),w*w*a]
        return np.concatenate(bilinear(b,den,fs=FS))[None,:]

    def error(pair):
        z = (y+db(response(sos(pair),f)))[::2]
        return z-z.mean()
    fit = least_squares(error,[-4,210],bounds=([-8,100],[0,400]))
    filtered = y+db(response(sos(fit.x),f))
    return dict(shelf_db=float(fit.x[0]),hz=float(fit.x[1]),sos=sos(fit.x).tolist(),
                held_span_db=float(np.ptp(filtered[1::2])),before_db=float(np.ptp(y[1::2])))
