"""Reconstruct published examples in native Acusim units. See README for assumptions."""

import math
from copy import deepcopy

from acusim.design import piston_mass_g


def dayton(hz, offset_mm=60.0, loss=0.02, length_mm=1000.0):
    """Rubino, Model Validation, RS100-4. Two segments, empty line."""
    sd = 35.3
    d = dict(
        front="cone",
        back="tap",
        re_ohm=3.1,
        le_mH=0.09,
        bl_Tm=2.86,
        sd_cm2=sd,
        mmd_g=4.263 - piston_mass_g(sd),
        cms_mm_N=0.7822,
        rms_Ns_m=0.81,
        volts=2.83,
    )

    def segment(a, b, mm):
        return {"from": a, "to": b, "length_mm": mm, "area_cm2": sd, "loss_Np_m": loss}

    return dict(
        name="Rubino RS100-4, empty line",
        notes="One air mass removed. Offset estimated from photo. Loss assumed unless calibrated. "
        "Inspect individual flows, the sum ignores outlet orientation and spacing.",
        nodes=dict(cap=0, tap=0, cone=0, end=0),
        drivers=dict(w=d),
        ducts=dict(
            stub=segment("cap", "tap", offset_mm), pipe=segment("tap", "end", length_mm - offset_mm)
        ),
        outlets=dict(cone=dict(area_cm2=sd), end=dict(area_cm2=sd)),
        hz=list(hz),
    )


def peerless(hz, passive=True, ql=20.0):
    """Dedieu's 0.5 L 830983, with or without the 830878."""
    rho, c, volume = 1.21, 344.0, 0.5

    def diaphragm(name, area_cm2, vas_l, fs, qms):
        k = rho * c * c * (area_cm2 * 1e-4) ** 2 / (vas_l * 1e-3)
        w = math.tau * fs
        return dict(
            front=name,
            back="box",
            sd_cm2=area_cm2,
            cms_mm_N=1000 / k,
            rms_Ns_m=k / (w * qms),
            mmd_g=1000 * k / w**2 - piston_mass_g(area_cm2, rho=rho),
            bl_Tm=0.0,
        )

    driver = diaphragm("cone", 13, 0.2, 142.27, 3.06)
    driver.update(re_ohm=4.093, bl_Tm=2.8, volts=2.0)
    m = dict(
        name="Peerless 830983, " + ("passive 830878" if passive else "sealed"),
        notes="One air mass removed per surface. WinISD project unavailable. "
        "2 V RMS, half space, no coil inductance. See replication study for leak assumption.",
        air=dict(rho=rho, c=c),
        hz=list(hz),
        nodes=dict(box=volume, cone=0),
        drivers=dict(w=driver),
        outlets=dict(cone=dict(area_cm2=13)),
    )
    if passive:
        m["drivers"]["pr"] = diaphragm("pr", 48, 3.2, 30, 10)
        m["nodes"]["pr"] = 0
        m["outlets"]["pr"] = dict(area_cm2=48, xyz_mm=[0, -100, 0])
    # Dedieu's leak is specified relative to the closed-box resonance.
    if ql:
        fc = 142.27 * math.sqrt(1 + 0.2 / volume)
        m["leaks"] = dict(box=math.tau * fc * volume * 0.001 / (rho * c * c * ql))
    return m


def satori(hz, other_l=1.5, inlet_r=0.61):
    """King, Satori MTM fig. 2, raw parallel woofers. No crossover."""
    r, length = 1.3 * 25.4, 6.5 * 25.4
    area = math.pi * r * r / 100
    gross_l = 7.625 * 21.75 * 13.125 * 0.0254**3 * 1000
    net_l = gross_l - area * length / 10000 - other_l
    drivers = {
        key: dict(
            front=key,
            back="box",
            sd_cm2=119,
            re_ohm=6.0,
            le_mH=0.09491,
            mmd_g=17.74 - piston_mass_g(119),
            bl_Tm=6.932,
            volts=2.83,
            cms_mm_N=1.447,
            rms_Ns_m=math.tau * 31.411 * 0.01774 / 5.466,
        )
        for key in ("upper", "lower")
    }
    return dict(
        name="King Satori MTM raw bass section",
        notes="Impedance and tuning only. Outlets treated as uncoupled baffled pistons. "
        "One air mass removed per woofer. No crossover, rear orientation or baffle diffraction.",
        nodes=dict(box=net_l, upper=0, lower=0, vent=0),
        drivers=drivers,
        hz=list(hz),
        ducts={
            "port": {
                "from": "box",
                "to": "vent",
                "area_cm2": area,
                "length_mm": length + inlet_r * r,
                "loss_Np_m": 0.02,
            }
        },
        outlets=dict(upper=dict(area_cm2=119), lower=dict(area_cm2=119), vent=dict(area_cm2=area)),
    )


def suspended(driver, hz, added_g):
    """Mms already includes the free-air load. Add only the test mass."""
    w = deepcopy(driver)
    w.update(back="rear", volts=0.242)
    w["mmd_g"] += added_g
    return dict(
        name=f"SEAS L16RNX plus {added_g:g} g",
        notes="Impedance test fixture. Fitted Mms includes air. Both faces pressure-released. "
        "Dummy transfer for solver bookkeeping. Ignore acoustic output.",
        nodes=dict(front=0, rear=0),
        drivers=dict(woofer=w),
        hz=list(hz),
        outlets=dict(front=dict(area_cm2=104), rear=dict(area_cm2=104)),
        boundary=dict(
            sources=["front", "rear"],
            probes=["dummy"],
            samples=[dict(hz=f, z=[[0, 0]] * 4, h=[[1, 0], [0, 0]]) for f in hz],
        ),
    )
