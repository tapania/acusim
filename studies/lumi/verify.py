"""Build replayable designs, validate against Lumi VII and compare tuning choices."""
import argparse
from copy import deepcopy
import csv
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.signal import sosfreqz

import acusim
from lumi import archive, build, apply_dsp, reduce_head, PORT, C
from filters import candidate, check_filters, interpolate


def dump(path, obj):
    path.write_text(json.dumps(obj,allow_nan=False,separators=(",",":"))+"\n")


def save_table(path, data):
    with path.open("w",newline="") as fp:
        w=csv.writer(fp)
        w.writerow(data.keys())
        w.writerows(zip(*data.values()))


def measure(project):
    rows = acusim.simulate(project)["samples"]
    f = np.array(project["hz"])
    p = np.array([[complex(*v["pa"]) for v in x["fields"]] for x in rows])
    out = {"hz":f}
    out.update(zip(project["boundary"]["probes"],(20*np.log10(abs(p)/2e-5)).T))
    out["fb_db"] = out["far_front"]-out["far_back"]
    out["group_ms"] = -np.gradient(np.unwrap(np.angle(p[:,0])), f)*1000/(2*np.pi)
    for name in ("HE","Split"):
        d=[r["drivers"][name] for r in rows]
        out[name+"_mm"]=np.array([v["peak_mm"] for v in d])
        for unit,key in [("A","current_a"),("V","voltage_v")]:
            out[name+"_"+unit]=np.array([abs(complex(*v[key])) for v in d])
    out["mouth_m_s"]=np.array([abs(complex(*x["ducts"]["port"]["out_m3_s"]))*np.sqrt(2)/PORT for x in rows])
    out["port_m_s"]=np.array([x["ducts"]["port"]["peak_m_s"] for x in rows])
    return out


def summary(d):
    f=d["hz"]
    band=(f>=30-1e-8)&(f<=1000)
    out={}
    for k in ("axis_1m","axis_2m","axis_3m"):
        if k in d:
            y=d[k][band]
            out[k+"_low"]=y.min()
            out[k+"_high"]=y.max()
            out[k+"_span"]=np.ptp(y)
    for k in ("HE_mm","Split_mm","port_m_s","mouth_m_s","HE_V","Split_V","HE_A","Split_A"):
        i=d[k].argmax()
        out[k]=d[k][i]
        out[k+"_at"]=float(f[i])
    for h in (20,30,220,250,315,500,630,800,1000):
        if f.min()<=h<=f.max():
            out[f"axis{h}"]=np.interp(h,f,d["axis_1m"])
            out[f"fb{h}"]=np.interp(h,f,d["fb_db"])
    out["gd30_ms"]=np.interp(30,f,d["group_ms"])
    return out


def run(path, dest):
    dest.mkdir(exist_ok=True,parents=True)
    data,original=archive(path)
    trial=candidate(original)
    reduced=reduce_head(data)
    p=build(data,original,reduced=reduced)
    answer={"float32":check_filters(trial)}
    dump(dest/"Lumi-VII-Trial-A.json",trial)
    with ZipFile(path) as z:
        ref=np.loadtxt(BytesIO(z.read("Results/response.csv")),delimiter=",",skiprows=1)
    results=[]
    # Reuse the slot elimination for polar plots at each drive setting.
    directions={f"deg{deg}": -37+deg//5 for deg in range(0,181,5)}
    polar=build(data,original,probes=directions)
    for label,dsp in [("original",original),("trial",trial)]:
        apply_dsp(p,dsp)
        dump(dest/f"{label}.acusim.json",p)
        dump(dest/f"{label}.diagnostics.json",acusim.diagnose(p))
        d=measure(p)
        save_table(dest/f"{label}.csv",d)
        a=answer[label]=summary(d)
        apply_dsp(polar,dsp)
        pattern=acusim.simulate(polar)["samples"]
        levels=np.array([[v["spl_db"] for v in x["fields"]] for x in pattern])
        norm=levels-levels[:,0:1]
        save_table(dest/f"{label}.horizontal.csv",dict(hz=d["hz"],**dict(zip(directions,norm.T))))
        assert np.allclose(-norm[:,-1],d["fb_db"],atol=1.e-8)
        # Reversed driver test includes all cross-loading from the other driver.
        reverse=deepcopy(p)
        reverse["drivers"]["Split"]["volts"]*=-1
        rev=measure(reverse)["axis_1m"]
        a["reversed220"]=float(rev[d["hz"]==220][0])
        # Solve each channel under voltage drive. The muted motor stays connected.
        branch={}
        for name,other in [("HE","Split"),("Split","HE")]:
            single=deepcopy(p)
            single["drivers"][other]["volts"]=0
            branch[name]=np.array([complex(*s["fields"][0]["pa"])
                                   for s in acusim.simulate(single)["samples"]])
        spl=lambda x:20*np.log10(abs(x)/2.e-5)
        assert np.allclose(spl(branch["HE"]+branch["Split"]),d["axis_1m"],atol=1.e-7,rtol=0.)
        phase=np.angle(branch["HE"]/branch["Split"],deg=True)
        a["phase_delta220_deg"]=float(phase[d["hz"]==220][0])
        save_table(dest/f"{label}.crossover.csv",
                   dict(hz=d["hz"],woofer_db=spl(branch["HE"]),head_db=spl(branch["Split"]),
                        sum_db=d["axis_1m"],reversed_db=rev,phase_delta_deg=phase))
        if label=="original":
            assert np.array_equal(d["hz"],ref[:,0])
            errors={k:float(np.max(abs(d[k]-ref[:,idx]))) for k,idx in
                    [("axis_1m",3),("fb_db",6),("HE_mm",7),("Split_mm",8),("HE_A",9),
                     ("Split_A",10),("mouth_m_s",11),("HE_V",12),("Split_V",13),("h30_1m",14),("h60_1m",15)]}
            for file,matrix in [("Results/distances.csv", np.array([d[k] for k in ("axis_1m","axis_2m","axis_3m")]).T),
                                ("Results/horizontal.csv",norm)]:
                with ZipFile(path) as z:
                    ref2=np.loadtxt(BytesIO(z.read(file)),delimiter=",",skiprows=1)
                errors[file]=float(np.max(abs(matrix-ref2[:,1:])))
            assert max(errors.values())<1.e-5, errors
            answer["max_replay_error"]=errors
        # Compare actual C++ source voltage against SciPy's discrete filter response.
        for ch in dsp["channels"]:
            name=ch["name"]
            v=sosfreqz(ch["sections"],worN=data["f"],fs=dsp["fs_Hz"])[1]
            v*=ch["gain_signed"]*ch["amplifier_Vrms_per_fullscale_sine"]
            v*=np.exp(-2j*np.pi*ch["delay_samples"]*data["f"]/dsp["fs_Hz"])
            calc=np.array([complex(*s["drivers"][name]["voltage_v"]) for s in acusim.simulate(p)["samples"]])
            assert max(abs(v-calc))<1e-7
        fine,_=archive(path,"check")
        b=measure(build(fine,dsp))
        save_table(dest/f"{label}.fine.csv",b)
        a["max_fine_axis_delta_db"]=float(max(abs(b["axis_1m"]-np.interp(b["hz"],d["hz"],d["axis_1m"]))[1:-1]))
        a["max_fine_fb_delta_db"]=float(max(abs(b["fb_db"]-np.interp(b["hz"],d["hz"],d["fb_db"]))[1:-1]))
        results.append(d)

    # Re-evaluate the exact coupled design on an interleaved LF grid. These are
    # interpolated geometry operators. Duct and DSP propagation are recomputed.
    f=np.arange(100,1101)/10
    dense=interpolate({k:v[:41] for k,v in data.items()},f)
    probes={"axis_1m":36,"far_front":-37,"far_back":-1}
    # Hide every other low-frequency sample, reconstruct only its acoustic
    # matrices and verify the predicted levels against the actual solves.
    hidden=np.arange(1,38,2)
    thin=interpolate({k:v[:41:2] for k,v in data.items()},data["f"][hidden])
    for i,(tag,dsp) in enumerate([("original",original),("trial",trial)]):
        test=measure(build(thin,dsp,probes=probes))
        answer[tag]["withheld_max_error"]={
            k:float(max(abs(test[k]-results[i][k][hidden]))) for k in ("axis_1m","HE_mm","port_m_s")}
    hd=reduce_head(dense,probes=probes)
    model=build(dense,original,probes=probes,reduced=hd)
    for label,dsp in [("original",original),("trial",trial)]:
        apply_dsp(model,dsp)
        d=measure(model)
        save_table(dest/f"{label}.bass.csv",d)
        answer[label+"_bass"]=summary(d)
    d=model["drivers"]["HE"]
    d.update(volts=1,delay_ms=0)
    del d["fs_hz"],d["sos"]
    model["drivers"]["Split"]["volts"]=0
    rows=acusim.simulate(model)["samples"]
    speed=np.array([abs(complex(*row["drivers"]["HE"]["velocity_m_s"])) for row in rows])
    impedance=np.array([complex(*row["drivers"]["HE"]["z_ohm"]) for row in rows])
    save_table(dest/"impedance.csv",dict(hz=f,ohm=abs(impedance),phase_deg=np.angle(impedance,deg=True),
               real_ohm=impedance.real,imag_ohm=impedance.imag,cone_rms_m_s_per_v=speed))
    peaks=np.where((np.diff(abs(impedance))[:-1]>0)&(np.diff(abs(impedance))[1:]<0))[0]+1
    answer["impedance_peaks_hz"]=f[peaks].tolist()
    notch=(f>=24)&(f<=36)
    answer["impedance_min_between_peaks_hz"]=float(f[notch][abs(impedance[notch]).argmin()])
    answer["notch_hz"]=float(f[notch][speed[notch].argmin()])
    litres=p["boundary"]["volume_l"]
    answer["chamber_l"]=litres
    answer["helmholtz_hz"]=C/(2*np.pi)*np.sqrt(PORT/(litres*.001*(.422+8*.034/(3*np.pi))))
    answer["driver_fs_hz"]={"HE":1/(2*np.pi*np.sqrt(.0937*.00044)),
                            "Split":1/(2*np.pi*np.sqrt(.0027*.00147))}
    assert abs(answer["helmholtz_hz"]-answer["notch_hz"])<1
    assert answer["trial_bass"]["HE_mm"]<.80*answer["original_bass"]["HE_mm"]
    for distance in (1,2,3):
        span=f"axis_{distance}m_span"
        assert answer["trial"][span] < answer["original"][span]
    assert answer["trial"]["max_fine_axis_delta_db"]<.1
    assert answer["trial"]["max_fine_fb_delta_db"]<1.
    assert answer["trial"]["axis220"]-answer["trial"]["reversed220"]>30
    assert abs(answer["trial"]["axis220"]-answer["original"]["axis220"])<.2
    cases={"nominal":{}, "warm":{"warm":1.2},"small":{"delta_l":-1},"large":{"delta_l":1},
           "leak":{"ql":5},"heavy":{"mass":1.1,"spring":.9},"light":{"mass":.9,"spring":1.1},
           "damped":{"alpha":.31},"sparse":{"alpha":.055},"end12":{"end_mm":12},
           "end44":{"end_mm":44},"fine_line":{"step":.001},
           "cloth_mass5":{"extra_mass":.005},"cloth_mass10":{"extra_mass":.01}}
    for length in (374,384,404,414):
        cases["port"+str(length)]={"port_mm":length}
    for r in (90,100,110,120,125,130,140,150):
        cases["cloth"+str(r)]={"cloth":r}
    for name,kw in cases.items():
        red=None if ("cloth" in kw or "extra_mass" in kw) else reduced
        design=build(data,original,reduced=red,**kw)
        for tag,dsp in (("original",original),("trial",trial)):
            apply_dsp(design,dsp)
            out=measure(design)
            m=summary(out)
            if name=="fine_line":
                answer[tag]["max_step_delta_db"]=max(abs(out["axis_1m"]-results[int(tag=="trial")]["axis_1m"]))
            good=(out["hz"]>=250)&(out["hz"]<=630)
            m.update(fb_min=out["fb_db"][good].min(),fb_mean=out["fb_db"][good].mean())
            cases_row=dict(case=name,design=tag,**m)
            if name=="nominal" and tag=="original":
                table={k:[] for k in cases_row}
            for k,v in cases_row.items():
                table[k].append(v)
    assert answer["trial"]["max_step_delta_db"]<.001
    save_table(dest/"sensitivity.csv",table)

    # Combined stress cases on an independent grid. These ranges are assumptions,
    # not manufacturing statistics. No random seed affects the tuned preset.
    rng=np.random.default_rng(37491)
    f=np.unique(np.r_[np.arange(15.05,40,.2), np.arange(40,100,1.3)])
    scan=interpolate({k:v[:40] for k,v in data.items()},f)
    short=reduce_head(scan,probes=probes)
    stress=[]
    for i in range(48):
        kw=dict(delta_l=rng.uniform(-1,1),end_mm=rng.uniform(12,44),ql=rng.uniform(5,15),
                warm=rng.uniform(1,1.2),mass=rng.uniform(.9,1.1),spring=rng.uniform(.9,1.1),
                alpha=rng.uniform(.055,.31),qp=rng.uniform(20,40))
        m=build(scan,original,probes=probes,reduced=short,**kw)
        row=dict(**kw)
        for tag,dsp in [("original",original),("trial",trial)]:
            apply_dsp(m,dsp)
            a=summary(measure(m))
            for key in ["HE_mm","port_m_s","axis_1m_span","axis30"]:
                row[tag+"_"+key]=a[key]
        stress.append(row)
    save_table(dest/"stress.csv",{key:[x[key] for x in stress] for key in stress[0]})
    for key in ("HE_mm","port_m_s","axis_1m_span","axis30"):
        ratios=np.array([r["trial_"+key]/r["original_"+key] for r in stress])
        answer[key+"_lower"]=int((ratios<1).sum())
        if key in ("HE_mm","port_m_s"):
            answer[key+"_drop_pct"]=[float(100*(1-f(ratios))) for f in (max,np.median,min)]
    assert answer["HE_mm_lower"]==48 and answer["port_m_s_lower"]==48
    dump(dest/"verification.json",answer)
    print(json.dumps(answer,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.archive,args.output)
