"""Import Lumi VII geometry operators and DSP into Acusim, without executing archive code."""
from io import BytesIO
from pathlib import Path
import argparse
import json
from zipfile import ZipFile

import numpy as np
from numpy import pi

RHO, C = 1.2, 343.
SPLIT, HE, PORT = .00302, .0227, pi*.034**2
PROBES = {"axis_1m":36, "axis_2m":182, "axis_3m":294, "far_front":-37,
          "far_back":-1, "h30_1m":42, "h60_1m":48, "side_1m":54,
          "rear_1m":72, "up15_1m":112, "down15_1m":106}
SOURCES = ("head","liner","cone","mouth","basket","junction")


def archive(path, mesh="full"):
    with ZipFile(path) as z:
        with np.load(BytesIO(z.read(f"Model/{mesh}.npz")), allow_pickle=False) as arrays:
            data = {k: arrays[k] for k in ("f","E","I","O")}
        return data, json.loads(z.read("DSP/Lumi-VII.json"))


def reduce_head(data, cloth=120., extra_mass=0., probes=PROBES):
    """Eliminate coupled slot velocities. Keep both sides of the PC83 independent."""
    f, ext, interior = (data[k] for k in ("f","E","I"))
    omega = 2*pi*f
    n = (ext.shape[1]-3)//5
    i = np.arange(n)
    modes = np.cos((i[:, None]+.5)*i*pi/n)*np.sqrt(2/n)
    modes[:,0] /= np.sqrt(2)
    modes = np.kron(np.eye(5), modes)
    beta = np.sqrt((omega[:,None]/C)**2-(np.tile(i,5)*pi/.034)**2+0j)
    z = RHO*omega[:,None]/beta

    def modal(x):
        return (modes*x[:,None,:]) @ modes.T

    t = modal(np.cos(beta*.012))
    b = 1j*np.sin(beta*.012)
    # Unknowns ordered [four terminal flows | external slot speeds].
    slots = 5*n
    u = np.eye(4+slots)
    face = np.vstack((u[0]/SPLIT, u[4:], u[2]/HE, u[3]/PORT))
    pressure = ext @ face
    qin = t @ u[4:] + modal(b/z) @ pressure[:,1:-2]
    sheet = (cloth+1j*omega*extra_mass)[:,None,None]
    pin = t @ pressure[:,1:-2] + modal(b*z) @ u[4:] + sheet*qin
    cavity = interior[:,:,:1]*(u[1]/SPLIT) - interior[:,:,1:] @ qin
    residual = pin - cavity[:,1:]
    sol = np.linalg.solve(residual[:,:,4:], -residual[:,:,:4])
    transform = np.concatenate((np.broadcast_to(np.eye(4),(len(f),4,4)),sol),axis=1)
    loads = np.stack((pressure[:,0],cavity[:,0],pressure[:,-2],pressure[:,-1]),axis=1)
    field = data["O"][:, list(probes.values())] @ (face @ transform)
    return loads @ transform, field


def segment(y0,y1,tube=False,step=.004):
    cuts = [.208,.676,.334,.350,.534,.550,.574,.604,.724,.754,.264,.316]
    bounds = [y0]+sorted([x for x in cuts if min(y0,y1)<x<max(y0,y1)],reverse=y0>y1)+[y1]
    grid = np.concatenate([np.linspace(a,b,int(np.ceil(abs(b-a)/step)),endpoint=False)
                           for a,b in zip(bounds,bounds[1:])]+[[y1]])
    y = (grid[1:]+grid[:-1])/2
    # Internal rounded cross-section less transducer, braces, vent wall and sundries.
    r = np.maximum(0,np.maximum(.208-y,y-.676))
    area = .436*np.sqrt(.108**2-r**2)
    area -= (np.abs(y-.664)<.060)*(.00155/.120)
    area += .032*np.sqrt(np.maximum(0,.092**2-(y-.664)**2))
    if tube:
        area -= pi*np.where(np.abs(y-.285)<.026,.041**2,.0365**2)
    neck = (np.abs(y-.342)<.008)|(np.abs(y-.542)<.008)
    area -= neck*.0082+.0002/.66
    return np.abs(np.diff(grid)),area,np.sqrt(1+.2*neck)


def chamber(f, port_mm=394, end_mm=28, delta_l=0, alpha=.16, ql=10, qp=30, step=.004):
    """Two-terminal impedance of the lossy line, CLOSED ends and inlet loss."""
    lip = .088+port_mm/1000
    paths = [segment(lip,.112,True,step),segment(.664,lip,False,step),segment(.664,.772,False,step)]
    raw = sum(length@area for length,area,_ in paths)
    volume = raw+delta_l/1000
    gamma = 2j*pi*f/C + alpha*(f/250.)**.65

    def cascade(path):
        lengths, areas, factors = path
        a,b,c,d = 1.,0.,0.,1.
        for length,area,fac in zip(lengths,areas,factors):
            z = RHO*C*fac*raw/(area*volume)
            x = gamma*length*fac
            ch,sh = np.cosh(x), np.sinh(x)
            a,b,c,d = a*ch+b*sh/z, a*sh*z+b*ch, c*ch+d*sh/z, c*sh*z+d*ch
        return a,b,c,d

    def stub(path):
        a,_,c,_ = cascade(path)
        return c/a

    a,b,_,d = cascade(paths[1])
    y = np.zeros((len(f),2,2),complex)
    y[:,0,0] = d/b+stub(paths[2])
    y[:,1,1] = a/b+stub(paths[0])+volume*2*pi*30/(ql*RHO*C*C)
    y[:,0,1] = y[:,1,0] = -1/b
    z = np.linalg.inv(y)
    z[:,1,1] += RHO*(port_mm+end_mm)*.001*2*pi*30/(PORT*qp)
    return z,volume*1000


def pairs(mat):
    return np.stack((mat.real,mat.imag),axis=-1).reshape(len(mat),-1,2).tolist()


def motor(front, back, sd, mms, cms, fs, qms, re, le, bl, xmax, faces):
    return dict(front=front, back=back, sd_cm2=sd*1e4,
                mmd_g=mms-faces*1000*8*RHO*(sd/pi)**1.5/3, cms_mm_N=cms,
                rms_Ns_m=2*pi*fs*mms*.001/qms, re_ohm=re, le_mH=le, bl_Tm=bl, xmax_mm=xmax)


def apply_dsp(design, dsp):
    fs = dsp["fs_Hz"]
    for channel in dsp["channels"]:
        d = design["drivers"][channel["name"]]
        d.update(max_v_rms=channel["amplifier_Vrms_per_fullscale_sine"],
                 volts=channel["amplifier_Vrms_per_fullscale_sine"]*channel["gain_signed"],
                 delay_ms=1000*channel["delay_samples"]/fs, fs_hz=fs, sos=channel["sections"])


def build(data, dsp, *, cloth=120., extra_mass=0., port_mm=394., end_mm=28., warm=1.,
          mass=1., spring=1., probes=PROBES, reduced=None, **options):
    f = data["f"]
    loads, obs = reduce_head(data,cloth,extra_mass,probes) if reduced is None else reduced
    rear, litres = chamber(f,port_mm,end_mm,**options)
    z = np.zeros((len(f),6,6),complex)
    z[:,:4,:4],z[:,4:,4:] = loads,rear
    h = np.pad(obs,((0,0),(0,0),(0,2)))
    he = motor("cone","basket",HE,93.7,.44,24.9,4.42,3.8*warm,2.7,10.51,10.5,1)
    he["mmd_g"] += 93.7*(mass-1)
    he["cms_mm_N"] /= spring
    split = motor("head","liner",SPLIT,2.7,1.47,80.1,3.41,3.9,.38,2.9,2,2)
    area = PORT*1e4
    project = dict(name="Lumi VII / Polar 83 Split",air={"rho":RHO,"c":C},
        notes=f"GRS 8SW-4HE + PC83-4. Fixed operator, {cloth:g} Pa s/m cloth. Regenerate for geometry changes. Physical port {port_mm:g} mm plus {end_mm:g} mm effective correction. Chamber air excludes vent and head.",
        nodes=dict.fromkeys(SOURCES,0), drivers={"HE":he,"Split":split},
        outlets={s:{"area_cm2":a*1e4} for s,a in zip(SOURCES,(SPLIT,SPLIT,HE,PORT,HE,PORT))},
        ducts={"port":{"from":"junction","to":"mouth","area_cm2":area,"length_mm":port_mm+end_mm}},
        hz=f.tolist(),boundary=dict(sources=list(SOURCES),probes=list(probes),volume_l=litres,
              samples=[dict(hz=float(x),z=q,h=r) for x,q,r in zip(f,pairs(z),pairs(h))]),
        goal=dict(band_hz=[30,1000],target_db=82,max_duct_m_s=12))
    apply_dsp(project,dsp)
    return project


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive")
    parser.add_argument("output",type=Path)
    parser.add_argument("--mesh",choices=["full","check"],default="full")
    parser.add_argument("--cloth",type=float,default=120)
    parser.add_argument("--port",type=float,default=394)
    args=parser.parse_args()
    project=build(*archive(args.archive,args.mesh), cloth=args.cloth,port_mm=args.port)
    args.output.write_text(json.dumps(project,allow_nan=False,separators=(",",":"))+"\n")
