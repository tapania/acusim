"""Network builders. Cabinet coordinates in mm, vertical Z, positive Y rear."""
from dataclasses import dataclass
from math import pi, sqrt, ceil

import numpy as np
from acusim.design import cabinet_mesh, piston_mass_g


@dataclass(frozen=True)
class Tower:
    height: int = 470
    length: int = 530
    lower: int = 240
    upper: int = 670
    motor_y: int = -55
    pipe_y: int = 70
    inlet: int = 0       # radial expansion in mm over the last 36 mm
    exit: int = 0        # radial expansion in mm over the first 36 mm
    branch: int = 0      # capped 20 mm bore stub, acoustic mm
    taper: float = 0.    # fractional area blocked at ceiling by sloped insert

    def check(self):
        z, end = self.height, self.length+71
        if not (110 < self.lower < self.upper-21 < 791 and min(abs(b-z) for b in (self.lower,self.upper)) > 99
                and 410 <= self.length <= 640 and 0 <= self.taper <= .1
                and 0 <= min(self.inlet, self.exit) <= max(self.inlet, self.exit) <= 16
                and 0 <= self.branch <= 350):
            raise ValueError("outside cabinet, brace spacing or insert limits")
        # Conservatively bound each motor and basket by a 142 mm cylinder.
        if (abs(self.motor_y)+88.5+10 > 159 or abs(self.pipe_y)+48 > 119
                or abs(self.pipe_y)+48+max(self.inlet,self.exit) > 138):
            raise ValueError("insufficient face or tube clearance")
        if (end > z-71 and self.pipe_y-self.motor_y < 71+48+self.inlet+2):
            raise ValueError("inlet or tube may intersect motor envelope")
        if self.inlet and any(end-47 < b < end+11 for b in (self.lower,self.upper)):
            raise ValueError("inlet overlaps brace")
        if self.branch and (min(abs(self.length/2+71-b) for b in (self.lower,self.upper)) < 26
                            or self.length/2+71+13 > z-71):
            raise ValueError("tap near brace or motor")


ORIGINAL = Tower(681, 530, 277, 487, -46, 60)


def path(d, name, start, end, length, area, loss=0., *, end_area=None, gap=None):
    if name in d['ducts']:
        raise ValueError("duplicate line")
    for key in (start, end):
        d['nodes'].setdefault(key, 0)
    row = {'from': start, 'to': end, 'length_mm': length, 'area_cm2': area, 'loss_Np_m': loss}
    if end_area is not None and end_area != area:
        row.update(end_cm2=end_area, shape='conical')
    if gap is not None:
        row['gap_mm'] = gap
    d['ducts'][name] = row


def cell(d, name, node, *, volume_l, length_mm, gap_mm, width_mm):
    """Side cavity with a parallel-plate neck, aggregate width excludes ribs."""
    if name in d['nodes'] or volume_l <= 0 or node not in d['nodes']:
        raise ValueError("invalid resonator cavity")
    d['nodes'][name] = volume_l
    path(d, name, node, name, length_mm, width_mm*gap_mm/100, gap=gap_mm)


def profile(t):
    # Axial position from floor and inside radius. Three straight conical
    # frusta approximate each quadratic flare, shared with the STL writer.
    end = 71+t.length
    stations = [(71, 45+t.exit), (71+t.length/2, 45), (end, 45+t.inlet)]
    for k in (1, 2, 3):
        if t.exit:
            stations.append((71+12*k, 45+t.exit*(1-k/3)**2))
        if t.inlet:
            stations.append((end-12*k, 45+t.inlet*(1-k/3)**2))
    return sorted(stations)


def bass(t, hz, *, loss=.07, port_loss=.025, end_offset=0., cms_scale=1.,
         motor_scale=1., re_scale=1., volume_scale=1., alternative=False):
    """Segmented column, air volume accounting and paired 1 V drives."""
    t.check()
    end, z = t.length+71, t.height
    braces = [t.lower, t.upper]
    tube = profile(t)
    breaks = {90,832,z-75,z,z+75,end,*(b+x for b in braces for x in (-9.5,9.5))}
    breaks.update(u for u, _ in tube if u > 90)
    if t.taper:
        breaks.update(range(150,830,60))
    levels = sorted(breaks)
    ids = {x:'n'+str(j) for j,x in enumerate(levels)}
    d = dict(name='Opposed column', hz=list(map(float,hz)), nodes={}, ducts={}, drivers={},
             outlets={'A':dict(area_cm2=140), 'B':dict(area_cm2=140),
                      'V':dict(area_cm2=pi*(.1*(45+t.exit))**2)})
    litres = 0.
    stub_volume = pi*12**2*t.branch
    for j,(a,b) in enumerate(zip(levels,levels[1:])):
        mid = (a+b)/2
        area = 186*280*(1-t.taper*(mid-90)/742)-(320000+stub_volume)/742
        if mid < end:
            r,s = np.interp([a,b], *zip(*tube))+3
            area -= pi*(r*r+r*s+s*s)/3
        if any(abs(u-mid) < 9.5 for u in braces):
            area -= 186*280 - 142*242 + (4-pi)*20**2
        if abs(mid-z) < 75:
            area -= (2080000-2*pi*74**2*19)/150
        area *= volume_scale
        if area <= 0:
            raise ValueError("blocked cabinet")
        litres += area*(b-a)*1e-6
        path(d,'box'+str(j),ids[a],ids[b],b-a,area/100,loss)
    last = ids[end]
    for j,((b,r),(a,s)) in enumerate(zip(tube[::-1],tube[-2::-1])):
        length = b-a
        if b == end:
            length += .8*r
        if a == 71:
            length += (.61-8/(3*pi))*s + end_offset
        # Apply end masses as additional straight lines, not stretched flares.
        if b == end and t.inlet:
            path(d,'inMass',last,'lip',.8*r,pi*r*r/100,port_loss)
            last, length = 'lip', length-.8*r
        if a == 71 and t.exit:
            # Combine the external correction with the long straight section below the tap.
            length = b-a
        if t.exit and b == 71+t.length/2:
            length += (.61-8/(3*pi))*(45+t.exit) + end_offset
        if length <= 0:
            raise ValueError("invalid port correction")
        dst = 'V' if a==71 else ('tap' if a==71+t.length/2 else 'p'+str(j))
        path(d,'vent'+str(j),last,dst,length,pi*r*r/100,port_loss,end_area=pi*s*s/100)
        if a == 71+t.length/2 and t.branch:
            path(d,'stub',dst,'closed',t.branch,pi,.48)
        last = dst

    mass, cms, bl = .03991,.00059898,8.47
    if alternative:
        cms = .01178/(1.204*343**2*.014**2)
        mass = 1/((2*pi*35)**2*cms)
        bl = sqrt(2*pi*35*mass*3.6/.47)
    for name in 'AB':
        d['nodes'][name] = 0
        d['drivers'][name] = dict(front=name,back=ids[z],sd_cm2=140,
            mmd_g=mass*1000-2*piston_mass_g(140),cms_mm_N=cms*1000*cms_scale,
            rms_Ns_m=sqrt(mass/cms)/2.65,re_ohm=3.6*re_scale,le_mH=.47,
            bl_Tm=bl*motor_scale,volts=1,xmax_mm=11.5,max_v_rms=18,max_a_rms=5)
    return d, litres, ids[832]


def rectangular_bem(d, size, patches, pitch):
    """Remesh a box while keeping physical patch positions and areas invariant.
    XYZ here are Acusim axes (right, up, forward). Patch centre is face local.
    """
    axes = [[-l/2, l/2] for l in size]
    rects = {}
    for key, (face, u, v, w, h) in patches.items():
        ia = 'xyz'.index(face[1])
        bounds = []
        for i, center, span in ((1,u,w), (2,v,h)):
            axis = axes[(ia+i)%3]
            a,b = center-span/2, center+span/2
            if span <= 0 or a < axis[0] or b > axis[1]:
                raise ValueError("patch outside box")
            axis.extend([a,b])
            bounds.append((a,b))
        rects[key] = (ia,face,bounds)
    grids = []
    for axis in axes:
        knots = sorted(set(axis))
        grid = [u for a,b in zip(knots,knots[1:]) for u in np.linspace(a,b,ceil((b-a)/pitch),endpoint=False)]
        grids.append(grid + [knots[-1]])
    cells = [len(g)-1 for g in grids]
    labels = {}
    for key,(ia,face,bounds) in rects.items():
        u,v = [[grids[(ia+i)%3].index(t) for t in pair] for i,pair in enumerate(bounds,1)]
        labels[key] = (face,u[0],v[0],u[1]-u[0],v[1]-v[0])
        if not np.isclose(d['outlets'][key]['area_cm2']*100, np.prod(patches[key][-2:])):
            raise ValueError("patch and network areas disagree")
    mesh = cabinet_mesh(size,cells,labels)
    mesh['vertices_mm'] = [[g[round((x/l+.5)*n)] for x,g,l,n in zip(row,grids,size,cells)]
                           for row in mesh['vertices_mm']]
    d['bem'] = mesh
    return d


def tower_bem(d, t, pitch):
    w = sqrt(14000)
    p = sqrt(100*d['outlets']['V']['area_cm2'])
    patches = {name:(sign+'x',t.height-461,-t.motor_y,w,w)
               for name,sign in zip('AB','+-')}
    patches['V'] = ('-y',-t.pipe_y,0,p,p)
    return rectangular_bem(d,(224,780,318),patches,pitch)
