"""Optional workshop exports for the straight-vent prototype. All lengths in mm."""
import csv
import struct
from collections import Counter
from math import sin,cos,pi,tan
from pathlib import Path
from .head import contour


def panel_layout(t):
    t.check()
    if t.inlet or t.exit or t.taper or t.branch:
        raise ValueError("the CAD fixture only supports the straight tube without inserts")
    posts = [(x,y,6.6) for x in (-73,73) for y in (-114,114)]
    head = [(x,y,5.6) for x in (-51,51) for y in (-88,50)]
    holes = [(t.motor_y,t.height-461,148)]
    for i in range(4):
        a = (2*i+1)*pi/4
        holes.append((t.motor_y+81.65*cos(a),t.height-461+81.65*sin(a),4.5))
    # (name, sheet position, width, length, corner radius, local bores about centre)
    parts = []
    for y in (22,780):
        parts.extend([('Side',x,y,318,742,0,holes) for x in (24,358)])
        parts.extend([('Face',692,y,186,742,0,[]),('Back',894,y,186,742,0,[(0,-311,18)])])
    for i in range(2):
        parts.extend([('Foot',24+326*i,1538,310,400,44,posts),
                      ('Top',676+240*i,1538,224,318,10,head+[(0,70,12)]),
                      ('Bottom',24+240*i,1954,224,318,10,posts+[(0,t.pipe_y,96.5)])])
        parts.extend([('Brace',504+296*i,y,280,186,0,[]) for y in (1954,2156)])
    for i,(_,x,y,w,h,_,bores) in enumerate(parts):
        if min(x,y,1220-x-w,2440-y-h)<18:
            raise ValueError("outside sheet")
        for _,a,b,c,d,_,_ in parts[:i]:
            if max(a-x-w,x-a-c,b-y-h,y-b-d)<16:
                raise ValueError("parts overlap or leave inadequate cutter margin")
        for u,v,diam in bores:
            if min(w/2-abs(u),h/2-abs(v))<=diam/2:
                raise ValueError("bore overhang")
    return parts


def check_stl(filename):
    """Check that the actual binary STL has paired, oppositely wound edges."""
    data=Path(filename).read_bytes()
    if len(data)<84 or len(data)!=84+50*struct.unpack_from('<I',data,80)[0]:
        raise ValueError("invalid binary STL length")
    edges=Counter()
    for row in struct.iter_unpack('<12fH',data[84:]):
        a,b,c=row[3:6],row[6:9],row[9:12]
        if len({a,b,c})!=3:
            raise ValueError("degenerate STL face")
        edges.update([(a,b),(b,c),(c,a)])
    if not edges or any(n!=1 or edges[b,a]!=1 for (a,b),n in edges.items()):
        raise ValueError(f"unpaired or duplicate edge in {filename}")


def workshop(out,t,ring,side,absorber):
    import cadquery as cq
    import ezdxf
    out = Path(out)
    out.mkdir(exist_ok=True,parents=True)
    doc = ezdxf.new('R2010')
    doc.units = 4
    m = doc.modelspace()
    for i,k in enumerate(['OUTSIDE','WINDOW','BORE','DRILL'],1):
        doc.layers.add(k,color=i)

    def rect(cx,cy,w,h,r,layer):
        x,y = cx-w/2,cy-h/2
        k = tan(pi/8)
        xy = [(x,y),(x+w,y),(x+w,y+h),(x,y+h)]
        if r:
            xy = [(x+r,y,0),(x+w-r,y,k),(x+w,y+r,0),(x+w,y+h-r,k),
                  (x+w-r,y+h,0),(x+r,y+h,k),(x,y+h-r,0),(x,y+r,k)]
        m.add_lwpolyline(xy,format='xyb',close=True,dxfattribs={'layer':layer})

    with (out/'sheet.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['part','sheet_x','sheet_y','width','length'])
        for name,x,y,w,h,r,holes in panel_layout(t):
            writer.writerow([name,x,y,w,h])
            cx,cy=x+w/2,y+h/2
            rect(cx,cy,w,h,r,'OUTSIDE')
            if name=='Brace':
                rect(cx,cy,242,142,20,'WINDOW')
            for a,b,diam in holes:
                m.add_circle((cx+a,cy+b),diam/2,dxfattribs={'layer':'DRILL' if diam<10 else 'BORE'})
    doc.saveas(out/'pair-19mm.dxf')
    if ezdxf.readfile(out/'pair-19mm.dxf').audit().has_errors:
        raise ValueError("DXF audit failed")
    exports = {}

    def save(name,part):
        body=part.val()
        if not body.isValid() or len(part.solids().vals())!=1 or body.Volume()<=0:
            raise ValueError("invalid solid "+name)
        b=body.BoundingBox()
        dims=[round(x,3) for x in (b.xlen,b.ylen,b.zlen)]
        if max(dims)>256:
            raise ValueError("print envelope exceeded")
        exports[name]=dict(mm=dims,solid_cm3=round(body.Volume()/1000,3))
        cq.exporters.export(part,str(out/(name+'.stl')),tolerance=.04,angularTolerance=.06)
        check_stl(out/(name+'.stl'))

    # Annular ring includes a flat 2 mm base. Seat front lip on the trial baffle.
    # Collinear stations can produce a torn seam in a revolved STL.
    count = 1 if ring['power']==1 else 20
    p = [(r,2+z-20) for z,r in contour(**ring,n=count)[1:]]
    p += [(ring['radius']+2,ring['height']+2),(ring['radius']+2,0),(71,0)]
    save('guide-test',cq.Workplane('XZ').polyline(p).close().revolve(360,(0,0),(0,1)))

    def screen(name,w,h,l,n,g):
        pts=[(0,(k-(n-1)/2)*h/n) for k in range(n)]
        part=cq.Workplane('XY').rect(w+6,h+6).extrude(l)
        save(name,part.faces('>Z').workplane().pushPoints(pts).rect(w,g).cutThruAll())
    screen('side-test',60,50,side['length'],18,side['gap'])
    screen('neck-test',60,5000/60,14,8,absorber['gap'])
    for depth in sorted(set(absorber['depths'])):
        cup=cq.Workplane('XY').rect(66,5000/60+6).extrude(depth+2)
        save('cavity-'+str(depth),cup.faces('>Z').workplane().rect(60,5000/60).cutBlind(-depth))
    # Open-edged, bonded-skin coupon. Fill vertically through the open short edge.
    outer=cq.Workplane('XY').box(180,11,180)
    fill=cq.Workplane('XY').box(177,8,180).translate((0,0,1.5))
    save('cast-coupon',outer.cut(fill).translate((0,0,90)))
    tower_step(cq,out,t)
    return exports



def tower_step(cq, out, t):
    """Reuse sheet features and test interference with worst-case motor cylinders."""
    library={n:(w,h,r,bores) for n,_,_,w,h,r,bores in panel_layout(t)}
    raw={}
    for name,(w,h,r,bores) in library.items():
        p=cq.Workplane("XY").box(w,h,19)
        if r:
            p=p.edges('|Z').fillet(r)
        if name=='Brace':
            p=p.cut(cq.Workplane('XY').box(242,142,26).edges('|Z').fillet(20))
            p=p.rotate((0,0,0),(0,0,1),90)
        for u,v,diam in bores:
            p=p.cut(cq.Workplane('XY',origin=(u,v,-12)).circle(diam/2).extrude(24))
        raw[name]=p.val()
    assembly=cq.Assembly(name="Pilari-II")
    objects=[]
    wood=(.75,.54,.35)
    metal=(.29,.34,.34)
    def place(label,part,color=wood):
        if not part.isValid() or part.Volume()<=0:
            raise ValueError("invalid shape "+label)
        for k,q in objects:
            a,b=part.BoundingBox(),q.BoundingBox()
            if any(getattr(a,c+'max') < getattr(b,c+'min')-.001 or
                   getattr(b,c+'max') < getattr(a,c+'min')-.001 for c in 'xyz'):
                continue
            if part.intersect(q).Volume()>1e-3:
                raise ValueError("interference "+label+" / "+k)
        objects.append((label,part))
        assembly.add(part,name=label,color=cq.Color(*color))

    for j,key in [(-1,'Left'),(1,'Right')]:
        p=cq.Workplane(obj=raw['Side']).edges('|Y and '+('>Z' if j==1 else '<Z')).fillet(10).val()
        place(key,p.rotate((0,0,0),(1,1,1),120).translate((102.5*j,0,461)))
        motor=cq.Solid.makeCylinder(71,99.9,(112*j,t.motor_y,t.height),(-j,0,0))
        flange=cq.Solid.makeCylinder(88.5,10,(112*j,t.motor_y,t.height),(j,0,0))
        place(key+'-envelope',motor.fuse(flange),(.19,.21,.23))
    for j,key in [(-1,'Face'),(1,'Back')]:
        place(key,raw[key].rotate((0,0,0),(1,0,0),90).translate((0,j*149.5,461)))
    for key,z in [('Top',841.5),('Bottom',80.5),('Foot',15.5)]:
        place(key,raw[key].translate((0,0,z)),metal if key=='Foot' else wood)
    for name,z in [('Low',t.lower),('High',t.upper)]:
        place(name,raw['Brace'].translate((0,0,z)))
    for i,(x,y,_) in enumerate(library['Foot'][3]):
        place('Post'+str(i),cq.Workplane('XY',origin=(x,y,25)).circle(15).circle(3.3).extrude(46).val(),metal)
        place('Pad'+str(i),cq.Solid.makeCylinder(17,6,(116 if x>0 else -116,162 if y>0 else -162,0)),metal)
    pipe=cq.Workplane('XY',origin=(0,t.pipe_y,71)).circle(48).circle(45).extrude(t.length)
    place('Tube',pipe.val(),(.13,.5,.5))
    path=str(out/'bass-assembly.step')
    assembly.export(path)
    imported=cq.importers.importStep(path)
    if len(imported.solids().vals())!=len(objects) or not imported.val().isValid():
        raise ValueError("invalid STEP round trip")
