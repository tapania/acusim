"""Inverse design, independent verification and measurement fits."""
import argparse
import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
import acusim as ac
from .system import Split, head_table, System
from .geometry import Tower, bass
from .optimize import search, compare
from .verify import assembly, verify_assembly, verify_guide, polar_check
from .experiments import (panel_study, absorber_study, room_study, vibration_study,
                          stress_study, shelf)
from .head import cartridge_search, waveguide_search, chamber, upper_split
from .drive import balance, onset_model
from .room import auxiliary, excess_loss
from .search import next_experiment


def save(path, data):
    text = json.dumps(data, indent=2, allow_nan=False)
    path.write_text(text+'\n')


def table(path, data):
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=data[0].keys())
        writer.writeheader()
        writer.writerows(data)


def run(args):
    out=args.out
    if out.exists() and any(out.iterdir()):
        raise ValueError("use a fresh output directory to avoid mixing runs")
    out.mkdir(exist_ok=True,parents=True)
    head=head_table(args.head)
    best,summary,rows=search(head, args.budget,args.seed,draws=8,finalists=12)
    t,split,risk=best
    print(f"Selected {t} / {split}",file=sys.stderr,flush=True)
    save(out/'search.json',summary)
    table(out/'candidates.csv',[dict(**asdict(g),**asdict(s),**m) for g,s,m in rows])
    cases,curves,stress,errors=compare(head,t,split,args.draws,args.seed+857)
    save(out/'cases.json',cases)
    save(out/'holdouts.json',errors)
    table(out/'tolerances.csv',stress)
    for k,data in curves.items():
        np.savetxt(out/(k+'.csv'),data,delimiter=',',fmt='%.7g',
                   header='Hz,direct_dB,floor_p10_dB,floor_p50_dB,floor_p90_dB,vent_relative_dB')
    final=cases['winner']
    d,litres,_=bass(t,np.arange(15.,501.))
    save(out/'column.json',d)
    save(out/'bass-diagnostics.json',ac.diagnose(d))
    model=System(t,np.arange(20.,400.1,.5),head)
    table(out/'limits.csv',[dict(hz=f,volts_rms=v,port_peak_m_s=u*v,peak_mm=x*v,
                                 watts_total=w*v*v) for f,v,u,x,w in zip(
                                     model.f,model.limit,model.speed,model.x,model.power)])
    checks = dict(tower=asdict(t),split=asdict(split),nominal=final['metrics'],
                  holdouts=sum(1 for x in stress if x['name']=='winner'),
                  passing=sum(1 for x in stress if x['name']=='winner' and x['feasible']),
                  mode='screen' if args.screen else 'full')
    save(out/'selection.json',checks)
    if args.screen:
        return checks

    print('Checking cabinet and head radiation',file=sys.stderr,flush=True)
    b = {}
    grid=list(range(100,401,10))
    for k in ('original','lower','winner'):
        g,s=Tower(**cases[k]['tower']),Split(**cases[k]['split'])
        pair=[verify_assembly(g,s,grid,p) for p in (115,75)]
        polar=polar_check(assembly(g,s,[150,200,230,260,300,350,400],75))
        b[k]=dict(checks=pair,polar=polar)
        save(out/('bem-'+k+'.json'),b[k])
    save(out/'assembly.json',assembly(t,split,grid,75))
    fine=b['winner']['checks'][-1]
    eq=shelf(grid,fine['direct_db'])
    save(out/'trial-dsp.json',dict(**final['dsp'],optional_common_cut=eq))
    checks.update(bem_span_db=fine['span_db'],bem_floor_db=fine['median_db'],
                  shelf_held_db=eq['held_span_db'],power_error=b['winner']['polar']['worst_power_fraction'])
    print('Evaluating independent experiments',file=sys.stderr,flush=True)
    card=cartridge_search()
    save(out/'cartridge.json',card)
    save(out/'chamber.json',chamber(card['hz'],pitch=42,**card['best']))
    guide=waveguide_search()
    save(out/'guide.json',guide)
    save(out/'guide-3d.json',verify_guide(guide['best']))
    absorber=absorber_study()
    save(out/'absorber.json',absorber)
    save(out/'panels.json',panel_study(t))
    save(out/'room-example.json',room_study())
    save(out/'balance-example.json',vibration_study(t))
    table(out/'drive-scenarios.csv',stress_study(t,litres,split))
    checks['cardioid_pass']=card['passed']
    checks['geometry_advantage'] = all(
        fine[key] > b['original']['checks'][-1][key] for key in ('median_db','p10_db')
    ) and fine['span_db'] < b['original']['checks'][-1]['span_db']
    if args.cad:
        from .fabricate import workshop
        parts=workshop(out/'workshop',t,guide['best'],card['best'],absorber)
        save(out/'workshop'/'solids.json',parts)
    save(out/'selection.json',checks)
    return checks


def fit(kind, source):
    """No pickled arrays. Complex transfers share a timebase and level reference."""
    if kind=='experiment':
        d=json.loads(source.read_text())
        observed={int(k):v for k,v in d.get('observed',{}).items()}
        return next_experiment(d['predicted_db'],[sum(x[1]) for x in d['options']],
                               d.get('error_db',1.5),observed)
    with np.load(source,allow_pickle=False) as data:
        if kind=='onset':
            model=onset_model(data['ratio'],data['hz'],data['speed'])
            return model(data['query_ratio'],data['query_hz']).tolist()
        fields={'balance':(balance,['hz','acceleration','pressure']),
                'room':(auxiliary,['hz','mains','options']),
                'loss':(excess_loss,['hz','transmitted','reference','length_m']),
                'upper':(upper_split,['hz','mid','tweeter'])}
        method,keys=fields[kind]
        return method(*(data[k] for k in keys))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    actions=parser.add_subparsers(dest='command',required=True)
    design=actions.add_parser('design',help='Pilari family search, stress and replay')
    design.add_argument('--head',type=Path,required=True)
    design.add_argument('--out',type=Path,required=True)
    design.add_argument('--budget',type=int,default=142)
    design.add_argument('--draws',type=int,default=24)
    design.add_argument('--seed',type=int,default=7)
    design.add_argument('--screen',action='store_true',help='skip 3D and auxiliary studies')
    design.add_argument('--cad',action='store_true',help='straight vent only, requires CadQuery and ezdxf')
    calibration=actions.add_parser('fit')
    calibration.add_argument('kind',choices=['upper','room','balance','loss','experiment','onset'])
    calibration.add_argument('source',type=Path)
    args=parser.parse_args()
    if args.command=='design' and args.screen and args.cad:
        parser.error('CAD exports require the full study')
    try:
        result=run(args) if args.command=='design' else fit(args.kind,args.source)
        print(json.dumps(result,allow_nan=False))
    except (ValueError, KeyError, OSError, ImportError) as err:
        parser.error(str(err))


if __name__=='__main__':
    main()
