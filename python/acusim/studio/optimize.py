"""Shared-frequency crossover search with frozen-filter holdouts."""
from dataclasses import asdict
from itertools import product

import numpy as np
from .geometry import Tower, ORIGINAL
from .system import System, HELD
from .search import variations, pareto, acquire

BOUNDS = dict(loss=(.035,.17), port_loss=(.0125,.05), end_offset=(-15,40),
              cms_scale=(.85,1.15), motor_scale=(.95,1.05), re_scale=(.97,1.15),
              volume_scale=(.97,1.03))


def objective(m):
    # Lower is better. Penalize both high leakage and the cost of a new part.
    return (m['span_db'] - .7*m['median_db'] - .35*m['p10_db'] + 4*m['mid_mm']
            + .18*max(0,m['port_db']+26) + .05*m['lid_db']
            + .25*m['extras'] + 2*max(0,5-m['headroom90_db']))


def constraints(m):
    return (m['headroom90_db'] >= 3 and m['port_db'] <= -16
            and m['mid_mm'] <= .65 and m['p10_db'] >= -11 and m['span_db'] <= 5)


def candidates():
    for z, length, braces, flare, branch, taper in product(
            range(420,531,10), (490,510,530,550,570), [(230,675),(265,640),(275,700)],
            [(0,0),(3,0),(0,10),(3,10)], (0,275,295,315), (0,.05)):
        t = Tower(z,length,*braces,inlet=flare[0],exit=flare[1],branch=branch,taper=taper)
        try:
            t.check()
        except ValueError:
            continue
        yield t


def stats(system, t, split):
    m = system.evaluate(split)[0]
    m['extras'] = sum(bool(x) for x in (t.inlet,t.exit,t.branch,t.taper))
    return dict(**m,score=objective(m),feasible=constraints(m))


def search(head, budget=96, seed=7, draws=6, finalists=8):
    pool = list(candidates())
    features = [[t.height,t.length,t.lower,t.upper,t.inlet,t.exit,t.branch,t.taper] for t in pool]
    coarse = np.unique(np.r_[20:101:5,100:401:4,150:231:10, 290:301:1])
    rows = []
    def evaluate(t):
        model = System(t,coarse,head)
        best = np.inf
        for fc in range(150,231,10):
            split = model.align(fc)
            record = stats(model,t,split)
            rows.append((t,split,record))
            best = min(best, record['score'] + (0 if record['feasible'] else 50))
        return best
    acquire(features,lambda j:evaluate(pool[j]),budget,seed)
    for t in [Tower(),Tower(branch=295),Tower(inlet=3,exit=10,branch=295)]:
        evaluate(t)
    valid = [r for r in rows if r[2]['feasible']]
    if not valid:
        raise ValueError("no feasible coarse design")
    objectives = [[m['span_db'],-m['median_db'],-m['p10_db'],m['mid_mm'],m['port_db'],
                   -m['headroom90_db'],m['extras']] for _,_,m in valid]
    frontier = [valid[i] for i in pareto(objectives)]
    scenarios = variations(BOUNDS,draws,seed+1)+[dict(alternative=True)]
    checked, used = [], set()
    for t,split,nominal in sorted(frontier,key=lambda row:row[2]['score']):
        if t in used:
            continue
        used.add(t)
        grid = np.arange(20.,401.,2.)
        m = System(t,grid,head)
        fixed = m.align(split.hz)
        trials = [stats(m,t,fixed)] + [stats(System(t,grid,head,**err),t,fixed) for err in scenarios]
        risk = float(np.mean([r['score'] for r in trials])*.5 + max(r['score'] for r in trials)*.5)
        checked.append((t,fixed,dict(risk=risk,feasible=all(r['feasible'] for r in trials),
                                     worst={k:float(fn(row[k] for row in trials))
                                            for k,fn in [('port_db',max),('span_db',max),
                                                         ('p10_db',min),('headroom90_db',min)]})))
        if len(checked)>=finalists:
            break
    good = [row for row in checked if row[2]['feasible']]
    if not good:
        raise ValueError("no robust finalist, inspect constraints or increase budget")
    winner = min(good,key=lambda r:r[2]['risk'])
    return winner, dict(pool=len(pool), evaluated=len(rows), pareto=len(frontier),
                        feasible=len(valid), seed=seed, bounds=BOUNDS, scenarios=scenarios,
                        finalists=[dict(tower=asdict(t),split=asdict(s),**m) for t,s,m in checked]), rows


def compare(head,t,split,draws,seed):
    """Fixed crossover and geometry. No retuning or selection on these data."""
    cases = [('original',ORIGINAL,150), ('original_retuned',ORIGINAL,split.hz),
             ('lower',Tower(),200), ('winner_low',t,150), ('winner',t,split.hz)]
    errors = variations(BOUNDS,draws,seed) + [dict(alternative=True)]
    out, curves, stress = {}, {}, []
    for name,g,fc in cases:
        model = System(g,np.arange(20.,400.1,.5),head,seats=HELD)
        fixed = split if name=='winner' else model.align(fc)
        stats0, curves[name] = model.evaluate(fixed)
        replay = System(g,model.f,head,seats=HELD,reference=True)
        for key in ('woofer','port','top','x','power'):
            np.testing.assert_allclose(getattr(model,key),getattr(replay,key),rtol=1e-7,atol=1e-9)
        out[name] = dict(tower=asdict(g), split=asdict(fixed), metrics=stats0,
                         dsp=model.dsp(fixed),warnings=model.warnings)
        if name in ('original','lower','winner'):
            for j,err in enumerate(errors):
                r = System(g,np.arange(20.,401.),head,seats=HELD,**err)
                stress.append(dict(name=name,draw=j,**stats(r,g,fixed)))
    return out, curves, stress, errors
