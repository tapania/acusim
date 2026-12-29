"""Audit the bounded search at a deliberately higher crossover and around mode two."""
import argparse
import json
from pathlib import Path
import numpy as np
import acusim as ac
from acusim.studio.geometry import Tower
from acusim.studio.system import System, head_table
from acusim.studio.verify import assembly


def sweep(head, cases):
    results = {}
    for key,fc in [('winner',230),('winner',300),('original',150)]:
        t = Tower(**cases[key]['tower'])
        model = System(t,np.arange(20.,400.1,1),head)
        split = model.align(fc)
        design = assembly(t,split,list(range(150,561,10)),75)
        angles = [0,-30,-15,-10,10,15,30,45,-45]
        design['angles_deg'] = [[0,i] for i in angles]
        ac.validate(design)
        samples = ac.simulate(design)['samples']
        results[fc] = dict(hz=design['hz'],angles=design['angles_deg'],
                           absolute_db=[[v['spl_db'] for v in q['fields']] for q in samples])
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    args = parser.parse_args()
    cases = json.loads((args.directory/'cases.json').read_text())
    head = head_table(Path(__file__).with_name('head.csv'))
    data = sweep(head,cases)
    (args.directory/'vertical.json').write_text(json.dumps(data,indent=2)+'\n')
