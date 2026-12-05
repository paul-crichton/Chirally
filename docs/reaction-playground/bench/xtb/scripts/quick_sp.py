import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from common import XTB
from systems import timing_system
for name in sys.argv[1:]:
    a,q,u = timing_system(name)
    for reuse in [True, False]:
        x = XTB(a.numbers, a.positions, charge=q, uhf=u, reuse=reuse)
        ts=[]
        for i in range(15):
            p = a.positions + 0.02*np.sin(0.2*i + np.arange(a.positions.size).reshape(-1,3))
            t=time.perf_counter(); e,f=x.compute(p); ts.append(time.perf_counter()-t)
        print(name, len(a), 'reuse' if reuse else 'fresh', 'median_ms %.2f'%(1e3*np.median(ts[3:])), 'E %.8f'%e, 'threads', os.environ.get('OMP_NUM_THREADS'), flush=True)
