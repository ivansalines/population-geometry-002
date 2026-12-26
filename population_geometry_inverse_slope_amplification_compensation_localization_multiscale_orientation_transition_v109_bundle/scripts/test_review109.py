"""Small full-scan checks on archived knots, not a server endpoint run."""
import inspect_population_geometry_v109 as v
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
v.tests()
b,s=v.load()
with TemporaryDirectory() as td:
    for i in range(2):
        rec,t=v.generate(b,s,Path(td),smoke=True)
        if i:assert t.equals(prev)
        prev=t
v.D['denominator_full']=256000
v.D['full_strides']=[4,6,8]
out=v.analyse(b,s,False)
v.refine(out)
g=out['summary'].query("contrast=='half'")
assert len(g)==9 and g.replay_max.max()<2e-6
print(g[['route','stride','cos_fixed','cos_shift','cos_shift_no_DE','DE_shift','first_power','replay_max']].to_string(index=False))
