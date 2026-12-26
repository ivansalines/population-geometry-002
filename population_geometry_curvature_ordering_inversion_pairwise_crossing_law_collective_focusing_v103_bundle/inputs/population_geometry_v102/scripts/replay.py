import pandas as pd,numpy as np,sys
from near import near
from pathlib import Path
out=Path(sys.argv[1])
p=pd.read_csv(out/'paths.csv',float_precision='round_trip')
curves={}
for d in pd.read_csv(out/'jets.csv',float_precision='round_trip').to_dict('records'):
 key=tuple(d[k] for k in ['Q','z','delta','root'])
 g=p[(p.Q==key[0])&(p.z==key[1])&(p.delta==key[2])&(p.root==key[3])]
 curves[key]=({r:dict(h=g.h.values,beff=(g.beff.values if r=='main' else (g.alpha_check.values-d['alpha']-d['v']*g.h.values)/g.h.values**2))for r in ['main','check']},d)
pd.DataFrame(near(curves)).to_csv(out/'early.csv',index=False)
