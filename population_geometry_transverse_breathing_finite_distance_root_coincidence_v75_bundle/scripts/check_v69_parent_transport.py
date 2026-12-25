#!/usr/bin/env python3
"""Lightweight independent fit of authenticated v68 fixed-source scalar data."""
import argparse, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import inspect_population_geometry_v69 as v69

def main():
    p=argparse.ArgumentParser();p.add_argument('parent');p.add_argument('--out-dir',required=True);a=p.parse_args();v69.auth68(a.parent)
    z=zipfile.ZipFile(a.parent) if Path(a.parent).is_file() else None
    def read(n):return pd.read_csv(io.BytesIO(z.read('population_geometry_v68/'+n))) if z else pd.read_csv(Path(a.parent)/n)
    s=read('source_response.csv');m=read('mode_geometry.csv');keys=['Q','case','shell_length','delta_p','branch'];d=s[s.source=='fold_dark'].merge(m[keys+['gap']],on=keys,validate='one_to_one');d['t']=d.branch*np.sqrt(d.delta_p);d['pole_signed']=d.critical_coupling/d.gap
    rows=[]
    for key,g in d.groupby(keys[:3]):
        g=g.sort_values('delta_p');near=g[g.delta_p<=1e-4];t=near.t.to_numpy();c=near.critical_coupling.to_numpy();gap=near.gap.to_numpy();cs=np.polynomial.polynomial.polyfit(t,c,2);gs=np.polynomial.polynomial.polyfit(t,gap,2)
        n=near[near.delta_p==near.delta_p.min()];v=cs[1]/gs[1]
        rows.append(dict(zip(keys[:3],key),coupling_slope=cs[1],gap_slope=gs[1],fitted_signed_limit=v,nearest_branch_minus=float(n[n.branch==-1].pole_signed.iloc[0]),nearest_branch_plus=float(n[n.branch==1].pole_signed.iloc[0]),max_nearest_limit_error=float(np.max(abs(n.pole_signed-v))),coupling_intercept=cs[0],gap_intercept=gs[0]))
    out=Path(a.out_dir);out.mkdir(exist_ok=True,parents=True);df=pd.DataFrame(rows);df.to_csv(out/'parent_v68_transport.csv',index=False)
    # Scalar gauge is consistent within a geometry because v68 aligns all modes to the fold.
    summary=df.groupby('Q')[['fitted_signed_limit','max_nearest_limit_error']].agg(['min','max']).to_string();(out/'parent_v68_transport.txt').write_text(summary+'\n');print(summary)
    if z:z.close()
if __name__=='__main__':main()
