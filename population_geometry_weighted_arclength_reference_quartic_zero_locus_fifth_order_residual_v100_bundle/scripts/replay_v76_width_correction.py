#!/usr/bin/env python3
"""Recompute the first width correction from the authenticated v76 archive."""
import argparse
import pandas as pd
from inspect_population_geometry_v77 import auth76

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent');p.add_argument('output');args=p.parse_args();data=auth76(args.parent);c=data['coefficients'];s=data['sensitivity'];rows=[]
    for (q,g),x in c.groupby(['Q','group']):
        x=x.sort_values('order');a=x.lambda_direction.to_numpy();b=x.balanced.to_numpy();T1=-a[7]/2+3*b[6]*a[5]/4
        for rr in s[(s.Q==q)&(s.group==g)].itertuples():
            resolved=bool(rr.halfwidth_resolved and abs(rr.halfwidth_sensitivity-rr.halfwidth_leading)>3*rr.halfwidth_uncertainty_proxy)
            rows.append(dict(Q=q,group=g,target_delta=rr.target_delta,T1_pred=T1,T1_est=(rr.halfwidth_scaled+a[5]/2)/rr.target_delta,uncertainty=rr.halfwidth_uncertainty_proxy/rr.target_delta**2.5,resolved=resolved))
    pd.DataFrame(rows).to_csv(args.output,index=False)
if __name__=='__main__':main()
