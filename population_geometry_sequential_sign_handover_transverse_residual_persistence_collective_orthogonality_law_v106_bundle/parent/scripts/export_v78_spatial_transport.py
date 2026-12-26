#!/usr/bin/env python3
"""Standalone Plotly board from v78 axial and parity CSVs; no interpolation."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--output',required=True);a=p.parse_args();d=Path(a.input)
    x=pd.read_csv(d/'axial_profiles.csv');r=pd.read_csv(d/'parity_profiles.csv');groups=list(x.groupby(['Q','group','target_delta'],sort=False));fig=make_subplots(rows=2,cols=1,shared_xaxes=True,vertical_spacing=.14,subplot_titles=('Normalized local squared norm per axial cell','Fraction of squared norm beyond axial position z'))
    colors={'full':'#007f87','regular':'#687c96','pole':'#bb7400','root_motion':'#8850bd'};buttons=[];counts=[]
    for i,((q,g,delta),df) in enumerate(groups):
        start=len(fig.data)
        for (k,par),s in df.groupby(['observable','parity'],sort=False):
            s=s.sort_values('z');v=s.squared_norm_fraction.to_numpy();rr=r[(r.Q==q)&(r.group==g)&np.isclose(r.target_delta,delta)&(r.observable==k)&(r.parity==par)].iloc[0];label=f'{k} / {par}';line=dict(color=colors[k],dash='solid' if par=='even' else 'dash');cd=np.column_stack([np.full(len(s),rr.weighted_norm),np.full(len(s),rr.far_squared_norm_fraction)]);style=dict(name=label,legendgroup=label,line=line,visible=i==0,mode='lines',customdata=cd,hovertemplate='z=%{x:.4g}<br>fraction=%{y:.5g}<br>global norm=%{customdata[0]:.5g}<br>fraction beyond z=8: %{customdata[1]:.5g}<extra>%{fullData.name}</extra>');fig.add_trace(go.Scatter(x=s.z,y=np.where(v>0,v,np.nan),**style),row=1,col=1);tail=np.cumsum(v[::-1])[::-1]-v;fig.add_trace(go.Scatter(x=s.z,y=np.where(tail>0,tail,np.nan),showlegend=False,**style),row=2,col=1)
        counts.append((start,len(fig.data),f'Q={q} {g} | δ={delta:g}',bool(df.center_resolved.iloc[0] and df.halfwidth_resolved.iloc[0])))
    for start,end,label,res in counts:
        title=f'v78 — Spatial Deformation Transport | {label}<br><sup>Root center and width resolved: {res}. Static response, not temporal propagation.</sup>'
        buttons.append(dict(label=label,method='update',args=[{'visible':[start<=j<end for j in range(len(fig.data))]},{'title':title}]))
    fig.add_vline(x=8,line_dash='dot',line_color='#a3a3a3',annotation_text='End of body-force support',annotation_position='top left',row=1,col=1);fig.add_vline(x=8,line_dash='dot',line_color='#a3a3a3',row=2,col=1)
    fig.update_yaxes(type='log',title_text='Cell fraction',row=1,col=1);fig.update_yaxes(type='log',title_text='Tail fraction',row=2,col=1);fig.update_xaxes(title_text='Axial distance from trace plane z',row=2,col=1)
    fig.update_layout(title=buttons[0]['args'][1]['title'],template='plotly_white',height=900,margin=dict(l=80,r=35,t=155,b=135),updatemenus=[dict(buttons=buttons,x=0,y=1.13,xanchor='left',yanchor='bottom')],legend=dict(orientation='h',x=0,y=-.17),hovermode='closest')
    fig.write_html(a.output,include_plotlyjs=True,full_html=True,config={'responsive':True,'displaylogo':False})
if __name__=='__main__':main()
