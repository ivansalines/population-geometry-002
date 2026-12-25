#!/usr/bin/env python3
"""Standalone Plotly board, generated from v79 output tables (no interpolation)."""
import argparse
from pathlib import Path
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output_dir',type=Path);p.add_argument('html',type=Path);a=p.parse_args()
    root=pd.read_csv(a.output_dir/'geometry_attribution.csv');body=pd.read_csv(a.output_dir/'robustness_ratios.csv');fig=make_subplots(rows=2,cols=1,subplot_titles=('Orthogonal opposed root deformation: signed quadratic attribution','Regular opposed orthogonal body response: gain beyond z=10'),vertical_spacing=.16)
    groups=[]
    for (q,case,d),r in root[root.parity=='odd'].groupby(['Q','group','target_delta']):
        x=r.iloc[0];b=body[(body.Q==q)&(body.group==case)&(body.target_delta==d)&(body.observable=='regular')&(body.parity=='odd')&(body.component=='orthogonal')];groups.append((q,case,d));visible=len(groups)==1
        flag='both root sensitivities resolved' if x.center_resolved and x.halfwidth_resolved else 'root sensitivity unresolved: diagnostic only'
        fig.add_trace(go.Bar(x=['Center','Width','Signed cross'],y=[100*x.center_fraction,100*x.width_fraction,100*x.signed_cross_fraction],name=flag,marker_color=['#64748b','#0d9488','#d97706'],visible=visible,hovertemplate='%{x}: %{y:.4f}%<extra></extra>'),row=1,col=1)
        fig.add_trace(go.Bar(x=[f'{g} / {s}' for g,s in zip(b.geometry,b.source)],y=b.common_far_gain_ratio,name='Relative far gain',marker_color='#0d9488',visible=visible,hovertemplate='%{x}: %{y:.5g}×<extra></extra>'),row=2,col=1)
    buttons=[]
    for i,(q,case,d) in enumerate(groups):
        label=f'Q={q} | {case} | δ={d:g}';buttons.append(dict(label=label,method='update',args=[{'visible':[j//2==i for j in range(len(fig.data))]},{'title':f'v79 — {label}'}]))
    q,case,d=groups[0];fig.update_layout(title=f'v79 — Q={q} | {case} | δ={d:g}',height=770,template='plotly_white',margin=dict(t=140,b=115,l=75,r=35),showlegend=True,legend=dict(orientation='h',y=-.24),updatemenus=[dict(buttons=buttons,x=0,y=1.13,xanchor='left',yanchor='bottom')]);fig.update_yaxes(title_text='Signed contribution (%)',row=1,col=1);fig.update_yaxes(title_text='Gain / reference gain',row=2,col=1);fig.add_hline(y=1,line_dash='dash',row=2,col=1);fig.update_xaxes(tickangle=-20,row=2,col=1)
    a.html.parent.mkdir(parents=True,exist_ok=True);fig.write_html(a.html,include_plotlyjs=True,full_html=True,config={'responsive':True,'displaylogo':False});print(a.html)
if __name__=='__main__':main()
