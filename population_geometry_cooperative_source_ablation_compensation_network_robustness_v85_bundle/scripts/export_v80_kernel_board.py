#!/usr/bin/env python3
"""Offline Plotly board from v80 measured or synthetic CSVs."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output_dir',type=Path);p.add_argument('html',type=Path);a=p.parse_args()
    t=pd.read_csv(a.output_dir/'attenuation.csv');k=pd.read_csv(a.output_dir/'signed_kernel.csv');keys=['Q','group','geometry','target_delta','observable'];fig=make_subplots(rows=3,cols=2,subplot_titles=['Edge-normalized attenuation','Absolute slice gain per unit force','Signed kernel: input 0 → output 0','Signed kernel: input 1 → output 0','Signed kernel: input 0 → output 1','Signed kernel: input 1 → output 1'],vertical_spacing=.09,horizontal_spacing=.13)
    groups=[];ranges=[];colors=dict(original='#0d9488',narrow='#64748b',shifted='#d97706',broad='#8b5cf6')
    for group,g in t.groupby(keys):
        q,case,geo,d,obs=group;label=f'Q={q} | {case} | {geo} | δ={d:g} | {obs}';start=len(fig.data);visible=not groups;groups.append(label)
        for source,b in g.groupby('source'):
            for col,y in [(1,'edge_normalized_gain'),(2,'slice_gain')]:
                fig.add_trace(go.Scatter(x=b.xi,y=b[y],mode='lines+markers',name=source,legendgroup=source,showlegend=col==1,marker=dict(size=5),line=dict(color=colors[source]),visible=visible,hovertemplate='ξ=%{x:g}<br>gain=%{y:.5g}<extra>%{fullData.name}</extra>'),row=1,col=col)
        h=k[(k.Q==q)&(k.group==case)&(k.geometry==geo)&np.isclose(k.target_delta,d)&(k.observable==obs)]
        # Shared signed color scale among all four displayed blocks in this selection.
        cap=max(abs(h[h.output_channel.isin([0,1])].coefficient).max(),1e-300)
        for row,oc in [(2,0),(3,1)]:
            for col,ic in [(1,0),(2,1)]:
                m=h[(h.input_channel==ic)&(h.output_channel==oc)].pivot(index='z',columns='source_center',values='coefficient').sort_index();fig.add_trace(go.Heatmap(x=m.columns,y=m.index,z=m.values,zmin=-cap,zmax=cap,colorscale='RdBu',reversescale=True,showscale=(row==2 and col==2),colorbar=dict(len=.45,y=.31,x=1.025,title='Signed gain'),visible=visible,hovertemplate='Source center=%{x:g}<br>Observation z=%{y:g}<br>Coefficient=%{z:.5g}<extra></extra>'),row=row,col=col)
        ranges.append((start,len(fig.data)))
    for row in (2,3):
        for col in (1,2):fig.update_xaxes(title_text='Source center z′',row=row,col=col);fig.update_yaxes(title_text='Observation z',row=row,col=col)
    for col in (1,2):fig.update_xaxes(title_text='Distance from source edge ξ',row=1,col=col);fig.update_yaxes(type='log',title_text='Normalized gain' if col==1 else 'Slice gain',row=1,col=col)
    buttons=[dict(label=label,method='update',args=[{'visible':[lo<=j<hi for j in range(len(fig.data))]},{'title':f'v80 — {label}'}]) for label,(lo,hi) in zip(groups,ranges)]
    fig.update_layout(title=f'v80 — {groups[0]}',template='plotly_white',height=1120,margin=dict(t=150,b=80,l=85,r=125),legend=dict(orientation='h',y=1.035,x=0),updatemenus=[dict(buttons=buttons,x=0,y=1.13,xanchor='left',yanchor='bottom',font=dict(size=10))]);a.html.parent.mkdir(parents=True,exist_ok=True);fig.write_html(a.html,include_plotlyjs=True,full_html=True,config={'responsive':True,'displaylogo':False});print(a.html)
if __name__=='__main__':main()
