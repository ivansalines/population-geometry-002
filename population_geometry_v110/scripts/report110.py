from pathlib import Path
import json
import numpy as np
R=Path(__file__).resolve().parents[1]
def export(o,data,run):
    quick=run['preflight']
    mode='Preflight · sizes 1–5, 14 and 15' if quick else 'Full search · all 32,767 nonempty subsets per case'
    payload={k:json.loads(data[k].to_json(orient='records',double_precision=15)) for k in ['frontier','criteria','stable','omissions','leaders','events']}
    keys=['case','mask']
    subset=data['stable'][keys].merge(data['supports'],on=keys)
    payload['zeros']=json.loads(subset[['case','mask','model','p1','p_last']].to_json(orient='records',double_precision=15))
    payload['terms']=[dict(case=t.case,model=t.model,pair=t.pair,q=t.q,u=t.u*1e10,v=t.v*1e10) for t in data['terms'].itertuples()]
    page=(R/'scripts/template.html').read_text()
    for k,v in [('MODE',mode),('DATA',json.dumps(payload,allow_nan=False)),('PLOT',(R/'inputs/plotly.min.js').read_text())]:page=page.replace('__'+k+'__',v)
    (o/'population_geometry_v110_support.html').write_text(page,encoding='utf-8')
    (o/'run_report.json').write_text(json.dumps(run,indent=2))
    L=['# '+json.loads((R/'design110.json').read_text())['title'],'',mode,'',
       'Post-processing two selected v109 cases. All coefficients are frozen. A match requires two simple interior roots and the original initial sign in all three reconstructions. Error is the maximum absolute displacement over both roots and all reconstructions, each compared with its own full curve.','',
       '## Support size by accuracy','','|Case|Tolerance in p|Smallest tested match|Minimum established within design|Best support at this size|Worst error|Nested size|','|---|---:|---:|---|---|---:|---:|']
    for a in data['criteria'].itertuples():
        L.append(f'|{a.case}|{"signs only" if a.tolerance==1 else a.tolerance}|{a.size}|{"yes" if a.minimum_known else "no"}|{a.best}|{a.worst:.7f}|{a.nested_size if a.nested_size>0 else "pending"}|')
    L+=['','A nested size requires a deletion path from the full set with the sign sequence preserved after every deletion. The accuracy constraint applies at the final set. In preflight, sizes 6 through 13 are untested. A winner above size 5 is only an upper bound until the full scan.','',
        '## Signed moment balance','', '|Case|Event|p|Log-ratio derivative|Log-ratio curvature|','|---|---:|---:|---:|---:|']
    for a in data['events'].query("model=='reference'").itertuples():
        L.append(f'|{a.case}|{a.event}|{a.p:.8f}|{a.velocity:+.6f}|{a.curvature:+.6f}|')
    for case in ['shape4','alt23']:
        f=data['leaders'].query("case==@case and model=='reference'")
        g=data['stable'].query("case==@case and size==3")
        L+=['','## '+case,'','Largest absolute terms in order: '.replace(': ',' · ')+' → '.join(f.leader)+'.',
            '','Stable triples · '+', '.join(g.members)+'.',
            '',f"Best triple retains {g.iloc[0].mass0:.2%} of the original absolute product mass at p = 0. This ratio does not measure fidelity of the two zero positions."]
    L+=['','## Limits','',f"{int(data['supports'].near.sum())} subset evaluations flagged for possible boundary or tangent ambiguity. Such rows cannot qualify. Subsets preserve original coefficients. Removing an edge from a sum does not rerun the model. The two cases were selected for their double crossings. The three checks share the same source data. The diagnostic exponent does not represent time."]
    (o/'SCIENTIFIC_REPORT.md').write_text('\n'.join(L)+'\n',encoding='utf-8')
    figure(o,data,mode)
def figure(o,d,mode):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ink,teal,orange,grey='#153653','#007d76','#c45027','#486479'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'font.size':10})
    fig=plt.figure(figsize=(12,6.35))
    fig.text(.055,.93,'POPULATION GEOMETRY    /    110      •      '+mode.upper(),color=teal,weight='bold')
    fig.text(.055,.845,'Three terms can recover the signs. Where are the zeros?',size=23,fontfamily='DejaVu Serif')
    fig.text(.055,.775,'Compare each full curve with the most accurate three-term subset across all three checks. Both plots use the reference slopes.',color=grey,size=11)
    for i,(case,name) in enumerate([('shape4','PCHIP  ·  k = 4'),('alt23','Direct transport  ·  k = 23')]):
        ax=fig.add_axes([.08+.49*i,.24,.385,.405])
        ax.spines[:].set_visible(False);ax.grid(axis='y',color='#dbe5ed');ax.set_axisbelow(True);ax.tick_params(length=0)
        ax.axhline(0,color=grey,lw=.9)
        t=d['terms'].query("case==@case and model=='reference'")
        best=d['stable'].query("case==@case and size==3").iloc[0]
        for g,label,col in [(t,'All 15',teal),(t[t.pair.isin(best.members.split('+'))],best.members,orange)]:
            p=np.linspace(0,1,501)
            w=np.exp(np.outer(p,g.q.values)/2)
            a,b=w*g.u.values,w*g.v.values
            y=(a*b).sum(1)/np.linalg.norm(a,axis=1)/np.linalg.norm(b,axis=1)
            ax.plot(p,y,lw=2.5,color=col,label=label)
            h=d['supports'].query("case==@case and model=='reference'")
            row=h[h['mask']==(32767 if len(g)==15 else best['mask'])].iloc[0]
            ax.scatter([row.p1,row.p_last],[0,0],s=40,c=col,edgecolor='white',zorder=4)
        ax.set(xlim=(-.025,1.02),xlabel='Weight exponent p')
        if not i:ax.set_ylabel('Cosine')
        ax.set_title(name,loc='left',size=14,pad=14,weight='bold')
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.21),ncol=2,frameon=False)
    fig.text(.055,.032,'Vertical scales differ. The markers indicate zero crossings. The exponent changes the weights applied to fixed v109 residuals.',color=grey)
    fig.savefig(o/'population_geometry_v110_triples.png',dpi=165)
    plt.close(fig)
