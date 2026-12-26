#!/usr/bin/env python3
"""Replay the measured Population Geometry v99 sendback and a supplementary reference test.

Use python population_geometry_v99_quartic_measured_generator.py --input PATH_TO_SENDBACK
Optionally pass --log population_geometry_v99.log for a byte-for-byte comparison.
Requires numpy, plotly and matplotlib (or --no-figure). All generated charts are offline.
Only data from the pinned ZIP are read. No code in the archive is executed.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, zipfile
import numpy as np
from numpy.polynomial import Polynomial as Poly

PIN='5536e9576fd1f18ec4d96bf215e92bd201429a2d9b72611c8cc8bc2801e63f9b'
RUN='population_geometry_v99/'
KEY='Q group experiment geometry target_delta z target_channel'.split()
COLORS=['#167c78','#d07b24','#4656ac']
LIMITS={'max_physical_error':1e-7,'absolute_leakage_error':1e-3,'signed_slice_scaled_error':1e-6}
BOUNDS=[(.0002,.002),(.0002,.003),(.0002,.004),(.0005,.004)]
DEFAULT='population_geometry_analytic_quartic_transport_projected_speed_curvature_area_velocity_coupling_v99_sendback.zip'

def require(ok,msg):
    if not ok: raise ValueError(msg)
def close(a,b,name,atol=2e-13,rtol=3e-11):
    require(np.allclose(a,b,rtol=rtol,atol=atol),name)
def sha(v):return hashlib.sha256(v).hexdigest()
def cast(x):
    if not x:return None
    if x in ('True','False'):return x=='True'
    try:return int(x)
    except ValueError:pass
    try:return float(x)
    except ValueError:return x
def key(r):return tuple(r[n] for n in KEY)
def rows(data):return [{k:cast(v) for k,v in x.items()} for x in csv.DictReader(io.StringIO(data.decode('utf-8-sig')))]
def vec(r,prefix,n=6):return np.array([r[prefix+str(j)] for j in range(n)])
def manifest(raw):return {n.removeprefix('./'):h for h,n in (s.split('  ',1) for s in raw.decode().splitlines())}

def load(path,log=None):
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        require(len(names)==len(set(names)),'Repeated ZIP entries')
        mf=z.read('sendback_sha256.txt')
        require(sha(mf)==PIN,'Expected the original v99 measured sendback')
        entries=manifest(mf)
        require(set(entries)==set(names)-{'sendback_sha256.txt'},'Manifest coverage')
        data={n:z.read(n) for n in entries}
    for n,h in entries.items():require(sha(data[n])==h,n)
    prefix=next(n[:-len('SOURCE_SHA256.txt')] for n in entries if n.endswith('_bundle/SOURCE_SHA256.txt'))
    def check(p,name):
        m=manifest(data[p+name])
        require({n[len(p):] for n in data if n.startswith(p)}==set(m)|{name},p+' coverage')
        for n,h in m.items():require(sha(data[p+n])==h,p+n)
        return m
    check(RUN,'output_sha256.txt')
    sub=check(prefix,'SOURCE_SHA256.txt')
    full=manifest(data['original_source_sha256.txt'])
    require(all(full[n]==h for n,h in sub.items()),'Source snapshot')
    check(prefix+'preflight/matrix/','output_sha256.txt')
    check(prefix+'parent_v98_preflight/measured_v97/','output_sha256.txt')
    report=json.loads(data[RUN+'run_report.json'])
    require(report['classification']=='LOCAL_POSITIVE_GAIN_QUARTIC_TRANSPORT' and not report['arguments']['self_test'],'Expected measured run')
    require(report['consistent']==4 and report['independent_checks']['rows']==48,'Incomplete verification')
    recorded=data['population_geometry_v99.log']
    require(recorded.count(b'V93 INDEPENDENT {')==48 and b'V99 INDEPENDENT PASS' in recorded,'Incomplete log')
    if log is not None:require(log.read_bytes()==recorded,'External and internal log differ')
    t={n:rows(data[RUN+n+'.csv']) for n in report['rows']}
    require(all(len(t[n])==v for n,v in report['rows'].items()),'Table count')
    for n in ['analytic','stencil_checks']:
        t['local_'+n]=rows(data[prefix+'preflight/matrix/'+n+'.csv'])
    t['v97']=rows(data[prefix+'parent_v98_preflight/measured_v97/finite_transport.csv'])
    return t,report

def field_replay(a,fields,vectors):
    # Join on source, gain and branch. Verify every nominal and perturbed input,
    # its reported prediction, and its six observed signed slices.
    ref={(v['branch'],v['gain_offset']):v for v in vectors}
    require(set(ref)=={(k,h) for k in ('regular','hard_aligned') for h in (.0003,.0015,.004)},'Probe grid')
    found=set(); out=[]
    for f in fields:
        h=round(f['min_efficiency']-a['eta0'],9)
        branch,mode=f['branch'],f['mode']
        require(mode in ('nominal','adversarial') and (branch,h,mode) not in found,'Field key')
        found.add((branch,h,mode))
        v=ref[branch,h];pert=mode=='adversarial'
        close(v['min_efficiency'],f['min_efficiency'],'Gain')
        close(vec(f,'c',24),vec(v,'c',24)+pert*vec(v,'d',24),'Field input')
        close(f['perturbation_norm'],a['error'] if pert else 0.,'Radius')
        close(f['predicted_leakage'],v['witness_leakage' if pert else 'nominal_leakage'],'Leakage prediction')
        actual=vec(f,'actual_slice_');pred=vec(f,'predicted_slice_')
        close(pred,vec(v,'witness_slice_raw_' if pert else 'slice_raw_'),'Slice prediction')
        difference=abs(f['actual_leakage']-f['predicted_leakage'])
        scaled=np.linalg.norm(actual-pred)/max(v['max_slice_gain'],np.linalg.norm(pred),1.e-300)
        close([difference,scaled],[f['absolute_leakage_error'],f['signed_slice_scaled_error']],'Reported discrepancies',atol=2e-15)
        require(all(0<=f[k]<tol for k,tol in LIMITS.items()),'Field threshold')
        signs=int(np.sum((np.sign(actual)==np.sign(pred))&(pred!=0)))
        out.append(dict(h=h,branch=branch,mode=mode,signs=signs,actual=actual.tolist(),pred=pred.tolist(),
                        **{k:f[k] for k in LIMITS}))
    require(len(found)==12,'Twelve field checks expected per bank')
    return out

def fit_reference(points,ab,a,g,lo,hi):
    """Finite cross-check with v97 observations only after anchoring the lower orders.
    No fourth coefficient or root is supplied to the finite fit.
    """
    s=[v for v in points if lo<=v['gain_offset']<=hi]
    h=np.array([v['gain_offset'] for v in s])
    require(len(s)>=4 and (np.diff(h)>0).all(),'Insufficient or unordered offset grid')
    speed_sq=np.array([[v['regular_sq'],v['hard_sq']] for v in s])/ab
    gap=np.array([v['via_release_difference'] for v in s])
    b=h/h.max()
    def estimate(alpha):
        speed=np.sqrt(speed_sq@np.array([1-alpha,alpha]))
        u=np.polynomial.polynomial.polyfit(b,(speed-1)/b,3)
        t=h+h.max()*(b[:,None]**np.arange(2,6)/np.arange(2,6))@u
        require(np.all(t>0) and (np.diff(t)>0).all(),'Coordinate monotonicity')
        c3=a['C3']-2*g(alpha)*a['C2']
        r=(gap/speed-a['C2']*t*t-c3*t**3)/t**4
        return float(np.polynomial.polynomial.polyfit(t/t.max(),r,2)[0])
    x=np.linspace(0,1,101);y=np.array([estimate(v) for v in x])
    roots=[]
    for i in np.flatnonzero(y[:-1]*y[1:]<0):
        l,r=x[i],x[i+1];sl=np.sign(y[i])
        for _ in range(25):
            m=(l+r)/2
            if np.sign(estimate(m))==sl:l=m
            else:r=m
        roots.append(float((l+r)/2))
    return dict(lo=lo,hi=hi,n=len(s),roots=roots,at_anchors=y[::50].tolist(),y=y[::5].tolist())

def reference(a,jets,points):
    """Both speeds are normalized at release before quadratic mixing.
    The hard velocity is transported throughout, with the appropriate rate factor.
    """
    V=np.array([[vec(next(r for r in jets if r['branch']==br and r['order']==j),'v',24)
                 for j in range(4)] for br in ('regular','hard_aligned')])
    close(V[0,0],V[1,0],'Common endpoint')
    ab=np.sum(V[:,1]**2,axis=1)
    g=2*np.sum(V[:,1]*V[:,2],axis=1)/ab
    L=(4*np.sum(V[:,2]**2,axis=1)+6*np.sum(V[:,1]*V[:,3],axis=1))/ab
    G=Poly([g[0],g[1]-g[0]]); E=Poly([L[0],L[1]-L[0]])
    # t'=sqrt(1+2G h+E h^2+...), h=t+k t^2+m t^3+...
    k=-G/2;m=(4*G**2-E)/6
    C=a['C4']+5*a['C3']*k+5*a['C2']*(k*k+m)
    close([k(1),m(1),C(1)],[a['arc_k'],a['arc_m'],a['arc_C4']],'Hard reference replay',atol=1e-9)
    # Independent factorization through area and projected speed.
    B3=a['A3']+2*k*a['A2'];B4=a['A4']+3*k*a['A3']+(k*k+2*m)*a['A2']
    T1=a['S1']+2*k*a['S0'];T2=a['S2']+3*k*a['S1']+3*m*a['S0']
    alt=B4*a['S0']+B3*T1+T2*a['A2']
    close(C.coef,alt.coef,'Area and rate identity')
    close([a['arc_area_term'],a['arc_mixed_term'],a['arc_speed_term']],[B4(1)*a['S0'],B3(1)*T1(1),T2(1)*a['A2']],'Hard split',atol=1e-9)
    roots=sorted(float(r.real) for r in C.roots() if abs(r.imag)<1e-12 and 0<r.real<1)
    checks=[fit_reference(points,ab,a,G,*bounds) for bounds in BOUNDS]
    require(all(len(w['roots'])==len(roots) for w in checks),'Root counts differ')
    vals=C(np.array([0.,.5,1.]))
    shifts=np.array([w['roots'] for w in checks])-np.array(roots)
    estimates=np.array([w['at_anchors'] for w in checks])
    require(np.all(np.sign(vals)==np.sign(estimates)),'Finite anchor disagreement')
    return dict(coef=C.coef.tolist(),roots=roots,anchors=vals.tolist(),checks=checks,
        max_root_delta=float(np.max(abs(shifts))),max_anchor_rel=float(np.max(abs(estimates/vals-1))),
        factorization_residual=float(np.max(abs(alt.coef-C.coef))))

def assemble(t,report):
    banks=[];comparison=[]
    for a in t['analytic']:
        def select(n,count):
            result=[r for r in t[n] if key(r)==key(a)]
            require(len(result)==count,'Case count '+n)
            return result
        w=select('windows',4);s=select('stencil_checks',6)
        local=select('local_analytic',1)[0];prior=select('local_stencil_checks',6)
        fields=field_replay(a,select('independent_checks',12),select('vectors',6))
        ref=reference(a,select('jets',8),select('v97',16))
        arc=[f for f in w if f['arc_passed']]
        require(len(arc)==1 and sum(v['passed'] for v in w)==2,'Window screen')
        u=arc[0]
        close(a['C4'],a['area_term']+a['mixed_term']+a['projected_speed_term'],'C4 split')
        close(a['arc_speed_term'],-a['projection_loss'],'Projection identity')
        changes=[r['step'] for r in s for p in prior if r['step']==p['step'] and r['passed']!=p['passed']]
        stats={k:max(f[k] for f in fields) for k in LIMITS}
        signs=sum(f['signs'] for f in fields)
        row={n:a[n] for n in KEY+['error','eta0','C2','C3','C4','area_term','mixed_term','projected_speed_term',
            'area_pct','mixed_pct','projected_speed_pct','direct_C4_error','stencil_pass','window_pass',
            'arc_C3','arc_C4','arc_area_term','arc_mixed_term','arc_speed_term','arc_window_pass']}
        row.update(matrix_C4=local['C4'],C4_replay_rel=abs(a['C4']-local['C4'])/abs(local['C4']),
            matrix_arc_C4=local['arc_C4'],arc_replay_rel=abs(a['arc_C4']-local['arc_C4'])/abs(local['arc_C4']),
            matrix_stencil_pass=local['stencil_pass'],changed_steps=' '.join(map(str,changes)),
            arc_h_min=u['h_min'],arc_h_max=u['h_max'],arc_fit=u['arc_fit'],arc_fit_error=u['arc_fit_error'],
            arc_min_signal=u['arc_min_signal'],arc_denominator=a['S0']*a['A4_den'],
            arc_wedge=a['arc_area_term']-a['S0']*a['A4_den'],field_checks=len(fields),channel_sign_matches=signs,
            **stats,ref_regular=ref['anchors'][0],ref_balanced=ref['anchors'][1],ref_hard=ref['anchors'][2],
            ref_poly_0=ref['coef'][0],ref_poly_1=ref['coef'][1],ref_poly_2=ref['coef'][2],
            ref_root_count=len(ref['roots']),ref_max_anchor_relative_error=ref['max_anchor_rel'],
            ref_max_root_shift=ref['max_root_delta'],ref_split_error=ref['factorization_residual'])
        for i in [0,1]:
            tag='ref_alpha_'+str(i+1)
            vals=[d['roots'][i] for d in ref['checks']] if len(ref['roots'])>i else []
            row[tag]=ref['roots'][i] if vals else None
            row[tag+'_finite_min']=min(vals) if vals else None
            row[tag+'_finite_max']=max(vals) if vals else None
        comparison.append(row)
        label='Q%d · z%d · %.3f'%(a['Q'],a['z'],a['target_delta'])
        banks.append(dict(a=a,label=label,f=select('finite',30),w=w,s=s,p=select('parameter_control',5),
            fields=fields,ref=ref,summary=row))
    require(len(banks)==4,'Four measured cases required')
    h=report['independent_checks']
    for k,j in zip(LIMITS,['max_physical_error','max_absolute_leakage_error','max_signed_slice_scaled_error']):
        close(max(r[k] for r in comparison),h[j],j,atol=1.e-19)
    return dict(banks=banks,synthetic=False,checks=48,signs=sum(x['channel_sign_matches'] for x in comparison)),comparison

def plotly_js():
    try:
        from plotly.offline import get_plotlyjs
        return get_plotlyjs()
    except ImportError:
        f=Path('/usr/share/python3-plotly/plotly.js')
        if not f.is_file():raise SystemExit('Install Plotly or supply --plotly-js')
        return f.read_text()

def figure(dataset,path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.lines import Line2D
    ink='#172c43';grey='#52697c';teal='#007c76';blue='#415ab0';rust='#aa5918'
    fig=plt.figure(figsize=(14,9),facecolor='white')
    def text(x,y,msg,c=ink,sz=11,bold=False,align='left',**kwargs):
        fig.text(x,y,msg,color=c,fontsize=sz,weight='bold' if bold else 'normal',ha=align,**kwargs)
    text(.052,.95,'POPULATION GEOMETRY    /    V99      •      SUPPLEMENTARY REFERENCE TEST',teal,11,True)
    text(.948,.95,'4 CASES    /    48 FIELD CHECKS',grey,10,True,'right')
    text(.052,.885,'One zero at Q = 216, two at Q = 1269',sz=26,bold=True)
    text(.052,.843,'The paths stay fixed. The weight α changes how progress is measured along them. Both speeds are normalized at release.',grey,12.5)
    banks=dataset['banks'];xx=np.linspace(0,1,501)
    for k,(q,box,ylim,yticks) in enumerate([(216,[.09,.435,.385,.289],(-480,2800),[-250,0,500,1000,1500,2000,2500]),
                                            (1269,[.565,.435,.385,.289],(-260,520),[-200,-100,0,100,200,300,400,500])]):
        ax=fig.add_axes(box);ax.set_xlim(0,1);ax.set_ylim(ylim);ax.set_yticks(yticks)
        ax.spines[:].set_visible(False)
        ax.set_xticks([0.,.25,.5,.75,1.],['0','.25','.50','.75','1'])
        ax.grid(axis='y',color='#dce6ec',lw=.8)
        ax.tick_params(length=0,pad=7,labelcolor=grey,labelsize=10)
        ax.axhline(0,color='#6a7c8f',lw=1.3)
        ax.axvline(.5,color='#8494a2',lw=1,ls=(0,(3,4)))
        ax.set_title('Q = '+str(q),loc='left',weight='bold',color=ink,fontsize=15,pad=28)
        ax.set_ylabel('Fourth coefficient  C₄(α)',color=ink,fontsize=11)
        ax.set_xlabel('Hard weight  α',color=ink,fontsize=11,labelpad=7)
        for i,b in enumerate(banks[2*k:2*k+2]):
            ref=b['ref'];a=b['a'];C=Poly(ref['coef']);color=[teal,blue][k] if not i else rust
            desc='z %d   δ %.3f'%(a['z'],a['target_delta'])
            ax.plot(xx,C(xx),color=color,lw=3.0 if not i else 2.2,ls='-' if not i else (0,(4,3)),label=desc,zorder=3)
            ax.scatter(ref['roots'],[0]*len(ref['roots']),s=46,marker='o',facecolors='white',edgecolors=color,linewidths=1.6,zorder=6)
            ax.scatter([.5],[C(.5)],c=color,s=32,marker='D' if i else 'o',zorder=5)
        ax.legend(loc='lower right',bbox_to_anchor=(1.03,1.015),fontsize=9.6,frameon=False,ncol=2,handlelength=2.3,columnspacing=1.4,labelcolor=grey)
    text(.052,.333,'C₄ BY REFERENCE',teal,10.5,True)
    text(.948,.333,'Separate vertical scales   •   Hollow markers indicate zero crossings.',grey,10,False,'right')
    xpos=[.055,.245,.391,.522,.665,.946]
    labels=['Q      z      δ','Gain h','Regular · α = 0','Equal · α = ½','Hard · α = 1','Zero crossings in α']
    fig.add_artist(Rectangle((.047,.269),.91,.042,transform=fig.transFigure,facecolor='#eaf1f6',edgecolor='none'))
    for i,lab in enumerate(labels):text(xpos[i],.282,lab,ink,10.3,True,'right' if i else 'left')
    for j,b in enumerate(banks):
        a=b['a'];ref=b['ref'];y=.237-j*.039
        parts=[f"{a['Q']:<4}  {a['z']:2g}   {a['target_delta']:.3f}",f"{a['C4']:+,.2f}"]+[f"{v:+,.2f}" for v in ref['anchors']]+['  /  '.join(f'{r:.5f}' for r in ref['roots'])]
        for i,val in enumerate(parts):text(xpos[i],y,val,ink if i not in (3,4) else (rust if val.startswith('-') else teal),11,i in (3,4),'right' if i else 'left',family='DejaVu Sans Mono')
        fig.add_artist(Line2D([.047,.957],[y-.012,y-.012],transform=fig.transFigure,color='#e0e8ed',lw=.85))
    text(.052,.063,'The sign belongs to a fourth-order correction. The leading gap stays positive in all four cases.',ink,11.8,True)
    text(.052,.029,'v99 endpoint derivatives with v97 finite-offset checks. The 48 field reconstructions test the sampled responses separately.',grey,10.3)
    fig.savefig(path,dpi=150);plt.close(fig)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=Path(DEFAULT))
    ap.add_argument('--log',type=Path)
    ap.add_argument('--output',type=Path,default=Path('population_geometry_v99_quartic_measured.html'))
    ap.add_argument('--csv',type=Path,default=Path('population_geometry_v99_quartic_comparison.csv'))
    ap.add_argument('--figure',type=Path,default=Path('population_geometry_v99_quartic_measured_summary.png'))
    ap.add_argument('--no-figure',action='store_true')
    ap.add_argument('--plotly-js',type=Path)
    args=ap.parse_args()
    dataset,table=assemble(*load(args.input,args.log))
    with args.csv.open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=list(table[0]));w.writeheader();w.writerows(table)
    if not args.no_figure:figure(dataset,args.figure)
    runtime=args.plotly_js.read_text() if args.plotly_js else plotly_js()
    payload=json.dumps([dataset],allow_nan=False,separators=(',',':')).replace('<',r'\u003c')
    args.output.write_text(PAGE.replace('@@DATA@@',payload).replace('@@PLOTLY@@',runtime),encoding='utf-8')
    print('v99 verified',dataset['checks'],'field checks',dataset['signs'],'signed channel matches')
    for t in table:
        print(t['Q'],t['z'],t['target_delta'],'weight roots',t['ref_alpha_1'],t['ref_alpha_2'])


PAGE=r'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Population Geometry v99 · Measured quartic transport</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f6f9;color:#162b43;font:15px/1.5 system-ui,sans-serif}
main{width:min(1360px,96%);margin:24px auto 60px}button{background:white;border:1px solid #a9bdcb;padding:6px 12px;border-radius:8px;cursor:pointer;color:#274b64}button:hover,button:focus{border-color:#177b76;background:#eefbf9}header{background:#10273f;color:#f8fbff;padding:32px 36px;border-radius:20px}
h1,h2,h3,p{margin:0}h1{font-size:clamp(28px,4.2vw,48px);letter-spacing:-.04em;line-height:1.12;margin:10px 0}
h2{font-size:23px;letter-spacing:-.02em}h3{font-size:17px}p{color:#536a81;margin:5px 0 10px}header p{color:#c3d6e8}
.eyebrow{font-size:12px;letter-spacing:.15em;font-weight:700;color:#7bdfcb}.tools,.legend,.metrics{display:flex;flex-wrap:wrap;gap:14px;align-items:center}
.tools{margin:22px 0 6px}label,select,button{font:inherit}label{font-weight:600}select{border:1px solid #96afc5;border-radius:8px;padding:8px;background:#fff;color:#152f49;max-width:100%}
.grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:16px;margin-top:16px}.box{padding:21px 22px 14px;background:white;border-radius:14px;border:1px solid #dae3eb;min-width:0}.wide{grid-column:1/-1}
.metrics{margin:16px 0 0;align-items:stretch}.metrics>div{flex:1;min-width:142px;border-radius:12px;background:white;padding:13px 18px;border:1px solid #dae3eb}
b.num{display:block;font:600 24px/1.55 ui-monospace,monospace;letter-spacing:-.03em}
small,.small{color:#62768b;font-size:13px}.plot{height:291px}.legend{margin-top:12px;font-weight:600;font-size:14px}.dot{display:inline-block;width:10px;height:10px;border-radius:3px;margin-right:6px}
input[type=range]{width:100%;accent-color:#147d78}table{width:100%;white-space:nowrap;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}
th,td{text-align:right;padding:9px 10px;border-bottom:1px solid #e6ecf1}th{color:#526a80;font-size:12px}th:first-child,td:first-child{text-align:left}
.scroll{overflow:auto}.ok{color:#0a7068;font-weight:650}.weak{color:#89612d}.call{font-size:16px;color:#234661;background:#edf5fa;padding:14px;border-radius:10px;margin-bottom:12px}#state{color:#c5e1f3;font-size:14px;margin-top:16px}
#cursor{font-variant-numeric:tabular-nums}summary{cursor:pointer;font-weight:600}footer{margin:18px 4px;color:#67788c;font-size:13px}
@media(max-width:850px){.grid{grid-template-columns:100%}header{padding:25px 20px}.box{padding:15px 11px}.tools{align-items:flex-start;flex-direction:column;gap:7px}.plot{height:285px}.metrics{gap:7px}}
</style><script>@@PLOTLY@@</script></head><body><main>
<header><div class="eyebrow">POPULATION GEOMETRY &nbsp; / &nbsp; V99 &nbsp; / &nbsp; MEASURED RUN</div>
<h1>Analytic quartic transport</h1><p>Projected-speed curvature &amp; area–velocity coupling audit</p>
<div class="tools"><select id="run" hidden aria-label="Measured run"></select><label for="bank">Selected case</label><select id="bank"></select></div>
<div id="state"></div></header>
<div id="tiles" class="metrics"></div>
<div class="grid">
<section class="box wide">
<h2>Measured run &nbsp; / &nbsp; Field reconstruction</h2>
<p id="nchecks"></p>
<div class="scroll"><table><thead><tr><th>Quantity</th><th>Selected case</th><th>All four cases</th><th>Acceptance limit</th><th>Outcome</th></tr></thead><tbody id="errors99"></tbody></table></div>
<details style="margin-top:12px"><summary>Inspect all 12 checks for the selected case</summary>
<p>Two sources at three gain offsets, each tested with and without the perturbation. Each row compares six signed field slices. The 48 field reconstructions test these responses. The release derivatives come from the matrix equations.</p>
<div class="scroll"><table><thead><tr><th>Branch</th><th>h</th><th>Input</th><th>Physical residual</th><th>Leakage error</th><th>Slice error</th><th>Signs</th></tr></thead><tbody id="fields99"></tbody></table></div>
<p id="local99"></p></details>
</section>
<section class="box wide" style="border-top:4px solid #167c78">
<div class="eyebrow" style="color:#167c78">SUPPLEMENTARY ANALYSIS &nbsp; / &nbsp; REFERENCE CHOICE</div>
<h2>Which branch sets the distance along the paths?</h2>
<p>Move α from the regular reference (0) to the hard reference (1). The two paths stay fixed. Each speed is divided by its value at release before the squared speeds are mixed. The original gain coordinate is a separate baseline.</p>
<div class="call"><label for="alpha" id="aLabel">Hard weight α</label>
<input id="alpha" type="range" min="0" max="1000" step="1" value="500">
<div class="tools" style="margin:5px 0 0"><button type="button" id="onlyR">Regular · 0</button><button type="button" id="even">Equal · ½</button><button type="button" id="onlyH">Hard · 1</button></div></div>
<div class="grid">
<div><h3>Q = 216</h3><div class="plot" id="path216"></div></div>
<div><h3>Q = 1269</h3><div class="plot" id="path1269"></div></div>
</div>
<p class="small">Each chart has its own vertical scale. Hollow markers show analytic zeros. The dotted vertical line marks the selected weight. The sign belongs to C₄. The leading gap stays positive.</p>
<div class="scroll"><table><thead><tr><th>Case · Q / z / δ</th><th>Gain C₄</th><th>Regular</th><th>Equal</th><th>Hard</th><th id="aHead">Selected</th><th>Zeros in α</th></tr></thead><tbody id="ref99"></tbody></table></div>
<p id="details99" class="call" style="margin-top:14px"></p>
<details><summary>Derivation and finite-offset checks</summary>
<p>This exploratory calculation uses the v99 endpoint coefficients and v97 finite observations in the return archive. It was added after the server run. It leaves the perturbation radius and the transported hard velocity field fixed. Only the coordinate and its associated velocity unit change.</p>
<p>Write R and H for the regular and hard endpoint derivatives. The new coordinate satisfies (dt/dh)² = (1−α) ‖R(h)‖²/‖R(0)‖² + α ‖H(h)‖²/‖H(0)‖². Denote the expansion by 1 + 2G h + E h² + … . Both G and E are affine functions of α. The inverse map h = t + k t² + m t³ + … has k = −G/2 and m = (4G² − E)/6.</p>
<p>The transported velocity gap transforms as Dₜ = (dh/dt)Dₕ. Therefore C₄(α) = C₄ − 5G C₃/2 + 5C₂(11G²/12 − E/6). This quadratic has at most two isolated roots. Their locations and the number inside [0,1] depend on the input curves. The equal reference gives both normalized squared speeds the same weight.</p>
<p>Each check fits a cubic to the scaled rate increment, integrates it to obtain t, rescales the v97 transport gap and subtracts the analytic second and third terms. A quadratic intercept of the remainder divided by t⁴ estimates C₄. A sign scan and bisection locate zeros of that finite estimate. These overlapping windows share data and lower-order coefficients. Their spread is a sensitivity check, with no uncertainty guarantee near zero.</p>
<div class="scroll"><table><thead><tr><th>Selected case · h</th><th>n</th><th>Regular</th><th>Equal</th><th>Hard</th><th>Estimated zeros</th></tr></thead><tbody id="finite99"></tbody></table></div>
<p id="spread99"></p>
</details></section>
<section class="box wide"><h2>01 &nbsp; What makes up the fourth coefficient?</h2>
<p>C₄ = A₄ S₀ + A₃ S₁ + A₂ S₂ &nbsp; · &nbsp; Every row uses the same gain convention. Labels give Q, z and δ.</p>
<div class="legend"><span><i class="dot" style="background:#167c78"></i>Area</span><span><i class="dot" style="background:#d07b24"></i>Area × velocity</span><span><i class="dot" style="background:#4656ac"></i>Projected speed</span></div>
<div class="grid"><div><h3>Signed contributions</h3><div id="amounts" class="plot"></div></div><div><h3>Shares of C₄</h3><div id="shares" class="plot"></div></div></div>
<div id="pair" class="call"></div></section>
<section class="box"><h2>02 &nbsp; Same paths, different rate</h2><p>Replace gain by hard arclength divided by the initial hard speed. Bars give the analytic C₄ in this coordinate.</p><div id="arc" class="plot"></div><p id="arcText"></p></section>
<section class="box"><h2>03 &nbsp; How stable is the area share?</h2><p>The auxiliary coordinate h = t + k t² leaves the initial gain scale unchanged. The horizontal axis varies k.</p><div id="coord" class="plot"></div><p id="restore"></p></section>
<section class="box wide"><h2>04 &nbsp; Finite transport at the selected release</h2><p id="desc"></p>
<label for="offset" id="cursor"></label><input id="offset" type="range" min="0" max="29" value="16" step="1">
<div class="grid"><div><h3>Quartic coefficient from finite gaps</h3><p class="small">Only offsets above the gain resolution threshold are drawn.</p><div id="finite" class="plot"></div></div><div><h3>What remains after subtraction?</h3><p class="small">All offsets, including those near the numerical floor.</p><div id="remainder" class="plot"></div></div></div>
<p class="call" id="readout"></p></section>
<section class="box"><h2>05 &nbsp; Projected-speed curvature</h2><p>S₂ is half the second derivative of the speed in the moving triangle plane.</p><div class="scroll"><table><tbody id="terms"></tbody></table></div></section>
<section class="box"><h2>06 &nbsp; Endpoint derivative check</h2><p>Seven one-sided nodes per spacing. Each line shows a relative error.</p><div id="stencils" class="plot"></div></section>
<section class="box wide"><h2>07 &nbsp; Resolution by window</h2><p>The gain and arc tests have different signal floors. These windows overlap. A weak window is kept for inspection.</p>
<div class="scroll"><table><thead><tr><th>Gain range</th><th>n</th><th>v98 C₄ fit</th><th>Direct fit</th><th>Signal</th><th>Gain test</th><th>Arc fit</th><th>Arc signal</th><th>Arc test</th></tr></thead><tbody id="wins"></tbody></table></div>
<details style="margin-top:14px"><summary>Scope and conventions</summary>
<p>Positive gain increment h at a fixed perturbation radius. Both source endpoints lie on the unit sphere after normalizing the perturbation. The shortest geodesics through the release and the two endpoints form the triangle. The gap compares direct and two-step parallel transport of the hard velocity.</p>
<p>The two analytic routes share third-order branch derivatives. Finite gap estimates use stored v98 observations. Charts show ordinary coefficients with factorials included. A negative arc C₄ is compatible with a positive velocity gap. The leading term is quadratic.</p>
<p>The gain screen requires signal above ten and four extrapolation errors below 1%. The arc screen requires signal above ten and two speed-integral reconstructions within 1%. See the README for the full definitions.</p></details></section>
</div><footer>Population Geometry · v99 &nbsp; / &nbsp; Local one-sided analysis · All displayed data and chart code are embedded.</footer></main>
<script id="measured99">
const runs=@@DATA@@;
const el=x=>document.getElementById(x), colors=['#167c78','#d07b24','#4656ac','#253950','#8a9eb2'];
const fmt=(x,n=3)=>x===null?'—':(Math.abs(x)>0&&Math.abs(x)<.001?x.toExponential(2):x.toLocaleString('en-US',{maximumFractionDigits:n}));
const sci=x=>x.toExponential(2), get=(array,k)=>array.map(x=>typeof k==='function'?k(x):x[k]);
let run,bank;
function draw(id,traces,options={}){
 const axis={gridcolor:'#e4ebf1',zerolinecolor:'#97aabf',automargin:true,tickfont:{size:11},nticks:6};
 let {x={},y={},legend=false,shapes=[],...rest}=options;
 const config={displaylogo:false,responsive:true,displayModeBar:false,scrollZoom:false};
 const layout={paper_bgcolor:'#fff',plot_bgcolor:'#fff',margin:{l:50,r:15,t:13,b:45},font:{family:'system-ui, sans-serif',color:'#385069',size:12},xaxis:{...axis,...x},yaxis:{...axis,...y},shapes,showlegend:legend,legend:{orientation:'h',x:0,y:1.04,yanchor:'bottom',font:{size:11}},...rest};
 Plotly.react(id,traces,layout,config);
}
function line(rows,x,y,name,color,dash='solid'){
 return {x:get(rows,x),y:get(rows,y),type:'scatter',mode:dash==='solid'?'lines+markers':'lines',name,line:{color:colors[color],width:2,dash},marker:{size:5},hovertemplate:'%{x:.4g} · %{y:.7g}<extra>'+name+'</extra>'};
}
function overview(){
 const labels=get(run.banks,'label'),aa=get(run.banks,'a'),y={autorange:'reversed',type:'category',showgrid:false};
 for(let share of [false,true]){
  const names=share?['area_pct','mixed_pct','projected_speed_pct']:['area_term','mixed_term','projected_speed_term'];
  let tr=names.map((k,i)=>({x:get(aa,k),y:labels,name:['Area','Mixed','Speed'][i],type:'bar',orientation:'h',marker:{color:colors[i]},
   text:share?get(aa,r=>r[k]>12?fmt(r[k],1)+'%':''):undefined,textposition:share?'inside':'none',insidetextanchor:'middle',textfont:{color:'#fff'},
   hovertemplate:'%{y}<br>%{x:.5f}'+(share?'%':'')+'<extra>'+['Area','Mixed','Speed'][i]+'</extra>'}));
  draw(share?'shares':'amounts',tr,{barmode:'relative',bargap:.35,y,x:{ticksuffix:share?'%':'',title:share?'Share of C₄':'Fourth coefficient'}});
 }
 draw('arc',[{type:'bar',orientation:'h',x:get(aa,'arc_C4'),y:labels,marker:{color:colors[3]},text:get(aa,r=>fmt(r.arc_C4,2)),textposition:'inside',textfont:{color:'white'},hovertemplate:'%{y}<br>%{x:.6f}<extra>Arc C₄</extra>'}],{y,x:{title:'Fourth coefficient per normalized hard arclength'},bargap:.35});
 draw('coord',run.banks.map((v,i)=>line(v.p,'k','area_pct',v.label,i)),{x:{title:'Quadratic coefficient k',dtick:.5},y:{ticksuffix:'%'},legend:true});
 let pair=aa.filter(r=>r.z===14&&r.target_delta===.006);
 el('pair').textContent=pair.length===2?'At z = 14 and δ = 0.006, the mixed term goes from '+fmt(pair[0].mixed_term,2)+' to '+fmt(pair[1].mixed_term,2)+' while its share rises from '+fmt(pair[0].mixed_pct,2)+'% to '+fmt(pair[1].mixed_pct,2)+'%. Release radii differ.':'The synthetic fixture exercises the equations and the field reconstruction. It is separate from the four measured cases.';
}
function offset(){
 let a=bank.a,all=bank.f,pts=all.filter(x=>x.resolved),p=all[+el('offset').value],h=p.gain_offset;
 let shapes=[{type:'line',xref:'x',x0:h,x1:h,yref:'paper',y0:0,y1:1,line:{dash:'dot',color:colors[3],width:1.3}}];
 el('cursor').textContent='Gain increment h = '+fmt(h,7)+'   ·   '+(p.resolved?'Above threshold':'Weak quartic signal')+'   ·   Signal ratio '+fmt(p.signal,2);
 const x={type:'log',title:'Gain increment h',exponentformat:'e'};
 draw('finite',[line(pts,'gain_offset','C4_effective','Chord',0),line(pts,'gain_offset','C4_direct_effective','Direct',1),line(pts,'gain_offset',()=>a.C4,'Analytic',2,'dash')],{x,y:{title:'Scaled residual'},legend:true,shapes:p.resolved?shapes:[]});
 const ab=k=>v=>Math.abs(v[k])||null;
 draw('remainder',[line(all,'gain_offset',ab('after_cubic'),'After C₃',2),line(all,'gain_offset',ab('after_quartic'),'After C₄',0),line(all,'gain_offset','floor','Floor',1,'dot')],{x,y:{type:'log',title:'Absolute rate',exponentformat:'e'},shapes,legend:true});
 el('readout').textContent='Finite gap '+sci(p.exact_gap)+'   ·   Quartic prediction '+sci(p.quartic_gap)+'   ·   Residual '+sci(p.after_quartic)+'   ·   Scaled quartic '+fmt(p.C4_effective,5)+(p.resolved?'':' (below threshold)');
}
const polynomial=(b,x)=>b.ref.coef[0]+x*(b.ref.coef[1]+x*b.ref.coef[2]);
const signed=(v,n=2)=>(v>0?'+':'')+fmt(v,n);
function showAlpha(){
 const u=Number(el('alpha').value)/1000;
 el('aLabel').textContent='Hard weight α = '+u.toFixed(3)+'    ·    '+bank.label+'    ·    C₄ = '+signed(polynomial(bank,u),4);
 el('aHead').textContent='α = '+u.toFixed(3);
 const xx=Array.from({length:201},(_,i)=>i/200);
 for(const q of [216,1269]){
   const traces=[];
   run.banks.filter(b=>b.a.Q===q).forEach((b,j)=>{
    const col=j?'#b0621f':q===216?'#167c78':'#4656ac';
    let name='z '+b.a.z+'   δ '+b.a.target_delta.toFixed(3);
    traces.push({x:xx,y:xx.map(x=>polynomial(b,x)),type:'scatter',mode:'lines',name,line:{color:col,width:3,dash:j?'dash':'solid'},hovertemplate:'α = %{x:.3f}<br>C₄ = %{y:.4f}<extra>'+name+'</extra>'});
    traces.push({x:b.ref.roots,y:b.ref.roots.map(()=>0),type:'scatter',mode:'markers',name,showlegend:false,marker:{size:9,color:'#fff',line:{color:col,width:2}},hovertemplate:'Zero at α = %{x:.6f}<extra>'+name+'</extra>'});
    traces.push({x:[u],y:[polynomial(b,u)],type:'scatter',mode:'markers',name,showlegend:false,marker:{size:b===bank?12:8,color:col,symbol:j?'diamond':'circle',line:{color:'white',width:1}},hovertemplate:'α = %{x:.3f}<br>C₄ = %{y:.4f}<extra>'+name+'</extra>'});
   });
   draw('path'+q,traces,{x:{range:[-.01,1.01],title:'Hard weight α',dtick:.25},y:{title:'C₄(α)',zerolinewidth:1.6,zerolinecolor:'#385069'},legend:true,shapes:[{type:'line',x0:u,x1:u,yref:'paper',y0:0,y1:1,layer:'below',line:{dash:'dot',color:'#70869b',width:1.3}}]});
 }
 el('ref99').innerHTML=run.banks.map(b=>'<tr'+(b===bank?' style="background:#eff7f7"':'')+'><td>'+b.label+'</td><td>'+signed(b.a.C4)+'</td>'+b.ref.anchors.map(v=>'<td>'+signed(v)+'</td>').join('')+'<td><b>'+signed(polynomial(b,u),3)+'</b></td><td>'+b.ref.roots.map(r=>r.toFixed(5)).join('  /  ')+'</td></tr>').join('');
}
function measured(){
 const r=bank.summary,all=run.banks;
 el('nchecks').textContent='The server passed '+run.checks+' field checks. Sign agreement across all six channels was '+run.signs+' / 288. The selected case contributes 12 checks.';
 el('errors99').innerHTML=[['Physical residual','max_physical_error',1e-7],['Absolute leakage error','absolute_leakage_error',1e-3],['Scaled six-channel error','signed_slice_scaled_error',1e-6]].map(([label,key,lim])=>{
   const high=Math.max(...all.map(b=>b.summary[key]));
   return '<tr><td>'+label+'</td><td>'+sci(r[key])+'</td><td>'+sci(high)+'</td><td>'+sci(lim)+'</td><td class="ok">'+(high<lim?'Pass':'Review')+'</td></tr>';
 }).join('');
 el('fields99').innerHTML=bank.fields.map(v=>'<tr><td>'+v.branch.replace('_',' ')+'</td><td>'+fmt(v.h,6)+'</td><td>'+(v.mode==='nominal'?'Nominal':'Perturbed')+'</td><td>'+sci(v.max_physical_error)+'</td><td>'+sci(v.absolute_leakage_error)+'</td><td>'+sci(v.signed_slice_scaled_error)+'</td><td>'+v.signs+' / 6</td></tr>').join('');
 el('local99').textContent='Preflight to server · relative C₄ change '+sci(r.C4_replay_rel)+' in gain and '+sci(r.arc_replay_rel)+' in normalized hard arclength. Stencils passing went from '+r.matrix_stencil_pass+' to '+r.stencil_pass+' of 6.'+(r.changed_steps?' Classification change at step '+r.changed_steps+'.':'');
 el('details99').textContent='With only the hard reference, the selected case gives '+signed(r.arc_area_term,4)+' from area, '+sci(r.arc_mixed_term)+' from the mixed term, and '+signed(r.arc_speed_term,4)+' from projection. The area term sets the sign in these four cases.';
 el('finite99').innerHTML=bank.ref.checks.map(v=>'<tr><td>'+fmt(v.lo,6)+' – '+fmt(v.hi,6)+'</td><td>'+v.n+'</td>'+v.at_anchors.map(t=>'<td>'+signed(t,4)+'</td>').join('')+'<td>'+v.roots.map(t=>t.toFixed(5)).join(' / ')+'</td></tr>').join('');
 el('spread99').textContent='Largest root shift for this case '+fmt(r.ref_max_root_shift,7)+'. Largest relative difference at α = 0, ½ or 1 across these four windows '+fmt(100*r.ref_max_anchor_relative_error,4)+'%.';
 showAlpha();
}
el('alpha').oninput=showAlpha;
for(const [id,n] of [['onlyR',0],['even',500],['onlyH',1000]])el(id).onclick=()=>{el('alpha').value=String(n);showAlpha()};

function choose(){
 bank=run.banks[+el('bank').value];let a=bank.a;
 el('state').textContent=(run.synthetic?'Synthetic test':'Measured v99 run')+'   /   '+(run.checks?run.checks+' field checks in this run':'v99 field checks pending')+'   /   '+a.status.replace(/_/g,' ')+'   /   '+a.stencil_pass+' of 6 stencils pass';
 el('tiles').innerHTML=[['Selected C₄',fmt(a.C4,4)],['Area share',fmt(a.area_pct,3)+'%'],['Mixed share',fmt(a.mixed_pct,3)+'%'],['Speed share',fmt(a.projected_speed_pct,3)+'%'],['Arc C₄',fmt(a.arc_C4,4)]].map(([n,v])=>'<div><small>'+n+'</small><b class="num">'+v+'</b></div>').join('');
 el('arcText').textContent=bank.label+'   ·   '+a.arc_window_pass+' of 4 windows pass   '+'   ·   Area '+fmt(a.arc_area_term,4)+'   ·   Mixed '+sci(a.arc_mixed_term)+'   ·   Speed '+fmt(a.arc_speed_term,4)+'. The sign refers to the fourth coefficient only.';
 el('restore').textContent='Returning each curve to normalized hard arclength recovers the selected arc C₄. Maximum relative discrepancy '+sci(Math.max(...get(bank.p,'arc_invariance_error')))+'.';
 el('desc').textContent=bank.label+'   ·   Fixed radius '+fmt(a.error,8)+'   ·   Release gain '+fmt(a.eta0,8)+'   ·   C₂ = '+fmt(a.C2,6)+'   ·   C₃ = '+fmt(a.C3,6);
 el('terms').innerHTML=[['Initial speed S₀',a.S0],['Slope S₁',a.S1],['Full speed, degree two',a.full_speed_2],['Projection loss',a.S2_loss],['Projected S₂',a.S2],['Second derivative 2S₂',a.speed_second],['C₄ without projection',a.C4_unprojected],['Analytic C₄',a.C4],['Transport series C₄',a.direct_C4],['Relative difference',a.direct_C4_error]].map(([n,v])=>'<tr><td>'+n+'</td><td>'+fmt(v,7)+'</td></tr>').join('');
 let s=bank.s;
 draw('stencils',[line(s,'step','third_error','Endpoint order 3',1),line(s,'step','C4_error','C₄',2),line(s,'step','S2_error','S₂',0),line(s,'step',()=>.005,'Tolerance',3,'dot')],{x:{type:'log',title:'Stencil spacing',exponentformat:'e'},y:{type:'log',title:'Relative error',exponentformat:'e'},legend:true});
 function status(res,pass){return '<td class="'+(pass?'ok':'weak')+'">'+(pass?'Pass':res?'Review':'Weak')+'</td>'}
 el('wins').innerHTML=bank.w.map(w=>'<tr><td>'+fmt(w.h_min,7)+' – '+fmt(w.h_max,7)+'</td><td>'+w.count+'</td><td>'+fmt(w.C4_v98_fit,5)+'</td><td>'+fmt(w.C4_direct_fit,5)+'</td><td>'+fmt(w.min_signal,2)+'</td>'+status(w.resolved,w.passed)+'<td>'+fmt(w.arc_fit,5)+'</td><td>'+fmt(w.arc_min_signal,2)+'</td>'+status(w.arc_resolved,w.arc_passed)+'</tr>').join('');
 measured();offset();
}
function selectRun(){
 run=runs[+el('run').value];el('bank').replaceChildren();run.banks.forEach((v,i)=>el('bank').add(new Option(v.label,i)));
 el('bank').value=run.synthetic?'0':'1';overview();choose();
}
runs.forEach((r,i)=>el('run').add(new Option(r.synthetic?'Synthetic fixture':'Measured matrix cases',i)));
el('run').value='0';el('run').onchange=selectRun;el('bank').onchange=choose;el('offset').oninput=offset;selectRun();
</script></body></html>'''
if __name__=='__main__':main()
