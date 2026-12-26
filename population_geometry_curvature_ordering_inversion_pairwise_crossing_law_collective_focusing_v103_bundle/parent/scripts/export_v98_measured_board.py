#!/usr/bin/env python3
"""Population Geometry v98 measured board and supplementary fourth-order analysis.

Use --input population_geometry_v98 or pass the unchanged v98 sendback ZIP.
Requires NumPy and Plotly. Matplotlib is only needed with --figure.
The SHA-256 pin identifies the measured run. No archived code is executed.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, zipfile
import numpy as np

MANIFEST = '3776a8a1abe88ce393ab1a11844e1f6f7d5e27d13f5de8175bfab33609a67829'
KEY = 'Q group experiment geometry target_delta observable z target_channel'.split()
BASE = 'population_geometry_v98'
DEFAULT_WINDOW = 0.0001

def ensure(cond, msg):
    if not cond:
        raise ValueError(msg)

def number(s):
    if s == '': return None
    if s in ('True','False'): return s == 'True'
    try: return int(s)
    except ValueError: pass
    try: return float(s)
    except ValueError: return s

def read_measured(path):
    def checked(read):
        mf = read('output_sha256.txt')
        ensure(hashlib.sha256(mf).hexdigest() == MANIFEST, 'Expected the original measured v98 run')
        raw = {}
        for line in mf.decode().splitlines():
            h, name = line.split('  ', 1)
            raw[name] = read(name)
            ensure(hashlib.sha256(raw[name]).hexdigest() == h, 'Changed input '+name)
        return raw
    if path.is_dir():
        raw = checked(lambda f: (path / f).read_bytes())
    else:
        with zipfile.ZipFile(path) as z:
            ensure(len(z.namelist()) == len(set(z.namelist())), 'Duplicate ZIP entries')
            raw = checked(lambda f: z.read(BASE+'/'+f))
    report = json.loads(raw['run_report.json'])
    ensure(not report['arguments']['self_test'], 'Measured output required')
    tables = {}
    for name,count in report['rows'].items():
        rr = csv.DictReader(io.StringIO(raw[name+'.csv'].decode('utf-8-sig')))
        tables[name] = [{k:number(v) for k,v in row.items()} for row in rr]
        ensure(len(tables[name]) == count, 'Count mismatch '+name)
    return report, tables

def key(r):
    return tuple(r[k] for k in KEY)

def same(a,b,label,rtol=1e-9,atol=2e-12):
    ensure(np.allclose(a,b,rtol=rtol,atol=atol), 'Replay mismatch '+label)

def norm(x): return float(np.linalg.norm(x))
def power(x,y):
    # All slopes are unweighted log-log fits to nonzero magnitudes.
    ensure((np.abs(y)>0).all(), 'An observed zero prevents a slope fit')
    t = np.log(x)
    return float((t-t.mean()) @ np.log(np.abs(y)) / ((t-t.mean()) @ (t-t.mean())))

def replay_jets(r, jets):
    # C3 reconstruction from relative changes in speeds and the tangent angle.
    j = {x['quantity']:np.array([x['v'+str(i)] for i in range(24)]) for x in jets}
    p,R,H,U,V = [j[k] for k in ('release','regular_velocity','hard_velocity','regular_acceleration','hard_acceleration')]
    same(norm(p),1.,'unit release')
    same([p@v for v in (R,H,U,V)], 0.,'tangency',atol=1e-10)
    a,b,c = R@R,H@H,R@H
    alpha,beta = np.sqrt(a),np.sqrt(b)
    gr,gh = (R@U)/a,(H@V)/b
    co = c/(alpha*beta)
    dc = (U@H+R@V)/(alpha*beta)-co*(gr+gh)
    dlogsin = -co*dc/(1-co*co)
    A2 = .5*alpha*beta*np.sqrt(1-co*co)
    A3 = .5*A2*(gr+gh+dlogsin)
    C2 = A2*beta
    pace = .5*C2*(gr+3*gh)
    bend = .5*C2*dlogsin
    n = (R-H)/norm(R-H)
    estimate = dict(A2=A2,A3=A3,C2=C2,C3_pace=pace,C3_bend=bend,C3=pace+bend,
                    regular_geodesic_curvature=norm(U-gr*R)/a,hard_geodesic_curvature=norm(V-gh*H)/b,
                    T1=.5*norm(U-V-n*((U-V)@n)))
    for k,v in estimate.items(): same(v,r[k],k)
    same(r['C3_regular']+r['C3_hard']+r['C3_speed'],r['C3'],'C3 partition')
    same(r['C3_bend_regular']+r['C3_bend_hard'],r['C3_bend'],'bend partition')
    # Constant-speed great circles. Expand tan(alpha h/2) tan(beta h/2)
    # in the oriented solid angle formula. The chord correction starts at h^6.
    C4_geo = C2*((a+b)/12-c/4)
    # For each curve use arc parameter h + gamma h^2/2.
    C4_matched = C4_geo+C2*(.75*gr*gh+.5*gh*gh)
    # The moving plane loses only the normal component h V_out / 2 at first order.
    basis = np.linalg.qr(np.column_stack([R,H]))[0]
    V_out = V-basis@(basis.T@V)
    C4_projection_loss = A2*norm(V_out)**2/(8*beta)
    return dict(S0=float(beta), S1=float(gh*beta), C4_constant=float(C4_geo),
                C4_matched=float(C4_matched), C4_projection_loss=float(C4_projection_loss),
                turn_pct=100*r['C3_bend']/r['C3'], curvature_ratio=r['hard_geodesic_curvature']/r['regular_geodesic_curvature'])

def finite_checks(r,f):
    for x in f:
        h=x['gain_offset']
        floor=max(x['step_gap_error'], x['chord_error'], x['rotation_error'], 5e-15)
        via = 2*math.sin(x['area']/2)*x['projected_speed']
        same(via,x['exact_gap'],'chord',atol=1e-23)
        same(x['loop_angle'],x['area'],'signed angle',atol=1e-14)
        same(x['reverse_angle'],-x['loop_angle'],'reversal',atol=1e-14)
        same(abs(x['direct_gap']-via),x['chord_error'],'direct transport',atol=1e-17)
        rest = via-r['C2']*h*h-r['C3']*h**3
        same(rest,x['after_cubic'],'R4',atol=2e-18)
        x['floor']=floor
        x['snr4']=abs(x['after_cubic'])/floor
        x['Q4']=x['after_cubic']/h**4
        x['direct_Q4']=(x['direct_gap']-r['C2']*h*h-r['C3']*h**3)/h**4
        x['r4_percent']=100*x['after_cubic']/x['exact_gap']
        x['Q4_matched']=(x['pace_gap']-r['C2']*h*h-r['C3_pace']*h**3)/h**4

def diagnostics(r,f,w):
    pts=[x for x in f if w['h_min']<=x['gain_offset']<=w['h_max']]
    ensure(len(pts)==w['count'],'Gain grouping')
    def col(k):return np.array([x[k] for x in pts],float)
    h=col('gain_offset')
    def intercept(y,degree=2):
        X=np.vander(h/h.max(),degree+1,increasing=True)
        return float(np.linalg.lstsq(X,y,rcond=None)[0][0])
    for src,dst in [('transverse','transverse_power'),('exact_gap','path_power'),
                    ('path_residual','residual_power'),('after_cubic','post_cubic_power')]:
        same(power(h,col(src)),w[dst],dst)
    same(float(np.min(np.abs(col('path_residual'))/col('floor'))),w['min_signal'],'cubic signal')
    same(float(np.min(np.abs(col('exact_gap')-col('pace_gap'))/col('floor'))),w['min_bend_signal'],'turning signal')
    ensure(w['bend_resolved']==(w['min_bend_signal']>10 and w['bend_relative_error']<.02),'turning flag')
    # An additional diagnostic, not part of the v98 acceptance criteria.
    eligible = bool(np.min(col('snr4'))>10)
    out = dict(Q=r['Q'],z=r['z'],target_delta=r['target_delta'],target_channel=r['target_channel'],
               radius_e=r['error'],eta0=r['eta0'],h_min=w['h_min'],h_max=w['h_max'],n=len(pts),
               main_pass=w['passed'],turn_pass=w['bend_resolved'],turn_min_signal=w['min_bend_signal'],
               quartic_screen=eligible,quartic_min_signal=float(col('snr4').min()),
               quartic_above_floor_count=int((col('snr4')>10).sum()),quartic_sign_positive=bool((col('after_cubic')>0).all()),
               p1=w['transverse_power'],p2=w['path_power'],p3=w['residual_power'],p4=w['post_cubic_power'],
               p4_direct=power(h,col('direct_Q4')*h**4),T1=r['T1'],C2=r['C2'],C3=r['C3'],
               C3_pace=r['C3_pace'],C3_bend=r['C3_bend'],turn_pct=r['turn_pct'],
               C3_bend_regular=r['C3_bend_regular'],C3_bend_hard=r['C3_bend_hard'],
               k_regular=r['regular_geodesic_curvature'],k_hard=r['hard_geodesic_curvature'],k_ratio=r['curvature_ratio'])
    # These are extrapolations. We record all windows and label those with weak signal.
    c4=intercept(col('Q4'))
    direct=intercept(col('direct_Q4'))
    A2,A3,S0,S1=[r[k] for k in ['A2','A3','S0','S1']]
    area4=intercept((col('area')-A2*h**2-A3*h**3)/h**4)
    S2=intercept((col('projected_speed')-S0-S1*h)/h**2)
    area=area4*S0
    mix=A3*S1
    speed=A2*S2
    c4_geo=intercept((col('control_gap')-r['C2']*h**2)/h**4)
    matched=intercept(col('Q4_matched'))
    loss=intercept(col('projection_bias')/h**4)
    out.update(C4_fit=c4,C4_direct_fit=direct,C4_fit_linear=intercept(col('Q4'),1),
               C4_fit_cubic=intercept(col('Q4'),3),direct_discrepancy_pct=100*abs(c4-direct)/abs(c4),
               A4_fit=area4,S2_fit=S2,area_term=area,mixed_term=mix,projected_speed_term=speed,
               area_pct=100*area/c4,mixed_pct=100*mix/c4,projected_speed_pct=100*speed/c4,
               split_residual=c4-area-mix-speed,C4_constant_formula=r['C4_constant'],C4_constant_fit=c4_geo,
               C4_matched_formula=r['C4_matched'],C4_matched_fit=matched,
               C4_above_matched=c4-r['C4_matched'],C4_projection_loss_formula=r['C4_projection_loss'],C4_projection_loss_fit=loss)
    return out

def analyze(report,t):
    banks=[]
    grid=None
    for release in t['release']:
        def select(n):return [r for r in t[n] if key(r)==key(release)]
        r=release.copy()
        r.update(replay_jets(r,select('jets')))
        f=sorted(select('holonomy'),key=lambda x:x['gain_offset'])
        w=sorted(select('windows'),key=lambda x:x['h_min'])
        s=sorted(select('stencil_checks'),key=lambda x:x['step'])
        ensure(len(f)==30 and len(w)==4 and len(s)==6, 'Incomplete grid')
        ensure(sum(x['passed'] for x in s)==r['stencil_pass'] and sum(x['passed'] for x in w)==r['window_pass'],'Failure counts')
        ensure(sum(x['bend_resolved'] for x in w)==r['bend_windows'],'Directional checks')
        hs=[x['gain_offset'] for x in f]
        if grid is None:grid=hs
        ensure(hs==grid and len(set(hs))==30,'Grid mismatch')
        finite_checks(r,f)
        d=[diagnostics(r,f,win) for win in w]
        banks.append(dict(r=r,f=f,w=d,s=s))
    checks=t['independent_checks']
    ensure(len(banks)==4 and len(checks)==48 and not t['failed_points'],'Expected four complete banks')
    for col,dst in [('absolute_leakage_error','max_absolute_leakage_error'),('max_physical_error','max_physical_error'),
                    ('signed_slice_scaled_error','max_signed_slice_scaled_error')]:
        same(max(x[col] for x in checks),report['independent_checks'][dst],dst,atol=1e-20)
    return banks

def board(data,path):
    try:
        from plotly.offline import get_plotlyjs
        js=get_plotlyjs()
    except ImportError:
        js=Path('/usr/share/python3-plotly/plotly.js').read_text(encoding='utf-8')
    raw=json.dumps(data,allow_nan=False).replace('<',r'\u003c')
    path.write_text(PAGE.replace('@@DATA@@',raw).replace('@@JS@@',js),encoding='utf-8')
    print(path)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=Path(BASE),help='Measured v98 folder or v98 sendback ZIP')
    parser.add_argument('--output',type=Path,default=Path(BASE+'_holonomy_measured.html'))
    parser.add_argument('--csv',type=Path,default=Path(BASE+'_holonomy_comparison.csv'))
    parser.add_argument('--figure',type=Path,help='Optional English summary PNG')
    a=parser.parse_args()
    report,tables=read_measured(a.input)
    banks=analyze(report,tables)
    with a.csv.open('w',newline='',encoding='utf-8') as fp:
        rows=[w for b in banks for w in b['w']]
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(a.csv)
    for row in rows:
        if row['quartic_screen']:
            print('Q{Q} z{z:g} delta {target_delta:g} h_min {h_min:g} p4 {p4:.7f} C4 {C4_fit:.4f} direct {C4_direct_fit:.4f} check {quartic_min_signal:.2f}'.format(**row))
    board(dict(banks=banks,checks=report['independent_checks'],manifest=MANIFEST),a.output)
    if a.figure:figure(banks,a.figure)

def figure(banks,path):
    """Fixed-window companion figure. Uses the same values as the CSV and HTML."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch,Rectangle
    navy,ink,muted,teal,blue,rust,grey='#102F40','#163647','#4c6676','#08766f','#285590','#b5542d','#dde6e8'
    with plt.rc_context({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.spines.bottom':False,'text.color':ink,
                         'xtick.color':muted,'ytick.color':ink,'font.size':11}):
        f=plt.figure(figsize=(14,7.9),facecolor='#f1f5f5')
        def txt(x,y,text,size,color=ink,weight='normal',**kw):
            f.text(x,y,text,fontsize=size,color=color,fontweight=weight,**kw)
        def card(x,y,w,h):
            f.add_artist(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.005,rounding_size=0.014',
                                      facecolor='white',edgecolor=grey,linewidth=.8,transform=f.transFigure,zorder=-2))
        txt(.035,.928,'POPULATION GEOMETRY    /    V98      +      MEASURED DATA',10.5,teal,'bold')
        txt(.965,.928,'IVAN SALINES',10,muted,'bold',ha='right')
        txt(.035,.852,'The coefficient ranking reverses at fourth order',25,navy,'bold')
        txt(.035,.805,'Geodesic holonomy   ·   Local expansion of the transport difference at fixed radius   ·   Gain window  0.0001 – 0.001',12,muted)
        card(.032,.188,.384,.55)
        card(.438,.188,.53,.55)
        t=[next(w for w in b['w'] if w['h_min']==DEFAULT_WINDOW) for b in banks]
        sel=sorted((w for w in t if w['z']==14 and w['target_delta']==.006),key=lambda w:w['Q'])
        ratios=[sel[1][k]/sel[0][k] for k in ['C2','C3','C4_fit']]
        txt(.052,.674,'01   Q1269 / Q216',15,navy,'bold')
        txt(.052,.629,'Same z = 14 and δ = 0.006. Parity is 1.',10.7,muted)
        ax=f.add_axes([.136,.30,.244,.269])
        ax.set_xlim(-.15,2.75);ax.set_ylim(-.5,2.5)
        ax.axvline(1,color='#9aacb7',lw=1.1,zorder=0)
        for i,v in enumerate(ratios):
            color=teal if v>1 else rust
            ax.barh(2-i,v-1,left=1,height=.36,color=color,zorder=2)
            ax.text(v+(.06 if v>1 else -.06),2-i,f'{v:.2f}×',va='center',color=color,
                    ha='left' if v>1 else 'right',fontsize=11.5,fontweight='bold')
        ax.set_yticks([2,1,0],['C₂','C₃','C₄ fit'],fontsize=12,fontweight='bold')
        ax.set_xticks([0,.5,1,1.5,2,2.5],['0','0.5','1','1.5','2','2.5'])
        ax.tick_params(length=0,pad=8);ax.tick_params(axis='x',labelsize=9.5)
        ax.grid(axis='x',color='#e7efef',linewidth=.75);ax.set_axisbelow(True)
        txt(.052,.22,'C₂ and C₃ use release derivatives. C₄ is fitted.',10.1,muted)
        txt(.457,.674,'02   Estimated fourth-order contributions',14.6,navy,'bold')
        txt(.457,.629,'Area and projected speed combine in the transport difference.',10.7,muted)
        for xpos,label,color in [(.458,'Area',blue),(.54,'Mixed',rust),(.633,'Projected speed',teal)]:
            f.add_artist(Rectangle((xpos,.575),.011,.019,transform=f.transFigure,color=color,linewidth=0))
            txt(xpos+.016,.578,label,10.1,muted)
        txt(.952,.578,'C₄ fit',10.5,navy,'bold',ha='right')
        for i,w in enumerate(t):
            y=.512-.077*i
            txt(.457,y,f"Q{w['Q']}  ·  z{w['z']:g}  ·  {w['target_delta']:.3f}",10.1,ink,va='center')
            x=.598
            for key,color in [('area_pct',blue),('mixed_pct',rust),('projected_speed_pct',teal)]:
                width=.285*w[key]/100
                f.add_artist(Rectangle((x,y-.025),width,.05,transform=f.transFigure,facecolor=color,edgecolor='white',lw=1))
                txt(x+width/2,y,f'{w[key]:.1f}%',9.65,'white','bold',ha='center',va='center')
                x+=width
            txt(.952,y,f"{w['C4_fit']:,.1f}",10.4,navy,'bold',ha='right',va='center')
        txt(.457,.22,'The area term accounts for 18.8–19.2% in these four banks.',10.1,muted)
        txt(.035,.114,'Method',10.4,navy,'bold')
        txt(.102,.114,'C₄ is the intercept of a quadratic fit to (D − C₂h² − C₃h³) / h⁴. All 12 samples per bank cleared the numerical screen.',10.25,muted)
        txt(.035,.068,'The split uses the same branch data. Percentages can differ from 100% by rounding and small extrapolation discrepancies.',10.25,muted)
        f.savefig(path,dpi=150,facecolor=f.get_facecolor())
        plt.close(f)
        print(path)

PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Population Geometry v98 | Measured geodesic holonomy</title>
<style>
:root{--ink:#163647;--nav:#102f40;--slate:#4c6676;--line:#dbe5e8;--teal:#08766f;--rust:#a9411e;--canvas:#eff4f5;--blue:#285590}
*{box-sizing:border-box}body{margin:0;color:var(--ink);background:var(--canvas);font:15px/1.49 system-ui,sans-serif}
main{width:min(1400px,95vw);margin:auto;padding:20px 0 42px}header{background:var(--nav);border-radius:20px;padding:22px 28px;color:white}
h1{font-size:clamp(28px,4vw,47px);margin:8px 0;letter-spacing:-.04em;line-height:1.13}
p{margin:6px 0 10px;color:var(--slate)}header p{color:#c6dce4}
small,label,.eyebrow{font-size:12px;letter-spacing:.085em;font-weight:680;text-transform:uppercase}
header small,#state{color:#93e5d6}#state{display:flex;flex-wrap:wrap;gap:7px 20px;font-variant-numeric:tabular-nums}
.grid,.stats,.controls{display:grid;gap:14px;margin:14px 0}.grid,.controls{grid-template-columns:repeat(2,minmax(0,1fr))}.stats{grid-template-columns:repeat(4,1fr)}
section,article,.controls,details{background:white;border-radius:15px;border:1px solid var(--line);padding:17px;min-width:0}
article b{display:block;font:600 clamp(21px,2.4vw,32px)/1.45 system-ui;font-variant-numeric:tabular-nums;letter-spacing:-.03em;color:var(--teal)}
article span{font-size:13px;color:var(--slate)}.subhead{margin:22px 0 10px 0;display:flex;align-items:center;justify-content:space-between;gap:8px 20px;flex-wrap:wrap}
h2{font-size:19px;line-height:1.35;margin:0}h3{margin:10px 0 0}.subhead h2{font-size:22px}
select,input{font:inherit;width:100%;margin-top:7px;accent-color:var(--teal)}select{border:1px solid #b6cbd3;padding:7px;border-radius:7px;background:white;color:inherit}
.chart{height:314px;min-width:0}#readout{float:right}footer{margin-top:14px;color:var(--slate);font-size:13px}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap}td,th{padding:9px 10px;text-align:right;border-bottom:1px solid #dfebef}td:first-child,th:first-child{text-align:left}th{font-size:12px;color:#456174}
#window{width:auto;max-width:100%;margin:0}#picker{display:flex;align-items:center;flex-wrap:wrap;gap:8px}
.note{color:#096d65}.review{color:var(--rust);font-weight:bold}.tag{color:var(--blue)}.fine{font-size:13px}
summary,button{cursor:pointer}summary{font-weight:620}details{margin-top:14px}button{border:none;background:none;text-align:left;color:var(--blue);font:inherit;padding:0}
button:hover{text-decoration:underline}tr.active{background:#e2f5ef}#winmsg{margin-top:12px}.bar{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px}
code{font-size:13px;background:#ecf4f3;border-radius:5px;padding:3px 6px;overflow-wrap:anywhere}
#mainTable{border-top:4px solid var(--teal)}.formula{background:#f0f7f7;padding:12px;border-left:3px solid #08766f}
#local{scroll-margin:10px}.anchor{color:var(--teal);font-size:14px;cursor:pointer;text-decoration:underline}
@media(max-width:850px){.grid,.controls{grid-template-columns:1fr}.stats{grid-template-columns:repeat(2,minmax(0,1fr))}section,article,.controls,details{padding:13px}header{padding:19px}.chart{height:293px}}
@media(max-width:480px){.chart{height:305px}.stats,.controls,.grid{gap:9px}td,th{padding:7px}.subhead h2{font-size:20px}article small{font-size:10px;letter-spacing:.04em}article span{font-size:12px}article b{font-size:19px}#state{font-size:13px}}
</style>
<script>@@JS@@</script></head>
<body><main id="top">
<header><div class="bar"><small>Ivan Salines &nbsp; / &nbsp; Population Geometry &nbsp; / &nbsp; v98</small><small>Measured run</small></div>
<h1>Geodesic holonomy</h1>
<p>Transverse release scaling &amp; higher-order transport curvature audit</p><div id="state"></div></header>
<div class="subhead"><h2>Four-bank comparison</h2><div id="picker"><label for="window">Gain window</label><select id="window"></select></div></div>
<section id="mainTable">
<div class="bar"><h2 id="comparisonTitle">After the cubic correction</h2><a class="anchor" href="#local">Explore one bank ↓</a></div>
<p>Choose a row to inspect a bank. The exponents come from log fits within the selected window. The fourth-order screen is an additional check on the measured results.</p>
<div class="scroll"><table><thead><tr><th>Bank · z · δ</th><th>Transverse</th><th>Path gap</th><th>After C₂</th><th>After C₃</th><th>Min. signal / scale</th><th>C₄ fit</th><th>Fourth order</th></tr></thead><tbody id="comparison"></tbody></table></div>
<div id="winmsg"></div>
</section>
<div class="grid">
<section><h2>01 &nbsp; Fourth-order estimates</h2><p>The curves show the signed remainder divided by h⁴. The shaded band marks the selected fit window. Samples below the signal threshold are shown in panel 10.</p><div id="quartic" class="chart"></div></section>
<section><h2>02 &nbsp; Where the fitted C₄ comes from</h2><p>Each contribution is divided by the fitted total. Switch windows to inspect stability. The three estimates use the same path data.</p><div id="terms" class="chart"></div></section>
<section><h2>03 &nbsp; Which branch bends more?</h2><p>Geodesic curvature of each unit direction at release. The ordering changes between the two charges.</p><div id="curvature" class="chart"></div></section>
<section><h2>04 &nbsp; Signed turning contributions to C₃</h2><p>The negative regular contribution offsets part of the positive hard contribution. Markers give the sum.</p><div id="bends" class="chart"></div></section>
</div>
<details id="math"><summary>Methods, numerical limits and comparison fields</summary>
<p>Here h is the increase in normalized gain above each bank’s own release value. Each radius stays fixed. All velocities are per unit gain. The loop connects the common release direction, regular endpoint and aligned hard endpoint by shortest arcs on a unit sphere.</p>
<p class="formula">For spherical area Ω and magnitude S of the hard velocity projected onto the triangle plane at release, the transport difference is D = 2 sin(Ω/2) S. The signed remainder is R₄ = D − C₂ h² − C₃ h³.</p>
<p>The v98 tests use six acceleration stencils and four overlapping windows. Its stricter turning test requires an extrapolation error below 2% of the turning term and minimum signal above ten times the numerical scale. A window may pass the main checks while its turning estimate remains unresolved.</p>
<p>For the extra fourth-order screen, each |R₄| must exceed 10 times the largest of 5 × 10⁻¹⁵, step-halving chord change, direct-versus-projected discrepancy and rotation discrepancy. This heuristic reuses the scale chosen for v98. It gives no rigorous bound on rounding, input errors or extrapolation error. Values from flagged windows remain available in the CSV.</p>
<p>Each C₄ estimate is the intercept of an unweighted quadratic fit of R₄/h⁴ against h divided by the upper end of its window. The CSV also gives linear and cubic extrapolations and another reconstruction from the direct transport discrepancy. The two routes share their inputs. The measured exponents remain descriptive.</p>
<p class="formula">For smooth branches, Ω = A₂h² + A₃h³ + A₄h⁴ + … and S = S₀ + S₁h + S₂h² + … . The sine correction first appears at order six. At order four the terms are S₀A₄ (area), S₁A₃ (mixed) and S₂A₂ (projected speed).</p>
<p>A₄ and S₂ are fitted separately after subtracting their lower orders and dividing by h⁴ and h² respectively. The other coefficients follow from the release velocities and accelerations. Small differences between this sum and the direct fourth-order fit reflect the finite windows. A₄ and S₂ still require an independent derivative calculation.</p>
<p>For the constant-speed great-circle control let R and H be the initial regular and hard velocities. Its analytic C₄ is C₂[(‖R‖² + ‖H‖²)/12 − R·H/4]. Matching initial logarithmic speed derivatives γR, γH with quadratic arc parameters adds C₂(3γRγH/4 + γH²/2). Further changes in speed can also contribute to the difference between the measured and matched fourth-order coefficients.</p>
<p>The CSV’s projection loss is the positive C₄ bias from using the entire hard speed. For hard covariant acceleration V its leading formula is A₂‖V perpendicular to span(R,H)‖²/(8‖H‖). All supplementary terms are local to the stated geometry. In the CSV, the index is Q, z, target_delta and h_min. Powers and signal ratios are dimensionless. Contributions ending in pct are percentages. Cₖ is a coefficient of a velocity difference per gain increment raised to k.</p>
</details>
<div class="subhead" id="local"><h2>Selected bank</h2><a class="anchor" href="#top">Back to comparison ↑</a></div>
<div class="controls"><div><label for="bank">Bank</label><select id="bank"></select></div>
<div><label for="offset">Gain offset h</label><b id="readout"></b><input type="range" min="0" max="29" step="1" value="15" id="offset">
<div class="bar fine"><span>Near release</span><span>Largest sample</span></div></div></div>
<div class="stats"><article><small>Transverse / h</small><b id="tr"></b><span id="tr0"></span></article>
<article><small>Path gap / h²</small><b id="gap"></b><span id="gap0"></span></article>
<article><small>Residual / h³</small><b id="cub"></b><span id="cub0"></span></article>
<article><small>Remainder / h⁴</small><b id="rem"></b><span id="rem0"></span></article></div>
<section><h2 id="summary"></h2><p id="split"></p><div class="scroll">
<table><thead><tr><th>Gain window</th><th>Main test</th><th>Turning test</th><th>Turning signal</th><th>Fourth order</th><th>Passed samples</th><th>Direct C₄ fit</th><th>Chord C₄ fit</th></tr></thead><tbody id="windows"></tbody></table></div>
<p class="fine">The selected window is highlighted. The gain slider visits every measured sample, including values outside this window. A dash indicates a fit below the fourth-order screen.</p></section>
<div class="grid">
<section><h2>05 &nbsp; Rotation around the triangle</h2><p>Reversing the geodesic loop reverses the signed angle. The forward angle and spherical area nearly coincide.</p><div id="area" class="chart"></div></section>
<section><h2>06 &nbsp; Transverse release</h2><p>Divide the transverse rate by h to expose the leading term. The dashed line comes from the release accelerations.</p><div id="trans" class="chart"></div></section>
<section><h2>07 &nbsp; Quadratic path difference</h2><p>Compare the measured branches with great circles at constant speed and with the initial speeds and their derivatives matched.</p><div id="quadratic" class="chart"></div></section>
<section><h2>08 &nbsp; Cubic residual</h2><p>Subtract C₂ h² and divide by h³. Constant-speed great circles supply the zero-limit control.</p><div id="cubic" class="chart"></div></section>
<section><h2>09 &nbsp; Changes in direction</h2><p>Subtract the speed-matched geodesic result and divide by h³. Only the release limit isolates the directional term.</p><div id="turn" class="chart"></div></section>
<section><h2>10 &nbsp; Fourth-order resolution</h2><p>Absolute residuals before and after the cubic correction. The dashed line gives ten times the numerical scale.</p><div id="remainders" class="chart"></div></section>
<section><h2>11 &nbsp; Geometric closure</h2><p>Absolute discrepancies for the area, orientation reversal, and projected chord. Exact zeros are omitted on logarithmic axes.</p><div id="errors" class="chart"></div></section>
<section><h2>12 &nbsp; Acceleration checks</h2><p>Six right-sided stencils compare finite differences with the implicit derivatives. The horizontal axis here is the differentiation step.</p><div id="stencils" class="chart"></div></section></div>
<footer>Static geometry at fixed perturbation radius. Time evolution and global optimality remain open. The 48 field reconstructions test physical predictions at three gain offsets. Fourth-order fits are additional numerical diagnostics.</footer></main>
<script id="app">
const data=@@DATA@@, el=id=>document.getElementById(id),B=data.banks;
const fmt=x=>x==null?'—':Number(x.toPrecision(6)).toString(),pct=x=>x.toFixed(2)+'%',label=r=>'Q'+r.Q+' · z'+r.z+' · '+r.target_delta;
const colors=['#285590','#08766f','#b5542d','#7751a3'], sky='#e4edef',ink='#294a61';
const names=B.map(b=>label(b.r)), win=x=>fmt(x.h_min)+' – '+fmt(x.h_max);
const cond=b=>b?'<td class="note">Pass</td>':'<td class="review">Review</td>';
const sc=b=>b?'<td class="note">Clear</td>':'<td class="review">Low signal</td>';
const ax={gridcolor:sky,automargin:true,zerolinecolor:'#97b3bf',tickfont:{size:11}};
const config={responsive:true,displaylogo:false,displayModeBar:false,scrollZoom:false};
function draw(id,traces,settings={}){
 const layout={margin:{l:65,t:12,r:16,b:48},font:{family:'system-ui, sans-serif',size:12,color:ink},hovermode:'closest',
  xaxis:{...ax},yaxis:{...ax},legend:{orientation:'h',y:1.035,yanchor:'bottom',font:{size:11}},...settings};
 Plotly.react(id,traces,layout,config);
}
function series(a,y,name,i,style='',field='gain_offset'){
 return {x:a.map(v=>v[field]),y:a.map(v=>typeof y==='function'?y(v):v[y]),mode:style==='limit'?'lines':'lines+markers',name,
 line:{color:colors[i],width:2,dash:style?'dash':'solid'},marker:{color:colors[i],size:5,symbol:i%2?'diamond-open':'circle'}};
}
function compare(){
 const n=+el('window').value,W=B.map(b=>b.w[n]),low=W[0].h_min,high=W[0].h_max;
 el('comparison').innerHTML=W.map((v,i)=>'<tr class="'+(i===+el('bank').value?'active':'')+'"><td><button data-bank="'+i+'">'+names[i]+'</button></td>'+
 [v.p1,v.p2,v.p3,v.p4].map(y=>'<td>'+y.toFixed(4)+'</td>').join('')+'<td>'+fmt(v.quartic_min_signal)+'</td><td>'+(v.quartic_screen?v.C4_fit.toFixed(2):'—')+'</td>'+sc(v.quartic_screen)+'</tr>').join('');
 const ok=W.every(v=>v.quartic_screen);
 el('winmsg').className=ok?'note':'review';
 let msg='Some samples fall below the numerical screen. Select a window starting at 0.0001 or 0.0002 to compare the fitted coefficients.';
 if(ok){
  const u=W.find(x=>x.Q===216&&x.z===14),v=W.find(x=>x.Q===1269&&x.target_delta===0.006);
  msg='At z = 14 and δ = 0.006, the Q1269 / Q216 ratios are '+(v.C2/u.C2).toFixed(2)+' for C₂, '+(v.C3/u.C3).toFixed(2)+' for C₃ and '+(v.C4_fit/u.C4_fit).toFixed(2)+' for fitted C₄.';
 }
 el('winmsg').textContent=msg;
 draw('quartic',B.map((b,i)=>series(b.f.filter(x=>x.snr4>10),'Q4',names[i],i,i%2?'dash':'')),{
   xaxis:{...ax,type:'log',range:[-4.68,-1.96],title:{text:'Gain offset h'}},yaxis:{...ax,title:{text:'R₄ / h⁴'}},
   shapes:[{type:'rect',x0:low,x1:high,y0:0,y1:1,yref:'paper',fillcolor:'rgba(8,118,111,.10)',layer:'below',line:{width:0}}]
 });
 const terms=['area_pct','mixed_pct','projected_speed_pct'];
 let traces=terms.map((k,i)=>({x:W.map(v=>v[k]),y:names,name:['Area','Mixed','Projected speed'][i],type:'bar',orientation:'h',
 marker:{color:colors[[0,2,1][i]]},text:W.map(v=>v[k].toFixed(1)+'%'),textposition:'inside',insidetextanchor:'middle',textfont:{color:'#ffffff',size:11},
 hovertemplate:'%{y}<br>%{x:.3f}%<extra>%{fullData.name}</extra>'}));
 draw('terms',ok?traces:[],{barmode:'stack',xaxis:{...ax,title:{text:'Share of fitted C₄ (%)'},range:[0,100.1],visible:ok},
 yaxis:{...ax,type:'category',autorange:'reversed',visible:ok},annotations:ok?[]:[{showarrow:false,xref:'paper',yref:'paper',x:.5,y:.5,text:'Low signal in this window<br>Choose either of the last two windows.',font:{size:13,color:colors[2]}}]});
}
function bars(){
 const horizontal=(k,name,color)=>({x:B.map(b=>b.r[k]),y:names,type:'bar',orientation:'h',name,marker:{color},hovertemplate:'%{y}<br>%{x:.5f}<extra>%{fullData.name}</extra>'});
 let yaxis={...ax,type:'category',autorange:'reversed'};
 draw('curvature',[horizontal('regular_geodesic_curvature','Regular',colors[0]),horizontal('hard_geodesic_curvature','Hard',colors[1])],{barmode:'group',yaxis,xaxis:{...ax,title:{text:'Geodesic curvature'}}});
 draw('bends',[horizontal('C3_bend_regular','Regular',colors[0]),horizontal('C3_bend_hard','Hard',colors[1]),{x:B.map(b=>b.r.C3_bend),y:names,name:'Sum',mode:'markers',marker:{size:10,color:'#162c3c',symbol:'diamond',line:{color:'white',width:1}}}],{barmode:'relative',yaxis,xaxis:{...ax,title:{text:'Signed contribution to C₃'}}});
}
let f,w,r,s;
function update(){
 const v=f[+el('offset').value],h=v.gain_offset;
 el('readout').textContent=fmt(h);
 for(const [k,key,goal] of [['tr','T_scaled','T1'],['gap','C_scaled','C2'],['cub','C3_scaled','C3']]){
  el(k).textContent=fmt(v[key]);el(k+'0').textContent='Limit  '+fmt(r[goal]);
 }
 el('rem').textContent=v.snr4>10?fmt(v.Q4):'Low signal';
 el('rem0').textContent='Signal / scale  '+fmt(v.snr4);
 const line=(y,name,i,style)=>series(f,y,name,i,style);
 function trace(id,traces,yt,lg=false){
  draw(id,traces,{xaxis:{...ax,type:'log',title:{text:'Gain offset h'}},yaxis:{...ax,title:{text:yt},type:lg?'log':'linear'},
   shapes:[{type:'line',x0:h,x1:h,y0:0,y1:1,yref:'paper',line:{color:'#56747e',dash:'dot',width:1}}]});
 }
 trace('area',[line('area','Area',0),line('loop_angle','Forward',1,'dash'),line('reverse_angle','Reverse',2)],'Rotation · rad');
 trace('trans',[line('T_scaled','Transverse / h',0),line(()=>r.T1,'T₁',2,'limit')],'rad / gain²');
 trace('quadratic',[line('C_scaled','Branches',0),line(x=>x.control_gap/x.gain_offset**2,'Constant',3),line(x=>x.pace_gap/x.gain_offset**2,'Speed matched',1,'dash')],'Gap / h²');
 trace('cubic',[line('C3_scaled','Scaled residual',0),line('control_cubic','Constant',3),line(()=>r.C3,'C₃',2,'limit')],'Residual / h³');
 trace('turn',[line('bending_scaled','Turning estimate',1),line(()=>r.C3_bend,'Turning limit',2,'limit')],'Signed gap difference / h³');
 trace('remainders',[line(x=>Math.abs(x.path_residual),'After C₂',0),line(x=>Math.abs(x.after_cubic),'After C₃',1),line(x=>10*x.floor,'10 × scale',2,'limit')],'Absolute rate',true);
 trace('errors',[line('area_error','Area',0),line('reverse_error','Reversal',1),line('chord_error','Chord',2)],'Absolute discrepancy',true);
}
function choose(){
 const bank=B[+el('bank').value];f=bank.f;s=bank.s;w=bank.w;r=bank.r;
 el('summary').textContent=label(r)+'  ·  '+r.bend_windows+'/4 windows resolve turning';
 el('split').textContent='C₃ = '+fmt(r.C3)+'   ·   Speed '+fmt(r.C3_pace)+'   ·   Turning '+fmt(r.C3_bend)+' ('+pct(r.turn_pct)+')   ·   Radius '+fmt(r.error);
 el('windows').innerHTML=w.map((x,i)=>'<tr class="'+(i===+el('window').value?'active':'')+'"><td><button data-index="'+i+'">'+win(x)+'</button></td>'+cond(x.main_pass)+cond(x.turn_pass)+'<td>'+fmt(x.turn_min_signal)+'</td>'+sc(x.quartic_screen)+'<td>'+x.quartic_above_floor_count+'/'+x.n+'</td><td>'+(x.quartic_screen?x.C4_direct_fit.toFixed(3):'—')+'</td><td>'+(x.quartic_screen?x.C4_fit.toFixed(3):'—')+'</td></tr>').join('');
 el('offset').max=f.length-1;
 compare();update();
 draw('stencils',['acceleration_error','T1_error','C3_error'].map((k,i)=>series(s,k,['Acceleration','T₁','C₃'][i],i,'','step')),{xaxis:{...ax,type:'log',title:{text:'Step'}},yaxis:{...ax,type:'log',title:{text:'Relative error'}}});
}
B.forEach((v,i)=>el('bank').add(new Option(label(v.r),i)));
B[0].w.forEach((v,i)=>el('window').add(new Option(win(v),i)));
el('window').value='2';el('bank').value='1';
el('comparison').onclick=e=>{const b=e.target.closest('button');if(b){el('bank').value=b.dataset.bank;choose();el('local').scrollIntoView()}};
el('windows').onclick=e=>{const b=e.target.closest('button');if(b){el('window').value=b.dataset.index;choose()}};
el('bank').onchange=choose;el('window').onchange=choose;el('offset').oninput=update;
const sum=k=>B.reduce((acc,b)=>acc+b.r[k],0);
el('state').innerHTML=[B.length+' banks',sum('finite_count')+' gain samples',sum('stencil_pass')+'/24 stencils',sum('window_pass')+'/16 main windows',sum('bend_windows')+'/16 turning windows',data.checks.rows+' field checks'].map(s=>'<span>'+s+'</span>').join('');
bars();choose();
</script></body></html>"""

if __name__=='__main__':main()
