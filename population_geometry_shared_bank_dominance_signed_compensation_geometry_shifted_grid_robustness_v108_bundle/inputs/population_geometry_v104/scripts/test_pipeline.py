"""Small algebraic fixture for post-processing only. Never used as bank evidence."""
from analysis104 import *
from export_v104 import export
import tempfile
def run():
    with tempfile.TemporaryDirectory() as tmp:
        o=Path(tmp);p=design();bs=read('banks')
        ep=read('endpoints');bs['bank']=list(OLD);ep['bank']=ep.delta.map({v:k for k,v in DELTA.items()})
        bt=[bs];rows=[ep]
        for k,r in zip('EF',[.0012,-.0017]):
            v=bs.iloc[[1]].copy();v['bank']=k
            a=ep[ep.bank=='B'].copy();a['bank']=k
            a['alpha']+=a.h**2*(r+a.h*.04);a['alpha_alt']=a.alpha
            bt.append(v);rows.append(a)
        for k,t in p.items():t.to_csv(o/(k+'.csv'),index=False)
        fn=lambda t:t.query('route=="main" and view_id=="hh"')[['pair','x']].copy()
        result=audit(o,pd.concat(bt),pd.concat(rows),p,fn)
        assert len(result)==6
        (o/'run_report.json').write_text('{"mode":"field"}')
        export(o)
        print('V104 POSTPROCESSING FIXTURE PASS')
if __name__=='__main__':run()
