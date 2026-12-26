#!/usr/bin/env python3
"""Independent ideal-polynomial test using Decimal arithmetic, no fitted coefficients."""
from decimal import Decimal as D, localcontext

def run():
    with localcontext() as ctx:
        ctx.prec=70
        b=list(map(D,['0','0','0','0','1','0','-.61','.51','.23','-.16']))
        a=list(map(D,['0','0','0','0','0','.98','1.28','.33','-.72','.19']))
        k=list(map(D,['-1','0','0','0','0','0','.04','-.05','.06','.07']))
        C0=-a[6]/2;T0=-a[5]/2
        C1=-a[8]/2+3*b[6]*a[6]/4+a[5]*b[7]/4
        T1=-a[7]/2+3*b[6]*a[5]/4
        def poly(c,s): return sum(x*s**j for j,x in enumerate(c))
        def root(d):
            x=d.sqrt();sm=-x;sp=x
            am,ap=poly(a,sm),poly(a,sp);km,kp=poly(k,sm),poly(k,sp);bm,bp=poly(b,sm),poly(b,sp)
            det=am*kp-ap*km;lam=(-bm*kp+bp*km)/det;inj=(-am*bp+ap*bm)/det
            n=[bb+lam*aa+inj*kk for bb,aa,kk in zip(b,a,k)]
            r=[-poly(a,s)/(poly([D(j)*n[j] for j in range(1,len(n))],s)/(2*s)) for s in (sm,sp)]
            return (r[1]+r[0])/2,(r[1]-r[0])/2
        print('delta,C1_measured,T1_measured,C1_error,T1_error')
        for d in map(D,['.01','.001','.0001','.00001','.000001']):
            m,w=root(d);c=(m/d**2-C0)/d;t=(w/(d*d.sqrt())-T0)/d
            print(','.join(str(float(v)) for v in [d,c,t,abs(c-C1),abs(t-T1)]))
        assert abs(c-C1)<D('1e-5') and abs(t-T1)<D('1e-5')
        print('FORMAL SERIES PASS C1=',C1,'T1=',T1)
if __name__=='__main__':run()
