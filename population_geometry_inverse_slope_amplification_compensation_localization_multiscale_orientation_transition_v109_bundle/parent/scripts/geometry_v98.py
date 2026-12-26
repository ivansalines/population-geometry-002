"""Spherical transport and implicit release derivatives based on v94 and v96."""
import numpy as np
from inspect_population_geometry_v97 import norm,pt,logmap,unit,v94
def tangent(p,v):return v-p*(p@v)
def release_jets(G,H,u,e,s):
    r=s['r'];L=s['L'];N=s['M']/L;U=H/L;mu=s['mu'];beta=s['beta']
    c=s['y'];a=np.sqrt(e**2-s['p']@s['p']);sg=np.sign(s['gt'])
    if abs(s['gt'])<1e-10 or a<=1e-10:raise ValueError('axis or room unresolved')
    v=s['v']*sg;d=s['p']+a*v;X=c+d
    # Hard root F=(A+e^2,k-e-eta). v94 reduced-resolvent derivatives.
    def dh(w):
        z=v94.direction(s,w)
        return np.array([z['dF'][0],z['dk']]),np.array([z['ddF'][0],z['ddk']]),z
    J=np.column_stack([dh(w)[0] for w in np.eye(2)])
    h1=np.linalg.solve(J,[0.,1.]);_,f2,z=dh(h1);h2=np.linalg.solve(J,-f2)
    ch=z['dy'];wh=z['dp']-v*(s['p']@z['dp'])/a+a*sg*z['dv']
    # Regular physical-space equations scaled by CONSTANT L at the base point.
    # Unknowns c,d,r,tau/L,mu,beta. No inverse of tau I - M.
    n=len(c);D=-2*r*U;D2=-2*U
    def unpack(w):return w[:n],w[n:2*n],*w[2*n:]
    def lin(w):
        C,W,R,T,M,B=unpack(w);Y=C+W
        return np.r_[N@Y+R*(D@X)-W-T*d,W+T*d-M*c-mu*C-B*u,c@C,d@W,u@C,2*Y@N@X+R*(X@D@X)]
    K=np.column_stack([lin(w) for w in np.eye(2*n+4)])
    rhs=np.zeros(2*n+4);rhs[-2]=1.
    y1=np.linalg.solve(K,rhs);C,W,R,T,M,B=unpack(y1);Y=C+W
    f2=np.r_[2*R*(D@Y)+R**2*(D2@X)-2*T*W,2*T*W-2*M*C,C@C,W@W,0.,2*Y@N@Y+4*R*(Y@D@X)+R**2*(X@D2@X)]
    y2=np.linalg.solve(K,-f2)
    # Total hard acceleration includes the acceleration of the two implicit coordinates.
    z2=v94.direction(s,h2)
    pp=z['ddp']+z2['dp'];vv=sg*(z['ddv']+z2['dv'])
    ap=-(s['p']@z['dp'])/a
    app=-(z['dp']@z['dp']+s['p']@pp+ap*ap)/a
    wh2=pp+app*v+2*ap*sg*z['dv']+a*vv
    wr2=unpack(y2)[1]
    p=unit(d);vr=W/e;vh=wh/e
    ar=wr2/e;ah=wh2/e
    residual=max(abs(p@vr),abs(p@vh),abs(p@ar+vr@vr),abs(p@ah+vh@vh),
                 norm(K@y2+f2),norm(J@h2+np.array([z['ddF'][0],z['ddk']])))
    return p,vr,vh,tangent(p,ar),tangent(p,ah),residual
def coefficients(R,H,AR,AH):
    a=R@R;b=H@H;c=R@H
    det=a*b-c*c
    if min(a,b)<1e-16 or det<1e-12*a*b:raise ValueError('degenerate release plane')
    wedge=np.sqrt(det);n=unit(R-H)
    D=AR-AH
    A2=wedge/2
    A3_R=(b*(R@AR)-c*(H@AR))/(4*wedge)
    A3_H=(a*(H@AH)-c*(R@AH))/(4*wedge)
    A3=A3_R+A3_H;speed=np.sqrt(b)
    dr=A3_R*speed;dh=A3_H*speed;dv=A2*(H@AH)/speed
    gamma_R=(R@AR)/a;gamma_H=(H@AH)/b
    C2=A2*speed
    tempo=C2*(gamma_R+3*gamma_H)/2
    bend_R=dr-C2*gamma_R/2;bend_H=dh-C2*gamma_H/2
    return dict(T1=.5*norm(tangent(n,D)),opening_slope=n@D,A2=A2,A3=A3,C2=C2,C3_regular=dr,C3_hard=dh,C3_speed=dv,C3=dr+dh+dv,
                gamma_regular=gamma_R,gamma_hard=gamma_H,C3_pace=tempo,C3_bend_regular=bend_R,C3_bend_hard=bend_H,C3_bend=bend_R+bend_H,
                regular_geodesic_curvature=norm(AR-gamma_R*R)/a,hard_geodesic_curvature=norm(AH-gamma_H*H)/b)

def expmap(p,v,h):
    t=norm(v)*h
    return np.cos(t)*p+np.sin(t)*unit(v)
def triangle(p,r,q,v):
    # p is the release direction, r regular and q hard.
    x=tangent(p,r-p);y=tangent(p,q-p)
    u=unit(x);y2=tangent(u,y);w=unit(y2)
    den=1+p@r+r@q+q@p
    if den<=0:raise ValueError('triangle outside local hemisphere')
    area=2*np.arctan2(norm(x)*norm(y2),den)
    def loop(a,b,z):return pt(b,p,pt(a,b,pt(p,a,z)))
    fwd=loop(r,q,u);back=loop(q,r,u)
    signed=np.arctan2(w@(fwd-u),u@fwd)
    reverse=np.arctan2(w@(back-u),u@back)
    vp=pt(q,p,v)
    speed=np.hypot(u@vp,w@vp)
    direct=pt(q,r,v);via=pt(p,r,vp)
    diff=norm(via-direct)
    exact=2*np.sin(area/2)*speed
    # Out-of-plane leakage from the two-dimensional action at p.
    loc=tangent(w,tangent(u,vp))
    return dict(area=area,loop_angle=signed,reverse_angle=reverse,area_error=abs(signed-area),
                reverse_error=abs(signed+reverse),roundtrip_error=norm(loop(q,r,fwd)-u),
                projected_speed=speed,offplane_speed=norm(loc),direct_gap=diff,exact_gap=exact,
                chord_error=abs(diff-exact),projection_bias=2*np.sin(area/2)*(norm(v)-speed))
def control(p,R,H,h,gr=0.,gh=0.):
    q=expmap(p,H,h+.5*gh*h*h);r=expmap(p,R,h+.5*gr*h*h)
    return triangle(p,r,q,pt(p,q,(1+gh*h)*H))['exact_gap']
def test_geometry():
    p,r,q,d=np.eye(4)
    t=triangle(p,r,q,p+d)
    assert abs(t['area']-np.pi/2)<1e-13 and abs(t['exact_gap']-np.sqrt(2))<1e-13
    assert max(t[k] for k in ('area_error','reverse_error','roundtrip_error','chord_error'))<1e-13
    assert triangle(p,r,q,d)['exact_gap']==0
    z=coefficients(r,q,p*0,p*0)
    assert z['C3']==z['T1']==0 and abs(z['C2']-.5)<1e-13
    paced=coefficients(r,q,2*r,3*q)
    assert abs(paced['C3_bend'])<1e-14 and abs(paced['C3_pace']-2.75)<1e-14
    try:triangle(p,r,r,d)
    except ValueError:pass
    else:raise AssertionError('degenerate plane')
    # Non-geodesic analytic fixture, with signed acceleration and a normal component.
    R=r;H=q;AR=.8*q+.4*r;AH=-.3*r+.6*q+.7*d
    c=coefficients(R,H,AR,AH)
    def path(v,a,h):
        x=p+h*v+h*h*a/2
        return unit(x),tangent(unit(x),v+h*a)/norm(x)
    h=1e-5;rr,vr=path(R,AR,h);hh,vh=path(H,AH,h)
    out=triangle(p,rr,hh,vh)
    tr=norm(tangent(unit(logmap(rr,hh)),vr-pt(hh,rr,vh)))
    assert abs(tr/h-c['T1'])<1e-4 and abs((out['exact_gap']/h**2-c['C2'])/h-c['C3'])<1e-4
    print('V98 OCTANT, ORIENTATION, PROJECTION AND ACCELERATION TESTS PASS',flush=True)
