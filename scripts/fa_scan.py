import numpy as np
K1,K2,E0,b=1.0,0.0,2.5,1.0
def dip(n): c=(K1-K2)*E0*n[2]; m=c*n; m=m.copy(); m[2]+=K2*E0; return m
def pair(n1,n2):
    q=0.5*b*(n1+n2); qm=np.linalg.norm(q); u=q/qm; m1,m2=dip(n1),dip(n2)
    return (m1@m2-3*(m1@u)*(m2@u))/(4*np.pi*qm**3), qm
for d in [1e-1,1e-2,1e-3]:
    best=(np.inf,None)
    for cfac in np.linspace(-3,3,121):          # tilt of n out of transverse plane ~ cfac*d
        a=cfac*d; n=np.array([np.cos(a),0,np.sin(a)])
        e1=np.array([-np.sin(a),0,np.cos(a)]); e2=np.array([0,1.,0])   # tangent basis at n
        for g in np.linspace(0,2*np.pi,181):
            n2=-n+d*(np.cos(g)*e1+np.sin(g)*e2); n2/=np.linalg.norm(n2)
            U,qm=pair(n,n2)
            if U<best[0]: best=(U,(cfac,g,qm))
    print(f"delta={d:.0e}: min pair energy {best[0]:+.3e} kT at tilt/delta={best[1][0]:+.2f}, |q|={best[1][2]:.1e}")
