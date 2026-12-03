import numpy as np, itertools
b=1.0; E0=1.5; K1=0.3; K2=1.0; kT=1.0; Fz=0.4; Fx=0.7; HC=0.3; kappa=0.5; psi0=0.3
def grid(nt,npf):
    x,w=np.polynomial.legendre.leggauss(nt); ph=2*np.pi*np.arange(npf)/npf
    X,P=np.meshgrid(x,ph,indexing='ij'); W=np.repeat(w[:,None]*(2*np.pi/npf),npf,1)
    s=np.sqrt(1-X**2); return np.stack([s*np.cos(P),s*np.sin(P),X],-1).reshape(-1,3),W.ravel()
N,w=grid(4,8); M=len(w)
c=(K1-K2)*E0*N[:,2]; MU=c[:,None]*N; MU[:,2]+=K2*E0
siteU=-0.5*E0*MU[:,2]-b*(Fx*N[:,0]+Fz*N[:,2])
q=0.5*b*(N[:,None]+N[None]); qm=np.linalg.norm(q,axis=-1)
ok=qm>=HC
with np.errstate(all='ignore'):
    u=q/qm[...,None]
    dd=(MU@MU.T-3*np.einsum('ka,kla->kl',MU,u)*np.einsum('la,kla->kl',MU,u))/(4*np.pi*qm**3)
Psi=np.arccos(np.clip(N@N.T,-1,1)); Phi=np.where(ok,dd+0.5*kappa*(Psi-psi0)**2,0.0)
B=np.where(ok,np.exp(-Phi/kT),0.0); s=w*np.exp(-siteU/kT)
def transfer(n):
    obs={'rx':(b*N[:,0],None,True),'rz':(b*N[:,2],None,True),'pz':(MU[:,2],None,True),
         'U':(siteU,Phi,True),'c2':(N[:,2]**2,None,False),'psi':(np.zeros(M),Psi/(n-1),False)}
    F0=s.copy(); F1={k:s*a for k,(a,C,t) in obs.items()}; F2={k:s*a*a for k,(a,C,t) in obs.items()}
    for i in range(1,n):
        G0=B@F0; nF1={}; nF2={}
        for k,(a,C,two) in obs.items():
            BC=None if C is None else B*C
            G1=B@F1[k]+(0 if BC is None else BC@F0)
            nF1[k]=s*(G1+a*G0)
            if two:
                G2=B@F2[k]+(0 if BC is None else 2*BC@F1[k]+(B*C*C)@F0)
                nF2[k]=s*(G2+2*a*G1+a*a*G0)
        F0=s*G0; F1=nF1; F2.update(nF2)
        cmax=F0.max(); F0/=cmax
        for k in F1: F1[k]/=cmax
        for k in F2: F2[k]/=cmax
    Z=F0.sum(); return {k:(F1[k].sum()/Z, F2[k].sum()/Z if obs[k][2] else None) for k in obs}
def brute(n):
    Z=0; acc={k:[0.,0.] for k in ['rx','rz','pz','U','c2','psi']}
    for idx in itertools.product(range(M),repeat=n):
        wt=np.prod(s[list(idx)]); Ub=0; ps=0
        for i in range(n-1):
            wt*=B[idx[i],idx[i+1]]; Ub+=Phi[idx[i],idx[i+1]]; ps+=Psi[idx[i],idx[i+1]]
        if wt==0: continue
        v={'rx':b*N[list(idx),0].sum(),'rz':b*N[list(idx),2].sum(),'pz':MU[list(idx),2].sum(),
           'U':siteU[list(idx)].sum()+Ub,'c2':(N[list(idx),2]**2).sum(),'psi':ps/(n-1)}
        Z+=wt
        for k in acc: acc[k][0]+=wt*v[k]; acc[k][1]+=wt*v[k]**2
    return {k:(acc[k][0]/Z,acc[k][1]/Z) for k in acc}
for n in [2,3,4]:
    T=transfer(n); Bf=brute(n)
    err=max(max(abs(T[k][0]-Bf[k][0]), abs(T[k][1]-Bf[k][1]) if T[k][1] is not None else 0) for k in T)
    print(f"n={n}: M={M}, max |transfer - brute| = {err:.2e}   e.g. <U>={T['U'][0]:.6f} vs {Bf['U'][0]:.6f}, <U2>={T['U'][1]:.6f} vs {Bf['U'][1]:.6f}")
