import numpy as np, sys
b=1.0; kT=1.0; n=100
def grid(nt,npf):
    x,w=np.polynomial.legendre.leggauss(nt); ph=2*np.pi*np.arange(npf)/npf
    X,P=np.meshgrid(x,ph,indexing='ij'); W=np.repeat(w[:,None]*(2*np.pi/npf),npf,1)
    s=np.sqrt(1-X**2); return np.stack([s*np.cos(P),s*np.sin(P),X],-1).reshape(-1,3),W.ravel()
G={}
def tm(E0,K1,K2,HC,Fz=0.0,nt=32,npf=64):
    if (nt,npf) not in G:
        N,w=grid(nt,npf); q=0.5*b*(N[:,None]+N[None]); qm=np.linalg.norm(q,axis=-1)
        with np.errstate(all='ignore'): u=q/qm[...,None]
        G[(nt,npf)]=(N,w,qm,u,np.arccos(np.clip(N@N.T,-1,1)))
    N,w,qm,u,Psi=G[(nt,npf)]
    c=(K1-K2)*E0*N[:,2]; MU=c[:,None]*N; MU[:,2]+=K2*E0
    site=-0.5*E0*MU[:,2]-b*Fz*N[:,2]
    ok=qm>=HC
    with np.errstate(all='ignore'):
        Phi=(MU@MU.T-3*np.einsum('ka,kla->kl',MU,u)*np.einsum('la,kla->kl',MU,u))/(4*np.pi*qm**3)
    Phi=np.where(ok,Phi,0.0); L=np.max(-Phi[ok]/kT)
    B=np.where(ok,np.exp(-Phi/kT-L),0.0); s=w*np.exp(-site/kT-np.max(-site/kT))
    a=np.stack([N[:,2]**2, b*N[:,2], MU[:,2]],1)
    F0=s.copy(); F1=s[:,None]*a; Fp=np.zeros_like(s); BP=B*Psi/(n-1)
    for i in range(1,n):
        G0=B@F0; G1=B@F1; Gp=B@Fp+BP@F0
        F1=s[:,None]*(G1+a*G0[:,None]); Fp=s*Gp; F0=s*G0
        cc=F0.max(); F0/=cc; F1/=cc; Fp/=cc
    Z=F0.sum(); m=F1.sum(0)/Z
    S=(3*m[0]/n-1)/2
    return S, Fp.sum()/Z, m[1]/(n*b), m[2]/(n*max(K1,K2)*E0) if E0>0 else np.nan, L
mode=sys.argv[1]
if mode=="FD":
    print("FD chains (K1=0), f=0: Hermans S | <psi>/pi | p_z/(n K2 E0)   [deepest bond well, kT]")
    for d in [0.1,0.3,0.5]:
        print(f" hard core d={d}b")
        for K2 in [0.01,0.1,1.0]:
            row=[]
            for E0 in [0.3,1.0,3.0]:
                S,ps,rz,pz,L=tm(E0,0.0,K2,d); row.append(f"E0={E0}: S={S:+.3f} psi={ps/np.pi:.2f}pi p={pz:.2f} [{L:.0f}]")
            print(f"   K2={K2:<5}"+" | ".join(row))
elif mode=="FA":
    print("FA chains (K2=0), f=0: Hermans S | <psi>/pi   [deepest bond well, kT]")
    for d in [0.1,0.3,0.5]:
        print(f" hard core d={d}b")
        for K1 in [0.1,1.0,5.0]:
            row=[]
            for E0 in [0.5,2.0,5.0]:
                S,ps,rz,pz,L=tm(E0,K1,0.0,d); row.append(f"E0={E0}: S={S:+.3f} psi={ps/np.pi:.2f}pi [{L:.0f}]")
            print(f"   K1={K1:<5}"+" | ".join(row))
else:
    print("grid convergence (32x64 vs 48x96), S and psi/pi:")
    for (E0,K1,K2,d) in [(3.0,0,1.0,0.3),(1.0,0,0.1,0.1),(5.0,5.0,0,0.3),(0.5,5.0,0,0.3)]:
        a=tm(E0,K1,K2,d); c=tm(E0,K1,K2,d,nt=48,npf=96)
        print(f"  E0={E0} K1={K1} K2={K2} d={d}: S {a[0]:+.4f} vs {c[0]:+.4f}; psi {a[1]/np.pi:.4f} vs {c[1]/np.pi:.4f}")
