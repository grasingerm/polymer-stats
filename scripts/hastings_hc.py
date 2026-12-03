import numpy as np, time
from numba import njit
# n=3 FA Ising chain; exact via transfer matrix vs two samplers
HC=0.3
n=3; b=1.0; E0=2.5; K1=1.0; K2=0.0; kT=1.0; Fz=0.3; Fx=0.0

def sphere_grid(nt,npf):
    x,w=np.polynomial.legendre.leggauss(nt)
    ph=2*np.pi*np.arange(npf)/npf
    X,P=np.meshgrid(x,ph,indexing='ij')
    W=np.repeat(w[:,None]*(2*np.pi/npf),npf,axis=1)
    s=np.sqrt(1-X**2)
    return np.stack([s*np.cos(P),s*np.sin(P),X],-1).reshape(-1,3), W.ravel()

def dip(N):
    c=(K1-K2)*E0*N[:,2]; M=c[:,None]*N; M[:,2]+=K2*E0; return M

def exact(nt,npf):
    N,w=sphere_grid(nt,npf); M=dip(N)
    site=-0.5*E0*M[:,2]-b*(Fx*N[:,0]+Fz*N[:,2])
    s=w*np.exp(-site/kT)
    q=0.5*b*(N[:,None,:]+N[None,:,:]); qm=np.linalg.norm(q,axis=-1)
    with np.errstate(all='ignore'):
        u=q/qm[...,None]
        Phi=(M@M.T-3*np.einsum('ka,kla->kl',M,u)*np.einsum('la,kla->kl',M,u))/(4*np.pi*qm**3)
    bad=qm<HC; Phi[bad]=0
    B=np.exp(-Phi/kT); B[bad]=0.0    # FA: repulsive limit -> weight 0
    Psi=np.arccos(np.clip(N@N.T,-1,1))
    rz=b*N[:,2]; c2=N[:,2]**2
    # n=3 closed form: sum s1 B12 s2 B23 s3
    v=B@s                 # sum over neighbor
    Z=np.sum(s*v*v)       # middle monomer sees both neighbors (B symmetric)
    # <rz>: sum over sites
    vr=B@(s*rz); vc=B@(s*c2); vp=(B*Psi)@s
    Rz=np.sum(s*(2*vr*v + rz*v*v))/Z
    C2=np.sum(s*(2*vc*v + c2*v*v))/Z
    Ps=np.sum(s*(2*vp*v))/Z/2.0    # mean over 2 bonds
    return Rz,C2,Ps

@njit(cache=True)
def nvec(th,ph):
    return np.array([np.cos(ph)*np.sin(th),np.sin(ph)*np.sin(th),np.cos(th)])
@njit(cache=True)
def logpi(th,ph):
    N=np.empty((n,3)); M=np.empty((n,3)); lp=0.0; U=0.0
    for i in range(n):
        st=np.sin(th[i])
        if st<=0.0: return -np.inf
        lp+=np.log(st)
        N[i]=nvec(th[i],ph[i]); c=(K1-K2)*E0*N[i,2]
        M[i]=c*N[i]; M[i,2]+=K2*E0
        U+=-0.5*E0*M[i,2]-b*(Fx*N[i,0]+Fz*N[i,2])
    for i in range(n-1):
        q=0.5*b*(N[i]+N[i+1]); qm=np.sqrt(q@q)
        if qm<HC: return -np.inf
        u=q/qm
        U+=(M[i]@M[i+1]-3*(M[i]@u)*(M[i+1]@u))/(4*np.pi*qm**3)
    return lp-U/kT
@njit(cache=True)
def zeta(th,ph,i,j):
    return 0.5*(1+nvec(th[i],ph[i])@nvec(th[j],ph[j]))
@njit(cache=True)
def cluster(th,ph,idx):
    up=idx
    while True:
        if up>=n-1: pu=0.0; break
        pu=zeta(th,ph,up,up+1)
        if np.random.random()<=pu: up+=1
        else: break
    lo=idx
    while True:
        if lo<=0: pl=0.0; break
        pl=zeta(th,ph,lo,lo-1)
        if np.random.random()<=pl: lo-=1
        else: break
    for i in range(lo,up+1): th[i]=np.pi-th[i]
    npu=zeta(th,ph,up,up+1) if up<n-1 else 0.0
    npl=zeta(th,ph,lo,lo-1) if lo>0 else 0.0
    return (1-npu)*(1-npl)/((1-pu)*(1-pl))
@njit(cache=True)
def run(nsteps,scheme,seed,dth,dph):
    np.random.seed(seed)
    th=np.random.uniform(0.1,np.pi-0.1,n); ph=np.random.uniform(0,2*np.pi,n)
    lp=logpi(th,ph); s_rz=0.0; s_c2=0.0; s_ps=0.0; cnt=0
    for step in range(nsteps):
        idx=np.random.randint(n); t2=th.copy(); p2=ph.copy(); a=1.0
        if scheme==0:   # as in mcmc_clustering_eap_chain.jl: perturb, then (w.p. 1/2) cluster on perturbed state
            t2[idx]=min(np.pi,max(0.0,t2[idx]+np.random.uniform(-dth,dth))); p2[idx]+=np.random.uniform(-dph,dph)
            if np.random.random()>0.5: a=cluster(t2,p2,idx)
        else:           # mixture: either local move or cluster move
            if np.random.random()<0.5: a=cluster(t2,p2,idx)
            else:
                t2[idx]=min(np.pi,max(0.0,t2[idx]+np.random.uniform(-dth,dth))); p2[idx]+=np.random.uniform(-dph,dph)
        lp2=logpi(t2,p2)
        if np.log(np.random.random()) < np.log(a)+lp2-lp:
            th=t2; ph=p2; lp=lp2
        if step>20000:
            N0=nvec(th[0],ph[0]);N1=nvec(th[1],ph[1]);N2=nvec(th[2],ph[2])
            s_rz+=b*(N0[2]+N1[2]+N2[2]); s_c2+=N0[2]**2+N1[2]**2+N2[2]**2
            s_ps+=0.5*(np.arccos(min(1.,max(-1.,N0@N1)))+np.arccos(min(1.,max(-1.,N1@N2))))
            cnt+=1
    return s_rz/cnt,s_c2/cnt,s_ps/cnt

for g in [(64,128)]:
    print("exact grid",g, ["%.5f"%v for v in exact(*g)])
dth,dph=3*np.pi/16,3*np.pi/8
for scheme,name in [(0,"combined move (current code)"),(1,"mixture of moves (fix)")]:
    t=time.time(); R=np.array([run(2_000_000,scheme,100+k,dth,dph) for k in range(24)])
    m=R.mean(0); e=R.std(0,ddof=1)/np.sqrt(len(R))
    print(f"{name:30s} rz={m[0]:.5f}±{e[0]:.5f}  cos2={m[1]:.5f}±{e[1]:.5f}  psi={m[2]:.5f}±{e[2]:.5f}  ({time.time()-t:.0f}s)")
