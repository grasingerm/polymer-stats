import numpy as np
rng=np.random.default_rng(1); E=np.array([0,0,1.0]); b=1.0
def T(r):
    rm=np.linalg.norm(r); u=r/rm; return (3*np.outer(u,u)-np.eye(3))/(4*np.pi*rm**3)
def energies(N,K1,K2,E0):
    n=len(N); X=np.cumsum(N,0)*b-0.5*b*N
    A=[E0*0+ (K1*np.outer(v,v)+K2*(np.eye(3)-np.outer(v,v))) for v in N]
    Ebig=np.zeros((3*n,3*n))
    for i in range(n):
        for j in range(n):
            if i!=j: Ebig[3*i:3*i+3,3*j:3*j+3]=A[i]@T(X[i]-X[j])
    Ablk=np.concatenate([A[i]@(E0*E) for i in range(n)])
    mu=np.linalg.solve(np.eye(3*n)-Ebig,Ablk)               # self-consistent dipoles
    U_sc=-0.5*E0*sum(mu[3*i+2] for i in range(n))
    mu0=Ablk.reshape(n,3); U_model=-0.5*E0*mu0[:,2].sum()
    for i in range(n):
        for j in range(i+1,n): U_model+=-mu0[i]@T(X[i]-X[j])@mu0[j]
    return U_sc,U_model
N=rng.normal(size=(4,3)); N/=np.linalg.norm(N,axis=1)[:,None]
print("non-self-consistent model vs exact self-consistent energy (random n=4 chain, K1=1.5K2):")
for chi in [0.4,0.2,0.1,0.05]:
    a,m=energies(N,1.5*chi,chi,1.0); print(f"  chi={chi:<5} |U_sc-U_model| = {abs(a-m):.3e}")
print("aligned FA neighbors along the field (collinear), U_sc/U_model:")
for chi in [1,3,6,6.2,6.28,6.3]:
    N2=np.array([[0,0,1.],[0,0,1.]]); a,m=energies(N2,chi,0.0,1.0); print(f"  chi_par={chi:<5} ratio={a/m:+.3f}")
