"""alpha (gluing angle of Z3-covariant phase) across straight walls of several orientations; coplanarity check"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/

from s2_triangular import *
b=0.05; L=60; tri=Tri(L)
def cov(S, kind):
    kap,xc,yc,ok,down,St=tri.plane_axis(S)
    ii=np.indices(down.shape); g=lambda k: St[ii[0],ii[1],(down+k)%3]
    T=g(1)-g(2) if kind=="Y" else -g(0)
    chi=np.einsum("...i,...i",St[...,0,:],np.cross(St[...,1,:],St[...,2,:]))
    return T[...,0]+1j*T[...,1],xc,yc,ok,down,chi
for name,h in [("Y",1.9),("V",3.5)]:
    for ang in (0,90,20):
        for seed in (0,1):
            t=np.radians(ang); s=tri.x*np.cos(t)+tri.y*np.sin(t)
            dom=(s>0).astype(int)
            sz=np.where(tri.sub==dom,-1.0,1.0)
            rg=np.random.default_rng(seed)
            S=np.zeros((L,L,3)); S[...,2]=sz; S[...,:2]=0.15*rg.normal(size=(L,L,2)); S/=np.linalg.norm(S,axis=-1,keepdims=True)
            hpin=np.where(tri.rim,2.0*sz,0.0)
            S=tri.relax(S,h,b,hpin,steps=120000,dt=0.08)
            F=tri.field(S,h,b,hpin); F-=np.einsum("...i,...i",F,S)[...,None]*S
            psi,xc,yc,ok,down,chi=cov(S,name)
            sc=xc*np.cos(t)+yc*np.sin(t); r=np.hypot(xc,yc)
            Lm=ok&(sc<-6)&(r<tri.Rd-6); Rm=ok&(sc>6)&(r<tri.Rd-6)
            zl=psi[Lm].mean(); zr=psi[Rm].mean()
            spread=max(np.abs(np.angle(psi[Lm]/zl)).max(),np.abs(np.angle(psi[Rm]/zr)).max())
            print(f"{name} wall-normal {ang:2d}deg seed{seed}: alpha={np.degrees(np.angle(zr/zl)):+8.3f} deg  phase spread within side {np.degrees(spread):.3f} deg  max|scalar chirality|={np.abs(chi[ok&(r<tri.Rd-4)]).max():.2e}  torque {np.abs(F[tri.inside]).max():.1e}",flush=True)
