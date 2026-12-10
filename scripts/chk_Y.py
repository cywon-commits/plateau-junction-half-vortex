"""Y junction: is the residual phase texture intrinsic? start from uniform covariant phase (alpha=0 gluing)"""
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))  # run from data/

import pickle
from s2_triangular import *
from scipy.spatial import cKDTree
b=0.05; L=96; tri=Tri(L); h=1.9
def prof(S,tag):
    kap,xc,yc,ok,down,St=tri.plane_axis(S)
    ii=np.indices(down.shape); g=lambda k: St[ii[0],ii[1],(down+k)%3]
    T=g(1)-g(2); psi=T[...,0]+1j*T[...,1]
    tree=cKDTree(np.stack([xc[ok],yc[ok]],-1)); p=psi[ok]
    for R in (8,16,28):
        a=np.radians(np.arange(0,360,15)); idx=tree.query_ball_point(np.stack([R*np.cos(a),R*np.sin(a)],-1),r=2.0)
        z=np.array([p[i].mean() for i in idx]); ph=np.degrees(np.angle(z/z[0]))
        print(tag,"R=%d arg psi_Y (deg, rel.) every 15deg:"%R,np.round(ph).astype(int).tolist(),"min|psi|=%.2f"%np.abs(z).min())
S2,_=pickle.load(open("s2_Y2.pkl","rb")); prof(S2,"random-init state (E=-10267.2415)")
E0,S0=three_sublattice(h,b,tries=30); o=np.argsort(S0[:,2]); S0=S0[o]
ph=np.arctan2(S0[1,1],S0[1,0]); c,s=np.cos(-ph),np.sin(-ph); S0=S0@np.array([[c,-s,0],[s,c,0],[0,0,1]]).T
dom=tri.domains("junction"); S=np.zeros((L,L,3))
for d in range(3):
    for k in range(3):
        S[(dom==d)&(tri.sub==(d+k)%3)]=S0[k]      # down, +v, -v in cyclic order -> psi uniform
S+=0.02*np.random.default_rng(0).normal(size=S.shape); S/=np.linalg.norm(S,axis=-1,keepdims=True)
sz=np.where(tri.sub==dom,-1.0,1.0); hpin=np.where(tri.rim,2.0*sz,0.0)
for k in range(4):
    S=tri.relax(S,h,b,hpin,steps=50000,dt=0.08)
    F=tri.field(S,h,b,hpin); F-=np.einsum("...i,...i",F,S)[...,None]*S
    print("uniform-init",k,"torque %.1e"%np.abs(F[tri.inside]).max(),"E=%.4f"%(tri.energy_density(S,h,b)*tri.inside).sum(),flush=True)
prof(S,"uniform-init state")
pickle.dump((S,h),open("s2_Yuni.pkl","wb"))
