"""M5.65, probe written with Amendment 2 (2026-12-25), before any control or row of the go: the loop reader of M5.44
and the closed-surface reader of M5.46 on two manufactured fields in which a box around two lines holds a line without
a whole turn. (1) The three closed lines of the plan-time probe (two coaxial rings of opposite sense, radius 3, at
heights 5 and -5, and a ring without a whole turn, radius 2), with the third ring moved to 4.5 from the axis, so that
the smallest box around the two others holds it. (2) One ring with a whole turn and a ring without one beside it.
Spacing 0.5, fields without a core, the ring angle taken in the meridian plane, as in m5_65_probe_rings.py.
Run from the research folder: python scripts/m5_65_probe_rings_b.py"""
import os, sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np
sys.path.insert(0, "scripts")
import m5_44_loops as L
import m5_46_degree as D
half=12.0; h=0.5; N=int(round(2*half/h))+1
x=np.linspace(-half,half,N)
X=np.stack(np.meshgrid(x,x,x,indexing="ij"),-1)
delta=0.4
def m6_of(n):
    a=np.cross(n,[0.0,1.0,0.0]); bad=np.linalg.norm(a,axis=-1)<1e-6
    a[bad]=np.cross(n[bad],[1.0,0.0,0.0]); m=a/np.linalg.norm(a,axis=-1,keepdims=True)
    M=np.einsum("...i,...j->...ij",n,n)+delta*np.einsum("...i,...j->...ij",m,m)
    return np.stack([M[...,a_,b_] for a_,b_ in L.PAIRS],-1)
def neutral_psi(X,center,R):
    Y=X-np.asarray(center); zeta=np.hypot(Y[...,0],Y[...,1])+1j*Y[...,2]
    return np.angle(zeta-R)-np.angle(zeta+R)
def turned(n,psi3):
    c,s=np.cos(psi3/2),np.sin(psi3/2)   # rotation about y by psi3/2
    return np.stack([c*n[...,0]+s*n[...,2], n[...,1], -s*n[...,0]+c*n[...,2]],-1)
def surf(lo,hi):
    il=[int(np.searchsorted(x,v-1e-9)) for v in lo]; ih=[int(np.searchsorted(x,v-1e-9)) for v in hi]
    return D.Surface(N,il,ih)
def reads(m6,surfs):
    w,n=L.eigen(m6); gap=w[...,2]-w[...,1]
    r=L.read_state(m6,x,second=False)
    print("  loops",r["loops"],"fragments",r["fragments"],[ (round(l["radius"],2),[round(c,1) for c in l["center"]]) for l in ([r["loop"]] if r["loop"] else [])+r["other_loops"]])
    for name,s in surfs:
        o=s.read(n,gap); print("  ",name,"liftable",o["liftable"],"|q|",o["abs_q"],"reason",o["reason"])
def meridian(X,axis,rings,sign):
    Y=X-np.asarray(axis); rho=np.hypot(Y[...,0],Y[...,1])
    rho_hat=np.stack([Y[...,0]/rho,Y[...,1]/rho,np.zeros_like(rho)],-1)
    zeta=rho+1j*Y[...,2]; psi=np.pi*(len(rings)-1)
    for z0,s in zip(rings,sign): psi=psi+s*np.angle((zeta-z0)*(zeta+np.conj(z0)))
    return np.cos(psi/2)[...,None]*rho_hat+np.sin(psi/2)[...,None]*np.array([0,0,1.0])
off=np.array([0.11,0.17,0.07])
# 1. rings of opposite sense at heights 5 and -5; the ring without a whole turn at 4.5 from their axis
n=meridian(X,off,(3+5j,3-5j),(1,-1))
n3=turned(n,neutral_psi(X,(4.63,0.21,0.07),2.0))
print("three lines, the one without a whole turn inside the box of the two others")
reads(m6_of(n3),[("around the upper ring",surf((-5,-5,3),(5,5,7.5))),("around the lower ring",surf((-5,-5,-7.5),(5,5,-3))),
                 ("around the ring without a whole turn",surf((1,-3.5,-2),(8.5,3.5,2))),
                 ("around the two rings, holding the third",surf((-5,-5,-7.5),(8.5,5,7.5))),("box surface",surf((-11.5,)*3,(11.5,)*3))])
# 2. one ring with a whole turn (axis at x = -3.9) and a ring without one beside it (center at x = 5.1)
n=meridian(X,(-3.89,0.17,0.07),(3+0j,),(1,))
n2=turned(n,neutral_psi(X,(5.13,0.21,0.07),2.0))
print("one ring with a whole turn and a ring without one beside it")
reads(m6_of(n2),[("around the ring with a whole turn",surf((-8.5,-5,-2.5),(0.5,5,2.5))),("around the ring without one",surf((1.5,-3.5,-2),(9,3.5,2))),
                 ("around both",surf((-8.5,-5,-2.5),(9,5,2.5))),("box surface",surf((-11.5,)*3,(11.5,)*3))])
