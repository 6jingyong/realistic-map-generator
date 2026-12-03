import sys
import os
from pathlib import Path
from generate import *
from functools import lru_cache

def axes(seed):
    return _axes(seed, os.environ.get("CRUST_MODE", "new"))

@lru_cache(maxsize=2)
def _axes(seed, mode):
    rng=np.random.default_rng(seed);p=sites(1000,rng);e,adj=graph(p);major=int(rng.integers(6,9));minor=int(rng.integers(4,7));s=far_seeds(p,major,rng)
    initial=grow(adj,s,np.ones(major),rng);edge=e[initial[e[:,0]]!=initial[e[:,1]]];pool=np.unique(edge);sub=[]
    for _ in range(minor):
        candidates=np.array([i for i in pool if i not in s and i not in sub]);dd=np.min(1-p[candidates]@p[s+sub].T,axis=1);sub.append(int(candidates[np.argmax(dd*rng.uniform(.5,1.5,len(dd)))]))
    speeds=np.r_[rng.uniform(.9,1.3,major),rng.uniform(.32,.53,minor)];lab=grow(adj,s+sub,speeds,rng);n=major+minor
    fine=sites(18000,rng);fe,fa=graph(fine);fl=lab[cKDTree(p).query(fine)[1]]; anchors=far_seeds(fine,int(rng.integers(3,5)),rng);cs=list(anchors)
    for k,i in enumerate(anchors):
        # Multiple nearby nuclei can merge into irregular continents, rather than one round island per seed.
        chord=np.linalg.norm(fine-fine[i],axis=1); pool=np.flatnonzero((chord>.16)&(chord<.53)); rng.shuffle(pool)
        for j in pool:
            if all(np.linalg.norm(fine[j]-fine[t])>.20 for t in cs):
                cs.append(int(j))
                if sum(np.linalg.norm(fine[t]-fine[i])<.55 for t in cs)>=3:break
    # Regions grow on finer graph. Crossing plate boundaries is costlier but allowed.
    hetero=smoothnoise(fine,rng,180);cl=grow(fa,cs,rng.uniform(.65,1.5,len(cs)),rng,lambda i,j:float(np.exp(.85*hetero[j]))*(1.35 if fl[i]!=fl[j] else 1),limit=int(len(fine)*rng.uniform(.33,.40)))
    c=cl>=0
    from growth import alternative
    c=alternative(seed,fine,fa,fl,anchors,c,hetero)
    provenance=np.zeros(len(fine), dtype=np.int16)
    events=[]
    if os.environ.get("CRUST_MODE") == "drift":
        from drift import sample
        c, provenance, events = sample(seed, fine, fa, cl>=0, hetero)
    if mode in ("macro", "advect", "rifted"):
        from macro import sample
        c, provenance, events = sample(seed, fine, fa, fl, cl>=0, hetero, coherent=mode != "macro", fallback=mode == "rifted")
    # Plate boundary samples from ACTUAL neighboring fine cells.
    be=fe[fl[fe[:,0]]!=fl[fe[:,1]]];a,b=be.T;u=fine[a]+fine[b];u/=np.linalg.norm(u,axis=1)[:,None];normal=fine[b]-fine[a];normal/=np.linalg.norm(normal,axis=1)[:,None]
    omega=rng.normal(size=(n,3));omega/=np.linalg.norm(omega,axis=1)[:,None];omega*=rng.uniform(.5,1.4,(n,1));va=np.cross(omega[fl[a]],u);vb=np.cross(omega[fl[b]],u);conv=np.sum((va-vb)*normal,axis=1); tang=np.linalg.norm(va-vb,axis=1)
    cc=c[a]&c[b];oo=~c[a]&~c[b];co=~cc&~oo;con=conv>.22;div=conv<-.22
    return dict(fine=fine, edges=fe, provenance=provenance, events=events, fl=fl, cont=c, omega=omega, ridge=u[oo&div], speed=-conv[oo&div], pairs=np.c_[fl[a[oo&div]],fl[b[oo&div]]], all_div=u[div], boundary=u, normal=normal, conv=conv, a=a,b=b, hetero=hetero, cc=cc, co=co, con=con)
