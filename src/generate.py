"""V0.6: hierarchical spherical region growth and diagnostic elevation prototype.
Not a dynamic or mass-conserving tectonic simulation. No elevation clipping.
"""
import numpy as np, scipy.sparse as sp, heapq, json, sys
from scipy.spatial import ConvexHull,cKDTree
from scipy.ndimage import gaussian_filter
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm,ListedColormap
P=Path(__file__).parent; R=6371.; W=1024; H=512

def sites(n,rng):
    z=1-2*(np.arange(n)+.5)/n; a=np.arange(n)*np.pi*(3-np.sqrt(5)); p=np.c_[np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),z]
    p+=rng.normal(0,.30*np.sqrt(4*np.pi/n),p.shape);return p/np.linalg.norm(p,axis=1)[:,None]
def graph(p):
    tri=ConvexHull(p).simplices; e=np.unique(np.sort(np.concatenate([tri[:,[0,1]],tri[:,[1,2]],tri[:,[0,2]]]),axis=1),axis=0); adj=[[] for _ in p]
    for i,j in e:
        d=np.linalg.norm(p[i]-p[j]);adj[i].append((j,d));adj[j].append((i,d))
    return e,adj

def grow(adj,seeds,speed,rng,cost=None,limit=None):
    n=len(adj);lab=np.full(n,-1,int);q=[];cnt=0
    for k,i in enumerate(seeds):heapq.heappush(q,(0.,k,int(i)))
    while q and (limit is None or cnt<limit):
        t,k,i=heapq.heappop(q)
        if lab[i]>=0:continue
        lab[i]=k;cnt+=1
        for j,d in adj[i]:
            if lab[j]<0:heapq.heappush(q,(t+d/speed[k]*(rng.uniform(.65,1.35) if cost is None else cost(i,j)),k,j))
    return lab

def far_seeds(p,k,rng):
    s=[int(rng.integers(len(p)))];d=1-p@p[s[0]]
    for _ in range(k-1):
        i=int(np.argmax(d*rng.uniform(.65,1.35,len(p))));s.append(i);d=np.minimum(d,1-p@p[i])
    return s

def xyzgrid():
    lon=(np.arange(W)+.5)*2*np.pi/W-np.pi;lat=np.pi/2-(np.arange(H)+.5)*np.pi/H;lo,la=np.meshgrid(lon,lat);return np.stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)],-1),lat

def distance(q,p):
    if not len(p):return np.full(len(q),1e5)
    d,_=cKDTree(p).query(q);return 2*R*np.arcsin(np.minimum(1,d/2))
def smoothnoise(q,rng,n):
    p=sites(n,rng);v=rng.normal(size=n);d,i=cKDTree(p).query(q,k=5);w=1/(d*d+1e-5);return (v[i]*w).sum(1)/w.sum(1)
def nearest_field(q,p,amp,sigma):
    if len(p)==0:return np.zeros(len(q))
    d,i=cKDTree(p).query(q,k=min(8,len(p)));d=np.asarray(d).reshape(len(q),-1);i=np.asarray(i).reshape(len(q),-1);km=2*R*np.arcsin(np.minimum(1,d/2));return np.max(amp[i]*np.exp(-.5*(km/sigma[i])**2),axis=1)

def run(seed):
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
    c=cl>=0;
    from growth import alternative
    c=alternative(seed,fine,fa,fl,anchors,c,hetero);grid,lat=xyzgrid();q=grid.reshape(-1,3);idx=cKDTree(fine).query(q)[1];plate=fl[idx];cont=c[idx];coast=fe[c[fe[:,0]]!=c[fe[:,1]]];cp=fine[coast].sum(1);cp/=np.linalg.norm(cp,axis=1)[:,None];cd=distance(q,cp)
    # Plate boundary samples from ACTUAL neighboring fine cells.
    be=fe[fl[fe[:,0]]!=fl[fe[:,1]]];a,b=be.T;u=fine[a]+fine[b];u/=np.linalg.norm(u,axis=1)[:,None];normal=fine[b]-fine[a];normal/=np.linalg.norm(normal,axis=1)[:,None]
    omega=rng.normal(size=(n,3));omega/=np.linalg.norm(omega,axis=1)[:,None];omega*=rng.uniform(.5,1.4,(n,1));va=np.cross(omega[fl[a]],u);vb=np.cross(omega[fl[b]],u);conv=np.sum((va-vb)*normal,axis=1); tang=np.linalg.norm(va-vb,axis=1)
    cc=c[a]&c[b];oo=~c[a]&~c[b];co=~cc&~oo;con=conv>.22;div=conv<-.22
    # Signed offshore arc/trench locations. Arc on overriding continental side,
    # or one oceanic side, chosen consistently by plate ID.
    side=np.where(co,np.where(c[b],1.,-1.),np.where(fl[b]<fl[a],1.,-1.));nn=normal*side[:,None]
    def shift(u,nn,km):return u*np.cos(km/R)+nn*np.sin(km/R)
    arc=con&~cc; arcp=shift(u[arc],nn[arc],260);trp=shift(u[arc],nn[arc],-120)
    # No unconstrained addition of independent continental thickening terms.
    # Shortening is a prescribed finite scenario variable, NOT predicted stress.
    sel=cc&con;short=.15+.37*np.tanh(conv[sel]);amp=(35/(1-short)-35)*(1-2800/3300)*1000
    wide=np.where(np.abs(hetero[a[sel]])>.6,480.,240.);upl=nearest_field(q,u[sel],amp,wide)*cont
    arcamp=(2400+2300*np.tanh(conv[arc]))*(.65+.35*np.tanh(hetero[a[arc]]+1));ar=nearest_field(q,arcp,arcamp,np.full(len(arcp),110.));tr=nearest_field(q,trp,2200+1800*np.tanh(conv[arc]),np.full(len(trp),100.))
    rift=nearest_field(q,u[div],np.full(div.sum(),650.),np.full(div.sum(),150.))*cont
    ridge=nearest_field(q,u[div],np.full(div.sum(),950.),np.full(div.sum(),200.))*(~cont)
    # Land/ocean base: coast is a transition, not a fixed final mask.
    low=smoothnoise(q,rng,240);hi=smoothnoise(q,rng,1900); base=np.where(cont,80+450*(1-np.exp(-cd/350))+150*low,-(40+3950*(1-np.exp(-cd/340)))+230*low*(1-np.exp(-cd/350)))
    # Independent intraplate relief: sparse spatially correlated Gaussian sources.
    bd=distance(fine,u);cand=np.flatnonzero(c&(bd>400));rng.shuffle(cand);local=np.zeros(len(q));localp=[];la=[];ls=[]
    for i in cand[:min(100,len(cand))]:
        localp.append(fine[i]);la.append(rng.uniform(150,800) if rng.random()<.92 else rng.uniform(800,1800));ls.append(rng.uniform(70,230))
    local=nearest_field(q,np.array(localp),np.array(la),np.array(ls))*cont
    background=base-tr-rift+ridge+local+hi*np.where(cont,105+upl*.075,80)
    # Competing uplift proxies, not an actual stress/strain budget; avoid counting both as independent thickening.
    z=background+np.maximum(upl,ar)
    # Preserve stable interiors: local source provenance and lack of deformation are visible.
    weight=np.repeat(np.cos(lat),W);land=z>0;crustland=(weight*cont).sum()/weight.sum();landarea=(weight*land).sum()/weight.sum();shares=np.bincount(plate,weights=weight,minlength=n)/weight.sum();pairs=np.unique(np.sort(np.c_[fl[a],fl[b]],axis=1),axis=0)
    old=cont&(upl<100)&(local<150);plat=land&(z>2500)&(upl>1400)
    r=dict(seed=seed,major=major,minor=minor,plates=n,adjacent_pairs=len(pairs),major_share=float(shares[:major].sum()),largest_share=float(shares.max()),smallest_share=float(shares.min()),continental_crust=float(crustland),land=float(landarea),max=float(z.max()),min=float(z.min()),plateau_area=float(weight[plat].sum()/weight.sum()),arc_land_area=float(weight[land&~cont&(background<=0)&(ar>500)].sum()/weight.sum()),intraplate_sources=len(localp),local_max=float(local.max()),max_prescribed_shortening=float(short.max()) if len(short) else 0, max_uplift=float(upl.max()),stable_area=float(weight[old].sum()/weight.sum()))
    shape=(H,W);data={k:v.reshape(shape) for k,v in dict(z=z,plate=plate,cont=cont,uplift=upl,arc=ar,trench=tr,local=local,base=base,rift=rift).items()};np.savez_compressed(P/f'seed-{seed}.npz',**data)
    print(json.dumps(r),flush=True);return r,data

CM=LinearSegmentedColormap.from_list('elev',['#152c48','#35668a','#9dc8cc','#91ad7b','#c7ac76','#9c795d','#f5f0e5'])
NORM=TwoSlopeNorm(vmin=-10000,vcenter=0,vmax=12000)
def show(results):
    fig,ax=plt.subplots(len(results),3,figsize=(13,3.0*len(results)),layout='constrained');ax=np.atleast_2d(ax)
    for k,(r,d) in enumerate(results):
        ax[k,0].imshow(d['plate'],cmap='tab20',interpolation='nearest',vmin=0,vmax=19);ax[k,0].set_title(f"Seed {r['seed']} | {r['major']} major + {r['minor']} minor")
        ax[k,1].imshow(d['cont'],cmap=ListedColormap(['#436e91','#c0a67a']),interpolation='nearest');ax[k,1].set_title('Continental crust (not final coastline)')
        im=ax[k,2].imshow(d['z'],cmap=CM,norm=NORM);ax[k,2].set_title(f"Elevation | peak {r['max']:.0f} m")
        for a in ax[k]:a.set_axis_off()
    fig.colorbar(im,ax=ax[:,2],shrink=.8,label='Elevation (m); display scale only');fig.savefig(P/'worlds.png',dpi=145);plt.close(fig)
    r,d=results[0];fig,ax=plt.subplots(2,2,figsize=(11,6),layout='constrained');
    for a,k,title in zip(ax.flat,['uplift','arc','local','z'],['Collision uplift','Subduction arc uplift','Intraplate relief','Final elevation']):
        im=a.imshow(d[k],cmap=CM if k=='z' else 'magma',norm=NORM if k=='z' else None);a.set_title(title);a.set_axis_off();fig.colorbar(im,ax=a,shrink=.75,label='m')
    fig.savefig(P/'mechanisms.png',dpi=145);plt.close(fig)
if __name__=='__main__':
    results=[run(s) for s in map(int,sys.argv[1:] or [42,157,982,7391])];(P/'results.json').write_text(json.dumps([r for r,d in results],indent=2));show(results)
