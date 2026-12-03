import os,sys,json,time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import generate as g,shelf as s,rift,land,ocean,audit
P=Path(__file__).parent.parent

def detect(z,cont,xyz,A):
 lab=s.components(z>0);ar=s.areas(lab,A);ar[0]=0;wet=s.components(z<=0);wa=s.areas(wet,A);wa[0]=0;sea=wet==wa.argmax();landmask=z>0
 dist=np.zeros(z.shape);dist[landmask]=2*s.R*np.arcsin(np.minimum(1,cKDTree(xyz[sea]).query(xyz[landmask],workers=2)[0]/2));lobes=[]
 def adjacent(m):return np.roll(m,1,1)|np.roll(m,-1,1)|np.vstack([m[:1],m[:-1]])|np.vstack([m[1:],m[-1:]])
 seaface=adjacent(sea)
 for r in [150,300,500]:
  core=s.components(landmask&(dist>r));ca=s.areas(core,A);ca[0]=0
  for parent in np.flatnonzero(ar>=1e6):
   m=lab==parent;ids=np.unique(core[m]);ids=ids[(ids>0)&(ca[ids]>=30000)]
   if len(ids)<2:continue
   valid=np.isin(core,ids)&m;cl=core[valid];assignment=cl[cKDTree(xyz[valid]).query(xyz[m],workers=2)[1]];aa=np.bincount(assignment,weights=A[m],minlength=len(ca));main=ids[np.argmax(aa[ids])]
   for j in ids:
    if j==main or not 50000<=aa[j]<=min(5e6,.35*ar[parent]):continue
    lobe=np.zeros(z.shape,bool);lobe[m]=assignment==j;edge=lobe&adjacent(~lobe);exposure=float(A[edge&seaface].sum()/max(A[edge].sum(),1))
    if exposure<.45 or any(A[lobe&x['mask']].sum()/A[lobe|x['mask']].sum()>.5 for x in lobes):continue
    lobes.append(dict(area_km2=float(aa[j]),neck_proxy_km=2*r,coastal_edge_fraction=exposure,mask=lobe))
 coast=landmask&seaface;ids=np.flatnonzero(ar>=10000);pairs=[]
 for i in ids:
  mi=coast&(lab==i);others=coast&np.isin(lab,ids[ids>i])
  if not mi.any() or not others.any():continue
  ol=lab[others];tree=cKDTree(xyz[others]);hits=tree.query_ball_point(xyz[mi],2*np.sin(250/(2*s.R)),workers=2);js=set(int(ol[k]) for h in hits for k in h)
  for j in js:pairs.append((int(i),j))
 return dict(peninsula_candidates=len(lobes),peninsula_areas_km2=sorted([x['area_km2'] for x in lobes],reverse=True),close_land_pairs=len(pairs)),lobes

def run(seed,w,mode):
 os.environ['CRUST_MODE']=mode;g.W=w;g.H=w//2;g.P=P/'cache';g.P.mkdir(exist_ok=True)
 _,d=g.run(seed);xyz,A=s.grid(d['z'].shape);z0,_=s.modify(d,seed,xyz);z,_,_,_=rift.modify(d,z0,xyz,seed);delta,_,_,_=land.inherited(d,z,seed,xyz,A);z+=delta
 ocean.P=P/'cache';dry=ocean.P/f'dry-{seed}-{w}.npz';np.savez_compressed(dry,z=z,cont=d['cont'],plate=d['plate']);ocean.run(dry)
 f=np.load(ocean.P/f'world-{seed}-{w}.npz');z=f['z'];ad,*_=audit.arc_fields(seed,xyz,d['plate'],d['cont']);z=z+ad
 assert np.isfinite(z).all();a=audit.audit(z,d['cont'],xyz,A);b,lobes=detect(z,d['cont'],xyz,A);a.update(b);a.update(seed=seed,width=w,mode=mode,crust_pct=float(100*A[d['cont']].sum()/A.sum()));np.savez_compressed(P/f'{mode}-{seed}-{w}.npz',z=z,cont=d['cont'],plate=d['plate'],lobes=np.logical_or.reduce([l['mask'] for l in lobes]) if lobes else np.zeros(z.shape,bool));return a
if __name__=='__main__':
 for arg in sys.argv[1:]:
  seed,w,mode=arg.split(':');t=time.time();a=run(int(seed),int(w),mode);(P/f'{mode}-{seed}-{w}.json').write_text(json.dumps(a,indent=2));print('FINAL',seed,w,mode,round(a['land_pct'],2),round(a['largest_land_km2']/1e6,1),a['peninsula_candidates'],a['close_land_pairs'],round(time.time()-t,1),flush=True)
