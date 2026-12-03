"""Static thermal depth and hotspot experiment. No hydrology."""
import numpy as np,json,sys
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates,label
import shelf as s, generate as g
from axes import axes
P=Path(__file__).parent; R=s.R

def dist(q,p):
 if len(p)==0:return np.full(len(q),np.inf)
 return 2*R*np.arcsin(np.minimum(1,cKDTree(p).query(q,workers=2)[0]/2))
def rotate(c,om,t):
 a=om/np.linalg.norm(om);theta=np.linalg.norm(om)*t*20/R
 return c*np.cos(theta)+np.cross(a,c)*np.sin(theta)+a*np.dot(a,c)*(1-np.cos(theta))
def field(q,tracks):
 h=np.zeros(len(q))
 for tr in tracks:
  for c,a,sg,age in tr['cones']:
   km=2*R*np.arcsin(np.minimum(1,np.linalg.norm(q-np.asarray(c),axis=1)/2));h=np.maximum(h,a*np.exp(-.5*(km/sg)**2))
 return h

def metrics(z,area):
 lab=s.components(z<=0); ar=s.areas(lab,area);ar[0]=0;m=lab==ar.argmax();wet=area[m].sum();d=-z[m];w=area[m]
 return dict(land_pct=float(100*area[z>0].sum()/area.sum()),shelf_pct=float(100*area[m&(z>=-200)].sum()/wet),mean_depth_m=float(np.sum(d*w)/wet),deep_pct=float(100*area[m&(z<-4000)].sum()/wet),deepest_m=float(d.max()),peak_m=float(z.max()),finite=bool(np.isfinite(z).all()))

def run(path, *, frozen_tracks=None, diagnostics=True):
 seed=int(path.stem.split('-')[1]);rng=np.random.default_rng(seed+160001);f=np.load(path);z=f['z'];cont=f['cont'];plate=f['plate'];xyz,area=s.grid(z.shape);q=xyz.reshape(-1,3);p=plate.ravel();c=cont.ravel();a=axes(seed);idx=cKDTree(a['fine']).query(q,workers=2)[1];assert np.array_equal(a['fl'][idx],p) and np.array_equal(a['cont'][idx],c)
 edge=(cont!=np.roll(cont,1,1))|(cont!=np.roll(cont,-1,1))|(cont!=np.vstack([cont[:1],cont[:-1]]))|(cont!=np.vstack([cont[1:],cont[-1:]]));coast=dist(q,xyz[edge]);rd=dist(q,a['ridge']);age=np.full(len(q),130.);fallback=np.ones(len(q),bool)
 for i in np.unique(p):
  ii=np.where(p==i)[0];rr=np.any(a['pairs']==i,axis=1)
  if not rr.any():continue
  ds,j=cKDTree(a['ridge'][rr]).query(q[ii],workers=2);km=2*R*np.arcsin(np.minimum(1,ds/2));age[ii]=km/np.maximum(6,10*a['speed'][rr][j]);fallback[ii]=False
 depth=2500+340*np.sqrt(70*(1-np.exp(-age/70)))
 oldridge=g.nearest_field(q,a['all_div'],np.full(len(a['all_div']),950.),np.full(len(a['all_div']),200.))
 blend=(1-np.exp(-(coast/600)**2))*(~c);base=z+(blend*(3950-depth-oldridge)).reshape(z.shape)
 if frozen_tracks is not None:
  tracks=frozen_tracks
 else:
  cand=g.sites(1800,rng);tree=cKDTree(q);ids=tree.query(cand,workers=2)[1];cand=cand[(~c[ids])&(coast[ids]>600)&(rd[ids]>350)&(base.ravel()[ids]<-1000)];rng.shuffle(cand);tracks=[];used=[]
  for cen in cand:
   if used and np.max(np.array(used)@cen)>np.cos(1300/R):continue
   pid=int(p[tree.query(cen)[1]]);om=a['omega'][pid];cones=[]
   for t in np.arange(0,rng.uniform(22,45),rng.uniform(3.5,6.5)):
    pos=rotate(cen,om,t);j=tree.query(pos)[1]
    if p[j]!=pid or c[j]:break
    sig=rng.uniform(38,75);slope=rng.uniform(.045,.075);amp=sig*1000*slope*np.sqrt(np.e)*np.exp(-t/22);cones.append([pos.tolist(),float(amp),float(sig),float(t)])
   if len(cones)>=3:tracks.append(dict(kind='intraplate',plate=pid,cones=cones));used.append(cen)
   if len(tracks)>=5:break
  if len(a['ridge']) and rng.random()<.5:
   ri=tree.query(a['ridge'],workers=2)[1];eligible=np.flatnonzero((coast[ri]>700)&(base.ravel()[ri]<-800))
   if len(eligible):
    k=rng.choice(eligible);tracks.append(dict(kind='ridge',plate=int(p[ri[k]]),cones=[[a['ridge'][k].tolist(),float(rng.uniform(2500,4400)),float(rng.uniform(110,180)),0.]]))
 hot=field(q,tracks).reshape(z.shape);out=base+hot;cases=[];best=None
 for tr in tracks if diagnostics else ():
  cen=np.array(tr['cones'][0][0]);u=np.cross([0,0,1.],cen);u/=np.linalg.norm(u);v=np.cross(cen,u);xx,yy=np.meshgrid(np.arange(-900,901,5),np.arange(-900,901,5));qq=cen+xx[...,None]/R*u+yy[...,None]/R*v;qq/=np.linalg.norm(qq,axis=-1)[...,None];h,w=z.shape;lo=np.arctan2(qq[...,1],qq[...,0]);la=np.arcsin(qq[...,2]);x=((lo+np.pi)%(2*np.pi))*w/(2*np.pi)-.5;y=np.clip((np.pi/2-la)*h/np.pi-.5,0,h-1);b=map_coordinates(np.concatenate([base[:,-1:],base,base[:,:1]],1),[y,x+1],order=1,mode='nearest');new=b+field(qq.reshape(-1,3),[tr]).reshape(b.shape);mask=(b<=0)&(new>0);labs,n=label(new>0);ar=np.bincount(labs.ravel())*25;ar[0]=0;old=np.bincount(labs.ravel(),weights=(b>0).ravel(),minlength=len(ar));count=int(((ar>=100)&(old==0)).sum());fine=float(mask.sum()*25);ch=field(q,[tr]).reshape(z.shape);coarse=float(area[(base<=0)&(base+ch>0)].sum());row=dict(kind=tr['kind'],cones=len(tr['cones']),new_islands_ge100km2=count,local_new_land_km2=fine,coarse_new_land_km2=coarse,local_peak_m=float(new.max()),track_span_km=float(dist(np.array(tr['cones'][-1][0])[None,:],cen[None,:])[0]));cases.append(row)
  if tr['kind']=='intraplate' and (best is None or (count,fine)>(best[0],best[1])):best=(count,fine,b,new,xx,yy)
 m=dict(seed=seed,width=z.shape[1],before=metrics(z,area),thermal=metrics(base,area),after=metrics(out,area),ridge_samples=len(a['ridge']),no_same_plate_ridge_pct=float(100*area.ravel()[fallback&~c].sum()/area.ravel()[~c].sum()),tracks=cases,stress_2x_peak_m=float((base+2*hot).max()),new_global_land_km2=float(area[(base<=0)&(out>0)].sum()));np.savez_compressed(P/f'world-{seed}-{z.shape[1]}.npz',z0=z,z=out,thermal=base,age=age.reshape(z.shape),hot=hot,cont=cont,plate=plate);(P/f'tracks-{seed}-{z.shape[1]}.json').write_text(json.dumps(tracks,indent=2));print(json.dumps(m),flush=True);return m,best

if __name__=='__main__':
 import matplotlib.pyplot as plt
 from matplotlib.colors import ListedColormap,BoundaryNorm
 rows=[];bestall=[]
 for path in map(Path,sys.argv[1:]):
  m,best=run(path);rows.append(m);(P/'results.json').write_text(json.dumps(rows,indent=2));
  if best is not None:bestall.append((m['seed'],best))
 cm=ListedColormap(['#142b45','#244b74','#40759a','#83b6c3','#b1d6d0','#a0b77e','#bda374','#8b7560','#f2e9dc']); norm=BoundaryNorm([-20000,-6000,-4000,-2000,-200,0,500,2000,4000,20000],cm.N)
 fig,ax=plt.subplots(2,2,figsize=(8,5.8),layout='constrained');d=np.load(P/f'world-{rows[0]["seed"]}-{rows[0]["width"]}.npz');ax[0,0].imshow(d['z0'],cmap=cm,norm=norm);ax[0,0].set_title('Before: simplified depth');ax[0,1].imshow(d['z'],cmap=cm,norm=norm);ax[0,1].set_title('After: thermal depth + hotspots');
 if bestall:
  seed,best=max(bestall,key=lambda x:(x[1][0],x[1][1]));count,fine,b,new,xx,yy=best;ax[1,0].imshow(b,cmap=cm,norm=norm,extent=[-900,900,900,-900]);ax[1,0].set_title(f'Seed {seed}: local before');ax[1,1].imshow(new,cmap=cm,norm=norm,extent=[-900,900,900,-900]);ax[1,1].set_title(f'Hotspot track: {count} new isolated islands');ax[1,1].contour(xx,yy,(b<=0)&(new>0),[.5],colors=['#ffdd55'],linewidths=.65)
 for a in ax.flat:a.set_axis_off()
 fig.savefig(P/'comparison.png',dpi=120);plt.close(fig)
