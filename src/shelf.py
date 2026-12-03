import numpy as np, json, sys
from scipy.ndimage import label
from scipy.spatial import cKDTree
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
P=Path(__file__).parent; R=6371.; SEEDS=[42,157,982,7391,27183,81901,46027]
def grid(shape):
 h,w=shape;lon=(np.arange(w)+.5)*2*np.pi/w-np.pi;lat=np.pi/2-(np.arange(h)+.5)*np.pi/h;lo,la=np.meshgrid(lon,lat);xyz=np.stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)],-1);area=np.broadcast_to((R**2*2*np.pi/w*(np.sin(lat+np.pi/2/h)-np.sin(lat-np.pi/2/h)))[:,None],shape);return xyz,area
def components(mask):
 a,n=label(mask);p=np.arange(n+1)
 def root(x):
  while p[x]!=x:p[x]=p[p[x]];x=p[x]
  return x
 for i,j in zip(a[:,0],a[:,-1]):
  if i and j:p[root(i)]=root(j)
 return np.array([root(i) for i in range(n+1)])[a]
def areas(a,w):return np.bincount(a.ravel(),weights=w.ravel())
def diagnose(z,cont,area):
 now=components(z>0);low=components(z>-120);a=areas(now,area);c=areas(now,area*cont);wet=components(z<=0);wa=areas(wet,area);wa[0]=0;ocean=wet==wa.argmax();cases=[]
 ids=np.flatnonzero((a>=10000)&(a<=500000)&(c>=.8*a));ids=ids[ids!=0]
 for k in ids:
  region=now==k;par=int(low[region][0]);others=np.unique(now[low==par]);others=others[others>0];main=others[np.argmax(a[others])]
  if main!=k and a[main]>=1e6 and ((low==par)&ocean&(z<=0)).any():cases.append(dict(id=int(k),area=float(a[k]),parent_area=float(a[main])))
 return dict(land_pct=float(area[z>0].sum()/area.sum()*100),shelf_pct_ocean=float(area[ocean&(z>=-200)].sum()/area[ocean].sum()*100),continental_submerged_pct=float(area[cont&ocean].sum()/area[cont].sum()*100),candidate_islands=len(ids),connected_islands=len(cases),peak=float(z.max()),minimum=float(z.min()),cases=cases),now,low
def noise(xyz,rng,n):
 p=rng.normal(size=(n,3));p/=np.linalg.norm(p,axis=1)[:,None];v=rng.normal(size=n);d,i=cKDTree(p).query(xyz.reshape(-1,3),k=6,workers=2);w=1/(d*d+1e-5);return ((v[i]*w).sum(1)/w.sum(1)).reshape(xyz.shape[:2])
def modify(d,seed,xyz):
 rng=np.random.default_rng(seed+71000);cont=d['cont'];z=d['z'];base=d['base'];edge=(cont!=np.roll(cont,1,axis=1))|(cont!=np.roll(cont,-1,axis=1))|(cont!=np.vstack([cont[:1],cont[:-1]]))|(cont!=np.vstack([cont[1:],cont[-1:]]));dd=cKDTree(xyz[edge]).query(xyz.reshape(-1,3),workers=2)[0];dist=(2*R*np.arcsin(np.minimum(1,dd/2))).reshape(cont.shape)
 reg=noise(xyz,rng,280);local=noise(xyz,rng,2500);active=np.maximum(d['arc']/1800,d['trench']/1800);width=(180+350/(1+np.exp(-1.7*reg)))/(1+1.4*active)
 inner=1-np.exp(-(dist/(width*.95+1))**2);margin=-175+85*reg+65*local;continental=margin*(1-inner)+base*inner
 shelfdepth=-185-40*np.tanh(reg);slope=np.maximum(0,dist-width*.22);offshore=shelfdepth-3900*(1-np.exp(-(slope/(150+width*.20))**1.4));blend=np.exp(-(dist/900)**2);ocean=offshore*blend+base*(1-blend)
 return z+np.where(cont,continental-base,ocean-base),z+np.where(cont,continental-base,0)
CM=ListedColormap(['#193952','#407699','#81bdc7','#bbd9d6','#a8bd89','#789b68','#a38e6e','#ded7c4']);N=BoundaryNorm([-15000,-2000,-200,-120,0,120,500,2000,15000],CM.N)
def render(z0,z1,now,low,case,seed):
 h,w=z0.shape;r,c=np.where(now==case['id']);cy=int(np.mean(r));cx=int(np.angle(np.exp(2j*np.pi*c/w).mean())*w/(2*np.pi))%w
 def crop(v):return np.roll(v,w//2-cx,axis=1)[max(0,cy-42):min(h,cy+43),w//2-65:w//2+66]
 fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained');par=int(low[now==case['id']][0]);
 for ax,z,title in zip(axs.flat,[z0,z1,z1+120,z1],['V0.6 baseline','V0.7 present sea level','V0.7 sea level -120 m','Candidate island and exposed shelf']):
  im=ax.imshow(crop(z),cmap=CM,norm=N);ax.set_title(title);ax.set_axis_off()
 axs[1,1].contour(crop(now==case['id']),levels=[.5],colors=['#ffdf57'],linewidths=2);axs[1,1].contour(crop((low==par)&(z1<=0)),levels=[.5],colors=['#ff7646'],linewidths=1)
 fig.suptitle(f'Seed {seed} | island {case["area"]:,.0f} km²\nYellow: island; orange: lowstand exposed terrain');fig.colorbar(im,ax=axs,shrink=.75,label='Height relative to displayed sea level (m)');fig.savefig(P/f'case-{seed}.png',dpi=150);plt.close(fig)
def run(source):
 results=[];worlds=[]
 for s in SEEDS:
  with np.load(source/f'seed-{s}.npz') as f:d={k:f[k] for k in f.files}
  z0=d['z'];cont=d['cont'];xyz,area=grid(z0.shape);m0,_,_=diagnose(z0,cont,area);z1,zi=modify(d,s,xyz);m1,now,low=diagnose(z1,cont,area);mi,_,_=diagnose(zi,cont,area);results.append(dict(seed=s,before=m0,after=m1,inner_only=mi));print(s,[(round(m['land_pct'],2),round(m['shelf_pct_ocean'],2),m['candidate_islands'],m['connected_islands']) for m in [m0,mi,m1]],flush=True)
  worlds.append((s,z0,z1))
  if m1['cases']:render(z0,z1,now,low,max(m1['cases'],key=lambda x:x['area']),s)
 (P/'results.json').write_text(json.dumps(results,indent=2));fig,axs=plt.subplots(3,2,figsize=(11,9),layout='constrained')
 for row,(s,z0,z1) in zip(axs,worlds[:3]):
  for ax,z,t in zip(row,[z0,z1],['V0.6','V0.7']):im=ax.imshow(z,cmap=CM,norm=N);ax.set_title(f'{t} | Seed {s}');ax.set_axis_off()
 fig.colorbar(im,ax=axs,shrink=.7,label='Elevation (m)');fig.savefig(P/'world-comparison.png',dpi=145);plt.close(fig)
if __name__=='__main__':run(Path(sys.argv[1]) if len(sys.argv)>1 else P.parent/'tectonics-v06')
