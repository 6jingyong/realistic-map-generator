"""Static continental inheritance experiment. No hydrology or climate."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
P=Path(__file__).parent
for n in ['tectonics-v06','tectonics-v07','tectonics-v08']:sys.path.insert(0,str(P/n))
import generate as g,shelf as s,rift
R=6371.
def inherited(d,z,seed,xyz,area):
 q=xyz.reshape(-1,3);cont=d['cont'];rng=np.random.default_rng(seed+150001);p=g.sites(2400,rng);p=p[rng.permutation(len(p))]
 edge=(cont!=np.roll(cont,1,axis=1))|(cont!=np.roll(cont,-1,axis=1))|(cont!=np.vstack([cont[:1],cont[:-1]]))|(cont!=np.vstack([cont[1:],cont[-1:]]))
 dist=2*R*np.arcsin(np.minimum(1,cKDTree(xyz[edge]).query(q,workers=2)[0]/2));ii=cKDTree(q).query(p,workers=2)[1];p=p[cont.ravel()[ii]&(dist[ii]>430)]
 n=max(1,round(area[cont].sum()/3.8e6));selected=[];params=[]
 for c in p:
  if selected and np.max(np.array(selected)@c)>np.cos(550/R):continue
  selected.append(c)
  if len(selected)>=n:break
 fields={k:np.zeros(len(q)) for k in ['highland','basin','belt','hills']}
 ranges={'highland':((550,1150),(350,800),(450,1250)),'basin':((450,950),(300,650),(220,750)),'belt':((550,1350),(80,180),(550,1700)),'hills':((250,650),(160,350),(180,550))}
 for c in selected:
  typ=rng.choice(list(fields));u=np.cross([0.,0.,1.],c);u/=np.linalg.norm(u);v=np.cross(c,u);t=rng.uniform(0,2*np.pi);u,v=np.cos(t)*u+np.sin(t)*v,-np.sin(t)*u+np.cos(t)*v
  L,W,A=[rng.uniform(*a) for a in ranges[typ]]
  near=np.flatnonzero(q@c>np.cos(min(4*L,5000)/R));qq=q[near];x=R*np.arctan2(qq@u,qq@c);y=R*np.arcsin(np.clip(qq@v,-1,1));bend=rng.uniform(-.30,.30)*L*np.sin(x/L*2)
  f=np.exp(-.5*((x/L)**2+((y-bend)/W)**2))
  if typ=='belt':f*=.76+.24*np.cos(x/rng.uniform(100,240)+rng.uniform(0,6.28))**2
  if typ=='hills':f*=.32+.68*(.5+.5*np.sin(x/85+np.sin(y/100))*np.cos(y/70))
  fields[typ][near]=np.maximum(fields[typ][near],A*f);params.append(dict(type=typ,center=c.tolist(),length_sigma_km=L,width_sigma_km=W,amplitude_m=A))
 taper=(1-np.exp(-(dist/350)**2))*cont.ravel();active=np.maximum(d['uplift'],d['arc']).ravel();inherit=1/(1+(active/1600)**2)
 old=d['local'].ravel();replacement=np.maximum(np.maximum(fields['belt'],fields['hills']),old*.7)
 delta=(fields['highland']-fields['basin']+replacement-old)*taper*inherit
 return delta.reshape(z.shape),{k:(v*taper*inherit).reshape(z.shape) for k,v in fields.items()},params,dist.reshape(z.shape)
def relief(z,xyz,km=180):
 h,w=z.shape;lo=np.arctan2(xyz[:,:,1],xyz[:,:,0]);la=np.arcsin(xyz[:,:,2]);v=[z];d=km/R
 for t in np.arange(8)*np.pi/4:
  a=np.arcsin(np.clip(np.sin(la)*np.cos(d)+np.cos(la)*np.sin(d)*np.cos(t),-1,1));b=lo+np.arctan2(np.sin(t)*np.sin(d)*np.cos(la),np.cos(d)-np.sin(la)*np.sin(a));j=((b+np.pi)%(2*np.pi))*w/(2*np.pi)-.5;i=np.clip((np.pi/2-a)*h/np.pi-.5,0,h-1)
  v.append(map_coordinates(np.concatenate([z[:,-1:],z,z[:,:1]],1),[i,j+1],order=1,mode='nearest'))
 return np.ptp(v,axis=0),np.mean(v[1:],axis=0)-z
def metrics(z,d,xyz,area,dist):
 cont=d['cont'];inner=cont&(dist>350)&(np.maximum(d['uplift'],d['arc'])<700);r,dep=relief(z,xyz);wt=area[inner];v=r[inner];ix=np.argsort(v);med=float(v[ix][np.searchsorted(np.cumsum(wt[ix]),wt.sum()/2)]);m,_,_=s.diagnose(z,cont,area)
 m.update(interior_relief_median_m=med,interior_relief_300_1200_pct=float(100*area[inner&(r>=300)&(r<1200)].sum()/wt.sum()),interior_very_low_relief_pct=float(100*area[inner&(r<150)].sum()/wt.sum()),interior_highland_pct=float(100*area[inner&(z>900)&(r<700)].sum()/wt.sum()),interior_depression_pct=float(100*area[inner&(dep>120)].sum()/wt.sum()),interior_area_km2=float(wt.sum()),finite=bool(np.isfinite(z).all()),below_sea_interior_km2=float(area[inner&(z<=0)].sum()))
 return m
def run(seed,w=512):
 g.W=w;g.H=w//2;_,d=g.run(seed);xyz,area=s.grid(d['z'].shape);z0,_=s.modify(d,seed,xyz);z,_,_,_=rift.modify(d,z0,xyz,seed);delta,f,params,dist=inherited(d,z,seed,xyz,area);new=z+delta
 m=dict(seed=seed,width=w,before=metrics(z,d,xyz,area,dist),after=metrics(new,d,xyz,area,dist),stress_peak=float((z+2*delta).max()),source_count={k:sum(p['type']==k for p in params) for k in f});np.savez_compressed(P/f'dry-{seed}-{w}.npz',z0=z,z=new,cont=d['cont'],plate=d['plate'],**f);(P/f'sources-{seed}-{w}.json').write_text(json.dumps(params,indent=2));print('DRY',json.dumps(m),flush=True);return m
if __name__=='__main__':
 rows=[]
 for arg in sys.argv[1:] or ['42','157','982','314159','86753']:
  seed,_,w=arg.partition(':');rows.append(run(int(seed),int(w or 512)));(P/'results.json').write_text(json.dumps(rows,indent=2))
