
"""V0.17: global dry-terrain audit; experimental replacement of oceanic arc uplift.
No climate/hydrology. No height clipping. Upstream cached arrays are V0.16.
"""
from pathlib import Path
import json,sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
import shelf as s
import generate as g
from axes import axes
from ocean import field,metrics
P=Path(__file__).parent; R=s.R

def arc_fields(seed,xyz,plate,cont):
 a=axes(seed);q=xyz.reshape(-1,3);u=a['boundary'];normal=a['normal'];aa=a['a'];bb=a['b'];fl=a['fl'];c=a['cont'];cc=a['cc'];co=a['co'];con=a['con'];conv=a['conv'];het=a['hetero']
 idx=cKDTree(a['fine']).query(q)[1];assert np.array_equal(fl[idx],plate.ravel()) and np.array_equal(c[idx],cont.ravel())
 side=np.where(co,np.where(c[bb],1.,-1.),np.where(fl[bb]<fl[aa],1.,-1.))
 arc=con&~cc;nn=normal*side[:,None];arcp=u[arc]*np.cos(260/R)+nn[arc]*np.sin(260/R)
 amp=(2400+2300*np.tanh(conv[arc]))*(.65+.35*np.tanh(het[aa[arc]]+1))
 old=g.nearest_field(q,arcp,amp,np.full(len(amp),110.))
 sel=cc&con;short=.15+.37*np.tanh(conv[sel]);ca=(35/(1-short)-35)*(1-2800/3300)*1000
 wide=np.where(np.abs(het[aa[sel]])>.6,480.,240.)
 uplift=g.nearest_field(q,u[sel],ca,wide)*cont.ravel()
 # Continuous inherited arc relief remains; only ocean-ocean samples get spatially correlated segmentation.
 # Immutable random spherical sites, independent of requested raster.
 rng=np.random.default_rng(seed+170019)
 modulation=g.smoothnoise(arcp,rng,12000)
 factor=.45+.55/(1+np.exp(-5*(modulation-.03)))
 factor=np.where(co[arc],1.,factor)
 new=g.nearest_field(q,arcp,amp*factor,np.full(len(amp),110.))
 delta=(np.maximum(uplift,new)-np.maximum(uplift,old)).reshape(cont.shape)
 return delta,old.reshape(cont.shape),new.reshape(cont.shape),int(arc.sum()),int((arc&~co).sum())

def relief(z,xyz,km=180):
 h,w=z.shape;lo=np.arctan2(xyz[:,:,1],xyz[:,:,0]);la=np.arcsin(xyz[:,:,2]);v=[z];d=km/R
 for t in np.arange(8)*np.pi/4:
  a=np.arcsin(np.clip(np.sin(la)*np.cos(d)+np.cos(la)*np.sin(d)*np.cos(t),-1,1));b=lo+np.arctan2(np.sin(t)*np.sin(d)*np.cos(la),np.cos(d)-np.sin(la)*np.sin(a));j=((b+np.pi)%(2*np.pi))*w/(2*np.pi)-.5;i=np.clip((np.pi/2-a)*h/np.pi-.5,0,h-1)
  v.append(map_coordinates(np.concatenate([z[:,-1:],z,z[:,:1]],1),[i,j+1],order=1,mode='nearest'))
 return np.ptp(v,axis=0)

def audit(z,cont,xyz,area):
 d,lab,_=s.diagnose(z,cont,area);ar=s.areas(lab,area);ar[0]=0
 wet=s.components(z<=0);wa=s.areas(wet,area);wa[0]=0;oc=wet==wa.argmax()
 a=area[z>0].sum();r=relief(z,xyz);land=z>0
 # Disjoint descriptive classes; not game tags, calibrated only in physical units.
 mountain=land&(r>=1000)
 highland=land&~mountain&(z>=1000)
 hill=land&~mountain&~highland&(r>=300)
 plain=land&~mountain&~highland&~hill
 csum=s.areas(lab,area*cont);csum[0]=0
 enclosed=(~oc)&(z<=0)
 basin=wet.copy();basin[~enclosed]=0;b=s.areas(basin,area);b[0]=0
 d.update(metrics(z,area));d.update(
    largest_land_km2=float(ar.max()),large_land_components=int((ar>=1e6).sum()),
    islands_10k_500k=int(((ar>=1e4)&(ar<=5e5)).sum()),
    oceanic_islands_10k_500k=int(((ar>=1e4)&(ar<=5e5)&(csum<.2*ar)).sum()),
    largest_land_components_km2=sorted(ar[ar>0].tolist(),reverse=True)[:8],
    enclosed_negative_km2=float(area[enclosed].sum()),largest_enclosed_negative_km2=float(b.max()),
    terrain_pct={k:float(100*area[v].sum()/a) for k,v in [('mountain',mountain),('highland',highland),('hill',hill),('plain',plain)]})
 return d

def run(path,manifest):
 f=np.load(path);z=f['z'];base=f['thermal'];cont=f['cont'];plate=f['plate'];seed=int(path.stem.split('-')[1]);xyz,area=s.grid(z.shape);q=xyz.reshape(-1,3)
 tracks=json.loads(manifest.read_text());hot=field(q,tracks).reshape(z.shape);fixed=base+hot
 delta,oldarc,newarc,narc,nocean=arc_fields(seed,xyz,plate,cont)
 new=fixed+delta
 assert np.isfinite(new).all() and np.all(delta<=1e-7)
 # Validate original hotspot reconstruction on canonical 512 input.
 if z.shape[1]==512:assert np.max(np.abs(fixed-z))<1e-7
 rec=dict(seed=seed,width=z.shape[1],arc_samples=narc,ocean_arc_samples=nocean,hotspot_event_count=sum(len(t['cones']) for t in tracks),max_hotspot_replay_change_m=float(np.max(np.abs(fixed-z))),arc_reduction_km2=float(area[(fixed>0)&(new<=0)].sum()),before=audit(z,cont,xyz,area),replay=audit(fixed,cont,xyz,area),after=audit(new,cont,xyz,area))
 np.savez_compressed(P/f'world-{seed}-{z.shape[1]}.npz',z0=z,z=new,hot=hot,arc_delta=delta,cont=cont,plate=plate)
 return rec
if __name__=='__main__':
 src=Path(sys.argv[1]);rows=[]
 for path in sorted(src.glob('world-*.npz')):
  seed=path.stem.split('-')[1];m=src/f'tracks-{seed}-512.json';r=run(path,m);rows.append(r);print(seed,r['width'],r['after']['land_pct'],r['after']['largest_land_km2'],flush=True);(P/'results.json').write_text(json.dumps(rows,indent=2))
