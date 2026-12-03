"""Prescribed continental extension, no advection or oceanic crust creation."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'tectonics-v07'))
import shelf as s
from axes import axes
R=s.R

def modify(d,z,xyz,seed,age=None):
    a=axes(seed);sel=a["cc"]&(a["conv"]<-.22);p=a["boundary"][sel];v=-a["conv"][sel];pair=np.sort(np.c_[a["fl"][a["a"][sel]],a["fl"][a["b"][sel]]],axis=1);shape=z.shape;q=xyz.reshape(-1,3)
    if not len(p):return z.copy(),np.ones(shape),np.zeros(shape),dict(samples=0,plate_pairs=0)
    # Prescribed 20km/Myr per dimensionless velocity unit, 180km initial width.
    pairs,idx,counts=np.unique(pair,axis=0,return_inverse=True,return_counts=True)
    if age is None:
        # Distinct inherited extension histories. One longer episode sampled by boundary length;
        # all remaining pairs have a shorter prescribed history. No coastline-dependent choice.
        rng=np.random.default_rng(seed+80000);dur=rng.uniform(.5,3.,len(pairs));chosen=rng.choice(len(pairs),p=counts/counts.sum());dur[chosen]=rng.uniform(6,10);age=dur[idx]
    ext=20*v*age; width=180+ext;beta_axis=width/180
    dist,ind=cKDTree(p).query(q,k=min(6,len(p)),workers=2);dist=np.asarray(dist).reshape(len(q),-1);ind=np.asarray(ind).reshape(len(q),-1)
    km=2*R*np.arcsin(np.minimum(1,dist/2));sigma=width[ind]/2.355
    strain=np.max((beta_axis[ind]-1)*np.exp(-.5*(km/sigma)**2),axis=1).reshape(shape)*d['cont']
    beta=1+strain;thinning=35*(1-1/beta);dry=1000*thinning*(3300-2800)/3300
    restore=d['rift']*np.minimum(1,strain/.15);initial=z+restore
    factor=3300/(3300-1030);out=initial-dry
    # Only connected marine depressions receive seawater loading. Closed lows remain unfilled.
    wet=s.components(out<=0);_,A=s.grid(shape);ar=s.areas(wet,A);ar[0]=0;marine=wet==ar.argmax()
    out=np.where(marine,np.where(initial<0,initial-dry*factor,np.where(out<0,out*factor,out)),out)
    return out,beta,thinning,dict(samples=len(p),plate_pairs=len(np.unique(pair,axis=0)),axis_beta_max=float(beta_axis.max()),extension_max_km=float(ext.max()),episode_max_myr=float(np.max(age)))

def inspect(z0,z,cont,beta,xyz,area):
    ids=s.components(z<=0); ar=s.areas(ids,area);ar[0]=0;oo=ids==ar.argmax();ids0=s.components(z0<=0);a0=s.areas(ids0,area);a0[0]=0;oo0=ids0==a0.argmax();tree=cKDTree(xyz[oo0])
    flood=(z0>0)&(z<=0)&cont&(beta>1.05);labels=s.components(flood); ar=s.areas(labels,area);ar[0]=0;cases=[]
    for i in np.flatnonzero(ar>=10000):
        m=labels==i;p=xyz[m];w=area[m];c=np.average(p,axis=0,weights=w);c/=np.linalg.norm(c);east=np.cross([0,0,1],c);east/=max(np.linalg.norm(east),1e-10);north=np.cross(c,east);xy=np.c_[p@east,p@north]*R;xy-=np.average(xy,axis=0,weights=w);vals,vec=np.linalg.eigh((xy*w[:,None]).T@xy/w.sum());length=float(np.ptp((xy@vec)[:,1]));ratio=float(np.sqrt(vals[1]/max(1,vals[0])));marine=float(area[m&oo].sum()/ar[i]);penetration=float(2*R*np.arcsin(min(1,tree.query(p,workers=2)[0].max()/2)));cases.append(dict(id=int(i),area=float(ar[i]),length_km=length,elongation=ratio,marine_fraction=marine,max_depth=float(-z[m].min()),penetration_km=penetration,candidate=bool(length>=500 and ratio>=2 and marine>.95 and penetration>=150)))
    m,_,_=s.diagnose(z,cont,area)
    return dict(land_pct=m['land_pct'],shelf_pct_ocean=m['shelf_pct_ocean'],islands=m['connected_islands'],peak=m['peak'],minimum=m['minimum'],flooded_km2=float(area[flood].sum()),marine_flood_km2=float(area[flood&oo].sum()),closed_flood_km2=float(area[flood&~oo].sum()),new_emerged_km2=float(area[(z0<=0)&(z>0)].sum()),beta_max=float(beta.max()),marine_candidates=sum(c['candidate'] for c in cases),cases=cases),labels

def render(seed,z0,z,beta,labels,case):
    rr,cc=np.where(labels==case['id']);h,w=z.shape;cy=int(rr.mean());cx=int(np.angle(np.exp(2j*np.pi*cc/w).mean())*w/(2*np.pi))%w
    shifted=(cc-cx+w//2)%w-w//2;dy=max(26,int(np.max(np.abs(rr-cy)))+12);dx=max(35,int(np.max(np.abs(shifted)))+15)
    def crop(x):return np.roll(x,w//2-cx,axis=1)[max(0,cy-dy):min(h,cy+dy+1),max(0,w//2-dx):min(w,w//2+dx+1)]
    fig,axs=plt.subplots(2,2,figsize=(9,7),layout='constrained')
    for ax,a,t in zip(axs.flat,[z0,z,beta,z-z0],['V0.7 before extension','V0.8 after extension','Stretching factor','Elevation change (m)']):
        kw=dict(cmap=s.CM,norm=s.N) if t.startswith('V0') else dict(cmap='viridis',vmin=1) if 'Stretching' in t else dict(cmap='RdBu_r',vmin=-4000,vmax=4000)
        im=ax.imshow(crop(a),**kw);ax.set_title(t);ax.set_axis_off();fig.colorbar(im,ax=ax,shrink=.7)
    axs[0,1].contour(crop(labels==case['id']),[.5],colors=['#ffdf57'],linewidths=1.5)
    fig.suptitle(f'Seed {seed} | flooded strip {case["area"]:,.0f} km² | length {case["length_km"]:,.0f} km\nYellow: flooded continental rift; not a certified peninsula');fig.savefig(P/f'case-{seed}.png',dpi=130);plt.close(fig)

def run(seeds):
    rows=[];worlds=[]
    for seed in seeds:
        with np.load(P.parent/'tectonics-v06'/f'seed-{seed}.npz') as f:d={k:f[k] for k in f.files}
        xyz,area=s.grid(d['z'].shape);z0,_=s.modify(d,seed,xyz);base,_,_=s.diagnose(z0,d['cont'],area);z,beta,thin,src=modify(d,z0,xyz,seed);m,lab=inspect(z0,z,d['cont'],beta,xyz,area)
        h,w=z.shape;A=area.reshape(h//2,2,w//2,2).sum((1,3));avg=lambda x:(x*area).reshape(h//2,2,w//2,2).sum((1,3))/A
        X,_=s.grid(A.shape);mc,_=inspect(avg(z0),avg(z),avg(d['cont'])>=.5,avg(beta),X,A)
        row=dict(seed=seed,source=src,before={k:base[k] for k in ['land_pct','shelf_pct_ocean','connected_islands','peak','minimum']},after=m,coarse_candidates=mc['marine_candidates'],max_thinning_km=float(thin.max()));rows.append(row)
        (P/'results.json').write_text(json.dumps(rows,indent=2));print(seed,'pairs',src['plate_pairs'],'flood',round(m['marine_flood_km2']),'closed',round(m['closed_flood_km2']),'cases',m['marine_candidates'],'coarse',mc['marine_candidates'],'islands',base['connected_islands'],m['islands'],'beta',round(m['beta_max'],2),flush=True)
        worlds.append((seed,z0,z));cs=[c for c in m['cases'] if c['candidate']]
        if cs:render(seed,z0,z,beta,lab,max(cs,key=lambda c:c['area']))
    rank=sorted(range(len(rows)),key=lambda i:rows[i]['after']['marine_flood_km2'],reverse=True)[:3]
    fig,ax=plt.subplots(len(rank),2,figsize=(9,2.7*len(rank)),layout='constrained');ax=np.atleast_2d(ax)
    for a,i in zip(ax,rank):
        seed,z0,z=worlds[i]
        for b,v,t in zip(a,[z0,z],['V0.7','V0.8']):b.imshow(v,cmap=s.CM,norm=s.N);b.set_title(f'{seed} | {t}');b.set_axis_off()
    fig.savefig(P/'worlds.png',dpi=145);plt.close(fig)
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or s.SEEDS)
