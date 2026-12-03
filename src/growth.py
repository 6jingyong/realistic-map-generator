import os,heapq
import numpy as np
def alternative(seed,p,adj,plate,anchors,old,hetero):
 mode = os.environ.get('CRUST_MODE', 'new')
 if mode == 'old':
  return old
 if mode in ('macro', 'advect', 'rifted'):
  from macro import sample
  return sample(seed,p,adj,plate,old,hetero,coherent=mode != "macro",fallback=mode == "rifted")[0]
 if mode == 'drift':
  from drift import sample
  return sample(seed,p,adj,old,hetero)[0]
 rng=np.random.default_rng(seed+180001);roots=list(anchors);budget=int(old.sum());m=len(roots)
 nearest=np.max(p@p[roots].T,axis=1);candidates=np.flatnonzero((nearest<np.cos(1200/6371))&(nearest>np.cos(4600/6371)))
 for i in rng.permutation(candidates):
  if np.max(p[roots]@p[i])<np.cos(1000/6371):roots.append(int(i))
  if len(roots)>=m+5:break
 k=len(roots);f=rng.uniform(.07,.16);w=rng.lognormal(0,.65,k);shares=np.r_[w[:m]/w[:m].sum()*(1-f),w[m:]/w[m:].sum()*f];quota=np.floor(shares*budget).astype(int);quota[np.argmax(shares)]+=budget-quota.sum()
 axis=rng.normal(size=(k,3));axis-=np.sum(axis*p[roots],axis=1)[:,None]*p[roots];axis/=np.linalg.norm(axis,axis=1)[:,None];anis=rng.uniform(.05,.60,k);speed=rng.uniform(.8,1.2,k);cost=np.exp(.85*hetero);lab=np.full(len(p),-1,int);counts=np.zeros(k,int);q=[]
 for j,i in enumerate(roots):lab[i]=j;counts[j]+=1
 def push(j,i,t):
  for l,d in adj[i]:
   if lab[l]>=0:continue
   direction=abs(np.dot((p[l]-p[i])/d,axis[j]));dt=d*cost[l]*(1.35 if plate[i]!=plate[l] else 1)*(1+anis[j]*(1-2*direction**2))/speed[j];heapq.heappush(q,(t+dt,j,l))
 for j,i in enumerate(roots):push(j,i,0)
 while q:
  t,j,i=heapq.heappop(q)
  if lab[i]>=0 or counts[j]>=quota[j]:continue
  lab[i]=j;counts[j]+=1
  if counts[j]<quota[j]:push(j,i,t)
 remaining=budget-int(counts.sum())
 if remaining:
  for i in np.flatnonzero(lab>=0):push(lab[i],i,0)
  while q and remaining:
   t,j,i=heapq.heappop(q)
   if lab[i]>=0:continue
   lab[i]=j;remaining-=1;push(j,i,t)
 assert (lab>=0).sum()==budget
 return lab>=0
