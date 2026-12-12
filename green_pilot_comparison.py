import numpy as np,pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.special import ndtr
from itertools import product
from pathlib import Path
P=Path(__file__).parent
z=np.load(P/'convergence_seed17.npz'); H=z['H']; d=z['d']; mask=H>0; K=np.load(P/'phase.npz')['Ks']; grid=np.r_[0,z['C']*1e6]; cal=np.mean([np.load(P/f'convergence_seed{s}.npz')['S'][2] for s in [17,29,43]],axis=0)+z['D']; cal=np.concatenate([np.broadcast_to(H,(1,3,4,4)),cal]); dense=np.linspace(0,100,10001); lut=PchipInterpolator(grid,cal,axis=0)(dense); ratios=np.log(lut[:,0,mask]/lut[:,2,mask]); assert np.all(np.diff(ratios,axis=0)>0)
rng=np.random.default_rng(20261211); n=2000; gamma=10**3.5; signs=np.array(list(product([-1,1],repeat=3))); rows=[]; paired=[]
for field in ['uniform','plume']:
 q=np.load(P/('convergence_seed71.npz' if field=='uniform' else 'receiver_plume_channels.npz')); A=q['D']+(q['S'][2] if field=='uniform' else q['S'])
 for c,a in zip(grid[1:],A):
  noise=rng.normal(size=(n,2,12))/np.sqrt(512*gamma); obs=np.log(a[0,mask]/a[2,mask])+np.log1p(noise[:,0])-np.log1p(noise[:,1]); old=obs/(d[mask]*(K[2]-K[0]))*1e6; new=np.column_stack([np.interp(obs[:,j],ratios[:,j],dense) for j in range(12)]); pred=np.zeros((n,4,4)); pred[:,mask]=H[mask]*np.exp(-K[1]*d[mask]*old*1e-6); aware=np.zeros_like(pred)
  for j,(i,k) in enumerate(np.argwhere(mask)): aware[:,i,k]=np.interp(new[:,j],dense,lut[:,1,i,k])
  for i,k in np.argwhere(~mask): aware[:,i,k]=np.interp(new.mean(axis=1),dense,lut[:,1,i,k])
  # Relative-noise model inherited from previous pilot test, including scattered-only links. Pooled green observations identical in flat channel.
  green=a[1]*(1+rng.normal(size=(n,4,4))/np.sqrt(1024*gamma)); true=a[1]; scale=np.linalg.norm(H)/2; T=true/scale; nv=np.linalg.norm(T)**2/4/10**1.4; results={}
  for label,E in [('perfect',np.broadcast_to(true,pred.shape)),('stale',np.broadcast_to(H,pred.shape)),('direct',pred),('aware',aware),('green_single',green),('green_pooled',green)]:
   X=E/scale; Xt=X.transpose(0,2,1); W=np.linalg.solve(Xt@X+nv*np.eye(4),Xt); F=W@T; b=np.zeros(n)
   for i in range(4): b+=ndtr(-(F[:,i,i,None]+np.delete(F[:,i,:],i,axis=1)@signs.T)/(np.sqrt(nv)*np.linalg.norm(W[:,i,:],axis=1)[:,None])).mean(axis=1)/4
   results[label]=b; rows.append([field,c,label,100*np.sqrt(np.mean(np.sum((E-true)**2,axis=(1,2))))/np.linalg.norm(true),b.mean(),b.std(ddof=1)/np.sqrt(n)])
  for label in ['direct','stale','green_single']:
   delta=results['aware']-results[label]; se=delta.std(ddof=1)/np.sqrt(n); paired.append([field,c,label,delta.mean(),delta.mean()-1.96*se,delta.mean()+1.96*se])
pd.DataFrame(rows,columns=['field','C','receiver','matrix_error_pct','BER','pilot_MC_SE']).to_csv(P/'green_pilot_results.csv',index=False)
pd.DataFrame(paired,columns=['field','C','comparator','aware_minus_comparator','CI_low','CI_high']).to_csv(P/'green_pilot_paired.csv',index=False)
