import numpy as np,pandas as pd
from pathlib import Path
P=Path(__file__).parent
z=np.load(P/'phase.npz'); mu,ph,K=z['mu'],z['phases'],z['Ks']; q=np.load(P/'convergence_seed17.npz'); H,d=q['H'],q['d']; T=np.array([[-.8,-.8,4],[-.8,.8,4],[.8,-.8,4],[.8,.8,4]])
az=np.deg2rad([225,315,135,45]); R=np.c_[.15+.12*np.cos(az),-.1+.12*np.sin(az),np.ones(4)]; N=np.c_[np.sin(np.deg2rad(40))*np.cos(az),np.sin(np.deg2rad(40))*np.sin(az),np.full(4,np.cos(np.deg2rad(40)))]; f=np.cos(np.deg2rad(50)); g=2.25/(1-f*f)
from scipy.integrate import cumulative_trapezoid
rows=[]; optical=[]
for k in range(3):
 cdf=cumulative_trapezoid(ph[k],mu,initial=0); sc=2*np.pi*cdf[-1]; cdf/=cdf[-1]; alb=sc/K[k]; asym=2*np.pi*np.trapz(mu*ph[k],mu)/sc
 for C in [10,25,50,70,100,200]:
  tau=K[k]*C*1e-6*d[H>0]; ts=sc*C*1e-6*d[H>0]; optical.append([k,C,alb,asym,tau.min(),tau.max(),100*np.mean(1-np.exp(-ts)*(1+ts))])
 for C in ([10,70,100] if k==1 else [70]):
  ext=K[k]*C*1e-6
  for seed in [17,29,43,71]:
   rng=np.random.default_rng(seed); M=262144; S=np.zeros((12,4,4)); tail=0
   for j in range(4):
    u=rng.random(M); a=rng.uniform(0,2*np.pi,M); v=np.c_[np.sqrt(1-u)*np.cos(a),np.sqrt(1-u)*np.sin(a),-np.sqrt(u)]; X=np.broadcast_to(T[j],v.shape).copy()
    for order in range(12):
     X+=rng.exponential(1/ext,len(X))[:,None]*v; ok=(X[:,2]>1)&(X[:,2]<4)&(rng.random(len(X))<alb); X=X[ok];v=v[ok]
     if not len(X):break
     for i in range(4):
      delta=R[i]-X; L=np.linalg.norm(delta,axis=1); w=delta/L[:,None]; inc=-w@N[i]; ct=np.sum(v*w,axis=1); S[order,i,j]=np.sum(np.where(inc>=f,1e-4*g*inc/L**2*np.exp(-ext*L)*np.interp(ct,mu,ph[k])/sc,0))/M
     m=np.interp(rng.random(len(X)),cdf,mu); a=rng.uniform(0,2*np.pi,len(X)); ref=np.zeros_like(v); ref[:,2]=1; ref[np.abs(v[:,2])>.9]=[1,0,0]; e=np.cross(v,ref);e/=np.linalg.norm(e,axis=1)[:,None]; h=np.cross(v,e);v=m[:,None]*v+np.sqrt(1-m*m)[:,None]*(np.cos(a)[:,None]*e+np.sin(a)[:,None]*h)
    tail+=len(X)
   D=H*np.exp(-ext*d); rows.append([k,C,seed,D.sum(),S[0].sum(),S[1].sum(),S[2:].sum(),S[-1].sum(),tail]);print(k,C,seed,flush=True)
   pd.DataFrame(rows,columns=['wave_index','C','seed','direct','single','double','orders3to12','order12','survivors12']).to_csv(P/'multiple_scattering_results.csv',index=False)
pd.DataFrame(optical,columns=['wave_index','C','albedo','asymmetry','tau_min','tau_max','straight_path_poisson_2plus_pct']).to_csv(P/'multiple_scattering_optical_depth.csv',index=False)
