import numpy as np,pandas as pd
from pathlib import Path
from scipy.integrate import cumulative_trapezoid
P=Path(__file__).parent
z=np.load(P/'phase.npz'); mu,ph,K=z['mu'],z['phases'],z['Ks']; q=np.load(P/'convergence_seed17.npz'); H,d=q['H'],q['d']; T=np.array([[-.8,-.8,4],[-.8,.8,4],[.8,-.8,4],[.8,.8,4]])
az=np.deg2rad([225,315,135,45]); R=np.c_[.15+.12*np.cos(az),-.1+.12*np.sin(az),np.ones(4)]; N=np.c_[np.sin(np.deg2rad(40))*np.cos(az),np.sin(np.deg2rad(40))*np.sin(az),np.full(4,np.cos(np.deg2rad(40)))]; f=np.cos(np.deg2rad(50)); g=2.25/(1-f*f)
k=1; cdf=cumulative_trapezoid(ph[k],mu,initial=0); sc=2*np.pi*cdf[-1]; cdf/=cdf[-1]; alb=sc/K[k]; freq=np.array([1,5,10,20,50,100])*1e6; rows=[]; links=[]
for C in [10,70,100]:
 for seed in [17,29,43,71]:
  rng=np.random.default_rng(seed); M=65536; ext=K[k]*C*1e-6; D=H*np.exp(-ext*d); moments=np.zeros((12,3,4,4)); F=np.zeros((12,len(freq),4,4),complex)
  for j in range(4):
   u=rng.random(M); a=rng.uniform(0,2*np.pi,M); v=np.c_[np.sqrt(1-u)*np.cos(a),np.sqrt(1-u)*np.sin(a),-np.sqrt(u)]; X=np.broadcast_to(T[j],v.shape).copy(); path=np.zeros(M)
   for order in range(12):
    step=rng.exponential(1/ext,len(X)); X+=step[:,None]*v; path+=step; ok=(X[:,2]>1)&(X[:,2]<4)&(rng.random(len(X))<alb); X=X[ok];v=v[ok];path=path[ok]
    if not len(X):break
    for i in range(4):
     delta=R[i]-X; L=np.linalg.norm(delta,axis=1); w=delta/L[:,None]; inc=-w@N[i]; ct=np.sum(v*w,axis=1); wt=np.where(inc>=f,1e-4*g*inc/L**2*np.exp(-ext*L)*np.interp(ct,mu,ph[k])/sc,0)/M; t=(path+L-d[i,j])/299792458*1e9
     for p in range(3):moments[order,p,i,j]=np.sum(wt*t**p)
     F[order,:,i,j]=np.exp(-2j*np.pi*freq[:,None]*t[None,:]*1e-9)@wt
    m=np.interp(rng.random(len(X)),cdf,mu); a=rng.uniform(0,2*np.pi,len(X)); ref=np.zeros_like(v); ref[:,2]=1; ref[np.abs(v[:,2])>.9]=[1,0,0]; e=np.cross(v,ref);e/=np.linalg.norm(e,axis=1)[:,None]; h=np.cross(v,e);v=m[:,None]*v+np.sqrt(1-m*m)[:,None]*(np.cos(a)[:,None]*e+np.sin(a)[:,None]*h)
  for n in [1,12]:
   A=moments[:n].sum(axis=0); dc=D+A[0]; mean=A[1]/dc; rms=np.sqrt(np.maximum(0,A[2]/dc-mean**2)); vis=H>0; response=D+F[:n].sum(axis=0); err=np.linalg.norm(response-dc,axis=(1,2))/np.linalg.norm(dc)*100; absresp=response*np.exp(-2j*np.pi*freq[:,None,None]*d/299792458); common=dc*np.exp(-2j*np.pi*freq[:,None,None]*d[vis].mean()/299792458); errcommon=np.linalg.norm(absresp-common,axis=(1,2))/np.linalg.norm(dc)*100
   rows.append([C,seed,n,mean[vis].mean(),rms[vis].mean(),rms[vis].max(),*err,*errcommon]);
   for i,j in zip(*np.where(vis)):links.append([C,seed,n,i+1,j+1,mean[i,j],rms[i,j]])
  print(C,seed,flush=True)
cols=['C','seed','order','mean_excess_ns','mean_rms_ns','max_rms_ns']+[f'error_{x:g}MHz_pct' for x in freq/1e6]+[f'common_error_{x:g}MHz_pct' for x in freq/1e6]
pd.DataFrame(rows,columns=cols).to_csv(P/'delay_assessment.csv',index=False);pd.DataFrame(links,columns=['C','seed','order','PD','LED','mean_excess_ns','rms_ns']).to_csv(P/'delay_links.csv',index=False)
