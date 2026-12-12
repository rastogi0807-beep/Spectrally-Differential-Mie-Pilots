import numpy as np
from scipy.special import spherical_jn,spherical_yn
from scipy.integrate import trapezoid
from numpy.polynomial.legendre import leggauss
import pandas as pd
from pathlib import Path
OUT=Path(__file__).parent
r=np.geomspace(.04e-6,5e-6,720); w=np.exp(-.5*(np.log(r/.5e-6)/np.log(1.6))**2)/r; mass=trapezoid(w*4*np.pi*r**3/3*1200,r)
mu=np.linspace(-1,1,4001); m=1.53+.002j
Ks=[]; phases=[]
for lam in [450e-9,530e-9,660e-9]:
 k=2*np.pi/lam;x=k*r; z=m*x; N=int(np.ceil(x.max()+4*x.max()**(1/3)+2)); ext=np.zeros_like(x); sca=ext.copy(); S1=np.zeros((len(r),len(mu)),complex); S2=S1.copy(); prev=np.zeros_like(mu); pi=np.ones_like(mu)
 for n in range(1,N+1):
  j=spherical_jn(n,x); jd=spherical_jn(n,x,True); h=j+1j*spherical_yn(n,x); hd=jd+1j*spherical_yn(n,x,True); p=x*j; dp=j+x*jd; q=x*h; dq=h+x*hd; jz=spherical_jn(n,z); pz=z*jz; dpz=jz+z*spherical_jn(n,z,True)
  a=(m*pz*dp-p*dpz)/(m*pz*dq-q*dpz); b=(pz*dp-m*p*dpz)/(pz*dq-m*q*dpz)
  ext+=(2*n+1)*(a+b).real; sca+=(2*n+1)*(abs(a)**2+abs(b)**2); tau=n*mu*pi-(n+1)*prev; f=(2*n+1)/(n*(n+1)); S1+=f*(a[:,None]*pi+b[:,None]*tau); S2+=f*(a[:,None]*tau+b[:,None]*pi); prev,pi=pi,((2*n+1)*mu*pi-(n+1)*prev)/n
 K=2*np.pi/k**2*trapezoid(w*ext,r)/mass; Q=2*np.pi/k**2*trapezoid(w*sca,r)/mass; D=trapezoid(w[:,None]*(abs(S1)**2+abs(S2)**2)/(2*k*k),r,axis=0)/mass; Ks.append(K); phases.append(D); print(lam,K,Q,2*np.pi*trapezoid(D,mu),flush=True)
Ks=np.array(Ks); phases=np.array(phases)
T=np.array([[-.8,-.8,4],[-.8,.8,4],[.8,-.8,4],[.8,.8,4]])
az=np.deg2rad([225,315,135,45]); R=np.column_stack([.15+.12*np.cos(az),-.1+.12*np.sin(az),np.ones(4)]); normals=np.column_stack([np.sin(np.deg2rad(40))*np.cos(az),np.sin(np.deg2rad(40))*np.sin(az),np.full(4,np.cos(np.deg2rad(40)))])
# integrate in source-receiver prolate spheroidal coordinates? receiver rays with cone, slab z=1..4; includes downward directions? FOV <=50 and tilt40 all upward.
def calc(fov,n):
 cmin=np.cos(np.deg2rad(fov)); u,wu=leggauss(n); c=cmin+(u+1)*(1-cmin)/2; wc=wu*(1-cmin)/2; phi=(np.arange(2*n)+.5)*np.pi/n; t,wt=leggauss(n); t=(t+1)/2; wt=wt/2; C=np.array([10,25,50,70,100])*1e-6; direct=np.zeros((5,3,4,4)); scatter=direct.copy(); clear=np.zeros((4,4)); dist=clear.copy(); g=2.25/np.sin(np.deg2rad(fov))**2
 for i,(rec,normal) in enumerate(zip(R,normals)):
  e=np.cross(normal,[0,0,1]);e/=np.linalg.norm(e); h=np.cross(normal,e); dirs=(c[:,None,None]*normal+np.sqrt(1-c*c)[:,None,None]*(np.cos(phi)[None,:,None]*e+np.sin(phi)[None,:,None]*h)).reshape(-1,3); weights=np.repeat(wc,2*n)*np.pi/n; cs=np.repeat(c,2*n); length=3/dirs[:,2]; s=length[:,None]*t; X=rec+dirs[:,None,:]*s[:,:,None]; W=weights[:,None]*length[:,None]*wt*cs[:,None]*1e-4*g/np.pi
  for j,tx in enumerate(T):
   v=tx-rec; d=np.linalg.norm(v); dist[i,j]=d; inc=v@normal/d; clear[i,j]=1e-4*g/np.pi*(3/d)*inc/d**2 if inc>=cmin else 0; direct[:,:,i,j]=clear[i,j]*np.exp(-C[:,None]*Ks*d); a=X-tx; l=np.linalg.norm(a,axis=2); cosT=-a[:,:,2]/l; angle=-np.sum(a*dirs[:,None,:],axis=2)/l; base=W*cosT/l**2; path=l+s
   for k in range(3):
    D=np.interp(angle,mu,phases[k]); scatter[:,k,i,j]=[np.sum(base*D*cc*np.exp(-Ks[k]*cc*path)) for cc in C]
 return C,clear,dist,direct,scatter
rows=[]
for f in [30,40,50]:
 for n in [40,80]:
  C,H,d,D,S=calc(f,n); mask=H>0
  for k,c in enumerate(C):
   A=D[k]+S[k]; est=np.log(A[0][mask]/A[2][mask])/(d[mask]*(Ks[2]-Ks[0])); pred=np.zeros_like(H);pred[mask]=H[mask]*np.exp(-Ks[1]*d[mask]*est); rows.append([f,n,c*1e6,mask.sum(),*(100*np.sum(S[k,l])/np.sum(D[k,l]) for l in range(3)),np.mean(est-c)*1e6,np.sqrt(np.mean((est-c)**2))*1e6,100*np.linalg.norm(pred-A[1])/np.linalg.norm(A[1]),100*np.linalg.norm(S[k,1][~mask])/np.linalg.norm(A[1])]);
 print('done',f,flush=True)
pd.DataFrame(rows,columns=['FOV','nodes','C','visible','blue_scatter_pct','green_scatter_pct','red_scatter_pct','bias','rmse','green_error_pct','blocked_green_pct']).to_csv(OUT/'single_scattering_results.csv',index=False)
