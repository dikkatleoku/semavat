"""Kozmik ağ: genişleyen evrende kütle çekimi hesabı (parçacık-ağ yöntemi, birlikte genişleyen koordinatlar).
Başlangıç dalgalanmaları soğuk karanlık madde tayfından (BBKS), madde payı 0,31. Çıktı: anlık parçacık yerleri ve yerel yoğunlukları."""
import numpy as np, ctypes, time, sys
from scipy import fft
C=ctypes.CDLL('./pm.so'); fp=np.ctypeslib.ndpointer(np.float32,flags='C')
C.yogunluk.argtypes=[fp,ctypes.c_long,ctypes.c_int,fp,ctypes.c_float]; C.oku.argtypes=[fp,ctypes.c_long,ctypes.c_int,fp,fp]
C.it.argtypes=[fp,fp,ctypes.c_long,ctypes.c_int,fp,ctypes.c_float]; C.kay.argtypes=[fp,fp,ctypes.c_long,ctypes.c_float]
n,N,L=144,288,70.; Om=.31; rng=np.random.default_rng(1453)
# --- baslangic
kf=2*np.pi/L; k1=np.fft.fftfreq(n,1/n)*kf; kz=np.fft.rfftfreq(n,1/n)*kf
K=np.sqrt(k1[:,None,None]**2+k1[None,:,None]**2+kz[None,None,:]**2); K[0,0,0]=1
def T(k): q=k/(Om*.68); return np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25
P=lambda k:k**.965*T(k)**2
kk=np.logspace(-4,2,4000); W=lambda x:3*(np.sin(x)-x*np.cos(x))/x**3
s8=np.sqrt(np.trapezoid(kk**2*P(kk)*W(8*kk)**2/(2*np.pi**2),kk)); A=(.82/.78/s8)**2
d=fft.rfftn(rng.standard_normal((n,)*3).astype(np.float32))*np.sqrt(A*P(K)/L**3*n**3); d[0,0,0]=0
S=[fft.irfftn(1j*k/K**2*d,s=(n,)*3).astype(np.float32)*(N/L) for k in (k1[:,None,None],k1[None,:,None],kz[None,None,:])]
S=np.stack(S,-1).reshape(-1,3); print('kayma rms (hucre, a=1)',S.std())
q=np.stack(np.meshgrid(*[(np.arange(n)+.5)*N/n]*3,indexing='ij'),-1).reshape(-1,3).astype(np.float32)
f=lambda a:((Om+(1-Om)*a**3)/a)**-.5
aa=np.concatenate([np.geomspace(.02,.12,26),np.linspace(.12,1,96)[1:]]); a=aa[0]
x=np.ascontiguousarray(q+np.float32(a)*S).astype(np.float32); p=np.ascontiguousarray(np.float32(a*a/f(a))*S).astype(np.float32); m=len(x)
s1=2*np.sin(np.pi*np.fft.fftfreq(N)); sz=2*np.sin(np.pi*np.fft.rfftfreq(N)); G=(s1[:,None,None]**2+s1[None,:,None]**2+sz[None,None,:]**2).astype(np.float32); G[0,0,0]=1; G=-1/G; G[0,0,0]=0
g=np.empty((N,)*3,np.float32)
def pot(a):
    C.yogunluk(x,m,N,g,(N/n)**3); D=fft.rfftn(g,workers=2); D*=G*(1.5*Om/a); return np.ascontiguousarray(fft.irfftn(D,s=g.shape,workers=2).astype(np.float32))
cik=[.045,.07,.10,.135,.175,.22,.27,.33,.40,.48,.58,.70,.84,1.]; j=0; t0=time.time(); ph=pot(a)
for i in range(len(aa)):
    a=aa[i]
    while j<len(cik) and a>=cik[j]-1e-9:
        o=np.empty(m,np.float32); gs=fft.irfftn(fft.rfftn(g,workers=2)*np.exp(-.5*(1.1**2)*(-1/np.where(G==0,-1,G))),s=g.shape,workers=2).astype(np.float32); C.oku(x,m,N,np.ascontiguousarray(gs),o)
        np.save('s%02d.npy'%j,np.concatenate([x,np.log10(np.maximum(o,1e-3))[:,None]],1).astype(np.float32)); 
        if j==4: np.save('g4.npy',gs)
        print('anlik',j,'a=%.3f'%a,'%.0f sn'%(time.time()-t0),'en yogun %.0f'%g.max(),flush=True); j+=1
    if i==len(aa)-1: break
    b=aa[i+1]; h=.5*(a+b); C.it(x,p,m,N,ph,f(a)*(h-a)); C.kay(x,p,m,f(h)/h**2*(b-a)); ph=pot(b); C.it(x,p,m,N,ph,f(b)*(b-h))
print('bitti %.0f sn'%(time.time()-t0))
