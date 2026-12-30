"""tarih.c'nin girdileri: dört ayrı anın yoğunluk ızgarası (agg.bin) ve genç Güneş'in diski (diskk.bin)."""
import ctypes,json,subprocess
import numpy as np
from scipy import fft, ndimage as ni
C=ctypes.CDLL('./pm.so'); fp=np.ctypeslib.ndpointer(np.float32,flags='C'); C.yogunluk.argtypes=[fp,ctypes.c_long,ctypes.c_int,fp,ctypes.c_float]
N=288; k=np.fft.fftfreq(N)*2*np.pi; kz=np.fft.rfftfreq(N)*2*np.pi; K2=k[:,None,None]**2+k[None,:,None]**2+kz[None,None,:]**2; o=[]
for j in (3,6,9,11):
    x=np.ascontiguousarray(np.load('s%02d.npy'%j)[:,:3]); g=np.empty((N,)*3,np.float32); C.yogunluk(x,len(x),N,g,8.); g=fft.irfftn(fft.rfftn(g,workers=2)*np.exp(-.5*.8**2*K2),s=g.shape,workers=2); o.append(np.log10(np.maximum(g,.02)).astype(np.float32))
np.stack(o).tofile('agg.bin')
a=np.frombuffer(subprocess.run(['./disk','130','131','1'],capture_output=True).stdout,np.uint8).reshape(792,1440,3).astype(np.float32)/255
p=json.loads('['+subprocess.run(['./disk','130','131','1','iz'],capture_output=True,text=True).stdout+']')[0]; cx,cy=p[0]*1440/904,p[1]*1440/904
R=560; X,Y=np.meshgrid(np.linspace(-1,1,512),np.linspace(-.55,.55,282)); l=a**2.2; l=l/(1.02-.92*l.max(-1,keepdims=True))
o=np.stack([ni.map_coordinates(ni.gaussian_filter(l[...,c],1.1),[cy+Y*R,cx+X*R],order=1,mode='constant') for c in range(3)],-1); m=np.clip((1-np.hypot(X,Y/.47))/.42,0,1); m=m*m*(3-2*m)
((o-.004).clip(0)*m[...,None]).astype(np.float32).tofile('diskk.bin')
