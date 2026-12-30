from PIL import Image
import numpy as np, os
import sys; A=sys.argv[1]+'/'; O=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../varliklar/img/atmosfer/'); os.makedirs(O,exist_ok=True)
def al(n,w,h): return Image.fromarray(np.fromfile(A+n+'.raw',np.uint8).reshape(h,w,4),'RGBA')
def koyu(im):                                 # yagmur bulutunun alti koyu
    a=np.asarray(im).astype(float); y=np.linspace(0,1,a.shape[0])[:,None]; u=np.clip((y-.42)/.48,0,1); k=1-.50*u*u*(3-2*u); a[...,0]*=k*.97; a[...,1]*=k*.985; a[...,2]*=k**.93; return Image.fromarray(np.clip(a,0,255).astype(np.uint8),'RGBA')
def sac(im):                                  # saydam yerlerin rengini komsudan doldur (kenarda siyahlik olmasin)
    a=np.asarray(im).copy(); m=a[...,3]>8; c=a[...,:3][m].mean(0) if m.any() else 200; a[...,:3][~m]=c; return Image.fromarray(a,'RGBA')
al('yer',3616,448).save(O+'yer.webp',quality=80,method=6)
for n,k,w,h in (('b4','bulut-yagmur',640,400),('b2','bulut-1',420,230),('b3','bulut-2',420,200)): sac(koyu(al(n,w,h)) if n=='b4' else al(n,w,h)).save(O+k+'.webp',quality=82,method=6)
for f in sorted(os.listdir(O)): print(f,os.path.getsize(O+f)//1024,'KB')
