"""Galaksi dokuları: 0 Samanyolu (sunumdaki doku), 1-6 sarmal, 7 çubuklu, 8-9 eliptik. Çıktı: gal.bin (10 x 512 x 512 x 3 float)."""
import numpy as np
from PIL import Image
from scipy import ndimage as ni
N=512; ax=(np.arange(N)+.5)/N*2-1; X,Y=np.meshgrid(ax,ax); R=np.hypot(X,Y)+1e-4; B=np.arctan2(Y,X); out=[]
def nz(rng,s): a=ni.gaussian_filter(rng.standard_normal((N,N)),s,mode='wrap'); return a/a.std()
im=np.asarray(Image.open(''+__import__('sys').argv[1]+'/img/samanyolu.webp').convert('RGB').resize((N,N),Image.LANCZOS)).astype(np.float32)/255
sy=im**2.2*1.9*(np.clip((1-R)/.25,0,1)[...,None]); out.append(sy)
def sarmal(t,kol,egim,rb,mavi,cubuk=0,sac=.5):
    g=np.random.default_rng(t); lr=np.log(R/.12); w=nz(g,7)*.22+nz(g,18)*.30
    faz=kol*(B-lr/np.tan(np.radians(egim)))+w*sac*2; k=np.exp((np.cos(faz)-1)*2.1); tz=np.exp((np.cos(faz+.75)-1)*5)
    ince=np.exp(.42*nz(g,2.2)+.35*nz(g,5)); ic=np.clip((R-.10)/.14,0,1); d=np.exp(-R/.235)*np.clip((1-R)/.35,0,1)
    d1=d*(.42+.35*k); mv=d*k*ic*ince*np.exp(.35*nz(g,11)); toz=1-.62*tz*ic*np.clip(np.exp(-R/.5),0,1)*np.clip(ince,.5,1.4)/1.2
    XX,YY=X*np.cos(.5)+Y*np.sin(.5),-X*np.sin(.5)+Y*np.cos(.5); sis=np.exp(-(R/rb)**.62*3.1)*9+np.exp(-R/(rb*2.2))*.35
    if cubuk: sis=sis+np.exp(-((XX/.21)**2+(YY/.05)**2)**.8)*1.0
    dug=np.zeros((N,N)); p=(mv/mv.sum()).ravel(); q=g.choice(N*N,340,p=p); np.add.at(dug.ravel(),q,g.random(340)**2.5+.1); dug=ni.gaussian_filter(dug,1.5)*30
    q=g.choice(N*N,700,p=p); y=np.zeros((N,N)); np.add.at(y.ravel(),q,g.random(700)**3+.1); y=ni.gaussian_filter(y,.8)*9
    c=(d1[...,None]*np.array([1.,.80,.56])*1.25+mv[...,None]*np.array([.46,.68,1.18])*1.9*mavi+(dug*d)[...,None]*np.array([1.3,.42,.62])*.9+(y*d)[...,None]*np.array([.7,.9,1.4])*.9)*np.clip(toz,.12,1)[...,None]+sis[...,None]*np.array([1.15,.86,.55])*.55
    return c.astype(np.float32)*1.15
for a in ((3,2,15,.05,1.1,0,.45),(5,2,21,.045,1.3,0,.7),(8,3,17,.05,1.2,0,.8),(11,2,11,.085,.7,0,.35),(14,4,20,.045,1.25,0,1.),(17,2,24,.04,1.35,0,.9),(20,2,16,.05,1.,1,.5)): out.append(sarmal(*a))
for re,q in ((.16,.95),(.12,.72)):
    r=np.hypot(X,Y/q); s=np.exp(-7.67*((r/re)**.25-1))*np.clip((1-R)/.4,0,1); out.append((np.minimum(s,60)[...,None]*np.array([1.05,.80,.52])*.09).astype(np.float32))
np.stack(out).astype(np.float32).tofile('gal.bin')
v=lambda c:(np.clip(c/(1+.35*c.max(-1,keepdims=True)),0,1)**(1/2.2)*255).astype(np.uint8)
s=np.vstack([np.hstack([v(c)[::2,::2] for c in out[:5]]),np.hstack([v(c)[::2,::2] for c in out[5:]])]); Image.fromarray(s).save('/tmp/gal.png')
