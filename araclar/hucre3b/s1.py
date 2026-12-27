from kalabalik import *
import sys
def hiz(kod): h=np.load(f'hiza_{kod}.npz'); return h['R'],h['T']
m=oku('8G61'); num,rn=ek('8G61')
SAG=norm((.957,-.142,-.252)); y0=norm(.55*np.array((.013,.934,.356))+.45*np.array((-.105,.271,.957))); YUK=norm(y0-SAG*(y0@SAG)); ILERI=np.cross(YUK,SAG)       # ekranın sağı, yukarısı, içeri doğru
O=np.array([253.,232,245]); B=np.stack([SAG,ILERI,YUK])                                                       # yeni eksenler: x sağ, y içeri, z yukarı
def yer(x): return (x-O)@B.T
X=yer(m.x); L_=np.isin(m.ch,['L5','L7','L8'])|np.char.startswith(m.ch.astype(str),'L'); S_=(m.ch=='S2')|np.char.startswith(m.ch.astype(str),'S')
el=(m.ch=='mR')|(m.ch=='At')|(m.ch=='Pt'); govde=~el&(m.ch!='5A')
r=m.res; say=np.bincount(r,minlength=r.max()+1); ort=np.stack([np.bincount(r,X[:,k],minlength=r.max()+1)/np.maximum(say,1) for k in range(3)],1)[r]
if __name__=='__main__':
    for ad,q in(('A',m.ch=='At'),('P',m.ch=='Pt'),('m',m.ch=='mR'),('L',L_),('S',S_)): print(ad,X[q].mean(0).round(),X[q].min(0).round(),X[q].max(0).round())
def ana_renk():
    t=np.zeros((len(X),3)); g=np.random.default_rng(3)
    for c in np.unique(m.ch):
        q=m.ch==c; h=g.uniform(-1,1)
        if c in('L5','L7','L8'): k=np.array((.50,.60,.74))
        elif c=='S2': k=np.array((.80,.62,.40))
        elif c.startswith('L'): k=np.array((.30,.41,.64))*(1+.16*h)
        else: k=np.array((.72,.42,.26))*(1+.16*h)
        t[q]=k
    return t
T_=ana_renk()
def kes(d,egim=0): return govde&((ort[:,1]+egim*np.abs(ort[:,2]))>d)                                       # öndeki amino asit ve nükleotitler bütün olarak kaldırılır
