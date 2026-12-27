# bebek modeli: MakeHuman'ın açık (CC0) insan ağı → bebek oranı → iskeletle duruş → yumuşatma ve ince bölme
import numpy as np, json, os, glob
from functools import lru_cache
import scipy.sparse as sp
D='mh/'
def _oku():
    f='temel.npz'
    if os.path.exists(f): d=np.load(f); return d['v'],d['q']
    V=[];Q=[];g=''
    for s in open(D+'3dobjs/base.obj'):
        if s[:2]=='v ': V.append([float(a) for a in s.split()[1:4]])
        elif s[:2]=='g ': g=s.split()[1]
        elif s[:2]=='f ' and g=='body': i=[int(a.split('/')[0])-1 for a in s.split()[1:]]; Q.append(i if len(i)==4 else i+[i[-1]])
    V=np.array(V);Q=np.array(Q); np.savez(f,v=V,q=Q); return V,Q
V0,QUAD=_oku(); NB=QUAD.max()+1
@lru_cache(None)
def hedef(ad):
    a=np.array([[float(x) for x in l.split()[:4]] for l in open(D+'targets/'+ad+'.target') if l.strip() and l[0]!='#']).reshape(-1,4); return a[:,0].astype(int),a[:,1:4]
def uygula(v,l):
    v=v.copy()
    for ad,w in l: i,d=hedef(ad); v[i]+=w*d
    return v
_k=json.load(open(D+'rigs/default.mhskel')); KEM=_k['bones']; EKL=_k['joints']; _w=json.load(open(D+'rigs/default_weights.mhw'))['weights']
SIRA=[]
def _s(b):
    if b in SIRA: return
    if KEM[b]['parent']: _s(KEM[b]['parent'])
    SIRA.append(b)
for b in KEM: _s(b)
W=np.zeros((NB,len(SIRA)))
for b,l in _w.items():
    for i,w in l:
        if i<NB: W[i,SIRA.index(b)]+=w
W/=np.maximum(W.sum(1),1e-9)[:,None]
_e=np.vstack([QUAD[:,[0,1]],QUAD[:,[1,2]],QUAD[:,[2,3]],QUAD[:,[3,0]]]); _e=_e[_e[:,0]!=_e[:,1]]; KOM=sp.coo_matrix((np.ones(2*len(_e)),(np.r_[_e[:,0],_e[:,1]],np.r_[_e[:,1],_e[:,0]])),shape=(NB,NB)).tocsr(); KOM.data[:]=1; KOM=sp.diags(1/np.maximum(np.asarray(KOM.sum(1)).ravel(),1))@KOM
def don(rx=0,ry=0,rz=0):
    a,b,c=np.radians([rx,ry,rz]); X=np.array([[1,0,0],[0,np.cos(a),-np.sin(a)],[0,np.sin(a),np.cos(a)]]); Y=np.array([[np.cos(b),0,np.sin(b)],[0,1,0],[-np.sin(b),0,np.cos(b)]]); Z=np.array([[np.cos(c),-np.sin(c),0],[np.sin(c),np.cos(c),0],[0,0,1]]); return Z@Y@X
def eksen(e,a):
    a=np.radians(a); K=np.array([[0,-e[2],e[1]],[e[2],0,-e[0]],[-e[1],e[0],0]]); return np.eye(3)+np.sin(a)*K+(1-np.cos(a))*K@K
def en_az(a,b):
    c=np.cross(a,b); s_=np.linalg.norm(c); return np.eye(3) if s_<1e-8 else eksen(c/s_,np.degrees(np.arctan2(s_,a@b)))
def normal(v,q):
    n=np.cross(v[q[:,2]]-v[q[:,0]],v[q[:,3]]-v[q[:,1]]); N=np.zeros_like(v)
    for k in range(4): np.add.at(N,q[:,k],n)
    return N/np.maximum(np.linalg.norm(N,axis=1),1e-12)[:,None]
_ks=QUAD[:,[0,1]]; _kom1=np.zeros(NB,int); _kom1[_e[:,0]]=_e[:,1]
def _cerceve(v):
    n=normal(v,QUAD); t=v[_kom1]-v; t-=n*(t*n).sum(1)[:,None]; t/=np.maximum(np.linalg.norm(t,axis=1),1e-12)[:,None]; return np.stack([t,np.cross(n,t),n],2)
def yumusat(v,n,l=.5):
    for _ in range(n): v=v+l*(KOM@v-v)
    return v
KIV=1
def durus(v,poz,olcek={},dm=10):       # poz: kemik→(rx,ry,rz) derece; .L verilirse .R aynalanır. olcek: kemik→çarpan
    p={};o={}
    for a,b in ((poz,p),(olcek,o)):
        for k,r in a.items():
            if k+'.L' in KEM:
                b[k+'.L']=r
                if a is not poz: b[k+'.R']=r
                elif r[0]=='y': b[k+'.R']=('y',(-r[1][0],r[1][1],r[1][2]),-r[2] if len(r)>2 else 0)
                elif r[0]=='k': b[k+'.R']=r
                else: b[k+'.R']=(r[0],-r[1],-r[2])
            else: b[k]=r
    for k in list(poz):
        if k.endswith(('.L','.R')): p[k]=poz[k]
    G={}; bas={}
    for b in SIRA:
        h=v[EKL[KEM[b]['head']]].mean(0) if True else 0; bas[b]=h; pa=KEM[b]['parent']; A,t=G[pa] if pa else (np.eye(3),np.zeros(3)); r=p.get(b,(0,0,0))
        if r[0]=='y':
            d=v[EKL[KEM[b]['tail']]].mean(0)-h; An=A/np.cbrt(np.linalg.det(A)); d0=An@d; d0/=np.linalg.norm(d0); d1=np.array(r[1],float); d1/=np.linalg.norm(d1); R=An.T@eksen(d1,r[2] if len(r)>2 else 0)@en_az(d0,d1)@An
        elif r[0]=='k':
            d=v[EKL[KEM[b]['tail']]].mean(0)-h; y_=b[-1]; av=v[EKL[KEM['finger5-1.'+y_]['head']]].mean(0)-v[EKL[KEM['finger2-1.'+y_]['head']]].mean(0); e_=av/np.linalg.norm(av); R=eksen(e_,r[1]*(1 if y_=='L' else -1)*KIV)
        else: R=don(*r)
        R=R*o.get(b,1.0)
        G[b]=(A@R,A@(h-R@h)+t)
    B=v[:NB]; M=np.stack([G[b][0] for b in SIRA]); T=np.stack([G[b][1] for b in SIRA]); A=np.einsum('ij,jkl->ikl',W,M); y=np.einsum('ikl,il->ik',A,B)+W@T
    if dm:                                                            # delta mush: eklem yerlerindeki ezilmeyi giderir
        s0=yumusat(B,dm); d=np.einsum('ikl,ik->il',_cerceve(s0),B-s0); olc=np.cbrt(np.abs(np.linalg.det(A))); s1=yumusat(y,dm); y=s1+np.einsum('ikl,il->ik',_cerceve(s1),d)*olc[:,None]
    nok=lambda b,uc='head',p=None: G[b][0]@v[EKL[KEM[b][uc]]].mean(0)+G[b][1] if p is None else p@G[b][0].T+G[b][1]
    return y,nok
def bol(v,q,ek=None):                  # Catmull–Clark ince bölme; ek: köşe özellikleri (doğrusal taşınır)
    n=len(v); u=q[:,3]!=q[:,2]; f=v[q].mean(1); 
    e=np.vstack([q[:,[k,(k+1)%4]] for k in range(4)]); s=np.sort(e,1); un,inv,say=np.unique(s,axis=0,return_inverse=True,return_counts=True); inv=inv.ravel(); fi=np.tile(np.arange(len(q)),4)
    ef=np.zeros((len(un),3)); np.add.at(ef,inv,f[fi]); mid=v[un].mean(1); ic=say==2; ep=mid.copy(); ep[ic]=(v[un[ic]].sum(1)+ef[ic])/4
    val=np.zeros(n); np.add.at(val,un.ravel(),1); R=np.zeros((n,3)); np.add.at(R,un[:,0],mid); np.add.at(R,un[:,1],mid); R/=np.maximum(val,1)[:,None]
    F=np.zeros((n,3)); fc=np.zeros(n)
    for k in range(4): np.add.at(F,q[:,k],f); np.add.at(fc,q[:,k],1)
    F/=np.maximum(fc,1)[:,None]; k=val[:,None]; nv=(F+2*R+(k-3)*v)/np.maximum(k,1); sin=np.zeros(n,bool); sin[un[~ic].ravel()]=True
    if sin.any(): 
        b=un[~ic]; S=np.zeros((n,3)); np.add.at(S,b[:,0],v[b[:,1]]); np.add.at(S,b[:,1],v[b[:,0]]); nv[sin]=.75*v[sin]+.125*S[sin]
    E=inv.reshape(4,-1).T+n; Fi=np.arange(len(q))+n+len(un)
    nq=np.vstack([np.stack([q[:,k],E[:,k],Fi,E[:,(k+3)%4]],1) for k in range(4)]); V=np.vstack([nv,ep,f])
    if ek is None: return V,nq
    return V,nq,np.vstack([ek,ek[un].mean(1),ek[q].mean(1)])
def ucgen(q): return np.vstack([q[:,[0,1,2]],q[:,[0,2,3]]])
IRK=[(f'macrodetails/{i}-{c}-baby',1/6) for i in('african','asian','caucasian') for c in('male','female')]
def bebek(ek=(),kilo='average'):
    return uygula(V0,IRK+[(f'macrodetails/universal-{c}-baby-averagemuscle-{kilo}weight',.5) for c in('male','female')]+list(ek))

KAPALI=[('expression/units/%s/eye-%s-closure'%(i,y),1/3) for i in('african','asian','caucasian') for y in('left','right')]
# ana rahmindeki duruş: sırt kavisli, baş öne eğik, bacaklar karna çekili, kollar göğüste
def cenin(kafa=1.2,kol=.95,bacak=.85,kilo='average',kapali=1.0,egik=1.0,el=None,ekk=(),dm=10,poz_ek={},gogus=1.0):
    v=bebek([(a,w*kapali) for a,w in KAPALI]+list(ekk),kilo)
    e=egik; p={'spine05':(14*e,0,0),'spine04':(14*e,0,0),'spine03':(13*e,0,0),'spine02':(10*e,0,0),'spine01':(6*e,0,0),'neck01':(0,0,0),'neck02':(-3*e,0,0),'neck03':(-4*e,0,0),'head':(-14*e,0,0),
     'upperleg01':('y',(.26,.66,.72)),'lowerleg01':('y',(-.22,-.86,.10),0),'foot':('y',(-.12,-.55,.8)),
     'upperarm01':('y',(.34,-.80,.42)),'lowerarm01':('y',(-.46,.40,.80)),'wrist':('y',(-.30,.80,.30))}
    for f,(a,b,c) in {2:(35,45,25),3:(42,50,30),4:(48,55,35),5:(52,55,35)}.items():
        for k,g in((1,a),(2,b),(3,c)): p[f'finger{f}-{k}']=('k',g)
    p.update(poz_ek)
    return v,p,{'head':kafa,'upperarm01':kol,'upperleg01':bacak,'spine03':gogus}

def iki(ad,w): return [(ad.replace('*',y),w) for y in('l','r')]
YUZ=iki('ears/*-ear-wing-decr',.9)+iki('ears/*-ear-flap-decr',.6)+iki('ears/*-ear-scale-decr',.25)+iki('cheek/*-cheek-volume-incr',.5)+[('nose/nose-scale-depth-decr',.35),('nose/nose-point-width-incr',.4),('nose/nose-scale-vert-decr',.3),('chin/chin-prominent-decr',.35),('chin/chin-height-decr',.25),('head/head-round',.35),('mouth/mouth-scale-horiz-decr',.45),('mouth/mouth-upperlip-volume-incr',.4),('mouth/mouth-lowerlip-volume-incr',.3),('mouth/mouth-angles-up',.2)]
