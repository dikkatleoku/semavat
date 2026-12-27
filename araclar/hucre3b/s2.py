from lipit import *
import sys
T=10.0; ADIM=8
m=oku('6DPV'); num,_=ek('6DPV'); k3=oku('3J8Y'); n3,_=ek('3J8Y')
def ca(mm,nn,ch,ad): q=(mm.ch==ch)&(mm.name=='CA'); return {(ad,n):x for n,x in zip(nn[q],mm.x[q])}
def fit(a,b): o=[k for k in a if k in b]; return cakis(np.array([a[k] for k in o]),np.array([b[k] for k in o]))
s=np.load('s2.npz'); mer=s['mer']; BOY=float(s['boy']); R3,t3=fit({**ca(k3,n3,'A','a'),**ca(k3,n3,'B','b')},{**ca(m,num,'A','a'),**ca(m,num,'H','b')})
q=(m.ch=='A')|(m.ch=='H'); xt=m.x[q]; ort=xt.mean(0); rad=norm(np.array((*(ort[:2]-mer),0))); XX=np.array((0,0,-1.)); YY=np.cross(rad,XX); B=np.stack([XX,YY,rad]); r14=np.linalg.norm(ort[:2]-mer); r13=r14*13/14
O=np.array((*mer,ort[2]))
def yer(x): y=(x-O)@B.T; y[:,2]-=r14-r13; return y
xt=yer(xt); mt=m.sec(q); DIM=kure(xt,yar(mt),renkle(mt,np.where((mt.ch=='A')[:,None],(.38,.53,.50),(.32,.44,.56)),.04))
def boru(aci0=0,x0=-9,x1=10,on=True):                          # 13 iplikçikli mikrotübül
    l=[]
    for j in range(13):
        a=-2*np.pi*j/13+aci0; 
        for i in range(x0,x1): l.append((eks((1,0,0),-a),np.array((i*BOY-j*3*BOY/2/13*1.0,0,0))))
    return l
# baş: ölçülmüş kinezin–mikrotübül yapısı; boyun bağı ayrıca çizilir
q=(k3.ch=='K')&(n3<=323); xk=yer(k3.x[q]@R3.T+t3); mk=k3.sec(q); hc=xk.mean(0); w=(k3.ch=='K')&(n3==323)&(k3.name=='CA'); BAG=yer(k3.x[w]@R3.T+t3)[0]-hc
BAS=[kure(xk-hc,yar(mk),renkle(mk,c,.05)) for c in((.90,.52,.20),(.80,.30,.46))]
if __name__=='__main__': print('bas merkezi',hc,'bag',BAG,'r13',r13,'tepe',xt[:,2].max())
# sap: sarmal sarılmış iki zincir, eğri boyunca bükülür
c7=oku('1D7M'); u,sv,v=np.linalg.svd(c7.x-c7.x.mean(0),full_matrices=False); xs=(c7.x-c7.x.mean(0))@v.T; xs=xs[:,[1,2,0]]; LS=np.ptp(xs[:,2])-3; xs[:,2]-=xs[:,2].min(); NS_=1
XS=np.vstack([(xs@eks((0,0,1),k*2.2).T)+(0,0,k*LS) for k in range(NS_)]); ms=c7; cs=np.vstack([renkle(ms,np.where((ms.ch==np.unique(ms.ch)[0])[:,None],(.90,.52,.20),(.80,.30,.46)),.05)]*NS_); rs=np.tile(yar(ms),NS_); SAP=kure(XS,rs,cs); LT=XS[:,2].max()
def bez(P_,t): t=np.atleast_1d(t)[:,None]; a,b,c,d=[np.asarray(p,float) for p in P_]; return (1-t)**3*a+3*(1-t)**2*t*b+3*(1-t)*t*t*c+t**3*d
def sap(P_):
    tt=np.linspace(0,1,80); p=bez(P_,tt); L_=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]; olc=L_[-1]/LT; z=XS[:,2]*olc; pos=np.stack([np.interp(z,L_,p[:,k]) for k in range(3)],1); tg=np.gradient(p,axis=0); tg/=np.linalg.norm(tg,axis=1)[:,None]; t=np.stack([np.interp(z,L_,tg[:,k]) for k in range(3)],1); t/=np.linalg.norm(t,axis=1)[:,None]
    a=np.cross((0,1,0),t); a/=np.linalg.norm(a,axis=1)[:,None]; b=np.cross(t,a); guncelle(SAP,pos+a*XS[:,:1]+b*XS[:,1:2],rs)
# boyun bağı: 15 amino asitlik esnek zincir
g8=oku('1U8F'); gn,gr=ek('1U8F'); AA=[]
for c in((.95,.62,.26),(.88,.40,.54)):
    r0=g8.res[(gr=='LYS')&(g8.name=='CB')][3]; w=g8.res==r0; x=g8.x[w]; nm=g8.name[w]; A=x[nm=='CA'][0]; t=norm(x[nm=='C'][0]-x[nm=='N'][0]); b=x[nm=='CB'][0]-A; b=norm(b-t*(b@t)); F=np.stack([t,b,np.cross(t,b)]); AA.append(kure((x-A)@F.T,yar(g8.sec(w)),renkle(g8.sec(w),c,.02)))
def bag(k,a,b):
    n=14; o=(a+b)/2+np.array((0,-5,6)); l=[]
    for i in range(n+1):
        p=bez([a,a*.4+o*.6,o*.6+b*.4,b],[max(0,(i-.4)/n),i/n,min(1,(i+.4)/n)]); t=norm(p[2]-p[0]+1e-6); y=np.cos(np.pi*i)*norm(np.cross(t,(0,1,.2))); y=norm(y-t*(y@t)); F=np.stack([t,y,np.cross(t,y)]); l.append(orn(AA[k],F.T,p[1]))
    return l
# kesecik: iki katlı lipit zarı, önü açık; içinde taşınan proteinler
RO,RI=196.,157.; BAK=norm((.30,-.92,.12))                       # BAK: zarın bize açık olan yanı
def kesecik():
    f='kesecik.npz'
    if os.path.exists(f): d=np.load(f); return d['x'],d['r'],d['c']
    LL=lipitler(kuy=(.80,.74,.60),bas=(.80,.50,.56),tohum=9); g=np.random.default_rng(4); X=[];R=[];C=[]; bak_=BAK
    for RR,yn in((RO,1),(RI,-1)):
        n=int(4*np.pi*RR**2/60)
        for i in range(n):
            z=1-2*(i+.5)/n; f_=i*2.399963; u=np.array((np.sqrt(1-z*z)*np.cos(f_),np.sqrt(1-z*z)*np.sin(f_),z)); 
            kes_=.60+.018*np.sin(7*np.arctan2(u[2]-bak_[2],u[0]-bak_[0]))
            if u@bak_>kes_: continue
            a,r,c=LL[g.integers(len(LL))]; e1=norm(np.cross(u,(.3,.5,.8))); e2=np.cross(u,e1); t=g.uniform(0,6.28); F=np.stack([np.cos(t)*e1+np.sin(t)*e2,-np.sin(t)*e1+np.cos(t)*e2,u]); q=(a*(1,1,yn))@F+u*(RR+g.normal(0,1)); 
            k=1 if yn>0 else 1
            X.append(q);R.append(r);C.append(c*g.uniform(.93,1.05))
    X=np.concatenate(X);R=np.concatenate(R);C=np.concatenate(C); np.savez(f,x=X,r=R,c=C); return X,R,C
kx,kr,kc=kesecik(); KES=kure(kx,kr,kc)
KA=takim(); g=np.random.default_rng(8); ICI=[];DISI=[]
sicak=[(1.75,1.10,.75),(1.6,1.35,.75),(1.5,.95,1.1),(.95,1.3,1.4)]
for _ in range(60000):
    if len(ICI)>=110: break
    k=g.choice([0,1,3,4,4,8,8]); r=KA[k][1]*.78; p=g.normal(size=3); p=norm(p)*(RI-18-r)*g.random()**.4
    if RI-18-r>0 and all(np.linalg.norm(p-q[1])>.74*(r+q[2]) for q in ICI): ICI.append((k,p,r,donrast(g),sicak[g.integers(4)]))
if __name__=='__main__': print('kesecikteki protein',len(ICI))
for _ in range(4000):
    if len(DISI)>=46: break
    u=norm(g.normal(size=3)); 
    if u@BAK>.70 or u@np.array((.1,0,-1))>.93: continue
    k=g.choice([4,8,8,8]); r=KA[k][1]*.7
    if all(np.linalg.norm(u*(RO+r*.6)-q[1])>.9*(r+q[2]) for q in DISI): DISI.append((k,u*(RO+r*.55),r,donrast(g),[(.7,1.15,.95),(.95,.9,1.3),(1.2,1.0,.7)][g.integers(3)]))
# arka plan: 8 adımda tam bir desen boyu kayar, böylece görüntü kesintisiz döner
PER=ADIM*BOY; CEV=[]
for _ in range(60000):
    if len(CEV)>=72: break
    y=g.uniform(300,1300); p=np.array((g.uniform(0,PER),y,g.uniform(-60-y*.18,860+y*.2))); k=g.choice(len(KA),p=np.array([.14,.13,.12,.12,.14,.08,.05,.05,.07,.10])); r=KA[k][1]*.8
    if abs(p[1]-560)<130+r and abs(p[2]+150)<130+r: continue
    if abs(p[1]-900)<130+r and abs(p[2]-430)<130+r: continue
    if all(np.linalg.norm(p-q[1]-np.array((s_*PER,0,0)))>.85*(r+q[2]) for q in CEV for s_ in(-1,0,1)): CEV.append((k,p,r,donrast(g),g.normal(size=3),g.uniform(0,6.28,3),g.integers(1,3,3)))
B0=boru(0,-11,12); ARKA=[(boru(.5,-16,17),(0,560,-150)),(boru(1.1,-20,21),(0,900,430))]
hx=hc[0]
def kare(t,ss=2,w=1440,h=792,**kw):
    c=t/T*ADIM; n=int(np.floor(c)); f=c-n; e=float(yum(f/.62)); kam=BOY*(n+e); l=[]
    kay=kam%BOY
    for R,p in B0:
        if (R@np.array((0,0,1)))[2]<-.75: continue
        l.append(orn(DIM,R,p+np.array((-kay,0,0))))
    for bo,o in ARKA:
        for R,p in bo:
            if (R@np.array((0,0,1)))[1]>.62: continue
            l.append(orn(DIM,R,p+np.array(o)+np.array((-kay,0,0))))
    # başlar: n+1. yuvadaki tutunur, n. yuvadaki kalkıp n+2'ye gider
    ayak=[]
    for k in(0,1):
        yer_=n+1 if (n+1)%2==k else n; dur=(yer_==n+1); 
        p=hc+np.array((BOY*(yer_-.5)-kam-hx+0,0,0)); R=np.eye(3)
        if not dur: s_=np.sin(np.pi*e); p=p+np.array((2*BOY*e,-30*s_,34*s_)); R=eks((0,1,0),-.5*s_)@eks((0,0,1),.35*s_)
        ayak.append((p,R)); l.append(orn(BAS[k],R,p))
    a=2*np.pi*t/T; J=np.array((6+3*np.sin(2*np.pi*f),-6,hc[2]+52+3*np.cos(2*np.pi*f)))
    for k in(0,1): p,R=ayak[k]; l+=bag(k,p+R@BAG,J+np.array((0,4*(1 if k else -1),0)))
    VM=np.array((-34+7*np.sin(a+.5)+3*np.sin(2*np.pi*f),36,hc[2]+52+128+RO+5*np.cos(a)+2.5*np.cos(2*np.pi*f+.5))); VR=eks((0,1,0),.10*np.sin(a))@eks((1,0,0),.07*np.cos(a)); alt=VM+VR@np.array((22,-34,-RO+7))
    sap([J,J+np.array((2,0,48)),alt+np.array((6,-6,-46)),alt]); l.append(orn(SAP))
    l.append(orn(KES,VR,VM))
    for k,p,r,R,rn in ICI: l.append(orn(KA[k][0],VR@eks((0,0,1),.12*np.sin(a+r))@R,VM+VR@(p+4*np.sin(a+np.array((r,2*r,3*r)))),renk=rn))
    for k,p,r,R,rn in DISI: l.append(orn(KA[k][0],VR@R,VM+VR@p,renk=rn))
    for k,p,r,R,ex,fa,ks in CEV:
        o=np.array([np.sin(a*ks[i]+fa[i]) for i in range(3)])*8
        for s_ in range(-3,4):
            x=p[0]-kam+s_*PER
            if abs(x)>(1420+p[1])*.5+90: continue
            l.append(orn(KA[k][0],eks(ex,.22*np.sin(a+fa[0]))@R,np.array((x,p[1],p[2]))+o))
    goz=(75+45*np.sin(a),-1440,462+20*np.cos(a)); he=(-28,0,416)      # kesecik bütünüyle görünür
    P_=dict(z0=1300,zl=520,gr=560,gs=2688,gm=(0,20,390),vb=540,vm=(0,60,390),vn=184,lc=(2.05,1.93,1.74),L=norm((-.40,-.92,.52)),Lr=norm((.85,.3,.1)),sis=(.036,.085,.125),sis2=(.007,.016,.032),odak=1415,aci=52,cocmax=15,spec=.4,vao_g=1.05,sss=.45); P_.update(kw)
    img,kt=cek(l,goz,he,50,ss=ss,w=w,h=h,**P_); return img,kt
if __name__=='__main__':
    import time
    for t in [float(a) for a in sys.argv[1:]]:
        s=time.time(); img,k=kare(t); print(t,round(time.time()-s,2),'sn'); kaydet(f's2_{t}.png',img)
