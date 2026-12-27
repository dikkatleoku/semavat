# ilk günler: döllenme (1 birim = 1 mikrometre; yumurta 110, sperm 55 mikrometre), bölünme, rahme tutunma
from embriyo import *
ISIK2={**ISIK,'gok':(.42,.24,.26),'yer':(.18,.08,.09),'sis':(.115,.030,.040),'sis2':(.010,.004,.010),'sssr':(16,6,4.5),'sss':1.0}
def fib(n):
    i=np.arange(n)+.5; z=1-2*i/n; f=i*2.399963; r=np.sqrt(1-z*z); return np.stack([r*np.cos(f),r*np.sin(f),z],1)
# ------------------------------------------------------------ 1. sperm
_hv,_ht=kure_ag(2); _NT=46; _NC=7
def _sperm_ag():
    t=[_ht]; n0=len(_hv); i=np.arange(_NT-1)[:,None]*_NC+np.arange(_NC)[None]+n0; j=np.arange(_NT-1)[:,None]*_NC+(np.arange(_NC)[None]+1)%_NC+n0; q=np.stack([i,j,j+_NC,i+_NC],-1).reshape(-1,4); return np.vstack([_ht,ucgen(q)]).astype(np.int32),n0+_NT*_NC
ST,SN=_sperm_ag()
def sperm(p,yon,ust,faz,gen=1.0,olc=1.0):             # p: başın ucu; kuyruk ilerleyen dalgayla çırpar
    e=norm(yon); u=norm(np.asarray(ust,float)-e*np.dot(ust,e)); w=np.cross(e,u); F=np.stack([e,u,w])
    s=np.linspace(0,1,_NT); L=50.; amp=(.6+7.5*s**1.1)*gen; ph=faz-s*2*np.pi*1.45; y=amp*np.sin(ph); z=.28*amp*np.cos(ph); x=-4.6-s*L; y=y-y[0];z=z-z[0]
    yol=np.stack([x,y,z],1); t=np.gradient(yol,axis=0); t/=np.linalg.norm(t,axis=1)[:,None]; a=np.cross(t,(0,0,1.)); a/=np.linalg.norm(a,axis=1)[:,None]; b=np.cross(t,a); r=np.where(s<.14,.72,.72-.50*(s-.14)/.86); th=np.arange(_NC)*2*np.pi/_NC
    k=(yol[:,None]+r[:,None,None]*(np.cos(th)[None,:,None]*a[:,None]+np.sin(th)[None,:,None]*b[:,None])).reshape(-1,3)
    yaw=.10*np.sin(faz+.4)*gen; h=_hv*(2.6,1.65,.95); h[:,1]*=1-.14*_hv[:,0]; h=h+(-2.6,0,0); h=np.stack([h[:,0]*np.cos(yaw)-h[:,1]*np.sin(yaw),h[:,0]*np.sin(yaw)+h[:,1]*np.cos(yaw),h[:,2]],1); return (np.vstack([h,k])*olc)@F+p
class Dollenme:
    T=5.0
    def __init__(s):
        g=np.random.default_rng(12); s.R=55; v,t=kure_ag(6); h=gurultu(v*55,9,3,3)*.55+gurultu(v*55,2.2,2,4)*.22; p=v*(55+h)[:,None]; c=np.tile((.96,.72,.52),(len(v),1))*(1+.10*gurultu(v*55,14,3,8)+.08*gurultu(v*55,2.0,2,9))[:,None]; s.yum=ag(p,nrm(p,t.astype(np.int32)),np.clip(c,0,1),t.astype(np.int32))
        p=v*(66+.5*gurultu(v*66,8,2,5))[:,None]; s.zona=ag(p,nrm(p,t.astype(np.int32)),np.tile((1.,.86,.72),(len(v),1)),t.astype(np.int32),em=np.clip(.10+.12*gurultu(v*66,3,2,6),0,1))
        # çevredeki besleyici hücreler: yumurtanın arkasını ve yanlarını sarar, önü açık
        x=[];r=[];c=[]
        for q in fib(520):
            q=norm(q+g.normal(0,.03,3)); on=q@norm((-.25,-1,.18))
            if on>.12+.10*g.random(): continue
            rr=g.uniform(5.2,7.4); x.append(q*(66+rr*.8+g.uniform(0,9)*(g.random()<.5)));r.append(rr);c.append(np.array((.95,.60,.55))*g.uniform(.82,1.08))
        s.hv,s.ht=kure_ag(3); X=np.array(x);R_=np.array(r); V=[];Tt=[];Cc=[]
        for i in range(len(X)): h=1+.07*gurultu(s.hv*3+i*7,1.4,2,7); V.append(X[i]+s.hv*(h*R_[i])[:,None]*(1,1,.92));Tt.append(s.ht+i*len(s.hv));Cc.append(np.tile(c[i],(len(s.hv),1)))
        V=np.vstack(V);Tt=np.vstack(Tt).astype(np.int32); s.cev=ag(V,nrm(V,Tt),np.clip(np.vstack(Cc),0,1),Tt)
        s.yap=[]; on=norm((-.72,-.62,.32)); s.yap.append((on*60.5,-on,(0,0,1),0.,1,1.))                                 # içeri giren sperm
        n=0
        while n<26:
            q=norm(g.normal(size=3)); 
            if q[1]>-.05 or q@on>.93: continue
            s.yap.append((q*67.5,norm(-q+g.normal(0,.28,3)),g.normal(size=3),g.uniform(0,6.28),1,g.uniform(.8,1.1))); n+=1
        s.yol=[]                                              # yanından geçenler: aynı yolda eşit aralıkla dizili, döngüde biri ötekinin yerine gelir
        while len(s.yol)<17:
            a=np.array((-190,g.uniform(-110,60),g.uniform(-95,95))); b=np.array((g.uniform(120,200),g.uniform(-120,90),g.uniform(-90,90))); m=(b-a); d=np.linalg.norm(np.cross(a,b)/np.linalg.norm(m)); 
            if d<78: continue
            s.yol.append((a,b,g.normal(size=3),g.uniform(0,6.28),g.uniform(0,1),int(g.integers(9,13)),g.uniform(.85,1.05)))
        s.n=len(s.yap)+len(s.yol)*4; T_=np.vstack([ST+i*SN for i in range(s.n)]); s.TT=T_.astype(np.int32); v=s.spermler(0); c=np.tile((.80,.78,.84),(len(v),1)); s.sp=ag(v,nrm(v,s.TT),c,s.TT); s.D=duvar(520,tohum=5,renk=(.40,.13,.15)); s.par=parcacik(120,(260,1,160),r=(.15,.5))
    def spermler(s,t):
        w=2*np.pi*t/s.T; V=[]
        for i,(p,e,u,f,k,o) in enumerate(s.yap): 
            q=p+e*(1.0*np.sin(2*w+f)) if i else p-e*(-3.0+0*w); V.append(sperm(q,e+.05*np.cross(e,norm(u))*np.sin(w+f),u,w*(9+i%3)+f,.75 if i else .9,1.0))
        for a,b,u,f,o,k,ol in s.yol:
            m=b-a; L=np.linalg.norm(m); e=m/L; ara=L/4*1.15
            for j in range(4): x=(j+(t/s.T+o)%1.0)*ara if False else ((j+o)*ara+ara*t/s.T); x=x; V.append(sperm(a+e*x+norm(np.cross(e,u))*3*np.sin(x*.05+f),e+.10*np.cross(e,norm(u))*np.cos(x*.05+f),u,w*k+f+x*0,.9,ol))
        return np.vstack(V)
    def kare(s,t,w=1440,h=792,ss=2):
        a=2*np.pi*t/s.T; v=s.spermler(t); agdegis(s.sp,v,nrm(v,s.TT)); goz=(30+14*np.sin(a),-330,26+6*np.cos(a)); he=(-26,0,0)
        img,kt=cek([orn(s.yum,Rz(5*np.sin(a))),orn(s.cev,Rz(2*np.sin(a))),orn(s.sp),orn(s.D,bayrak=6)],goz,he,45,ss=ss,w=w,h=h,gr=110,vb=100,vn=160,z0=350,zl=260,odak=262,aci=22,cocmax=16,**{**ISIK2,'ao_r':5})
        img*=kisik(img.shape); return zar(img,kt,[orn(s.zona)],renk=(.95,.70,.55),taban=.07,us=2.4,parlak=.10),kt
    def nokta(s): return dict(yumurta=(36,-40,-24),sperm=s.yap[0][0]-np.array((3,2,0)))
# ------------------------------------------------------------ 2. bölünme
class Bolunme:
    T=9.0
    def __init__(s):
        v,t=kure_ag(6); p=v*(66+.4*gurultu(v*66,8,2,5))[:,None]; s.zona=ag(p,nrm(p,t.astype(np.int32)),np.tile((1.,.86,.72),(len(v),1)),t.astype(np.int32),em=np.clip(.10+.12*gurultu(v*66,3,2,6),0,1)); s.D=duvar(520,tohum=5,renk=(.40,.13,.15)); s.par=parcacik(120,(260,1,160),r=(.15,.5))
        g=np.random.default_rng(5); s.zam=[.9,2.6,4.2,5.7]; s.R0=51.
        # her bölünmede kardeş hücreler ayrılır; hücreler birbirini iterek yerleşir (önceden benzetilir, 60 kare/sn)
        FPS=30; N=int(s.T*FPS); P=np.zeros((1,3)); s.kayit=[]; kus=0; ay=[]; anne=np.array([0]); ek=[norm((1,.25,.25)),None,None,None]; tb=-9
        for f in range(N):
            tt=f/FPS
            if kus<4 and tt>=s.zam[kus]:
                Q=[];an=[]
                for i,p in enumerate(P):
                    if kus==0: e=ek[0]
                    else:
                        e=norm(g.normal(size=3)); e=norm(e-.75*norm(p+1e-6)*(e@norm(p+1e-6)))
                        if kus==1: e=(norm((-.25,.2,1)),norm((.1,1,.25)))[i]
                    Q+=[p+e*1.5,p-e*1.5]; an+=[i,i]
                P=np.array(Q); anne=np.array(an); kus+=1; tb=tt
            r=s.R0*.985**(kus>0)/len(P)**(1/3)*(1. if kus==0 else 1.02); u=float(yum1((tt-tb)/.95)) if kus else 1.
            for _ in range(6):                                 # itme ve zarın içinde kalma
                if len(P)>1:
                    d=P[:,None]-P[None]; m=np.linalg.norm(d,axis=2)+np.eye(len(P))*1e3; kard=(anne[:,None]==anne[None])&~np.eye(len(P),dtype=bool); hed=np.where(kard,2*r*(.10+.80*u),2*r*.88); it=np.clip(hed-m,0,None); P=P+(d/m[...,None]*(it*.16)[...,None]).sum(1)
                    mm=np.linalg.norm(P,axis=1); lim=62.5-r; P=np.where((mm>lim)[:,None],P/mm[:,None]*lim,P); P=P-.02*P.mean(0)-.004*P
            s.kayit.append((P.copy(),r,anne.copy(),u,kus))
        s.id=None
    def ag_(s,f,h=1.35):
        P,r,an,u,k=s.kayit[f]; X=np.arange(-64,64+h,h); kk=max(1.5,r*.8*(1-u)**1.3); a=_hucre(X,P,r*(1+(.26*(1-u) if k else 0))-(kk/4*(1-u)**.7 if k else 0),an.astype(np.int64),kk); v,t,_,_=marching_cubes(a,0); v=v*h-64; t=t[:,::-1].astype(np.int32)
        d=np.linalg.norm(v[:,None]-P[None],axis=2); i=d.argmin(1); q=v-P[i]+i[:,None]*31.7+k*77; an_=np.array([P[an==an[j]].mean(0) for j in range(len(P))]); q0=v-an_[i]+an[i][:,None]*31.7+(k-1)*77; G=(lambda o,kt,sd: gurultu(q,o,kt,sd) if (u>=1 or not k) else ((1-u)*gurultu(q0,o,kt,sd)+u*gurultu(q,o,kt,sd))*(1+.35*np.sin(np.pi*u))); n=nrm(v,t); s2=np.sort(d,1); yk=1-np.exp(-((s2[:,1]-s2[:,0])/5.)**2) if len(P)>1 else 1.; v=v+n*(yk*(.45*G(7,2,3)+.16*G(2.2,2,4)))[:,None]; n=nrm(v,t); c=np.tile((.96,.72,.54),(len(v),1))*(1+.09*G(13,2,8)+.07*G(2.0,2,9)+.05*np.sin(i*2.4)*min(1,k/2)*(u if k==2 else 1))[:,None]
        s2=np.sort(d,1); 
        if len(P)>1: c=c*(1-.35*np.exp(-((s2[:,1]-s2[:,0])/3.2)**2)*(u if k else 1))[:,None]*np.array((1,.96,.93))
        return v,n,np.clip(c,0,1),t
    def kare(s,t,w=1440,h=792,ss=2,ince=1.05):
        f=min(int(round(t*30)),len(s.kayit)-1); a=2*np.pi*t/s.T; o=ag(*(lambda z:(z[0],z[1],z[2],z[3]))(s.ag_(f,ince))); goz=(30+14*np.sin(a),-330,40+6*np.cos(a)); he=(-26,0,0); R=Rz(16*np.sin(a))
        img,kt=cek([orn(o,R),orn(s.D,bayrak=6)],goz,he,37,ss=ss,w=w,h=h,gr=100,vb=90,vn=170,z0=350,zl=260,odak=280,aci=22,cocmax=16,**{**ISIK2,'ao_r':6}); L.geri(1)
        img*=kisik(img.shape); return zar(img,kt,[orn(s.zona,R)],renk=(.95,.70,.55),taban=.07,us=2.4,parlak=.10),kt
    def nokta(s): return {}
def yum1(u): u=np.clip(u,0,1); return u*u*(3-2*u)
@nb.njit(parallel=True,fastmath=True,cache=True)
def _hucre(X,P,r,an,k):
    n=len(X); o=np.empty((n,n,n),np.float32); m=len(P)
    for i in nb.prange(n):
        for j in range(n):
            for l in range(n):
                b=1e9
                for a in range(m):
                    d=((X[i]-P[a,0])**2+(X[j]-P[a,1])**2+(X[l]-P[a,2])**2)**.5-r
                    for c in range(a):
                        if an[c]==an[a]:
                            e=((X[i]-P[c,0])**2+(X[j]-P[c,1])**2+(X[l]-P[c,2])**2)**.5-r; h=max(k-abs(d-e),0.)/k; d=min(d,e)-h*h*k*.25
                    b=min(b,d)
                o[i,j,l]=b
    return o
# ------------------------------------------------------------ 3. rahme tutunma
class Tutunma:
    T=6.0
    def __init__(s):
        g=np.random.default_rng(9); s.BR=62; s.bm=np.array((10,-6,26.)); f=fib(92); f=np.array([norm(q+g.normal(0,.05,3)) for q in f]); v,t=kure_ag(6); t=t.astype(np.int32); d=v@f.T; s2=np.sort(d,1); ac=np.arccos(np.clip(s2[:,-1],-1,1)); ac2=np.arccos(np.clip(s2[:,-2],-1,1)); kab=1-np.exp(-((ac2-ac)/.075)**2); h=3.4*np.clip(1-(ac/.23)**2,0,1)*.9+1.2*kab
        p=v*(s.BR-3+h+.35*gurultu(v*60,3,2,3))[:,None]*(1,1,.95); cek_=np.exp(-(ac/.075)**2); s.tro=ag(p,nrm(p,t),np.clip(np.tile((.98,.76,.62),(len(v),1))*(1-.35*cek_[:,None]*np.array((.3,.7,.5))),0,1),t,em=np.clip(.10+.62*cek_+.42*np.exp(-((ac2-ac)/.030)**2),0,1))
        X=np.arange(-52,53,1.3); P=[]                          # iç hücre kümesi: rahim duvarına bakan kutupta
        while len(P)<34:
            q=norm(g.normal(size=3)+np.array((.15,-.10,-1.0))*1.2)*g.uniform(26,46)
            if q[2]<-12 and np.linalg.norm(q)<47 and all(np.linalg.norm(q-z)>10.2 for z in P): P.append(q)
        P=np.array(P); a=_hucre(X,P,9.4,np.arange(len(P)),2.); vv,tt,_,_=marching_cubes(a,0); vv=vv*1.3-52; tt=tt[:,::-1].astype(np.int32); i=np.linalg.norm(vv[:,None]-P[None],axis=2).argmin(1); n=nrm(vv,tt); vv=vv+n*(.35*gurultu(vv+i[:,None]*9.1,4,2,1))[:,None]; s.ihk=ag(vv,nrm(vv,tt),np.clip(np.tile((.97,.55,.42),(len(vv),1))*(1+.10*np.sin(i*2.1)+.06*gurultu(vv,3,2,2))[:,None],0,1),tt)
        # rahim iç zarı: kadifemsi, hücreli, bez ağızlı yüzey; embriyonun çevresinde çöküp kenardan sarar
        n=620; x=np.linspace(-330,330,n); y=np.linspace(-190,430,n); Xx,Yy=np.meshgrid(x,y,indexing='ij'); q=np.stack([Xx.ravel(),Yy.ravel(),0*Xx.ravel()],1); rr=np.hypot(q[:,0]-s.bm[0],q[:,1]-s.bm[1])
        z=-30+15*gurultu(q,95,3,2)+3.0*gurultu(q,22,2,3); cuk=np.exp(-(rr/58)**4); ken=np.exp(-((rr-74)/17)**2); z=z*(1-cuk)*(1-.35*ken)+cuk*(-34)+ken*17
        bez=np.zeros(len(q))
        for _ in range(46):
            b=np.array((g.uniform(-320,320),g.uniform(-150,420)))
            if np.hypot(*(b-s.bm[:2]))<118: continue
            dd=np.hypot(q[:,0]-b[0],q[:,1]-b[1]); ro=g.uniform(8,14); z-=26*np.exp(-(dd/ro)**2.6); z+=3.4*np.exp(-((dd-ro*1.6)/(ro*.5))**2); bez=np.maximum(bez,np.exp(-(dd/(ro*.95))**2.4))
        from scipy.spatial import cKDTree
        gx,gy=np.meshgrid(np.arange(-340,341,6.6),np.arange(-200,441,6.6),indexing='ij'); no=np.stack([gx.ravel(),gy.ravel()],1)+g.uniform(-2.4,2.4,(gx.size,2)); dk,ix=cKDTree(no).query(q[:,:2],k=2); boy=np.random.default_rng(1).uniform(.5,1.2,len(no))[ix[:,0]]; z+=1.9*boy*np.clip(1-(dk[:,0]/4.3)**2,0,1)+.5*gurultu(q,2.6,2,6)
        q[:,2]=z; I=np.arange(n*n).reshape(n,n); qd=np.stack([I[:-1,:-1],I[1:,:-1],I[1:,1:],I[:-1,1:]],-1).reshape(-1,4); tt=ucgen(qd).astype(np.int32); dv=damar(q*(1,1,0),70,31,.05); c=np.tile((.93,.46,.42),(len(q),1))*(1+.13*gurultu(q,40,2,9)+.06*(boy-.8))[:,None]*(1-.55*bez[:,None])*(1-.45*dv[:,None]*np.array((.25,.75,.65)))*(1-.12*ken[:,None]*np.array((0,.6,.5))); s.end=ag(q,nrm(q,tt),np.clip(c,0,1),tt); s.par=parcacik(140,(260,1,160),r=(.15,.5)); s.D=duvar(900,tohum=5,renk=(.40,.13,.15))
    def kare(s,t,w=1440,h=792,ss=2):
        a=2*np.pi*t/s.T; b=s.bm+np.array((0,0,1.6*np.sin(a))); o=1+.012*np.sin(2*a); R=Rz(3*np.sin(a))@Ry(2*np.cos(a)); goz=(20+22*np.sin(a),-385,150+8*np.cos(a)); he=(-34,0,32)
        img,kt=cek([orn(s.ihk,R,b,s=o),orn(s.end),orn(s.D,bayrak=6)],goz,he,41,ss=ss,w=w,h=h,gr=330,gs=3072,gm=(0,80,0),vb=330,vm=(0,120,0),vn=190,z0=400,zl=330,odak=392,aci=24,cocmax=16,**{**ISIK2,'ao_r':7})
        img*=kisik(img.shape); return zar(img,kt,[orn(s.tro,R,b,s=o)],renk=(1.05,.70,.55),taban=.13,us=1.9,parlak=.12),kt
    def nokta(s): return dict(ic=s.bm+(4,-36,-22),dis=s.bm+(-44,-30,30),duvar=(-120,70,-14))
if __name__=='__main__':
    r=[]
    for S in(Dollenme,Tutunma): t=time.time(); q=S(); print(S.__name__,time.time()-t); t=time.time(); r.append(ton(q.kare(0,960,528)[0])[...,::-1]); print(time.time()-t)
    q=Bolunme()
    for z in(0.3,2.2,3.9,5.4,8.6): r.append(ton(q.kare(z,960,528)[0])[...,::-1])
    r.append(r[0]*0); cv2.imwrite('i1.png',np.vstack([np.hstack(r[i:i+2]) for i in range(0,len(r),2)]))
