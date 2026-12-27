# 8. haftadan doğuma: bebek sahneleri
from govde import *
import sys,time
KAT=3; BM,BQ=bolme(QUAD,NB,KAT); BT=ucgen(BQ).astype(np.int32)
KORDUGUM=[(.02,1.0)]
def Rx(a): return eksen(np.array((1.,0,0)),a)
def Ry(a): return eksen(np.array((0,1.,0)),a)
def Rz(a): return eksen(np.array((0,0,1.)),a)
_B0=bebek()[:NB]; _y=_B0[:,1]; _i=np.where((abs(_B0[:,0])<.03)&(abs(_y-(_y.min()+.478*np.ptp(_y)))<.12)&(_B0[:,2]>_B0[:,2].mean()))[0]; GOBEK=_i[np.argmin(abs(_y[_i]-(_y.min()+.478*np.ptp(_y))))]
class Bebek:
    def __init__(s,ay,boy=100,yon=(-62,0),tohum=3,renk=(.88,.60,.52),kirmizi=.5,damarli=.5,mumsu=.0,kiris=.0,sac=0,goz=None,dm=14,goz_acik=0,**k):
        s.k=dict(ay); s.dm=dm; v,p,o=cenin(**ay); s.v,s.p,s.o=v,p,o; y,nok=durus(v,p,o,dm); a=cev(BM@y); m=(a.max(0)+a.min(0))/2; s.S=boy/np.ptp(a,0).max(); s.m=m; s.nok=nok
        d=cev(BM@v[:NB]); s.D=d; g=lambda ol,kat,t: gurultu(d,ol,kat,tohum+t)                     # renk ve kabartı dinlenme duruşundaki yere bağlı: deriyle taşınır
        c=np.tile(np.array(renk,float),(len(d),1)); c*=(1+.05*g(.5,3,1)+.035*g(.12,2,2)+.02*g(.03,2,3))[:,None]
        # kan toplanan yerler: yanak, burun, kulak, parmak, diz, topuk
        kiz=np.clip(.35+.55*g(.35,2,9),0,1)*.5
        for b,r,w in (('head',.0,.0),('foot.L',.35,.8),('foot.R',.35,.8),('lowerleg01.L',.28,.7),('lowerleg01.R',.28,.7),('lowerarm01.L',.25,.6),('lowerarm01.R',.25,.6),('finger3-1.L',.45,.9),('finger3-1.R',.45,.9)):
            if r: q=cev(v[EKL[KEM[b]['head']]].mean(0)[None])[0]; kiz=np.maximum(kiz,w*np.exp(-((d-q)**2).sum(1)/r**2))
        ag_=cev(v[EKL['oris05____head'] if 'oris05____head' in EKL else EKL[KEM['oris05']['head']]].mean(0)[None])[0]; s.agiz=ag_; kiz=np.maximum(kiz,1.1*np.exp(-(((d-ag_)*(1,.8,1.9))**2).sum(1)/.13**2)); kiz=np.maximum(kiz,.55*np.exp(-((d-ag_-(0,0,.2))**2).sum(1)/.12**2))
        for x in(-1,1): kiz=np.maximum(kiz,.6*np.exp(-((d-ag_-(x*.33,.12,.12))**2).sum(1)/.2**2))
        c=c*(1-kirmizi*kiz[:,None]*np.array((.10,.42,.40)))
        if damarli: dv=damar(d,.42,tohum+20,.038)*np.clip(.55+.8*g(.9,1,30),0,1)*(1-.8*np.exp(-(((d-ag_-(0,.1,.25))/(.75,.6,.55))**2).sum(1))); c=c*(1-damarli*dv[:,None]*np.array((.42,.40,.16)))
        if sac:                                              # ince saç: başın üstünde tarama izli koyuluk
            h=cev(v[EKL[KEM['head']['head']]].mean(0)[None])[0]; u=d-ag_; teta=np.arctan2(d[:,0],-(d[:,1]-h[1]-.1)); ust=np.clip((u[:,2]+.62*np.clip(d[:,1]-ag_[1]-.1,0,1.1)-.98+.10*gurultu(d,.12,2,tohum+61))*3.2,0,1)*np.clip((d[:,2]-h[2]-.05)*5,0,1)*(1-np.exp(-(((abs(d[:,0])-.62)/.2)**2+((u[:,2]-.42)/.26)**2+((d[:,1]-h[1]+.05)/.26)**2))); 
            tel=gurultu(np.stack([d[:,0]*1.0,(d[:,1]+d[:,2])*.10,(d[:,1]-d[:,2])*.9],1),.035,2,tohum+60)*.5+.5; w=np.clip(ust*(.55+.65*tel),0,1)*sac; c=c*(1-w[:,None]*np.array((.60,.68,.72)))
            for x in(-1,1): kas=np.exp(-((u[:,0]-x*.235)/.13)**2-((u[:,2]-.50+.35*(abs(u[:,0])-.235)**2*4)/.022)**2)*(d[:,1]<h[1]); c=c*(1-.55*sac*(kas*(.6+.5*tel))[:,None]*np.array((.6,.68,.72)))
        if mumsu: w=np.clip((g(.30,4,40)-.05)*1.2,0,1)*mumsu*np.clip(1-3*(d[:,2]>d[:,2].max()-.9),0,1); c=c*(1-w[:,None])+w[:,None]*np.array((.97,.92,.86))
        s.kab=(kiris*(.0050*g(.16,2,50)+.0020*g(.05,2,51))+.0005*g(.02,2,52)); s.c=np.clip(c,0,1)
        a,n=s.nokta(y); s.id=ag(a,n,s.c,BT); s.goz=None
        if goz:                                              # göz küresi: iris ve göz bebeği, ıslak parlaklık
            s.goz=[]; vk,tk=kure_ag(4)
            for y_,a0 in(('L',14598),('R',14670)):
                e=v[a0:a0+72]; r=np.ptp(e,0).max()/2*.985; ay_=np.arccos(np.clip(vk[:,2],-1,1)); cg=np.tile((.93,.89,.87),(len(vk),1)); i_=np.clip((.50-ay_)*22,0,1)[:,None]; cg=cg*(1-i_)+i_*np.array((.34,.33,.40)); p_=np.clip((.22-ay_)*24,0,1)[:,None]; cg=cg*(1-p_)+p_*.03; s.goz.append((y_,e.mean(0),r,ag(vk*r,vk,cg,tk)))
        s.R=Ry(yon[1])@Rz(yon[0])
    def nokta(s,y):
        a=cev(BM@y); n=nrm(a,BT)
        a=a+n*s.kab[:,None]; n=nrm(a,BT); return (a-s.m)*s.S,n
    def poz(s,p2,kor=lambda v:v,kapa=0,yumruk=None):
        p=dict(s.p); p.update(p2); s.vv=s.v+kapa*(uygula(V0,KAPALI)-V0) if kapa else s.v
        if yumruk is not None:
            for k in list(p):
                if k.startswith('finger') and p[k][0]=='k' and k.count('.')==0: p[k]=('k',p[k][1]*yumruk)
        y,nok=durus(s.vv,p,s.o,s.dm); y=kor(y); s.nok=nok; a,n=s.nokta(y); s.a=a; agdegis(s.id,a,n); return y
    def gobek(s,y):
        n=cev(normal(y,QUAD)[GOBEK][None])[0]; return s.yer(y[GOBEK]),s.R@n
    def yer(s,p): return s.R@((cev(np.asarray(p,float)[None])[0]-s.m)*s.S)
    def orn(s,**k): return orn(s.id,s.R,(0,0,0),**k)
    def gozler(s):
        l=[]; C=np.array([[1,0,0],[0,0,-1],[0,1,0]],float)
        for y_,m_,r,i in s.goz or []:
            p=s.nok('head',p=m_[None])[0]; q=s.nok('head',p=(m_+(0,0,1))[None])[0]-p; o_=np.linalg.norm(q); up=s.nok('head',p=(m_+(0,1,0))[None])[0]-p; M=np.stack([np.cross(up,q)/o_**2,up/o_,q/o_],1); l.append(orn(i,s.R@C@M,s.yer(p),s=s.S*o_))
        return l
def kese(rx,ry,rz,tohum=5,ol=70,gen=.03,n=6,renk=(1,.78,.62),dolc=30):          # amniyon kesesi: damarlı ince zar
    v,t=kure_ag(n); p=v*(rx,ry,rz); p=p+v*(gurultu(p,ol,3,tohum)*gen*rx)[:,None]; nn=nrm(p,t.astype(np.int32)); c=np.tile(np.array(renk,float),(len(v),1)); d=damar(p,dolc,tohum+3,.028); c=c*(1-d[:,None]*np.array((.10,.62,.62))); return ag(p,nn,c,t,em=np.clip(d*.9,0,1))
def duvar(R,mer=(0,0,0),tohum=2,renk=(.62,.20,.17)):                          # geride, bulanık rahim iç yüzeyi
    v,t=kure_ag(6); p=v*R; h=gurultu(p,R*.35,4,tohum); p=p+v*(h*R*.05)[:,None]; d=damar(p,R*.3,tohum+5,.05); c=np.tile(np.array(renk,float),(len(v),1))*(1+.25*h[:,None]); c=c*(1-d[:,None]*np.array((.35,.65,.55))); return ag(p+np.array(mer),-nrm(p,t.astype(np.int32)),np.clip(c,0,1),t)
def kordon(yol,r,tohum=1,kiv=.30,ten=None):
    p=catmull(yol,260); v,t,fa,s=boru(p,r*(1+.05*np.sin(np.arange(260)*.31)),36,kiv/r,.13,3); c=np.tile(np.array((.93,.80,.76)),(len(v),1)); d1=np.clip(np.cos(3*fa),0,1)**2; u=np.clip(np.cos(fa),0,1)**1.5; w=np.clip(-np.cos(fa+.9),0,1)**2; c=c*(1-u[:,None]*np.array((.42,.50,.20)))*(1-.55*w[:,None]*np.array((.12,.62,.60))); c*=(1+.05*gurultu(v,r*.7,2,tohum))[:,None]
    if ten is not None: c=.35*c+.65*np.array(ten)*(1+.08*gurultu(v,r,2,tohum))[:,None]
    return ag(v,nrm(v,t.astype(np.int32)),np.clip(c,0,1),t)
def parcacik(n,kutu,tohum=6,r=(.15,.5)):
    g=np.random.default_rng(tohum); return kure(g.uniform(-1,1,(n,3))*kutu,g.uniform(*r,n)*g.random(n)**.5,np.tile((1.,.86,.74),(n,1)))
ISIK=dict(L=norm((-.45,-.62,.70)),Lr=norm((.55,.72,.30)),lc=(1.25,.98,.80),gok=(.40,.20,.17),yer=(.17,.055,.05),sis=(.13,.026,.022),sis2=(.012,.003,.006),sss=.95,sssr=(14,4.0,2.6),spec=.42,vao_g=.95,ao_r=5,ao_g=.9,kesk=4.5)
def kisik(b,g=.55):
    h,w=b[:2]; y,x=np.mgrid[0:h,0:w]; r=((x/w-.56)/.62)**2+((y/h-.48)/.66)**2; return (1-g*np.clip(r-.25,0,1))[...,None].astype(np.float32)
def goster(B,ad,kes=(92,84,76),kes_m=(0,0,0),yol=(),kr=2.6,goz=(18,-300,22),he=(-22,0,0),fov=40,d_renk=(.36,.105,.095),R=420,n=260,poz=None,**k):
    y=B.poz(poz or {}); g,gn=B.gobek(y); K=kese(*kes); D=duvar(R,renk=d_renk); P=parcacik(n,(230,1,140),r=(.12,.32)); l=[B.orn(),*B.gozler(),orn(D,bayrak=6),orn(P,bayrak=2)]
    if len(yol): l.append(orn(kordon([g-gn*1.5,g+gn*4]+[tuple(q) for q in yol],kr)))
    I=dict(ISIK); I.update(k); uz=float(np.linalg.norm(np.subtract(goz,he)))
    img,kt=cek(l,goz,he,fov,**{**dict(ss=2,gr=130,vb=110,vn=160,z0=uz+30,zl=260,odak=uz-25,aci=30,cocmax=18),**I}); img*=kisik(img.shape); img=zar(img,kt,[orn(K,t=kes_m)],renk=(.85,.42,.32),taban=.02,us=3.4,parlak=.05); 
    if ad: kaydet(ad,img)
    return img

KOR=[(-40,-30,-40),(-62,-10,-62),(-10,10,-74),(50,20,-66),(96,30,-30)]
def asama(a):
    if a==8: return Bebek(dict(kafa=1.72,kol=.74,bacak=.56,kilo='min',egik=1.0,ekk=[(q,w*(.4 if 'ear' not in q else 1)) for q,w in YUZ]+iki('eyes/*-eye-scale-incr',.9)+iki('eyes/*-eye-trans-out',.8)+iki('ears/*-ear-trans-down',.8)+[('stomach/stomach-pregnant-incr',.5),('head/head-scale-vert-decr',.35),('nose/nose-scale-depth-decr',.5)]),yon=(-60,24),renk=(.92,.50,.42),kirmizi=.6,damarli=.8,kiris=.6,tohum=11)
    if a==12: return Bebek(dict(kafa=1.56,kol=.84,bacak=.68,kilo='min',ekk=YUZ+iki('eyes/*-eye-scale-incr',.4),poz_ek={'upperarm01.L':('y',(.45,-.55,.70)),'lowerarm01.L':('y',(-.15,.55,.80)),'lowerleg01.R':('y',(-.05,-.70,.62))}),yon=(-58,34),renk=(.91,.54,.46),kirmizi=.8,damarli=.75,kiris=.5,tohum=7)
    if a==20: return Bebek(dict(kafa=1.34,kol=.92,bacak=.80,kilo='min',ekk=YUZ,poz_ek={'lowerleg01.L':('y',(-.34,-.80,.05)),'upperleg01.L':('y',(.20,.72,.66))}),yon=(-58,30),renk=(.91,.57,.49),kirmizi=.8,damarli=.5,kiris=1,sac=.2)
    if a==28: return Bebek(dict(kafa=1.27,kol=.92,bacak=.82,kilo='min',kapali=.0,ekk=YUZ+[('mouth/mouth-angles-up',.45)]+iki('eyes/*-eye-scale-incr',.35),poz_ek={'lowerarm01.L':('y',(-.40,.05,.90)),'wrist.L':('y',(-.5,.4,.6)),'upperarm01.L':('y',(.34,-.86,.36))}),yon=(-46,20),renk=(.93,.61,.53),kirmizi=.7,damarli=.2,kiris=.35,sac=.6,mumsu=.12,goz=1)
    if a==38: return Bebek(dict(kafa=1.10,kol=.96,bacak=.90,kilo='max',ekk=YUZ+iki('cheek/*-cheek-volume-incr',.4)),yon=(-52,20),renk=(.94,.61,.53),kirmizi=.8,damarli=.06,kiris=.15,sac=1.0,mumsu=.15)
if __name__=='__main__':
    r=[]
    for a in [int(x) for x in sys.argv[1:]] or (8,12,20,28,38):
        B=asama(a); r.append(ton(goster(B,None,yol=KOR,w=960,h=528))[...,::-1])
    if len(r)%2: r.append(r[0]*0)
    cv2.imwrite('c1.png',np.vstack([np.hstack(r[i:i+2]) for i in range(0,len(r),2)]))
