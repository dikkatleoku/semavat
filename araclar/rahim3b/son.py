# bütün aşamalar: kare(t) → görüntü, kamera ; nokta(t): yazıların göstereceği yerler
from ilk import *
def sin(x): return float(np.sin(x))
class EmbSahne:
    def __init__(s,h):
        s.h=h; s.T=6.0; s.E=Embriyo(h); s.R0=Rz(-14)@Ry(8 if h==4 else 6)
        s.D=duvar(420,renk=(.36,.105,.095)); s.par=parcacik(160,(230,1,140),r=(.12,.32)); s.kes=kese(*((58,46,62) if h==4 else (66,54,72)),tohum=5,ol=60,gen=.02,dolc=26); v,t=kure_ag(5); t=t.astype(np.int32); r=25 if h==4 else 13; p=v*(r+.6*gurultu(v*r,9,3,3))[:,None]*(1,1,.92); d=damar(p,17 if h==4 else 9,41,.045); c=np.tile((.96,.74,.47),(len(v),1))*(1-.55*d[:,None]*np.array((.12,.72,.62)))*(1+.05*gurultu(p,3,2,5))[:,None]; s.ys=ag(p,nrm(p,t),np.clip(c,0,1),t); s.yp=np.array((-58,8,-46.) if h==4 else (-74,6,-52.))
        s.nab=[]
    def kare(s,t,w=1440,h=792,ss=2):
        a=2*np.pi*t/s.T; n=8 if s.h==4 else 12; f=(t/s.T*n)%1; nab=np.exp(-((f-.18)/.09)**2)+.45*np.exp(-((f-.48)/.10)**2); s.E.poz(nab,2.5*sin(a)); R=Rz(5*sin(a))@Ry(2*np.cos(a))@s.R0; b=np.array((0,0,1.5*sin(a))); s.R,s.b=R,b
        uc=R@np.array((-39,0,-20.) if s.h==4 else (-43,0,-26.))+b; yp=s.yp+np.array((1.5*np.cos(a),0,1.5*sin(a+1))); yon=norm(R@np.array((-1,0,0)))
        l=[orn(s.E.id,R,b),orn(s.D,bayrak=6),orn(s.ys,Rz(4*sin(a)),yp)]
        k1=kordon([uc-yon*5,uc,uc+yon*10+(0,2,-2),uc+np.array((-30,22,-14.)),uc+np.array((-62,55,-26.)),uc+np.array((-150,190,-40.))],5.0 if s.h==4 else 4.5,kiv=.10,ten=(.95,.60,.54)); k2=kordon([uc+yon*2,uc*.5+yp*.5+(0,-2,5),yp+norm(uc-yp)*(20 if s.h==4 else 10)],1.9 if s.h==4 else .9,kiv=.05,ten=(.97,.72,.52)); l+=[orn(k1),orn(k2)]
        goz=(-30+18*sin(a),-300,26+6*np.cos(a)); he=(-34,0,2) if s.h==4 else (-34,0,6); uz=305
        img,kt=cek(l,goz,he,43 if s.h==4 else 43,ss=ss,w=w,h=h,gr=120,vb=100,vn=170,z0=uz+30,zl=260,odak=uz-15,aci=22,cocmax=17,**{**ISIK,'ao_r':4,'sssr':(10,3.6,2.5)}); L.geri(2)
        img*=kisik(img.shape); s.yp_=yp; return zar(img,kt,[orn(s.kes,Rz(3*sin(a)),(4,0,6) if s.h==4 else (6,0,8))],renk=(.85,.45,.35),taban=.02,us=3.2,parlak=.02),kt
    def nokta(s):
        d=(dict(kalp=(-14,-13,6),kol=(17,-17,1),bel=(33,-5,-8),kese=None) if s.h==4 else dict(goz=(-31,-19,29),kulak=(-1,-15,25),el=(-10,-24,3),ayak=(-6,-21,-26))); return {k:(s.R@np.array(p,float)+s.b if p is not None else s.yp_+(0,-20,6)) for k,p in d.items()}
class Cenin:
    AY={8:dict(T=6.0,kes=(66,60,62),km=(6,0,2),fov=40),12:dict(T=6.0,kes=(76,68,70),km=(4,0,0),fov=40),20:dict(T=6.5,kes=(80,74,72),km=(2,0,0),fov=38),28:dict(T=7.0,kes=(84,76,72),km=(0,0,0),fov=39)}
    def __init__(s,h):
        s.h=h; s.B=asama(h); s.__dict__.update(s.AY[h]); s.K=kese(*s.kes,tohum=5+h); s.D=duvar(420,tohum=2+h,renk=(.36,.105,.095)); s.par=parcacik(200,(230,1,140),r=(.12,.32),tohum=h)
    def kare(s,t,w=1440,h=792,ss=2):
        a=2*np.pi*t/s.T; B=s.B; p={}; kapa=0; yum=1+.10*sin(a); dw=lambda c,g: np.exp(-(((t/s.T-c+.5)%1-.5)/g)**2)
        if s.h==8: p={'lowerarm01.L':('y',(-.46+.10*sin(a),.40+.12*sin(a),.80)),'lowerarm01.R':('y',(.46,.40+.14*sin(a+2),.80)),'lowerleg01.L':('y',(-.22,-.86,.10+.22*sin(a+1))),'head':(-14+2.5*sin(a),0,0)}
        if s.h==12:
            tk=dw(.30,.075)+.8*dw(.52,.07); yum=.95-.75*dw(.72,.11)+.12*sin(a); p={'lowerleg01.R':('y',(-.05,-.70+.55*tk,.40+.75*tk)),'upperleg01.R':('y',(-.26,.66-.30*tk,.72+.1*tk)),'lowerarm01.L':('y',(-.15,.55+.08*sin(a),.80)),'head':(-14+3*sin(a),0,0)}
        if s.h==20: q=.5-.5*np.cos(a); p={'lowerarm01.L':('y',(-.46-.05*q,.40+.16*q,.80-.12*q)),'lowerleg01.L':('y',(-.34,-.80,.05+.25*dw(.6,.12))),'head':(-14+3.5*q,2*sin(a),0),'lowerarm01.R':('y',(.46,.36+.10*sin(a+1),.80))}; yum=.9+.25*sin(a+.5)
        if s.h==28: kapa=min(1.,1.05*dw(.22,.022)+1.05*dw(.70,.022)+.95*dw(.755,.020)); p={'lowerarm01.L':('y',(-.40,.05+.07*sin(a),.90)),'head':(-14+2.5*sin(a),4*sin(a+1),0),'lowerleg01.R':('y',(.22,-.86,.10+.12*sin(a)))}; yum=.85+.25*sin(a+1)
        y=B.poz(p,kapa=kapa,yumruk=yum); R=Rz(4*sin(a))@Ry(3*sin(a+.8)); b=np.array((0,0,1.6*sin(a+.4))); R0=B.R; B.R=R@R0; g,gn=B.gobek(y); s.g=g+b
        yol=[g-gn*1.5,g+gn*(3 if s.h>8 else 5)]+[np.array(q,float)+(2.2*sin(a+i),0,1.5*sin(a+i*1.3)) for i,q in enumerate(KOR if s.h>8 else [(-44,-22,-34),(-58,0,-50),(-10,16,-62),(44,24,-54),(90,34,-24)])]; ko=kordon(yol,{8:2.2,12:2.4,20:2.7,28:3.0}[s.h])
        l=[B.orn(),orn(s.D,bayrak=6),orn(ko)]+B.gozler(); B.R=R0
        for o in l[:1]+l[3:]: o['m'][3]+=b[0];o['m'][7]+=b[1];o['m'][11]+=b[2]
        goz=(18+16*sin(a),-300,20+6*np.cos(a)); he=(-24,0,0); uz=303
        img,kt=cek(l,goz,he,s.fov,ss=ss,w=w,h=h,gr=130,vb=110,vn=170,z0=uz+30,zl=260,odak=uz-25,aci=26,cocmax=18,**ISIK); L.geri(1); img*=kisik(img.shape); s.kor=yol[3 if s.h==8 else 2]; s.el=R@R0@((cev(B.nok('finger3-1.L')[None])[0]-B.m)*B.S)+b
        return zar(img,kt,[orn(s.K,Rz(2.5*sin(a)),s.km)],renk=(.85,.42,.32),taban=.02,us=3.2,parlak=.02),kt
    def nokta(s): return dict(kordon=s.kor,el=s.el,kese=(-s.kes[0]*.86,0,-s.kes[2]*.45))
# ------------------------------------------------------------ doğuma hazır: rahmin kesiti
@nb.njit(parallel=True,fastmath=True,cache=True)
def _rahim(X,Y,Z,kes):
    d1=np.empty((len(X),len(Y),len(Z)),np.float32); d2=np.empty_like(d1)
    for i in nb.prange(len(X)):
        for j in range(len(Y)):
            for l in range(len(Z)):
                x=X[i];y=Y[j];z=Z[l]; m=((x/50.)**2+(y/45.)**2+((z-6)/60.)**2)**.5; m2=((x/2500.)**2+(y/2025.)**2+((z-6)/3600.)**2)**.5; e=m*(m-1)/(m2+1e-9)
                r=max(5.,27-(-46-z)*.95) if z<-46 else 27.; r=min(27.,r); c=(x*x+y*y)**.5-r; c=max(c,z+30); c=max(c,-92-z); k=14.; h=max(k-abs(e-c),0.)/k; ic=min(e,c)-h*h*k*.25
                kal=6.2+max(0.,min(1.,(-50-z)/22.))*4.5+max(0.,(z-30)/40.)*1.5; d=max(ic-kal,-ic); d=max(d,-88-z); d1[i,j,l]=max(d,kes+.10*x*0-y); d2[i,j,l]=ic
    return d1,d2
class Dogum:
    T=6.5; DON=88; EG=142; BX=1
    def __init__(s):
        s.B=asama(38); h=.8; X=np.arange(-72,72,h);Y=np.arange(-8,66,h);Z=np.arange(-93,84,h); s.kes=-2.; f,ic=_rahim(X,Y,Z,s.kes); 
        # plasenta: üst arka duvara tutunmuş süngerimsi doku
        gx,gy,gz=np.meshgrid(X,Y,Z,indexing='ij'); p=np.stack([gx.ravel(),gy.ravel(),gz.ravel()],1); yo=norm((.62,.10,.80)); u=p-np.array((0,0,6)); co=(u@yo)/np.linalg.norm(u,axis=1); g=(gurultu(p,7,2,3)*1.4).reshape(ic.shape); kl=np.clip((co.reshape(ic.shape)-.70)/.20,0,1)**.5*15; pl=np.maximum(np.maximum(-ic-kl-g*(kl>1),ic),s.kes-gy); pl[kl<=.4]=5
        def yap(a): v,t,_,_=marching_cubes(np.pad(a,1,constant_values=9),0); v=(v-1)*h+(X[0],Y[0],Z[0]); return v,t[:,::-1].astype(np.int32)
        v,t=yap(f); from scipy.ndimage import map_coordinates; di=map_coordinates(ic,((v-(X[0],Y[0],Z[0]))/h).T,order=1); n=nrm(v,t); kesit=np.clip((-n[:,1]-.8)*8,0,1)*(v[:,1]<s.kes+1.2); lif=gurultu(np.stack([di*2.2,np.arctan2(v[:,2],v[:,0])*9,v[:,1]*.3],1),1.5,3,4); ez=np.exp(-(di/1.1)**2); dz=damar(v,20,51,.05)
        c=np.tile((.74,.34,.31),(len(v),1))*(1+.10*gurultu(v,18,2,1))[:,None]*(1-.40*dz[:,None]*np.array((.3,.7,.6))); ck=np.tile((.84,.42,.38),(len(v),1))*(1+.16*lif)[:,None]*(1-.45*ez[:,None]*np.array((.25,.7,.65))); c=c*(1-kesit[:,None])+ck*kesit[:,None]; v=v+n*(.35*gurultu(v,3.5,2,6)*(1-kesit))[:,None]; s.rah=ag(v,nrm(v,t),np.clip(c,0,1),t)
        v,t=yap(pl); n=nrm(v,t); c=np.tile((.66,.20,.22),(len(v),1))*(1+.22*gurultu(v,3.2,3,8))[:,None]; d=damar(v,16,71,.07)*(n[:,1]<.5); c=c*(1-.5*d[:,None]*np.array((.2,.5,.1))); s.pla=ag(v,n,np.clip(c,0,1),t)
        s.K=kese(47,42,57,tohum=3,dolc=20,gen=.012); s.D=duvar(520,tohum=9,renk=(.26,.075,.07)); s.mukus=None; s.ply=np.array((26,14,38.)); s.par=parcacik(120,(230,1,140),r=(.12,.3))
    def kare(s,t,w=1440,h=792,ss=2):
        a=2*np.pi*t/s.T; B=s.B; q=.5-.5*np.cos(a); y=B.poz({'upperarm01':('y',(.40,-.86,.22)),'lowerarm01.L':('y',(-.62,.10+.07*sin(a),.62)),'lowerarm01.R':('y',(.55,-.02,.70)),'wrist':('y',(-.6,.2,.4)),'neck01':(6,0,0),'head':(6+2.0*sin(a),0,0),'lowerleg01.L':('y',(-.22,-.86,.02+.10*sin(a+1))),'upperleg01':('y',(.22,.74,.64))},yumruk=.9+.2*sin(a)); R0=B.R; B.R=Rz(2.5*sin(a))@Ry(s.EG+1.5*sin(a+.6))@Rz(s.DON); b=np.array((s.BX,-3+.6*sin(a),-9+.6*np.cos(a))); g,gn=B.gobek(y); g=g+b
        ko=kordon([g-gn*1.5,g+gn*4,g+gn*7+(-6,-3,8),(-30,-22,20),(-24,-24,42),(4,-14,50),(18,4,44),s.ply],2.1); l=[B.orn(),orn(s.rah),orn(s.pla),orn(ko),orn(s.D,bayrak=6)]; l[0]['m'][3]+=b[0];l[0]['m'][7]+=b[1];l[0]['m'][11]+=b[2]; s.b=B.yer(B.nok('head'))+b; B.R=R0
        goz=(6+14*sin(a),-420,20+6*np.cos(a)); he=(-39,0,-14); uz=424
        img,kt=cek(l,goz,he,43.5,ss=ss,w=w,h=h,gr=130,vb=108,vn=170,z0=uz+70,zl=320,odak=uz-20,aci=16,cocmax=17,**{**ISIK,'lc':(1.2,.94,.78),'gok':(.42,.22,.18)}); L.geri(1); img*=kisik(img.shape)
        return zar(img,kt,[orn(s.K,np.eye(3),(0,0,6))],renk=(.8,.42,.34),taban=.012,us=3.4,parlak=.03),kt
    def nokta(s): return dict(rahim=(-54,-2,18),plasenta=(35,-4,44),kordon=(-28,-24,30),agiz=(9,-4,-77))
SAHNE=[Dollenme,Bolunme,Tutunma,lambda:EmbSahne(4),lambda:EmbSahne(6),lambda:Cenin(8),lambda:Cenin(12),lambda:Cenin(20),lambda:Cenin(28),Dogum]
if __name__=='__main__':
    r=[]
    for i in [int(a) for a in sys.argv[1:]]:
        t=time.time(); S=SAHNE[i](); t1=time.time(); r.append(ton(S.kare(1.9,960,528)[0])[...,::-1]); print(i,round(t1-t,1),round(time.time()-t1,2))
    if len(r)%2: r.append(r[0]*0)
    cv2.imwrite('s.png',np.vstack([np.hstack(r[i:i+2]) for i in range(0,len(r),2)]))
