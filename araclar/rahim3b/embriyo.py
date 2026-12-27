# 4. ve 6. hafta embriyoları: işaretli uzaklık alanlarının yumuşak birleşimi (Carnegie 12-13 ve 16-17. evre özellikleri)
from cenin import *
from skimage.measure import marching_cubes
@nb.njit(parallel=True,fastmath=True,cache=True)
def alan(X,Y,Z,P,tur):                 # P: her satır bir parça ; tur 0: yuvarlak koni a→b (ra,rb,k,yassı-y) ; 1: elipsoit (merkez, yarıçap, k) ; 2: oyuk küre ; y simetrik
    o=np.empty((len(X),len(Y),len(Z)),np.float32)
    for i in nb.prange(len(X)):
        for j in range(len(Y)):
            for l in range(len(Z)):
                x=X[i];y=abs(Y[j]);z=Z[l];d=1e6
                for n in range(len(P)):
                    p=P[n]
                    if tur[n]==0:
                        ax,ay,az,bx,by,bz,ra,rb,k,s=p[0],p[1],p[2],p[3],p[4],p[5],p[6],p[7],p[8],p[9]
                        vx=x-ax;vy=(y-ay)*s;vz=z-az;wx=bx-ax;wy=(by-ay)*s;wz=bz-az;t=(vx*wx+vy*wy+vz*wz)/(wx*wx+wy*wy+wz*wz+1e-9);t=min(1.,max(0.,t));e=((vx-t*wx)**2+(vy-t*wy)**2+(vz-t*wz)**2)**.5-(ra+(rb-ra)*t)
                    else:
                        rx,ry,rz,k=p[3],p[4],p[5],p[6];ux=(x-p[0]);uy=(y-p[1]);uz=(z-p[2]);c=np.cos(p[7]);q=np.sin(p[7]);ux,uz=ux*c+uz*q,-ux*q+uz*c
                        m=((ux/rx)**2+(uy/ry)**2+(uz/rz)**2)**.5;m2=((ux/rx/rx)**2+(uy/ry/ry)**2+(uz/rz/rz)**2)**.5;e=m*(m-1)/(m2+1e-9)
                    if tur[n]==2:
                        e=-e;h=max(k-abs(d-e),0.)/k;d=max(d,e)+h*h*k*.25
                    else:
                        h=max(k-abs(d-e),0.)/k;d=min(d,e)-h*h*k*.25
                o[i,j,l]=d
    return o
class Kur:
    def __init__(s): s.P=[];s.t=[]
    def koni(s,a,b,ra,rb,k=4,yas=1.): s.P.append([a[0],a[1],a[2],b[0],b[1],b[2],ra,rb,k,yas]); s.t.append(0)
    def zincir(s,l,k=4,yas=1.):
        for a,b in zip(l[:-1],l[1:]): s.koni((a[0],0,a[1]),(b[0],0,b[1]),a[2],b[2],k,yas)
    def elips(s,m,r,k=4,a=0): s.P.append([*m,*r,k,np.radians(a),0,0]); s.t.append(1)
    def oyuk(s,m,r,k=2,a=0): s.P.append([*m,*r,k,np.radians(a),0,0]); s.t.append(2)
    def ag(s,kutu,h=.55):
        g=[np.arange(a,b,h) for a,b in kutu]; f=alan(*g,np.array(s.P,float),np.array(s.t)); v,t,_,_=marching_cubes(f,0); v=v*h+[a for a,_ in kutu]; return v,t[:,::-1].astype(np.int32)
def egri(l,n):
    from scipy.interpolate import CubicSpline
    l=np.array(l,float); s=np.r_[0,np.cumsum(np.hypot(*np.diff(l[:,:2],axis=0).T))]; c=CubicSpline(s,l); return c(np.linspace(0,s[-1],n))
def hafta4():
    K=Kur(); om=egri([(-31,15,9.5),(-36,27,12.5),(-27,43,14),(-10,50,13),(7,44,11.5),(18,29,10.5),(24,10,11.5),(23,-9,11.5),(16,-26,10),(4,-37,7.6),(-9,-39,5.6),(-19,-33,4),(-22,-24,2.6)],40)
    K.zincir([tuple(p) for p in om],5,1.14)
    K.elips((-9,9,5),(0,0,0)); K.P.pop();K.t.pop()
    K.elips((8,0,14),(16,10.5,15),8); K.elips((10,0,-12),(14,10,16),8); K.elips((-12,0,31),(17,10.5,12),7,15)
    K.elips((-10,0,5),(13.5,13.2,12.8),4,-20); K.elips((-1,0,-9),(13,12.5,12),6)                                   # kalp ve karaciğer kabarıklığı
    K.koni((-6,8.5,33),(-23,4,19),5.0,4.5,3.4); K.koni((-10,9,35),(-26,8,27),3.6,3.4,3.2)                         # birinci yay: alt ve üst çene
    K.koni((1,9.5,29),(-11,6,16),4.3,3.5,2.8); K.koni((7,9.5,24),(-2,7.5,14),3.5,2.7,2.6); K.koni((11,9.5,19.5),(4.5,8.5,12.5),2.6,2.1,2.2)
    K.elips((-31,10.8,30),(5,2.6,5),2.5); K.oyuk((-31.5,13.6,30),(2.4,2,2.4),1.6); K.oyuk((6,12.6,38),(2.6,2.2,2.2),1.8)                          # göz ve kulak çukuru
    K.elips((17,12.5,1),(7.2,5.4,5.0),3.5,55); K.elips((10,9.5,-27),(5.6,4.4,4.0),3,20)                            # kol ve bacak tomurcuğu
    tr=egri([tuple(p) for p in om],400); s=np.linspace(0,1,400); so=[]
    for q in np.linspace(.40,.955,29):
        i=int(q*399); p=tr[i]; t=tr[min(399,i+3)]-tr[i-3]; t=t[:2]/np.hypot(*t[:2]); n=np.array((-t[1],t[0])); n=n if n@(p[:2]-np.array((-2,2)))>0 else -n; r=p[2]*.31*(1 if q<.8 else .9); so.append((p[0]+n[0]*p[2]*.70,p[1]+n[1]*p[2]*.70)); K.elips((p[0]+n[0]*p[2]*.66,p[2]*.58,p[1]+n[1]*p[2]*.66),(r*1.25,r*1.35,r*.80),.9,np.degrees(np.arctan2(n[1],n[0])))
    for a,b in zip(tr[60:385:4],tr[64:389:4]):                                                                   # sırt oluğu
        pass
    K.elips((-2,0,-28),(9,7,10),6); K.koni((-7,0,-19),(-40,0,-20),8.0,5.6,6); v,t=K.ag(((-50,42),(-25,25),(-52,68))); return v,t,om
def hafta6():
    K=Kur(); om=egri([(-31,13,13),(-37,30,17),(-25,49,18.5),(-3,52,16.5),(14,41,13.5),(23,22,14.5),(25,1,16),(20,-20,14.5),(9,-35,10.5),(-4,-41,6.4),(-13,-38,3.8),(-17,-31,2.2)],40)
    K.zincir([tuple(p) for p in om],6,1.08)
    K.elips((8,0,14),(18,13,16),9); K.elips((9,0,-14),(16,13,18),9); K.elips((-13,0,28),(22,15,17),8,10)
    K.elips((-1,0,8),(16,14.5,14),5,-15); K.elips((1,0,-10),(17,16,15),7)
    K.koni((-12,12,24),(-34,7.5,12),5.2,4.8,2.4); K.koni((-8,11,17),(-28,4,5.5),5.2,4.6,2.4); K.elips((-43,4.2,17),(4.2,3.6,4.6),3); K.oyuk((-46.5,4.6,15),(1.6,1.5,2.0),1.4)          # üst ve alt çene, burun
    K.elips((-30,15.4,28.5),(6.6,3.4,6.6),2.4); K.elips((-30.5,17.6,28.5),(4.4,2.2,4.4),1.2)                     # göz
    for a in range(6): K.elips((-1+4.6*np.cos(a*1.047+.4),13.4,25+4.9*np.sin(a*1.047+.4)),(2.3,1.3,2.2),3.0)
    K.oyuk((-1,16.4,25),(2.0,2.6,2.6),1.4)
    K.koni((17,14,13),(8,21,5),6.2,5.0,3.5); K.koni((8,21,5),(-2,22.5,3),5.0,4.2,2.5); K.elips((-9,21.5,3),(8.2,2.8,7.6),2.5,8)                                                              # kol ve el tomurcuğu
    for i,a in enumerate((-50,-25,0,25,52)): r=np.radians(180+a-8); K.koni((-7,22,3),(-9+9.0*np.cos(r),21.8,3-9.0*np.sin(r)),1.9,2.1,1.3)
    K.koni((15,12,-22),(5,18,-25),6.4,5.0,3.5); K.elips((-3,18.5,-25),(7.6,2.9,6.4),3,-6)                                                                                                # bacak ve ayak
    tr=egri([tuple(p) for p in om],400)
    for q in np.linspace(.46,.95,26):
        i=int(q*399); p=tr[i]; t=tr[min(399,i+3)]-tr[i-3]; t=t[:2]/np.hypot(*t[:2]); n=np.array((-t[1],t[0])); n=n if n@(p[:2]-np.array((-2,2)))>0 else -n; r=p[2]*.20; K.elips((p[0]+n[0]*p[2]*.80,p[2]*.44,p[1]+n[1]*p[2]*.80),(r*1.1,r*1.5,r*.85),1.6,np.degrees(np.arctan2(n[1],n[0])))
    K.elips((0,0,-30),(10,8,10),6); K.koni((-9,0,-19),(-44,0,-26),8.6,5.0,6); v,t=K.ag(((-58,46),(-30,30),(-54,74))); return v,t,om
class Embriyo:
    def __init__(s,h,tohum=4):
        v,t,om=(hafta4 if h==4 else hafta6)(); s.h=h; v=v.astype(float); n=nrm(v,t)
        for _ in range(3): pass
        g=lambda o,k,q: gurultu(v,o,k,tohum+q); v=v+n*(.10*g(3.2,2,1)+.20*g(9,2,2))[:,None]; n=nrm(v,t); s.v,s.t,s.n=v,t,n
        c=np.tile(np.array((.94,.57,.50) if h==4 else (.94,.56,.48)),(len(v),1))*(1+.05*g(12,3,3)+.03*g(1.6,2,4))[:,None]
        ka=np.array((-9,0,6) if h==4 else (-1,0,8)); d=np.linalg.norm((v-ka)*(1,.85,1),axis=1); s.kal=np.exp(-(d/12.5)**4); c=c*(1-s.kal[:,None]*np.array((.10,.52,.50)))
        kc=np.array((-1,0,-9) if h==4 else (1,0,-10)); d=np.linalg.norm(v-kc,axis=1); w=np.exp(-(d/15)**4)*(1-s.kal); c=c*(1-w[:,None]*np.array((.22,.48,.46)))
        dv=damar(v,15 if h==6 else 13,tohum+9,.045)*np.clip(.6+g(30,1,5),0,1); c=c*(1-.60*dv[:,None]*np.array((.28,.62,.58)))
        if h==6:                                               # gözün renkli halkası, mercek; sırtta beyin boşluğu gölgesi
            e=np.stack([v[:,0]+30.5,(abs(v[:,1])-17)*.6,v[:,2]-28.5],1); r=np.linalg.norm(e,axis=1); hal=np.clip((5.4-r)*1.4,0,1); mer=np.clip((2.0-r)*1.6,0,1); c=c*(1-hal[:,None]*np.array((.80,.76,.62)))+ (hal*mer)[:,None]*np.array((.10,.12,.16))
        s.c=np.clip(c,0,1); s.id=ag(v,n,s.c,t); s.om=om
    def poz(s,nab,kiv=0):                                      # nab: kalp vuruşu 0-1
        ka=np.array((-9,0,6) if s.h==4 else (-1,0,8)); y=v=s.v; u=v-ka; y=v+u*(s.kal*(.19 if s.h==4 else .06)*nab)[:,None]
        if kiv: r=np.clip(-(v[:,2]+6)/40,0,1)**2; a=np.radians(kiv)*r; m=np.array((20,-6)); X=y[:,0]-m[0];Z=y[:,2]-m[1]; y=np.stack([m[0]+X*np.cos(a)-Z*np.sin(a),y[:,1],m[1]+X*np.sin(a)+Z*np.cos(a)],1)
        agdegis(s.id,y,nrm(np.ascontiguousarray(y),s.t))
if __name__=='__main__':
    r=[]
    for h in(4,6):
        t=time.time(); E=Embriyo(h); print(h,len(E.v),time.time()-t); D=duvar(420,renk=(.36,.105,.095)); 
        for goz in((-40,-300,30),(-190,-230,40)):
            uz=305; img,kt=cek([orn(E.id,Rz(-10)),orn(D,bayrak=6)],goz,(-4,0,8),33,ss=2,w=960,h=528,gr=90,vb=80,vn=150,z0=uz+30,zl=260,odak=uz-15,aci=20,cocmax=18,**{**ISIK,'ao_r':4,'sssr':(9,3.4,2.4)}); r.append(ton(img*kisik(img.shape))[...,::-1])
    cv2.imwrite('e1.png',np.vstack([np.hstack(r[:2]),np.hstack(r[2:])]))
