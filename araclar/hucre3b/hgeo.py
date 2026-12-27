# bütün hücrenin üç boyutlu parçaları. 1 birim = 20 nanometre (hücre ≈ 21 mikrometre)
from kalabalik import *
import numba as nb
from skimage.measure import marching_cubes
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree
NM=np.array((-178.,28,-8)); NR=np.array((160.,142,128)); A0=np.array((548.,352,176)); ZK=36.
G=np.random.default_rng(7)
def sinus(tohum,n=7,f=.03):
    g=np.random.default_rng(tohum); K=g.normal(size=(n,3)); K=K/np.linalg.norm(K,axis=1)[:,None]*f*g.uniform(.6,1.5,(n,1)); F=g.uniform(0,6.28,n)
    return lambda x,y,z: sum(np.sin(k[0]*x+k[1]*y+k[2]*z+f_) for k,f_ in zip(K,F))/np.sqrt(n/2)
def mc(V,o,h,ters=False):
    v,t,n,_=marching_cubes(V,0,spacing=(h,h,h),allow_degenerate=False); return (v+o).astype(np.float32),n.astype(np.float32),t.astype(np.int32)
def hucre_r(u):                                      # birim yön → hücre yüzeyi
    n1=sinus(3,6,2.2)(u[...,0],u[...,1],u[...,2]); n2=sinus(4,8,6.5)(u[...,0],u[...,1],u[...,2]); k=1+.040*n1+.012*n2
    # süperelips: yanlarda daha dolgun
    q=(np.abs(u[...,0]/A0[0])**2.4+np.abs(u[...,1]/A0[1])**2.4)**(2/2.4)+(u[...,2]/A0[2])**2; return k/np.sqrt(q)
def cekirdek_ici(p): return np.linalg.norm((p-NM)/NR,axis=-1)-1
# ---------- hücre zarı: üstü açık kâse
def zar():
    nt,nf=1500,420; th=np.linspace(0,2*np.pi,nt,endpoint=False); X=[]
    fi=np.linspace(-np.pi/2+.02,np.arcsin(.55),nf); T,F=np.meshgrid(th,fi,indexing='ij'); u=np.stack([np.cos(F)*np.cos(T),np.cos(F)*np.sin(T),np.sin(F)],-1); r=hucre_r(u); P0=u*r[...,None]
    kz=ZK+9*np.sin(2*th+.6)+5*np.sin(5*th+1.2)
    # her boylamda z = kesim yüksekliğine kadar olan bölümü yeniden örnekle
    D=np.empty_like(P0)
    for i in range(nt):
        z=P0[i,:,2]; j=np.argmax(z>kz[i]); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(P0[i],axis=0),axis=1))]; w=(kz[i]-z[j-1])/(z[j]-z[j-1]); sm=s[j-1]+w*(s[j]-s[j-1]); q=np.linspace(0,1,nf)**.9*sm
        for k in range(3): D[i,:,k]=np.interp(q,s,P0[i,:,k])
    def nor(P): a=np.roll(P,-1,0)-np.roll(P,1,0); b=np.gradient(P,axis=1); n=np.cross(a,b); n/=np.linalg.norm(n,axis=-1)[...,None]+1e-9; s=np.sign((n*P).sum(-1).mean()); return n*s
    n=nor(D); KAL=6.5; dis=D; ic=D-n*KAL
    ku=lambda o,s:np.array([[o+((i)%nt)*nf+j,o+((i+1)%nt)*nf+j,o+((i+1)%nt)*nf+j+1,o+(i%nt)*nf+j+1] for i in range(nt) for j in range(nf-1)])
    q1=ku(0,1); q2=ku(nt*nf,1); q=np.vstack([q1,q2]); t=np.vstack([q[:,[0,1,2]],q[:,[0,2,3]]]); V=np.vstack([dis.reshape(-1,3),ic.reshape(-1,3)]); N=np.vstack([n.reshape(-1,3),-n.reshape(-1,3)])
    g=sinus(12,8,.05)(*V.T); c=np.array((.60,.43,.41))*(1+.10*g)[:,None]; c[nt*nf:]=np.array((.50,.37,.41))*(1+.09*g[nt*nf:])[:,None]
    # kenar: iki açık çizgi arasında koyu bant (çift katlı zar)
    ks=9; a=dis[:,-1];b=ic[:,-1]; E=np.stack([a*(1-k/(ks-1))+b*k/(ks-1)+np.array((0,0,1.0))*2.0*np.sin(np.pi*k/(ks-1)) for k in range(ks)],1); en=np.zeros_like(E); 
    for k in range(ks): f=np.cos(np.pi*k/(ks-1)); en[:,k]=n[:,-1]*f+np.array((0,0,1.))*np.sqrt(max(0,1-f*f))
    ec=np.where((np.abs(np.arange(ks)-(ks-1)/2)<1.6)[None,:,None],np.array((.30,.17,.20)),np.array((.88,.68,.56)))*np.ones((nt,1,1)); o=len(V)
    q=np.array([[o+i*ks+j,o+((i+1)%nt)*ks+j,o+((i+1)%nt)*ks+j+1,o+i*ks+j+1] for i in range(nt) for j in range(ks-1)]); t=np.vstack([t,q[:,[0,1,2]],q[:,[0,2,3]]]); V=np.vstack([V,E.reshape(-1,3)]);N=np.vstack([N,en.reshape(-1,3)]);c=np.vstack([c,ec.reshape(-1,3)])
    return V,N,np.clip(c,0,1),t,dis,ic,n
# ---------- endoplazmik retikulum
@nb.njit(parallel=True,fastmath=True)
def kapsuller(V,S,ox,oy,oz,h,k):
    nx,ny,nz=V.shape
    for i in nb.prange(nx):
        x=ox+i*h
        for s in range(S.shape[0]):
            ax,ay,az,bx,by,bz,r=S[s]; R=r+9
            if x<min(ax,bx)-R or x>max(ax,bx)+R: continue
            j0=max(0,int((min(ay,by)-R-oy)/h));j1=min(ny-1,int((max(ay,by)+R-oy)/h)+1);k0=max(0,int((min(az,bz)-R-oz)/h));k1=min(nz-1,int((max(az,bz)+R-oz)/h)+1)
            dx=bx-ax;dy=by-ay;dz=bz-az;L2=dx*dx+dy*dy+dz*dz+1e-9
            for j in range(j0,j1+1):
                y=oy+j*h
                for l in range(k0,k1+1):
                    z=oz+l*h; t=((x-ax)*dx+(y-ay)*dy+(z-az)*dz)/L2; t=min(1.,max(0.,t)); ex=x-ax-t*dx;ey=y-ay-t*dy;ez=z-az-t*dz; d=np.sqrt(ex*ex+ey*ey+ez*ez)-r; v=V[i,j,l]; q=max(0.,k-abs(d-v))/k; V[i,j,l]=min(d,v)-q*q*k*.25
def er(yasak):
    h=1.45; lo=np.array((-470.,-285,-150)); hi=np.array((480.,285,100)); n=((hi-lo)/h).astype(int)+1; print('ER ızgarası',n,np.prod(n)/1e6,'M')
    x=(lo[0]+np.arange(n[0])*h)[:,None,None].astype(np.float32); y=(lo[1]+np.arange(n[1])*h)[None,:,None].astype(np.float32); z=(lo[2]+np.arange(n[2])*h)[None,None,:].astype(np.float32)
    ux,uy,uz=(x-NM[0])/NR[0],(y-NM[1])/NR[1],(z-NM[2])/NR[2]; r=np.sqrt(ux*ux+uy*uy+uz*uz); dn=(r-1)*143/ (1+.0*r); az=np.arctan2(uy,ux); PER=13.5
    w1=sinus(21,6,.022);w2=sinus(22,6,.055); dal=3.6*w1(x,y,z)+1.1*w2(x,y,z); s=dn+dal+PER*az/(2*np.pi)*2
    d=np.abs(np.mod(s-8,PER)-PER/2)-2.35
    pen=np.exp(-((az+.10)/.95)**4); dm=(104*pen+10)*(1-.35*np.clip((z-20)/70,0,1)**2)+10*sinus(23,5,.03)(x,y,z); dreg=np.maximum(dn-dm,6-dn); dreg=np.maximum(dreg,(z-72-6*w1(x,y,z)))
    del ux,uy,uz
    hol=sinus(24,8,.075)(x,y,z); dh=(hol-1.35)*7                       # pencereler
    V=np.maximum(d,dreg); V=np.maximum(V,dh); q=np.maximum(0,3-np.abs(d-np.maximum(dreg,dh)))/3; V=(V+q*q*.75).astype(np.float32); del d,dreg,hol,dh,q,s
    # ince boru ağı
    g=np.random.default_rng(31); P_=[]
    while len(P_)<760:
        p=np.array((g.uniform(-462,472),g.uniform(-275,275),g.uniform(-140,34))); u=p/np.linalg.norm(p); 
        if np.linalg.norm(p)>.86*hucre_r(u) or cekirdek_ici(p)<.10 or yasak(p,12): continue
        if P_ and np.linalg.norm(np.array(P_)-p,axis=1).min()<21: continue
        P_.append(p)
    P_=np.array(P_); kt=cKDTree(P_); S=[];gor=set()
    for i,p in enumerate(P_):
        for dd,j in list(zip(*kt.query(p,5)))[1:4]:
            if (min(i,j),max(i,j)) in gor or dd>58: continue
            gor.add((min(i,j),max(i,j))); m_=(p+P_[j])/2+g.normal(0,8,3)
            if cekirdek_ici(m_)<.06 or yasak(m_,8): continue
            a=p
            for t in np.linspace(1/6,1,6): b=(1-t)**2*p+2*t*(1-t)*m_+t*t*P_[j]; S.append((*a,*b,1.75));a=b
    kapsuller(V,np.array(S,np.float32),*[np.float32(q) for q in lo],np.float32(h),np.float32(5.)); v,nn,t=mc(V,lo,h); print('ER üçgen',len(t)); return v,nn,t
# ---------- mitokondri (yerel eksen x boyunca, uzunluğu L, yarıçapı R)
def mito(tohum,Lm,R,kesik,h=.8):
    g=np.random.default_rng(tohum); hy=R+12; x=np.arange(-Lm/2-R-4,Lm/2+R+4,h,dtype=np.float32)[:,None,None]; y=np.arange(-hy-8,hy+8,h,dtype=np.float32)[None,:,None]; z=np.arange(-hy,hy,h,dtype=np.float32)[None,None,:]
    bg=g.uniform(-.5,.5); c1=bg*Lm*.16; yy=y-c1*((2*x/Lm)**2-.4)-3*np.sin(x*.05+tohum); zz=z-3*np.sin(x*.04+2*tohum); rr=R*(1+.07*np.sin(x*.09+tohum)+.05*np.sin(x*.21+1.7*tohum)); ex=np.maximum(np.abs(x)-(Lm/2-R*.2),0); n1=sinus(tohum+50,7,.16)
    d=np.sqrt(ex*ex+yy*yy+zz*zz)-rr+.55*n1(x,y,z)
    if not kesik: v,n,t=mc(d,(x.ravel()[0],y.ravel()[0],z.ravel()[0]),h); dd=n1(*v.T); c=np.array((.66,.32,.22))*(1+.13*dd)[:,None]; return v,n,np.clip(c,0,1),t
    dis=np.abs(d+.9)-.9; ic=np.abs(d+4.0)-.9            # dış zar, iç zar
    sp=7.2; f=x+3.2*np.sin(yy*.13+zz*.10+tohum)+1.6*sinus(tohum+9,5,.10)(x,yy,zz); k=np.floor(f/sp); m_=np.abs(f-(k+.5)*sp)-1.35; yon=np.where(np.mod(k,2)==0,1.,-1.); uz=.62*R+.25*R*np.sin(k*2.3+tohum); kr=np.maximum(m_,d+4.2); kr=np.maximum(kr,-(yy*yon)-uz+.4*zz*yon*0)   # kıvrımlar iki yandan içeri uzanır
    kr=np.maximum(kr,np.abs(x)-(Lm/2-1)); V=np.minimum(np.minimum(dis,ic),kr); ma=d+5.4; tab=np.maximum(ma,zz+7.0)              # tabanda matriks dolgusu
    V=np.minimum(V,tab); kes=zz-1.5-1.2*np.sin(x*.07+tohum)-.8*np.sin(yy*.2); V=np.maximum(V,kes)
    o=(x.ravel()[0],y.ravel()[0],z.ravel()[0]); v,n,t=mc(V,o,h); al=lambda F:map_coordinates(np.broadcast_to(F,V.shape),((v-np.array(o))/h).T,order=1)
    dv=al(d); mk=al(m_); kv=al(kr); tv=al(tab); c=np.tile(np.array((.72,.34,.22)),(len(v),1)); icr=(dv<-2.6); c[icr]=(.97,.70,.40); c[icr&(kv>.6)&(tv<.7)]=(.52,.20,.15); c[(dv<-1.6)&(dv>-3.2)]=(.45,.18,.14); c*= (1+.07*n1(*v.T))[:,None]; return v,n,np.clip(c,0,1),t
# ---------- Golgi: üst üste kavisli keseler
def golgi(h=.9):
    x=np.arange(-86,86,h,dtype=np.float32)[:,None,None];y=np.arange(-62,62,h,dtype=np.float32)[None,:,None];z=np.arange(-34,52,h,dtype=np.float32)[None,None,:]; o=(-86,-62,-34); V=np.full(np.broadcast_shapes(x.shape,y.shape,z.shape),50.,np.float32); K=np.zeros(V.shape,np.int8); n1=sinus(61,6,.05);n2=sinus(62,7,.13)
    for i in range(7):
        R1,R2=(70-3.2*abs(i-2.5)*1.6),(47-2.2*abs(i-2.5)*1.5); q=np.sqrt((x/R1)**2+(y/R2)**2); r=(q-1)*R2+5*n1(x+30*i,y,z*0+7*i)+1.6*n2(x,y+20*i,0*z); zc=(i-3)*8.6+15*((x/70)**2+(y/47)**2)+1.6*n1(x+11*i,y-9*i,0*z); kal=1.9+1.9*np.exp(-((r+5)/6)**2); dz=np.abs(z-zc)-kal; dr=r; d=np.maximum(dz,dr); w=np.maximum(0,4-np.abs(dz-dr))/4; d=d+w*w; ho=(n2(x*1.4+17*i,y*1.4,0*z)-1.25)*5; ho=np.where(r>-24,ho,-9); d=np.maximum(d,ho); m_=d<V; V=np.where(m_,d,V); K=np.where(m_,i,K).astype(np.int8)
    v,n,t=mc(V,o,h); k=map_coordinates(K.astype(np.float32),((v-np.array(o))/h).T,order=0); u=(k/6)[:,None]; c=np.array((.86,.64,.34))*(1-u)+np.array((.72,.36,.38))*u; c*=(1+.05*n2(*v.T))[:,None]; return v,n,np.clip(c,0,1),t
# ---------- çekirdek: öne ve yukarı bakan kapağı kesilmiş; zar, gözenekler, kromatin, çekirdekçik
KN=norm((.06,-.62,.78)); KD=34.
def cekirdek():
    n=360000; i=np.arange(n)+.5; z=1-2*i/n; f=i*2.399963; u=np.stack([np.sqrt(1-z*z)*np.cos(f),np.sqrt(1-z*z)*np.sin(f),z],1); w=1+.012*sinus(71,6,2.5)(*u.T)+.004*sinus(72,8,9)(*u.T)
    h=2.0; lo=NM-NR*1.08-6; hi=NM+NR*1.08+6; nn=((hi-lo)/h).astype(int)+1; x=(lo[0]+np.arange(nn[0])*h)[:,None,None];y=(lo[1]+np.arange(nn[1])*h)[None,:,None];zz=(lo[2]+np.arange(nn[2])*h)[None,None,:]
    ux,uy,uz=(x-NM[0])/NR[0],(y-NM[1])/NR[1],(zz-NM[2])/NR[2]; r=np.sqrt(ux*ux+uy*uy+uz*uz)+1e-6; ww=1+.012*sinus(71,6,2.5)(ux/r,uy/r,uz/r)+.004*sinus(72,8,9)(ux/r,uy/r,uz/r); d=(r/ww-1)*142
    pl=(x-NM[0])*KN[0]+(y-NM[1])*KN[1]+(zz-NM[2])*KN[2]-KD; V=np.maximum(np.minimum(np.abs(d)-1.25,np.abs(d+4.6)-1.15),pl); V=np.minimum(V,np.maximum(d+9,pl+13))     # iki zar + dipte koyu dolgu
    v,no,t=mc(V.astype(np.float32),lo,h); dv=map_coordinates(d,((v-lo)/h).T,order=1); c=np.tile(np.array((.44,.45,.72)),(len(v),1)); c[dv<-2.4]=(.62,.60,.86); c[dv<-7]=(.16,.12,.27); c*=(1+.07*sinus(73,8,.06)(*v.T))[:,None]
    # gözenekler: 8 parçalı halkalar
    P_=[]; g=np.random.default_rng(6); k=0; m_=900; i=np.arange(m_)+.5; z=1-2*i/m_; f=i*2.399963; q=np.stack([np.sqrt(1-z*z)*np.cos(f),np.sqrt(1-z*z)*np.sin(f),z],1)+g.normal(0,.018,(m_,3)); q/=np.linalg.norm(q,axis=1)[:,None]; w=1+.012*sinus(71,6,2.5)(*q.T)+.004*sinus(72,8,9)(*q.T); p=NM+q*NR*w[:,None]; nr=q/NR; nr/=np.linalg.norm(nr,axis=1)[:,None]; X=[];C=[];R=[]
    for a,b in zip(p,nr):
        if (a-NM)@KN>KD-3: continue
        e1=norm(np.cross(b,(.3,.2,.9)));e2=np.cross(b,e1)
        for j in range(8): t_=j*np.pi/4; X.append(a+b*1.2+3.0*(np.cos(t_)*e1+np.sin(t_)*e2));C.append((.86,.74,.62));R.append(1.35)
        X.append(a+b*.3);C.append((.12,.09,.20));R.append(1.9)
    # kromatin: kesit yüzeyinin hemen altında ip yumakları
    g=np.random.default_rng(77); KX=[];KC=[];KR=[]; e1=norm(np.cross(KN,(0,1,.2)));e2=np.cross(KN,e1); nc=NM+KN*(KD-8)+e1*34+e2*(-12); yog=sinus(74,9,.045); 
    for s_ in range(2600):
        while True:
            a=g.uniform(-165,165,2); q0=NM+KN*(KD-g.uniform(1,15))+e1*a[0]+e2*a[1]; ci=cekirdek_ici(q0)
            if ci<-.075: break
        q_=q0; dr=g.normal(size=3); het=(ci>-.17) or yog(*q0)>.75 or abs(np.linalg.norm((q0-nc)/(42,42,42))-1)<.16; uz=int(g.integers(50,110)); top=np.array((.31,.25,.50)) if het else np.array((.52,.46,.70))
        if np.linalg.norm(q0-nc)<37: continue
        for j in range(uz):
            dr=.72*dr+g.normal(size=3)*.75; dr/=np.linalg.norm(dr); y_=q_+dr*(1.45 if het else 1.9)
            if (y_-NM)@KN>KD-.5 or (y_-NM)@KN<KD-19 or cekirdek_ici(y_)>-.058 or np.linalg.norm(y_-nc)<39: dr=-dr+g.normal(size=3)*.4; continue
            q_=y_; KX.append(q_);KC.append(top*g.uniform(.88,1.1));KR.append(1.25 if het else 1.0)
    for j in range(15000):                              # çekirdekçik
        b=g.normal(size=3); b/=np.linalg.norm(b); rr=38*g.random()**.33; a=nc+b*rr*(1+.10*np.sin(3*b[0]+4*b[1]))
        if (a-NM)@KN>KD-.3 or (a-NM)@KN<KD-24: continue
        KX.append(a);KC.append(np.array((.60,.32,.46) if np.sin(a[0]*.22)+np.sin(a[1]*.25+1)+np.sin(a[2]*.2)>.4 else (.42,.20,.36))*g.uniform(.88,1.1));KR.append(1.7)
    return (v,no,np.clip(c,0,1),t),(np.array(X),np.array(R),np.array(C)),(np.array(KX),np.array(KR),np.clip(np.array(KC),0,1)),nc
