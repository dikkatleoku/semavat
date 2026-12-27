# deri, ince bölme matrisi, kordon, zar, sıcak arka plan
from insan import *
from r3 import *
import numba as nb
def bolme(q,n,kat):                                    # Catmull–Clark'ın doğrusal matrisi (bir kez kurulur, her karede çarpılır)
    M=sp.identity(n,format='csr')
    for _ in range(kat):
        e=np.vstack([q[:,[k,(k+1)%4]] for k in range(4)]); s=np.sort(e,1); un,inv,say=np.unique(s,axis=0,return_inverse=True,return_counts=True); inv=inv.ravel(); m=len(un); f=len(q); ic=say==2
        Fm=sp.csr_matrix((np.full(4*f,.25),(np.repeat(np.arange(f),4),q.ravel())),(f,n)); Em=sp.csr_matrix((np.full(2*m,.5),(np.repeat(np.arange(m),2),un.ravel())),(m,n))
        ef=sp.csr_matrix((np.ones(4*f),(inv,np.tile(np.arange(f),4))),(m,f))@Fm; Ep=sp.diags(np.where(ic,.5,1.))@Em+sp.diags(np.where(ic,.25,0.))@ef
        val=np.bincount(un.ravel(),minlength=n).astype(float); val[val==0]=1; Rm=sp.diags(1/val)@sp.csr_matrix((np.ones(2*m),(un.ravel(),np.repeat(np.arange(m),2))),(n,m))@Em
        fc=np.bincount(q.ravel(),minlength=n).astype(float); fc[fc==0]=1; Fv=sp.diags(1/fc)@sp.csr_matrix((np.ones(4*f),(q.ravel(),np.repeat(np.arange(f),4))),(n,f))@Fm
        Vn=sp.diags(1/val)@(Fv+2*Rm+sp.diags(val-3)); b=un[~ic]; sn=np.zeros(n,bool); sn[b.ravel()]=True
        if sn.any(): S=sp.csr_matrix((np.ones(2*len(b)),(np.r_[b[:,0],b[:,1]],np.r_[b[:,1],b[:,0]])),(n,n)); Vn=sp.diags((~sn).astype(float))@Vn+sp.diags(sn.astype(float))@(.75*sp.identity(n)+.125*S)
        M=sp.vstack([Vn,Ep,Fm]).tocsr()@M; E=inv.reshape(4,-1).T+n; Fi=np.arange(f)+n+m; q=np.vstack([np.stack([q[:,k],E[:,k],Fi,E[:,(k+3)%4]],1) for k in range(4)]); n=n+m+f
    return M.astype(np.float32),q
@nb.njit(parallel=False,fastmath=True,cache=True)
def nrm(v,t):
    n=np.zeros_like(v)
    for i in range(len(t)):
        a,b,c=t[i]; x0=v[b,0]-v[a,0];x1=v[b,1]-v[a,1];x2=v[b,2]-v[a,2];y0=v[c,0]-v[a,0];y1=v[c,1]-v[a,1];y2=v[c,2]-v[a,2]; p=x1*y2-x2*y1;q=x2*y0-x0*y2;r=x0*y1-x1*y0
        for k in (a,b,c): n[k,0]+=p;n[k,1]+=q;n[k,2]+=r
    for i in range(len(n)):
        l=(n[i,0]**2+n[i,1]**2+n[i,2]**2)**.5+1e-12; n[i,0]/=l;n[i,1]/=l;n[i,2]/=l
    return n
@nb.njit(fastmath=True,cache=True)
def _gur(x,y,z,s):
    i=int(np.floor(x));j=int(np.floor(y));k=int(np.floor(z)); fx=x-i;fy=y-j;fz=z-k; fx=fx*fx*(3-2*fx);fy=fy*fy*(3-2*fy);fz=fz*fz*(3-2*fz); r=0.
    for a in range(2):
        for b in range(2):
            for c in range(2):
                h=((i+a)*374761393+(j+b)*668265263+(k+c)*2147483647+s*144269)&0xffffffff; h=((h^(h>>13))*1274126177)&0xffffffff; h=(h^(h>>16))&0xffff
                r+=(h/65535.)*((fx if a else 1-fx)*(fy if b else 1-fy)*(fz if c else 1-fz))
    return r*2-1
@nb.njit(parallel=True,fastmath=True,cache=True)
def gurultu(p,olc,kat,s):                               # çok katlı değer gürültüsü
    o=np.zeros(len(p))
    for i in nb.prange(len(p)):
        a=1.;f=1./olc;t=0.
        for k in range(kat): t+=a*_gur(p[i,0]*f+7.3*k,p[i,1]*f+3.1*k,p[i,2]*f+1.7*k,s+k); a*=.5;f*=2.03
        o[i]=t
    return o
def damar(p,olc,s,ince=.06):                            # damar ağı: gürültünün sıfır geçişleri, bükülmüş koordinatta
    q=p+olc*.35*np.stack([gurultu(p,olc*.6,2,s+k*11) for k in range(3)],1); a=gurultu(q,olc,2,s+50); b=gurultu(q,olc*.45,2,s+90); kol=np.clip(gurultu(p,olc*2,1,s+70)*1.5+.5,0,1)
    return np.maximum(np.exp(-(a/ince)**2),.6*kol*np.exp(-(b/(ince*1.1))**2))
def cev(y): return np.stack([y[:,0],-y[:,2],y[:,1]],1)        # MakeHuman ekseni (y yukarı) → sahne ekseni (z yukarı)
def boru(yol,r,n=28,burgu=0,cik=.0,kat=3,renk=None):          # eğri boyunca boru ; burgu: sarmal kabartı
    yol=np.asarray(yol,float); t=np.gradient(yol,axis=0); t/=np.linalg.norm(t,axis=1)[:,None]; a=np.zeros_like(yol); u=np.array((0,0,1.)) if abs(t[0,2])<.9 else np.array((1.,0,0)); a[0]=norm(u-t[0]*(u@t[0]))
    for i in range(1,len(yol)): x=a[i-1]-t[i]*(a[i-1]@t[i]); a[i]=x/np.linalg.norm(x)
    b=np.cross(t,a); th=np.arange(n)*2*np.pi/n; r=np.broadcast_to(r,len(yol)); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(yol,axis=0),axis=1))]; fa=th[None]-burgu*s[:,None]; rr=r[:,None]*(1+cik*np.cos(kat*fa)); v=(yol[:,None]+rr[...,None]*(np.cos(th)[None,:,None]*a[:,None]+np.sin(th)[None,:,None]*b[:,None])).reshape(-1,3)
    i=np.arange(len(yol)-1)[:,None]*n+np.arange(n)[None]; j=np.arange(len(yol)-1)[:,None]*n+(np.arange(n)[None]+1)%n; q=np.stack([i,j,j+n,i+n],-1).reshape(-1,4); return v,ucgen(q),fa.ravel(),np.repeat(s,n)
def catmull(p,n):
    from scipy.interpolate import CubicSpline
    p=np.asarray(p,float); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(p,axis=0),axis=1))]; return CubicSpline(s,p)(np.linspace(0,s[-1],n))
def kure_ag(n=5):                                          # eşit dağılımlı küre ağı (ikosahedron bölmesi)
    f=(1+5**.5)/2; v=np.array([(-1,f,0),(1,f,0),(-1,-f,0),(1,-f,0),(0,-1,f),(0,1,f),(0,-1,-f),(0,1,-f),(f,0,-1),(f,0,1),(-f,0,-1),(-f,0,1)],float); v/=np.linalg.norm(v[0]); t=np.array([(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),(3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)])
    for _ in range(n):
        e=np.sort(np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1); u,i=np.unique(e,axis=0,return_inverse=True); i=i.reshape(3,-1).T+len(v); m=v[u].mean(1); m/=np.linalg.norm(m,axis=1)[:,None]; t=np.vstack([np.stack([t[:,0],i[:,0],i[:,2]],1),np.stack([t[:,1],i[:,1],i[:,0]],1),np.stack([t[:,2],i[:,2],i[:,1]],1),i]); v=np.vstack([v,m])
    return v,t
