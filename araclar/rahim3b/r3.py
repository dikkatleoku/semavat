# r3.c'nin Python arayüzü
import ctypes as ct, numpy as np, os, cv2
L=ct.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libr3.so')); fp=ct.POINTER(ct.c_float); up=ct.POINTER(ct.c_uint8); ip=ct.POINTER(ct.c_int)
L.add_sph.restype=ct.c_int; L.add_mesh.restype=ct.c_int
class Ornek(ct.Structure): _fields_=[('id',ct.c_int),('m',ct.c_float*12),('renk',ct.c_float*4),('isik',ct.c_float),('bayrak',ct.c_int)]
OR=np.dtype([('id','i4'),('m','f4',12),('renk','f4',4),('isik','f4'),('bayrak','i4')])
class Kam(ct.Structure):
    _fields_=[('R',ct.c_float*9),('T',ct.c_float*3),('f',ct.c_float),('cx',ct.c_float),('cy',ct.c_float),('w',ct.c_int),('h',ct.c_int),('kes',ct.c_float*4),
     ('L',ct.c_float*3),('Lr',ct.c_float*3),('lc',ct.c_float*3),('gok',ct.c_float*3),('yer',ct.c_float*3),('sis',ct.c_float*3),('sis2',ct.c_float*3),('z0',ct.c_float),('zl',ct.c_float),('odak',ct.c_float),('aci',ct.c_float),('cocmax',ct.c_float),
     ('gm',ct.c_float*3),('gr',ct.c_float),('gs',ct.c_int),('vm',ct.c_float*3),('vb',ct.c_float),('vn',ct.c_int),('ao_r',ct.c_float),('ao_g',ct.c_float),('vao_g',ct.c_float),('sss',ct.c_float),('sssr',ct.c_float*3),('spec',ct.c_float),('poz',ct.c_float),('makro',ct.c_float),('kesk',ct.c_float)]
def f4(a): return np.ascontiguousarray(a,dtype=np.float32)
def kure(xyz,r,rgb,em=None):
    x=f4(np.column_stack([xyz,np.broadcast_to(r,len(xyz))])); c=np.zeros((len(x),4),np.uint8); c[:,:3]=np.clip(np.asarray(rgb)*255,0,255); c[:,3]=255 if em is None else np.clip(em*255,0,255); c=np.ascontiguousarray(c)
    return L.add_sph(len(x),x.ctypes.data_as(fp),c.ctypes.data_as(up))
def ag(v,n,rgb,t,em=None):
    v=f4(v);n=f4(n);t=np.ascontiguousarray(t,dtype=np.int32); c=np.zeros((len(v),4),np.uint8); c[:,:3]=np.clip(np.asarray(rgb)*255,0,255); c[:,3]=255 if em is None else np.clip(em*255,0,255); c=np.ascontiguousarray(c)
    return L.add_mesh(len(v),v.ctypes.data_as(fp),n.ctypes.data_as(fp),c.ctypes.data_as(up),len(t),t.ctypes.data_as(ip))
def guncelle(id,xyz,r):
    x=f4(np.column_stack([xyz,np.broadcast_to(r,len(xyz))])); L.upd(id,x.ctypes.data_as(fp))
def norm(a): a=np.asarray(a,float); return a/np.linalg.norm(a)
def bak(goz,hedef,yuk=(0,0,1)):
    goz=np.asarray(goz,float); z=norm(np.asarray(hedef,float)-goz); x=norm(np.cross(z,yuk)); y=np.cross(z,x)   # ekran y aşağı
    R=np.stack([x,y,z]); return R,-R@goz
def orn(id,R=np.eye(3),t=(0,0,0),s=1.0,renk=(1,1,1),kar=0,isik=0,bayrak=0):
    o=np.zeros((),OR); M=np.zeros((3,4)); M[:,:3]=np.asarray(R)*s; M[:,3]=t; o['id']=id;o['m']=M.ravel();o['renk']=(*renk,kar);o['isik']=isik;o['bayrak']=bayrak; return o
VARS=dict(w=1440,h=792,kes=(0,0,0,1e9),L=norm((-.5,-.6,.75)),Lr=norm((.7,.5,.2)),lc=(2.5,2.35,2.1),gok=(.42,.55,.66),yer=(.16,.15,.17),sis=(.045,.12,.15),sis2=(.008,.02,.035),z0=400,zl=900,odak=600,aci=0,cocmax=14,
  gm=(0,0,0),gr=400,gs=2048,vm=(0,0,0),vb=400,vn=128,ao_r=9,ao_g=1.0,vao_g=1.0,sss=.5,sssr=(26,12,8),spec=.35,poz=1.0,makro=.9,kesk=2.2)
def cek(orn_l,goz,hedef,fov,ss=2,yuk=(0,0,1),kay=(0,0),bloom=.0,**k):
    p=dict(VARS); p.update(k); K=Kam(); R,T=bak(goz,hedef,yuk); K.R[:]=list(R.ravel()); K.T[:]=list(T); w,h=p['w'],p['h']; K.f=w/2/np.tan(np.radians(fov)/2); K.cx=w/2+kay[0]*w; K.cy=h/2+kay[1]*h
    for a,b in p.items():
        c=getattr(K,a)
        if hasattr(c,'__len__'): c[:]=[float(q) for q in b]
        else: setattr(K,a,int(b) if a in('w','h','gs','vn') else float(b))
    I=np.array(orn_l,dtype=OR) if not isinstance(orn_l,np.ndarray) else orn_l
    out=np.empty((h,w,4),np.float32); gl=np.empty((h,w,3),np.float32)
    L.render(I.ctypes.data_as(ct.POINTER(Ornek)),len(I),ct.byref(K),ss,out.ctypes.data_as(fp),gl.ctypes.data_as(fp))
    if p['aci']>0:
        o2=np.empty((h,w,3),np.float32); L.dof(out.ctypes.data_as(fp),w,h,ct.c_float(p['odak']),ct.c_float(p['aci']),ct.c_float(p['cocmax']),o2.ctypes.data_as(fp)); img=o2
    else: img=out[...,:3].copy()
    if bloom>0:
        g=cv2.GaussianBlur(cv2.resize(gl,(w//4,h//4),interpolation=cv2.INTER_AREA),(0,0),5)+.6*cv2.GaussianBlur(cv2.resize(gl,(w//4,h//4),interpolation=cv2.INTER_AREA),(0,0),16); img+=bloom*cv2.resize(g,(w,h),interpolation=cv2.INTER_LINEAR)
    return img,(K,R,T)
def ton(img,poz=1.0,doy=.84):               # filmsi ton eğrisi (ACES yaklaşımı) + sRGB
    x=np.maximum(img*poz,0); y=(x@np.array((.2126,.7152,.0722),np.float32))[...,None]; x=np.maximum(y+(x-y)*doy,0); x=(x*(2.51*x+.03))/(x*(2.43*x+.59)+.14); x=np.clip(x,0,1); x=np.where(x<.0031308,12.92*x,1.055*np.power(x,1/2.4)-.055); return (x*255+.5).astype(np.uint8)
def kaydet(ad,img,poz=1.0): cv2.imwrite(ad,ton(img,poz)[...,::-1])
def izdus(kt,p):                            # dünya noktası → 904x496 birimi
    K,R,T=kt; v=R@np.asarray(p,float)+T; return ((K.f*v[0]/v[2]+K.cx)/K.w*904,(K.f*v[1]/v[2]+K.cy)/K.h*496,v[2])
L.zar.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_float,ct.c_float,ct.c_float,ct.c_void_p]
L.upd.argtypes=[ct.c_int,ct.c_void_p]; L.updn.argtypes=[ct.c_int,ct.c_void_p]
def agdegis(id,v,n): v=f4(v);n=f4(n); L.upd(id,v.ctypes.data); L.updn(id,n.ctypes.data)
def zar(img,kt,orn_l,renk=(1,.75,.6),taban=.04,us=2.2,parlak=.5,ss=2,bul=0):     # saydam zarı görüntünün üstüne bindirir
    K=kt[0]; I=np.array(orn_l,dtype=OR); o=np.empty((K.h,K.w,4),np.float32); r=f4(renk); L.zar(I.ctypes.data,len(I),ct.addressof(K),ss,0,r.ctypes.data,taban,us,parlak,o.ctypes.data)
    if bul: o=cv2.GaussianBlur(o,(0,0),bul)
    return img*(1-o[...,3:])+o[...,:3]
