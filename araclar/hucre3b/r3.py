import ctypes as ct, numpy as np, gemmi, os, cv2, colorsys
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
RAD={'C':1.75,'N':1.6,'O':1.5,'P':1.85,'S':1.85,'MG':1.3,'ZN':1.4}
P='pdb/'
class Mol:
    def __init__(s,x,el,ch,res,name): s.x=x;s.el=el;s.ch=ch;s.res=res;s.name=name
    def sec(s,m): return Mol(s.x[m],s.el[m],s.ch[m],s.res[m],s.name[m])
def oku(kod,su=False):
    f=f'{P}{kod}.npz'
    if os.path.exists(f): d=np.load(f); return Mol(d['x'],d['el'],d['ch'],d['res'],d['name'])
    st=gemmi.read_structure(f'{P}{kod}.cif.gz'); X=[];E=[];C=[];R=[];N=[]; r=0
    for c in st[0]:
        for q in c:
            if q.name in('HOH','DOD'): continue
            r+=1
            for a in q:
                if a.element.name in('H','D') or a.altloc not in('\0','A'): continue
                X.append(a.pos.tolist());E.append(a.element.name.upper());C.append(c.name);R.append((r,q.seqid.num,q.name));N.append(a.name)
    R=np.array(R,dtype=object); d=dict(x=np.array(X,np.float32),el=np.array(E),ch=np.array(C),res=np.array(R[:,0],int),name=np.array(N)); np.savez(f,**d,num=np.array(R[:,1],int),rn=np.array(R[:,2],str)); return Mol(d['x'],d['el'],d['ch'],d['res'],d['name'])
def ek(kod): d=np.load(f'{P}{kod}.npz'); return d['num'],d['rn']
def renkle(m,taban,oynak=.05,elem=True,tohum=1):  # taban: (n,3) ya da tek renk; atom ve amino asit başına küçük farklar
    c=np.broadcast_to(np.asarray(taban,float),(len(m.x),3)).copy(); g=np.random.default_rng(tohum); t=g.normal(0,oynak,m.res.max()+1)[m.res]; c*= (1+t)[:,None]
    if elem:
        for e,k in(('N',(.93,.97,1.06)),('O',(1.08,.98,.96)),('P',(1.12,1.05,.92)),('S',(1.1,1.06,.8))): c[m.el==e]*=k
    return np.clip(c,0,1)
def yar(m): return np.array([RAD.get(e,1.7) for e in m.el])
def cakis(a,b):                              # a'yı b'ye oturtan dönüş ve öteleme (Kabsch)
    ca,cb=a.mean(0),b.mean(0); U,_,Vt=np.linalg.svd((a-ca).T@(b-cb)); d=np.sign(np.linalg.det(Vt.T@U.T)); R=Vt.T@np.diag([1,1,d])@U.T; return R,cb-R@ca
