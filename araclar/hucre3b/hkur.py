from hgeo import *
import time,pickle
t0=time.time()
GOL=np.array((196.,-2,34)); SEN=np.array((118.,-128.,42))
def yasak(p,pay):
    if np.linalg.norm((p-GOL)/(74,92,62))<1+pay/70: return True
    return np.linalg.norm(p-SEN)<26+pay
V={}
V['zar']=zar(); print('zar',time.time()-t0)
V['cek']=cekirdek(); print('çekirdek',time.time()-t0,len(V['cek'][2][0]))
V['er']=er(yasak); print('er',time.time()-t0)
V['golgi']=golgi(); print('golgi',time.time()-t0,len(V['golgi'][3]))
V['mk']=[mito(i,L_,R_,True) for i,(L_,R_) in enumerate(((104,19),(88,20),(120,18)))]; V['mt']=[mito(10+i,L_,R_,False,1.1) for i,(L_,R_) in enumerate(((112,16),(80,17),(150,15),(62,17),(100,16)))]; print('mito',time.time()-t0,[len(a[3]) for a in V['mk']+V['mt']])
V['GOL']=GOL;V['SEN']=SEN; pickle.dump(V,open('hucre.pkl','wb'),4)
