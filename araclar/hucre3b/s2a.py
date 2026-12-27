from r3 import *
m=oku('6DPV'); num,rn=ek('6DPV'); k3=oku('3J8Y'); n3,_=ek('3J8Y')
def ca(mm,nn,ch,ad=None): q=(mm.ch==ch)&(mm.name=='CA'); return {(ad or ch,n):x for n,x in zip(nn[q],mm.x[q])}
def fit(a,b): o=[k for k in a if k in b]; A=np.array([a[k] for k in o]);B=np.array([b[k] for k in o]); R,t=cakis(A,B); return R,t,np.sqrt(((A@R.T+t-B)**2).sum(1).mean()),len(o)
d0={**ca(m,num,'A','a'),**ca(m,num,'B','b')}; R,t,e,n=fit(d0,{**ca(m,num,'C','a'),**ca(m,num,'D','b')}); print('yan komsu',np.degrees(np.arccos((np.trace(R)-1)/2)),R[2].round(4),'rmsd',e)
aci=np.arctan2(R[1,0],R[0,0]); I=np.eye(2)-R[:2,:2]; mer=np.linalg.solve(I,t[:2]); print('merkez',mer,'aci',np.degrees(aci),'yukselme',t[2],'yaricap',np.linalg.norm(m.x[m.ch=='A'].mean(0)[:2]-mer))
R2,t2,e2,_=fit(d0,{**ca(m,num,'K','a')}); print('boyuna',t2,e2)
a3={**ca(k3,n3,'A','a'),**ca(k3,n3,'B','b')}; R3,t3,e3,n=fit(a3,d0); print('kinezin hizasi rmsd',e3,n)
np.savez('s2.npz',mer=mer,aci=aci,yuk=t[2],boy=abs(t2[2]),R3=R3,t3=t3)
q=k3.ch=='K'; x=k3.x[q]@R3.T+t3; print('K',x.mean(0),'radyal',np.linalg.norm(x.mean(0)[:2]-mer), 'uc',n3[q].min(),n3[q].max()); w=(k3.ch=='K')&(k3.name=='CA')&(n3==n3[q].max()); print('son CA',(k3.x[w]@R3.T+t3))
l=oku('1D7M'); print('sarmal',l.x.shape,np.ptp(l.x,0)); u,s,v=np.linalg.svd(l.x-l.x.mean(0),full_matrices=False); print(np.ptp((l.x-l.x.mean(0))@v[0]))
