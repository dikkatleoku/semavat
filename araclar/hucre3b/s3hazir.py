from r3 import *
S=[oku(k) for k in('8H9S','8H9T','8H9U')]; NUM=[ek(k)[0] for k in('8H9S','8H9T','8H9U')]; CR=list('12345678')
def ca(i,ch): m=S[i]; q=np.isin(m.ch,ch)&(m.name=='CA'); return {(c,n):x for c,n,x in zip(m.ch[q],NUM[i][q],m.x[q])}
def fit(a,b): o=[k for k in a if k in b]; A=np.array([a[k] for k in o]);B=np.array([b[k] for k in o]); R,t=cakis(A,B); return R,t,np.sqrt(((A@R.T+t-B)**2).sum(1).mean()),len(o)
# sabit parça (a alt birimi, çevre sapı) üzerinden hizala
sab=['N','R','K']; tr=[(np.eye(3),np.zeros(3))]
for i in(1,2): R,t,e,n=fit(ca(i,['N']),ca(0,['N'])); print('durum',i+1,'a alt birimi rmsd',e,n); tr.append((R,t))
c=ca(0,CR); mer=np.array([np.mean([x for (h,n),x in c.items() if h==k],0) for k in CR]); o=mer.mean(0); u,s,vt=np.linalg.svd(mer-o); eks=vt[2]
f1=S[0].x[np.isin(S[0].ch,list('ABCDEF'))].mean(0); 
if (f1-o)@eks>0: eks=-eks          # yukarı: F1'den uzağa (zarlar arası boşluk tarafı)
print('F1 uzaklik',(f1-o)@eks)
aa=S[0].x[S[0].ch=='N'].mean(0)-o; print('a yonu',aa-eks*(aa@eks))
kon=lambda i,ch:(S[i].x[S[i].ch==ch]@tr[i][0].T+tr[i][1]).mean(0)
es=[{k:k for k in 'ABCDEF'}]
for i in(1,2):
    d={}
    for k in'ABCDEF':
        grup='ABC' if k in'ABC' else 'DEF'; p=kon(0,k); d[k]=min(grup,key=lambda q:np.linalg.norm(kon(i,q)-p))
    es.append(d); print(i+1,d,[round(float(np.linalg.norm(kon(i,d[k])-kon(0,k))),1) for k in'ABCDEF'])
ac=[0]
for i in(1,2):
    a={k:x@tr[i][0].T+tr[i][1] for k,x in ca(i,['G']).items()}; R,t,e,n=fit(ca(0,['G']),a); w=np.array((R[2,1]-R[1,2],R[0,2]-R[2,0],R[1,0]-R[0,1])); aci=np.degrees(np.arctan2(np.linalg.norm(w),np.trace(R)-1)); sg=np.sign(w@eks); print('rotor',i+1,aci*sg,'rmsd',e,'eksen uyumu',abs(norm(w)@eks)); ac.append(aci*sg)
np.savez('s3.npz',o=o,eks=eks,a=aa-eks*(aa@eks),ac=ac,R=np.array([t[0] for t in tr]),T=np.array([t[1] for t in tr])); import json; json.dump(es,open('s3es.json','w'))
for i in range(3):
    b=gemmi.cif.read(P+('8H9S','8H9T','8H9U')[i]+'.cif.gz').sole_block(); print([(r[0],r[1]) for r in b.find('_pdbx_nonpoly_scheme.',['mon_id','pdb_strand_id'])][:24])
