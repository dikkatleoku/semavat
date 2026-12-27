from r3 import *
import re
b=gemmi.cif.read(P+'6Y0G.cif.gz').sole_block(); t={r[0]:r[1] for r in b.find('_entity.',['id','pdbx_description'])}; p={r[0]:r[1] for r in b.find('_entity_poly.',['entity_id','pdbx_strand_id'])}
print([(p[k],t[k][:40]) for k in p if not re.search('ribosomal protein|60S|40S',t[k],re.I)])
for k in('8G61','8G5Z','6Y57','6Y0G','6OLI'): oku(k)
def Pat(kod,ch):
    m=oku(kod); num,rn=ek(kod); q=(m.ch==ch)&(m.name=='P'); return dict(zip(num[q],m.x[q])),m,num
ref,m0,n0=Pat('8G61','L5')
for kod,ch in(('8G5Z','L5'),('6Y57','L5'),('6Y0G','L5'),('6OLI','t')):
    d,m,n=Pat(kod,ch); o=[i for i in ref if i in d]; A=np.array([d[i] for i in o]);B=np.array([ref[i] for i in o]); R,T=cakis(A,B); e=np.linalg.norm(A@R.T+T-B,axis=1); g=e<np.median(e)*3; R,T=cakis(A[g],B[g]); print(kod,len(o),'rmsd',np.sqrt((np.linalg.norm(A[g]@R.T+T-B[g],axis=1)**2).mean())); np.savez(f'hiza_{kod}.npz',R=R,T=T)
m=oku('6OLI'); num,rn=ek('6OLI'); q=(m.ch=='y')&(m.name=='CA'); print('yeni zincir',q.sum(),list(zip(num[q],rn[q]))[:3]); print({c:int(((oku('6Y0G').ch==c)&(oku('6Y0G').name=='P')).sum()) for c in('A4','B4','C4','D4')})
