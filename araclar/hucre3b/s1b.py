from s1 import *
from scipy.interpolate import CubicSpline
T=10.0; DON=2                                                   # döngü süresi ve içindeki uzama sayısı
# ------- gövde: öndeki parçalar bütün artıklar olarak kaldırıldı
z=ort[:,2]; esik=np.where(z>45,-5+.36*(z-50),np.where(z>-12,-9.0,np.interp(z,[-34,-12],[7,-9])))
esik=esik+4*np.sin(ort[:,0]*.06)*np.cos(z*.05)
q=govde&(ort[:,1]>esik); GOV=kure(X[q],yar(m)[q],renkle(m.sec(q),T_[q]))
q=govde; g2=np.random.default_rng(1); TAM=kure(X[q],yar(m)[q],renkle(m.sec(q),T_[q]))
# ------- tRNA: tek gövde, ölçülmüş duruşlar
wP=m.ch=='Pt'; xt=X[wP]; tn=num[wP]; tp=m.name[wP]=='P'; c0=xt.mean(0); ref=dict(zip(tn[tp],xt[tp]-c0))
def durus(kod,ch):
    k=oku(kod); n,_=ek(kod); w=(k.ch==ch)&(k.name=='P'); x=k.x[w]
    if kod!='8G61': R,t=hiz(kod); x=x@R.T+t
    x=yer(x); d=dict(zip(n[w],x)); o=[i for i in ref if i in d]; R,t=cakis(np.array([ref[i] for i in o]),np.array([d[i] for i in o])); return mq(R),t
D={'AT':durus('8G5Z','At'),'AA':durus('8G61','At'),'AP':durus('6Y57','D4'),'PP':durus('8G61','Pt'),'PE':durus('6Y57','B4')}
D['EE']=(D['PE'][0],D['PE'][1]+np.array((-22,-6,-2))); D['CIK']=(slerp(D['PE'][0],mq(eks((0,1,.3),1.2)@qm(D['PE'][0])),1),D['PE'][1]+np.array((-210,-90,10))); D['GEL']=(mq(eks((.2,1,.2),-.9)@qm(D['AT'][0])),D['AT'][1]+np.array((250,-70,-30)))
def kc(b): return renkle(m.sec(wP),b)
TRN=kure(xt-c0,yar(m)[wP],kc((.17,.60,.52)))
e=oku('8G5Z'); w=e.ch=='EF'; R5,t5=hiz('8G5Z'); xe=yer(e.x[w]@R5.T+t5); EF=kure(xe-D['AT'][1],yar(e.sec(w)),renkle(e.sec(w),(.62,.42,.66))); RAT=qm(D['AT'][0])
def gecis(a,b,u): u=yum(u); return slerp(D[a][0],D[b][0],u),D[a][1]*(1-u)+D[b][1]*u
def trna(f):                                                    # f: 0 → 3 ; her birim bir uzama adımı
    if f<.42: q,p=gecis('GEL','AT',f/.36); p=p+np.array((0,0,26*np.sin(np.pi*yum(f/.36)))); 
    elif f<.60: q,p=gecis('AT','AA',(f-.44)/.14)
    elif f<.70: q,p=gecis('AA','AA',0)
    elif f<.82: q,p=gecis('AA','AP',(f-.70)/.12)
    elif f<1: q,p=gecis('AP','PP',(f-.82)/.14)
    elif f<1.70: q,p=gecis('PP','PP',0)
    elif f<1.82: q,p=gecis('PP','PE',(f-1.70)/.12)
    elif f<2.0: q,p=gecis('PE','EE',(f-1.82)/.14)
    else: q,p=gecis('EE','CIK',(f-2.05)/.6)
    return q,p
# ------- mRNA
pr=X[(m.ch=='mR')&(m.name=='P')]
yol=np.array([(-620,-150,-120),(-400,-95,-34),(-250,-62,-66),(-140,-34,-34),(-70,-10,-46),(-34,12,-32),*pr[1:-1:2],(33,14,-36),(62,-6,-50),(120,-34,-34),(230,-60,-70),(380,-92,-36),(620,-150,-90)],float)
u=np.r_[0,np.cumsum(np.linalg.norm(np.diff(yol,axis=0),axis=1))]; sp=CubicSpline(u,yol); uu=np.linspace(0,u[-1],6000); pp=sp(uu); al=np.r_[0,np.cumsum(np.linalg.norm(np.diff(pp,axis=0),axis=1))]; oz=al[np.argmin(np.linalg.norm(pp-pr[4],axis=1))]
def ypt(s): s=np.atleast_1d(s)*6.1+oz; return np.stack([np.interp(s,al,pp[:,k]) for k in range(3)],-1)
NT=[]
for i,rr in enumerate(np.unique(m.res[m.ch=='mR'])[2:8]):
    w=m.res==rr; x=X[w]; nm=m.name[w]; P0=x[nm=='P'][0]; k=np.argmin(np.linalg.norm(pr-P0,axis=1)); t=norm(pr[k+1]-pr[k-1]); b=x[nm=="C1'"][0]-P0; b=norm(b-t*(b@t)); F=np.stack([t,b,np.cross(t,b)]); baz=np.array([not('P' in a or "'" in a) for a in nm])
    c=np.where(baz[:,None],[(.92,.50,.30),(.95,.78,.36),(.62,.42,.80),(.35,.62,.86)][i%4],(.80,.20,.30)); NT.append((kure((x-P0)@F.T,yar(m)[w],renkle(m.sec(w),c,.03))))
def mrna(kay):
    l=[]
    for i in range(-95,100):
        s=i-kay; p=ypt([s-.6,s,s+.6]); t=norm(p[2]-p[0]); fi=np.sign(s)*max(0,abs(s)-7)*.55; b=eks(t,fi)@np.array((0,-1.,.1)); b=norm(b-t*(b@t)); F=np.stack([t,b,np.cross(t,b)]); l.append(orn(NT[i%6],F.T,p[1]))
    return l
# ------- yeni protein: tünelde açık zincir, çıkınca sarmal
R6,t6=hiz('6OLI'); n6=oku('6OLI'); ca=yer(n6.x[(n6.ch=='y')&(n6.name=='CA')]@R6.T+t6)[::-1]
uz=np.array([ca[0],*ca[4:-1:5],ca[-1],(-12,18,128),(-6,8,143),(6,-6,155)]); us=np.r_[0,np.cumsum(np.linalg.norm(np.diff(uz,axis=0),axis=1))]; zs=CubicSpline(us,uz); LT=us[-1]; nT=LT/3.0
eksen=np.array([(6,-6,155),(24,-14,163),(56,-26,160),(92,-40,150),(130,-54,146),(170,-66,154),(230,-84,176),(320,-110,200)],float); es=np.r_[0,np.cumsum(np.linalg.norm(np.diff(eksen,axis=0),axis=1))]; ez=CubicSpline(es,eksen)
def zin(i):                                                     # i. amino asidin yeri (kesirli olabilir)
    if i<nT: return zs(max(0,i*3.0))
    h=(i-nT)*1.55; h=min(h,es[-1]-1); p=ez(h); t=norm(ez(h,1)); a=norm(np.cross(t,(0,0,1))); b=np.cross(t,a); f=np.radians(100)*(i-nT); r=2.3*min(1,(i-nT)/3); return p+r*(np.cos(f)*a+np.sin(f)*b)
AA=[]; g8=oku('1U8F'); gn,gr=ek('1U8F')
for ad,c in(('LEU',(.95,.68,.20)),('LYS',(.93,.52,.18)),('PHE',(.98,.78,.36)),('GLU',(.90,.60,.28))):
    r0=g8.res[(gr==ad)&(g8.name=='CB')][3]; w=g8.res==r0; x=g8.x[w]; nm=g8.name[w]; A=x[nm=='CA'][0]; t=norm(x[nm=='C'][0]-x[nm=='N'][0]); b=x[nm=='CB'][0]-A; b=norm(b-t*(b@t)); F=np.stack([t,b,np.cross(t,b)]); AA.append(kure((x-A)@F.T,yar(g8.sec(w)),renkle(g8.sec(w),c,.02)))
def zincir(kay,ilk=0):
    l=[]
    for i in range(ilk,int(nT)+190):
        s=i+kay
        if s<0: continue
        p0,p,p1=zin(s-.5) if s>.5 else zin(0),zin(s),zin(s+.5); t=norm(p1-p0+1e-6)
        if s<nT: f=np.pi*s*.94; a=norm(np.cross(t,(0,1,0))); b=np.cos(f)*a+np.sin(f)*np.cross(t,a)
        else: h=min((s-nT)*1.55,es[-1]-1); b=p-ez(h); 
        b=b-t*(b@t); b=norm(b+1e-6); F=np.stack([t,b,np.cross(t,b)]); l.append(orn(AA[i%2],F.T,p))
    return l
# ------- çevre
KA=takim(); g=np.random.default_rng(11); CEV=[]
def bos(p,r):
    if np.hypot(p[0],(p[2]-20))<175+r and p[1]<190+r: return False
    if p[1]<60 and abs(p[2]+45)<45+r: return False
    if p[1]<120 and p[0]>0 and abs(p[2]-165)<38+r: return False
    if p[1]<60 and p[0]>90 and abs(p[2])<70+r: return False
    return all(np.linalg.norm(p-q[1])>.82*(r+q[2]) for q in CEV)
den=0
while len(CEV)<120 and den<40000:
    den+=1; y=g.uniform(-60,1100) if g.random()<.9 else g.uniform(-330,-160); d=1050+y; hw=d*.32+60; p=np.array((g.uniform(-hw,hw),y,20+g.uniform(-hw*.58,hw*.58))); k=g.choice(len(KA),p=np.array([.13,.13,.12,.12,.14,.09,.05,.04,.08,.10])); r=KA[k][1]*.8
    if y<-100 and np.hypot(p[0]/1.7,p[2]-20)<150: continue
    if bos(p,r): CEV.append((k,p,r,donrast(g),g.normal(size=3),g.uniform(0,6.28,3),g.integers(1,3,3)))
print('cevre',len(CEV))
RIB2=[((-470,560,-40),eks((0,0,1),1.1)@eks((1,0,0),.5)),((560,820,150),eks((1,1,0),1.9))]
def kare(t,ss=2,w=1440,h=792,**kw):
    c=t/T*DON; n=int(np.floor(c)); f=c-n; l=[orn(GOV)]
    tr=yum((f-.72)/.24); par=0
    for d in(0,1,2):
        q,p=trna(f+d); R=qm(q)
        if d==2 and f>.66: continue
        l.append(orn(TRN,R,p))
    # uzama faktörü: tRNA'yı getirir, sonra ayrılır
    q,p=trna(min(f,.42)); R=qm(q)@RAT.T; ay=yum((f-.44)/.34)
    if f<.80: l.append(orn(EF,R@eks((0,1,0),.8*ay),p+R@np.zeros(3)+ay*np.array((260,-130,60))))
    bag=yum((f-.60)/.05); kay=(n%DON)+tr
    l+=mrna(3*kay)
    # zincir: bağ kurulana kadar yeni amino asit tRNA'nın ucunda bekler
    uc=xt[np.isin(tn,[76])]-c0; q,p=trna(f); ucp=(uc@qm(q).T+p).mean(0); 
    l+=zincir(tr+(0 if n%2==0 else 0)-0,1) if False else zincir_(n,tr)
    if f<.9: l.append(orn(AA[(n+1)%2],eks((0,1,0),1.),ucp*(1-tr)+zin(1.0)*tr*1.0))
    isil=np.exp(-((f-.62)/.035)**2)
    if isil>.02: l.append(orn(ISIK,np.eye(3),zin(.6)+np.array((0,-6,0)),1+1.5*isil,(1,.85,.45),0,9*isil,2))
    for k,p,r,R,e,fa,ks in CEV:
        a=2*np.pi*t/T; o=np.array([np.sin(a*ks[i]+fa[i]) for i in range(3)])*np.array((9,9,7)); l.append(orn(KA[k][0],eks(e,.22*np.sin(a+fa[0]))@R,p+o))
    for p,R in RIB2: l.append(orn(TAM,eks((0,0,1),.05*np.sin(2*np.pi*t/T))@R,p))
    sal=2*np.pi*t/T; goz=(70*np.sin(sal),-1060,40+26*np.cos(sal)); he=(30,0,24)
    P_=dict(z0=960,zl=520,gr=300,gs=2048,gm=(20,0,20),vb=300,vm=(20,40,20),vn=128,lc=(2.05,1.93,1.72),L=norm((-.5,-.72,.72)),Lr=norm((.85,.35,.2)),sis=(.030,.092,.125),sis2=(.006,.017,.032),odak=1050,aci=34,cocmax=17,spec=.4,vao_g=1.15,sss=.45); P_.update(kw)
    return cek(l,goz,he,30,ss=ss,bloom=.35,w=w,h=h,**P_)
ISIK=kure(np.zeros((1,3)),2.2,(1,1,1),np.ones(1))
def zincir_(n,tr):
    # sıra numarası dışa doğru artar; her uzamada bütün zincir bir yer ilerler
    l=[]
    for i in range(1,int(nT)+190):
        s=i-1+1.0+tr-0.0; p0,p,p1=zin(max(0,s-.5)),zin(s),zin(s+.5); t=norm(p1-p0+1e-6)
        if s<nT: f=np.pi*s*.94; a=norm(np.cross(t,(0,1,0))); b=np.cos(f)*a+np.sin(f)*np.cross(t,a)
        else: b=p-ez(min((s-nT)*1.55,es[-1]-1))
        b=b-t*(b@t); b=norm(b+1e-6); F=np.stack([t,b,np.cross(t,b)]); l.append(orn(AA[(i+n)%2],F.T,p))
    return l
if __name__=='__main__':
    import time
    for t in [float(a) for a in sys.argv[1:]]:
        s=time.time(); img,k=kare(t); print(t,round(time.time()-s,2),'sn'); kaydet(f's1_{t}.png',img)
