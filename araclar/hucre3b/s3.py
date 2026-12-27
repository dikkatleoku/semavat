from lipit import *
import json,sys
T=9.0
d=np.load('s3.npz'); es=json.load(open('s3es.json')); Zk=d['eks']; Xk=norm(d['a']); Yk=np.cross(Zk,Xk); B=np.stack([Xk,Yk,Zk]); o=d['o']; S=[oku(k) for k in('8H9S','8H9T','8H9U')]; NUM=[ek(k)[0] for k in('8H9S','8H9T','8H9U')]
def yer(i,x): return (x@d['R'][i].T+d['T'][i]-o)@B.T
AC=[0,-122.1,-256.2,-360.]; TS=[0,122.1/360,256.2/360,1]
ROT=list('12345678GHI'); STA=[c for c in np.unique(S[0].ch) if c not in ROT and c!='J']
rk={'A':(.80,.36,.26),'B':(.76,.33,.27),'C':(.83,.40,.27),'D':(.86,.64,.30),'E':(.88,.67,.34),'F':(.83,.60,.28),'O':(.52,.36,.62),'K':(.24,.60,.55),'L':(.30,.66,.60),'M':(.34,.55,.62),'N':(.20,.58,.44),'Q':(.40,.66,.52),'R':(.30,.52,.48),'S':(.36,.60,.56),'T':(.42,.62,.60),'P':(.30,.56,.60),'G':(.50,.58,.92),'H':(.58,.66,.95),'I':(.66,.72,.96)}
for i,c in enumerate('12345678'): rk[c]=(.34,.46,.86) if i%2 else (.50,.62,.95)
rk['1']=(.98,.90,.55)
# dönen parça
m=S[0]; q=np.isin(m.ch,ROT)&np.isin(m.name,m.name); xr=yer(0,m.x[q]); mr=m.sec(q); ROTOR=kure(xr,yar(mr),renkle(mr,np.array([rk[c] for c in mr.ch]),.04))
# duran parça: üç ölçülmüş durum arasında yumuşak geçiş (ortak atomlar)
anah=[]
for i in range(3):
    mm=S[i]; ters={v:k for k,v in es[i].items()}; q=np.isin(mm.ch,STA); x=yer(i,mm.x[q]); anah.append({(ters.get(c,c),n,a):p for c,n,a,p in zip(mm.ch[q],NUM[i][q],mm.name[q],x)})
ort=[k for k in anah[0] if k in anah[1] and k in anah[2]]; XS=np.array([[a[k] for k in ort] for a in anah],np.float32); el={(c,n,a):e for c,n,a,e in zip(m.ch,NUM[0],m.name,m.el)}; ko=np.array([k[0] for k in ort]); rs=np.unique([f'{k[0]}{k[1]}' for k in ort],return_inverse=True)[1]
ms=Mol(XS[0],np.array([el[k] for k in ort]),ko,rs,np.array([k[2] for k in ort])); ys=yar(ms); STATOR=kure(XS[0],ys,renkle(ms,np.array([rk[c] for c in ko]),.045)); print('duran atom',len(ort),'donen',len(xr))
def stator(u):
    k=0 if u<TS[1] else 1 if u<TS[2] else 2; f=(u-TS[k])/(TS[k+1]-TS[k]); f=float(yum((f-.15)/.7)); guncelle(STATOR,XS[k]*(1-f)+XS[(k+1)%3]*f,ys)
KOPYA=kure(np.vstack([XS[0],xr]),np.r_[ys,yar(mr)],np.vstack([renkle(ms,np.array([rk[c] for c in ko]),.045),renkle(mr,np.array([rk[c] if c!='1' else rk['2'] for c in mr.ch]),.04)]))
OZ={k:XS[0][ko==k].mean(0) for k in 'ABCDEF'}
if __name__=='__main__': print({k:v.round() for k,v in OZ.items()}, 'z arasi',XS[0][:,2].min(),XS[0][:,2].max(), 'c halka',xr[np.isin(mr.ch,list('12345678'))][:,2].min(),xr[np.isin(mr.ch,list('12345678'))][:,2].max(),'N',XS[0][ko=='N'].mean(0))
# zar
dal=lambda x,y:3.0*np.sin(x*.012+.6)*np.cos(y*.01); zc=xr[np.isin(mr.ch,list('12345678'))]; ZM=(zc[:,2].min()+zc[:,2].max())/2+1
eng=np.vstack([XS[0],xr]); eng=eng[np.abs(eng[:,2]-ZM)<34]-(0,0,ZM)
KOP=[((-215,175),.9),((40,330),2.4),((250,205),4.0),((-60,560),.3),((-330,470),1.6),((330,520),3.3)]
eng2=[eng]+[eng@eks((0,0,1),a).T+np.array((*p,0)) for p,a in KOP]
f='zar3.npz'
if not os.path.exists(f): zx,zr,zc_=duz_zar(-520,520,-14,900,engel=np.vstack(eng2),dalga=dal); np.savez(f,x=zx,r=zr,c=zc_)
z_=np.load(f); ZAR=kure(z_['x']+(0,0,ZM),z_['r'],z_['c'])
# ATP, ADP, fosfat: yapının içindeki gerçek moleküller
def ligand(ad):
    num,rn=ek('8H9S'); q=rn==ad; r0=m.res[q][0]; w=m.res==r0; x=m.x[w]; mm=m.sec(w); c=np.array([{'C':(.96,.80,.36),'N':(.45,.60,.95),'O':(.95,.42,.28),'P':(1.0,.62,.12)}.get(e,(.9,.9,.9)) for e in mm.el]); return x-x.mean(0),yar(mm)*1.12,c,mm
def lig(ad,k=None,gr=0):
    x,r,c,mm=ligand(ad); c=c*(1-gr)+np.array((.60,.68,.80))*gr; return kure(x,r,c,np.full(len(x),1.)),mm,x
ATP,ma,xa=lig('ATP'); ADP,md,xd=lig('ADP',gr=.55)
HP=kure(np.zeros((1,3)),1.0,(1.,.80,.30),np.ones(1))
KA=takim(); g=np.random.default_rng(21); CEV=[]
for _ in range(20000):
    if len(CEV)>=46: break
    y=g.uniform(140,950); dd=620+y; p=np.array((g.uniform(-dd*.42,dd*.42),y,g.uniform(-dd*.30-40,-95))); k=g.choice([0,1,2,3,4,8,9],p=[.18,.18,.12,.12,.2,.1,.1]); r=KA[k][1]*.8
    if np.hypot(p[0],max(0,p[1])*.8)<120+r or any(np.hypot(p[0]-a[0],p[1]-a[1])<95+r for a,_ in KOP) or p[2]+r>ZM-34: continue
    if all(np.linalg.norm(p-q[1])>.85*(r+q[2]) for q in CEV): CEV.append((k,p,r,donrast(g),g.normal(size=3),g.uniform(0,6.28,3),g.integers(1,3,3)))
g=np.random.default_rng(5); PRO=[(np.array((g.uniform(-330,330),g.uniform(-60,420),ZM+36+abs(g.normal(0,34)))),g.uniform(0,6.28,3),g.integers(1,4,3)) for _ in range(150)]
def egri(P_,u):
    P_=np.array(P_,float); n=len(P_)-1; s=np.clip(u,0,1)*n; i=min(int(s),n-1); f=s-i; a,b,c,e=P_[max(0,i-1)],P_[i],P_[i+1],P_[min(n,i+2)]; return .5*(2*b+(c-a)*f+(2*a-5*b+4*c-e)*f*f+(3*b-a-3*c+e)*f**3)
def molyol(u):                                                   # her β alt birimi: açılınca ATP çıkar, ADP girer
    l=[];iz={}
    for j,(k,ts) in enumerate((('E',0.0),('F',TS[1]),('D',TS[2]))):
        v=(u-ts+.06)%1; m0=OZ[k]; y=np.array((m0[0],m0[1],0)); y=norm(y); ic=m0+y*2+np.array((0,0,-4)); 
        yan=np.sign(y[0]) if abs(y[0])>.25 else 1.0; dis=ic+y*58; on=np.array((yan*150,-70,-165+20*j)); uz=np.array((yan*330,-60,-120+30*j))
        if v<.42: p=egri([ic,dis,on,uz],yum(v/.42*.98+.01)*.5+v/.42*.5); s=min(1,v*30)*min(1,(.42-v)*14); l.append(orn(ATP,eks((.3,1,.2),6*v+j),p,1.45*s+.01,(1,1,1),0,.9*s,2)); iz['ATP%d'%j]=(p,s)
        w=(u-ts-.10)%1
        if w<.40: p=egri([np.array((-yan*300,-60,-205+14*j)),np.array((-yan*150,-80,-190)),ic+y*60+np.array((0,0,-20)),ic],yum(w/.40)); s=min(1,w*10)*min(1,(.40-w)*30); l.append(orn(ADP,eks((1,.4,.2),5*w+j),p,1.45*s+.01,(1,1,1),0,.12*s,2)); iz['ADP%d'%j]=(p,s)
    return l,iz
def protonlar(t,u):
    l=[]; a=2*np.pi*t/T
    for p,f,k in PRO: q=p+np.array([np.sin(a*k[i]+f[i]) for i in range(3)])*np.array((16,14,8)); q[2]=max(q[2],ZM+31); l.append(orn(HP,np.eye(3),q,2.1,(1,.80,.32),0,1.5,2))
    # a alt biriminin yarım kanalları: giriş üstten, çıkış alttan; arada c halkasıyla bir tur
    r=25.; 
    for i in range(8):
        th=np.radians(-360*u)+i*np.pi/4; p=np.array((r*np.cos(th),r*np.sin(th),ZM-1)); l.append(orn(HP,np.eye(3),p*np.array((1.22,1.22,1)),1.9,(1,.80,.32),0,1.6 if np.sin(th)<.2 else .8,2))
    for i in range(3):
        f=(8*u+i)/3%1; l.append(orn(HP,np.eye(3),egri([(62,-46,ZM+62),(50,-30,ZM+40),(40,-22,ZM+20),(31,-14,ZM+1)],f),2.1*min(1,f*6),(1,.80,.32),0,1.8,2))
        l.append(orn(HP,np.eye(3),egri([(31,-10,ZM-3),(42,-24,ZM-20),(56,-44,ZM-44),(90,-60,ZM-84)],f),2.1*min(1,(1-f)*4),(1,.80,.32),0,1.8,2))
    return l
def kare(t,ss=2,w=1440,h=792,**kw):
    u=(t/T)%1; stator(u); l=[orn(ZAR),orn(STATOR),orn(ROTOR,eks((0,0,1),np.radians(-360*u)))]
    for p,a in KOP: l.append(orn(KOPYA,eks((0,0,1),a),(*p,0)))
    mm,iz=molyol(u); l+=mm; l+=protonlar(t,u); a=2*np.pi*t/T
    for k,p,r,R,e,fa,ks in CEV: l.append(orn(KA[k][0],eks(e,.22*np.sin(a+fa[0]))@R,p+np.array([np.sin(a*ks[i]+fa[i]) for i in range(3)])*6))
    goz=(34*np.sin(a),-690,ZM+34+10*np.cos(a)); he=(0,0,ZM-66)
    P_=dict(z0=640,zl=300,gr=270,gm=(0,60,ZM-50),vb=250,vm=(0,90,ZM-60),vn=128,lc=(2.15,1.90,1.62),L=norm((-.55,-.80,.62)),Lr=norm((.85,.2,-.1)),gok=(.52,.46,.50),yer=(.20,.12,.12),sis=(.120,.050,.040),sis2=(.022,.008,.012),odak=690,aci=40,cocmax=17,spec=.4,vao_g=1.0,sss=.45,ao_r=8); P_.update(kw)
    img,kt=cek(l,goz,he,43,ss=ss,bloom=.55,w=w,h=h,**P_); return img,kt,iz
if __name__=='__main__':
    import time
    for t in [float(a) for a in sys.argv[1:]]:
        s=time.time(); img,k,iz=kare(t); print(t,round(time.time()-s,2),'sn'); kaydet(f's3_{t}.png',img)
