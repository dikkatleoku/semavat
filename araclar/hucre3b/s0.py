from hgeo import *
import pickle,sys
T=10.0
V=pickle.load(open('hucre.pkl','rb')); GOL,SEN=V['GOL'],V['SEN']; g=np.random.default_rng(2024)
def m4(a): return ag(a[0],a[1],a[2],a[3])
zv,zn,zc,zt,DIS,IC,ZN_=V['zar']; ZAR=ag(zv,zn,zc,zt); (cv_,cn,cc,ct_),(px,pr,pc),(kx,kr,kc),NC=V['cek']; CEK=ag(cv_,cn,cc,ct_); POR=kure(px,pr,pc); KRO=kure(kx,kr,kc)
ev,en,et=V['er']; dnE=(cekirdek_ici(ev))*143; ea=sinus(90,7,.04)(*ev.T); sh=np.clip((dnE-60)/60,0,1)[:,None]; ec=np.array((.28,.45,.56))*(1-sh)+np.array((.30,.49,.52))*sh; ec=ec*(1+.07*ea)[:,None]; ER=ag(ev,en,ec,et)
GG=m4(V['golgi']); MK=[m4(a) for a in V['mk']]; MT=[m4(a) for a in V['mt']]; Lk=[104,88,120]; Lt=[112,80,150,62,100]
# golgi duruşu: kenarları ve kat kat yapısı kameraya görünsün
GR=np.stack([norm((.28,.90,.10)),norm(np.cross(norm((.90,-.30,.26)),norm((.28,.90,.10)))),norm((.90,-.30,.26))],1); GR[:,1]=np.cross(GR[:,2],GR[:,0]); GR[:,1]/=np.linalg.norm(GR[:,1]); GR[:,2]=np.cross(GR[:,0],GR[:,1])
def icte(p,o=.86): return np.linalg.norm(p)<o*hucre_r(p/np.linalg.norm(p))
def dnuc(p): return cekirdek_ici(p)*143
def er_bolge(p,pay=0): a=np.arctan2((p[1]-NM[1])/NR[1],(p[0]-NM[0])/NR[0]); return dnuc(p)<104*np.exp(-((a+.10)/.95)**4)+10+pay
MIT=[]
def yerlestir(ori,L_,R_,tip,no):
    p,ax=ori; e=[p+ax*s*L_/2 for s in(-1,-.5,0,.5,1)]
    for q in e:
        if not icte(q,.80) or dnuc(q)<R_+9 or er_bolge(q,R_+2) or np.linalg.norm((q-GOL)/(68,88,56))<1.12 or np.linalg.norm(q-SEN)<R_+26: return False
        for (p2,a2,L2,R2,_,_,_) in MIT:
            t=np.clip((q-p2)@a2,-L2/2,L2/2); 
            if np.linalg.norm(q-p2-a2*t)<R_+R2+6: return False
    MIT.append((p,ax,L_,R_,tip,no,None)); return True
KNM=norm((0,-.50,.87))
EL=[((330,-150,26),(.9,-.25)),((60,-236,22),(1,.10)),((-330,-170,22),(.8,-.55)),((392,60,30),(.35,.9)),((-120,-214,16),(1,-.12)),((40,205,34),(1,.25)),((250,150,34),(.95,-.4)),((-395,40,20),(.25,1))]
for i,(p,a) in enumerate(EL):
    ax=np.array((*a,0.)); ax=norm(ax-KNM*(ax@KNM)); ok=yerlestir((np.array(p,float),ax),Lk[i%3],19,'k',i%3); print('kesik mitokondri',i,ok)
for _ in range(60000):
    if len(MIT)>=58: break
    no=g.integers(5); p=np.array((g.uniform(-470,470),g.uniform(-300,300),g.uniform(-120,20))); a=g.uniform(0,6.28); ax=norm((np.cos(a),np.sin(a),g.uniform(-.2,.2))); yerlestir((p,ax),Lt[no],16,'t',no)
print('mitokondri',len(MIT))
# komşu hücreler: uzakta, bulanık
def komsu(t_):
    from scipy.spatial import ConvexHull
    n=9000;i=np.arange(n)+.5;z=1-2*i/n;f=i*2.399963;u=np.stack([np.sqrt(1-z*z)*np.cos(f),np.sqrt(1-z*z)*np.sin(f),z],1);t=ConvexHull(u).simplices;w=1+.05*sinus(t_,6,2.2)(*u.T)+.02*sinus(t_+1,8,7)(*u.T);v=u*w[:,None]*(500,330,210);nn=u/np.array((500,330,210));nn/=np.linalg.norm(nn,axis=1)[:,None];return ag(v,nn,np.clip(np.array((.22,.19,.25))*(1+.16*sinus(t_+2,8,12)(*u.T))[:,None],0,1),t)
KOM=[(komsu(200+3*i),p,a) for i,(p,a) in enumerate((((-930,760,-260),.5),((160,1050,-240),-.2),((1080,620,-300),.9),((-1150,-190,-420),1.3),((1200,-260,-430),-.8),((620,1700,-260),.3),((-620,1750,-300),.1)))]
# lizozom, endozom, peroksizom: hafif pürüzlü küreler
def kurecik(tohum,renk,n=5200,puruz=.05):
    from scipy.spatial import ConvexHull
    i=np.arange(n)+.5; z=1-2*i/n; f=i*2.399963; u=np.stack([np.sqrt(1-z*z)*np.cos(f),np.sqrt(1-z*z)*np.sin(f),z],1); t=ConvexHull(u).simplices; s=sinus(tohum,8,4.5)(*u.T); w=1+puruz*s; return ag(u*w[:,None],u,np.clip(np.array(renk)*(1+.13*s)[:,None],0,1),t)
LZ=[kurecik(1,(.36,.50,.26)),kurecik(2,(.42,.53,.24),puruz=.07),kurecik(3,(.30,.46,.30)),kurecik(4,(.54,.38,.50)),kurecik(5,(.60,.47,.32))]; KS=[kurecik(10+i,c,900,.03) for i,c in enumerate(((.74,.48,.54),(.76,.58,.44),(.50,.56,.70),(.70,.42,.45)))]
LIZ=[]
SEC=[((268,-74,48),15,1),((118,-52,58),12,0),((-262,-196,30),13,2),((430,-60,36),12,0),((-8,-268,20),11,1)]
for p,r,k in SEC: LIZ.append((np.array(p,float),r,k))
for _ in range(20000):
    if len(LIZ)>=34: break
    r=g.uniform(7,14); p=np.array((g.uniform(-480,480),g.uniform(-310,310),g.uniform(-110,34)))
    if not icte(p,.86) or dnuc(p)<r+6 or er_bolge(p,r) or np.linalg.norm((p-GOL)/(68,88,56))<1.15: continue
    if any(np.linalg.norm(p-q[0])<r+q[1]+4 for q in LIZ) or any(np.linalg.norm(p-m_[0]-m_[1]*np.clip((p-m_[0])@m_[1],-m_[2]/2,m_[2]/2))<r+m_[3]+3 for m_ in MIT): continue
    LIZ.append((p,r,int(g.choice(5,p=[.25,.2,.2,.15,.2]))))
# mikrotübüller: sentrozomdan zara
YOL=[];X=[];C=[]
for i in range(96):
    a=g.uniform(0,6.28); u=norm((np.cos(a),np.sin(a),g.uniform(-.35,.10))); son=u*hucre_r(u)*g.uniform(.80,.93); ilk=SEN+norm(son-SEN+(0,0,30))*6; o1=SEN+(son-SEN)*.35+g.normal(0,44,3)*(1,1,.5)+(0,0,8); o2=SEN+(son-SEN)*.72+g.normal(0,48,3)*(1,1,.5)
    tt=np.linspace(0,1,24)[:,None]; q=(1-tt)**3*ilk+3*(1-tt)**2*tt*o1+3*(1-tt)*tt*tt*o2+tt**3*son; kot=np.array([dnuc(p)<4 for p in q])
    if kot.any(): 
        n_=int(np.argmax(kot)); 
        if n_<8: continue
        q=q[:n_]
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]; z=np.arange(0,s[-1],.75); w=np.stack([np.interp(z,s,q[:,k]) for k in range(3)],1); YOL.append(w); X.append(w); C.append(np.tile(np.array((.50,.60,.54))*g.uniform(.85,1.08),(len(w),1)))
MTB=kure(np.concatenate(X),.72,np.concatenate(C)); print('mikrotübül',len(YOL))
X=[]
for c_,ax in((SEN,norm((.8,.5,.35))),(SEN+(15,13,3),norm((-.4,.75,.5)))):
    e1=norm(np.cross(ax,(0,0,1)));e2=np.cross(ax,e1)
    for j in range(9):
        for k in range(3):
            a=j*2*np.pi/9; q=(6.2+1.0*k)*np.array((np.cos(a+.17*k),np.sin(a+.17*k))); z=np.arange(-13,13,.9); X.append(c_+q[0]*e1+q[1]*e2+z[:,None]*ax)
X=np.concatenate(X); SENT=kure(X,1.05,np.tile((.80,.76,.56),(len(X),1)))
# zarın altındaki aktin ağı ve zar proteinleri
X=[];C=[]
for i in range(2600):
    a,b=g.integers(IC.shape[0]),g.integers(90,IC.shape[1]-6); p=IC[a,b]; n=ZN_[a,b]; d=np.cross(n,g.normal(size=3)); d/=np.linalg.norm(d); L_=g.uniform(16,46); z=np.arange(0,L_,.8)[:,None]; X.append(p-n*g.uniform(1,4)+d*z-n*(z*z/900)); C.append(np.tile(np.array((.66,.50,.50))*g.uniform(.8,1.1),(len(z),1)))
AKT=kure(np.concatenate(X),.55,np.concatenate(C))
X=[];C=[];R=[]; pal=np.array(((.70,.54,.44),(.52,.50,.50),(.56,.46,.56),(.68,.47,.44)))
for D_,s_ in((DIS,1),(IC,-1)):
    a=g.integers(D_.shape[0],size=26000); b=(D_.shape[1]*np.sqrt(g.random(26000))).astype(int); X.append(D_[a,b]+s_*ZN_[a,b]*.8);C.append(pal[g.integers(4,size=26000)]*g.uniform(.8,1.05,(26000,1)));R.append(g.uniform(.6,1.25,26000))
ZP=kure(np.concatenate(X),np.concatenate(R),np.concatenate(C))
# ribozomlar: ER katları, dış çekirdek zarı ve serbest kümeler
A=ev[et];ar=np.linalg.norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]),axis=1); me=A.mean(1); dn_=cekirdek_ici(me)*143; w=ar*(np.exp(-np.maximum(dn_-95,0)/16)+.05); f=g.choice(len(et),size=95000,p=w/w.sum()); b=g.dirichlet((1,1,1),len(f)); q=(A[f]*b[:,:,None]).sum(1); nn_=en[et[f]].mean(1); nn_/=np.linalg.norm(nn_,axis=1)[:,None]
rc=np.array((.80,.68,.50))*g.uniform(.82,1.08,(len(q),1)); RE=kure(q+nn_*.7,.95,rc)
X=[]
while len(X)<9500:
    p=np.array((g.uniform(-520,520),g.uniform(-340,340),g.uniform(-150,30)))
    if not icte(p,.93) or dnuc(p)<5: continue
    n_=g.integers(3,13); d=norm(g.normal(size=3)); e=norm(np.cross(d,g.normal(size=3))); r_=n_*.42+1; 
    for i in range(n_): t=i*2.6/r_; X.append(p+r_*(np.cos(t)*d+np.sin(t)*e)+np.cross(d,e)*i*.5) if len(X)<120000 else None
X=[]
def serbest(N):
    P_=np.column_stack([g.uniform(-540,540,N),g.uniform(-350,350,N),g.uniform(-160,34,N)]); u=P_/np.linalg.norm(P_,axis=1)[:,None]; ok=(np.linalg.norm(P_,axis=1)<.94*hucre_r(u))&(cekirdek_ici(P_)*143>5); return P_[ok]
SP=serbest(30000); X=[]
for p in SP[:11000]:
    n_=g.integers(2,11); d=norm(g.normal(size=3)); e=norm(np.cross(d,g.normal(size=3))); r_=n_*.42+1.2; t=np.arange(n_)*2.7/r_; X.append(p+r_*(np.cos(t)[:,None]*d+np.sin(t)[:,None]*e)+np.cross(d,e)*np.arange(n_)[:,None]*.5)
X=np.concatenate(X); RS=kure(X,.95,np.array((.66,.55,.46))*g.uniform(.7,1.08,(len(X),1))); print('ribozom',len(q),len(X))
SV=serbest(190000); TOZ=kure(SV,.6,np.array(((.40,.50,.55),(.46,.43,.54),(.52,.46,.42)))[g.integers(3,size=len(SV))]*g.uniform(.7,1.05,(len(SV),1)))
# duran kesecikler
KEC=[]
for p in SP[11000:]:
    if len(KEC)>=460: break
    yak=np.linalg.norm((p-GOL)/(68,88,56)); 
    if er_bolge(p,4) or yak<.95 or (yak>1.5 and g.random()<.55): continue
    if any(np.linalg.norm(p-m_[0]-m_[1]*np.clip((p-m_[0])@m_[1],-m_[2]/2,m_[2]/2))<m_[3]+7 for m_ in MIT) or any(np.linalg.norm(p-q_[0])<q_[1]+7 for q_ in LIZ): continue
    KEC.append((p,g.uniform(2.6,5.4),int(g.integers(4)),g.uniform(0,6.28,3)))
# hareketli kesecikler: mikrotübül boyunca iki yönde
HAR=[(YOL[i],s,g.random(),g.uniform(3.4,5.2),int(g.integers(4)),int(g.integers(1,3))) for i in g.permutation(len(YOL))[:64] for s in((1,) if g.random()<.7 else (-1,)) if len(YOL[i])>220]
# salgı yolu: ER → Golgi → sağdaki zar → dışarı
sag=norm((.985,-.17,.03)); ZKAP=sag*hucre_r(sag); ZKAP[2]=30
EG1=np.array([(66,-8,52),(92,6,66),(120,14,60),GOL+GR@np.array((-34,-6,-30))]); EG2=np.array([GOL+GR@np.array((40,8,36)),(292,-34,66),(400,-66,56),(480,-84,44),ZKAP+(-6,0,6),ZKAP+(16,-2,8)])
def egri(P_,u):
    n=len(P_)-1; s=np.clip(u,0,1)*n; i=min(int(s),n-1); f=s-i; a,b,c,e=P_[max(0,i-1)],P_[i],P_[i+1],P_[min(n,i+2)]; return .5*(2*b+(c-a)*f+(2*a-5*b+4*c-e)*f*f+(3*b-a-3*c+e)*f**3)
PRT=kure(g.normal(0,3.2,(26,3)),1.25,np.tile((.96,.70,.72),(26,1)))
def kare(t,ss=2,w=1440,h=792,goz=None,he=None,fov=39.5,**kw):
    a=2*np.pi*t/T; l=[orn(ZAR),orn(ZP),orn(AKT),orn(CEK),orn(POR),orn(KRO),orn(ER),orn(RE),orn(RS),orn(TOZ),orn(MTB),orn(SENT)]
    l.append(orn(GG,eks((1,0,0),.02*np.sin(a))@GR,GOL))
    for id_,p,b in KOM: l.append(orn(id_,eks((0,0,1),b),p))
    for i,(p,ax,L_,R_,tip,no,_) in enumerate(MIT):
        z=KNM if tip=='k' else norm(np.cross(ax,np.cross((0,0,1),ax))); y=np.cross(z,ax); R=np.stack([ax,y,z],1); R=eks(z,.045*np.sin(a+i*1.7))@R; l.append(orn((MK if tip=='k' else MT)[no],R,p+np.array((2.2*np.sin(a+i),2.0*np.cos(a+1.3*i),1.2*np.sin(a+2.1*i))),1.0 if tip=='k' else 1.0))
    for i,(p,r,k) in enumerate(LIZ): l.append(orn(LZ[k],eks((.3,.2,1),.3*np.sin(a+i)),p+3*np.array((np.sin(a+i),np.cos(a+2*i),.5*np.sin(a+3*i))),r))
    for p,r,k,f in KEC: l.append(orn(KS[k],np.eye(3),p+2.6*np.sin(a*np.array((1,2,1))+f),r))
    for y_,yn,f0,r,k,hz in HAR:
        u=(f0+yn*hz*t/T)%1; j=u*(len(y_)-1); p=y_[int(j)]; s=min(1,u*12,(1-u)*12); l.append(orn(KS[k],np.eye(3),p+(0,0,r+1),max(.01,r*s)))
    for i in range(3):
        u=(t/T+i/3)%1
        if u<.24: l.append(orn(KS[2],np.eye(3),egri(EG1,yum(u/.24)),6.4*min(1,u*20)*min(1,(.24-u)*25+.2),(.9,1.0,1.15)))
        elif .36<u<.86: v=(u-.36)/.50; l.append(orn(KS[0],np.eye(3),egri(EG2[:-1],v),8.6*min(1,v*8),(1.12,.92,.95)))
        elif u>=.86: v=(u-.86)/.14; l.append(orn(PRT,eks((0,0,1),v),EG2[-2]*(1-min(1,v*1.4))+EG2[-1]*min(1,v*1.4)+np.array((14*v,0,2*v)),1+2.3*v,(1,1,1),0,0,0)); 
    goz=np.array((60*np.sin(a),-1292,1118+22*np.cos(a))) if goz is None else goz; he=np.array((10,-22,-30)) if he is None else he; uz=np.linalg.norm(goz-he)
    P_=dict(z0=uz+120,zl=900,gr=640,gs=4096,gm=(0,0,0),vb=600,vm=(0,0,0),vn=176,lc=(1.95,1.74,1.46),L=norm((-.46,-.30,.84)),Lr=norm((.8,.4,.1)),gok=(.27,.33,.40),yer=(.12,.10,.11),sis=(.030,.070,.095),sis2=(.006,.014,.026),odak=uz,aci=22,cocmax=11,spec=.40,vao_g=1.75,ao_r=9,ao_g=1.1,sss=.75,sssr=(16,8,6),makro=.25,kesk=2.6); P_.update(kw)
    return cek(l,goz,he,fov,ss=ss,w=w,h=h,**P_)
if __name__=='__main__':
    import time
    for t in [float(a) for a in sys.argv[1:]]:
        s=time.time(); img,k=kare(t); print(t,round(time.time()-s,2),'sn'); kaydet(f's0_{t}.png',img)
