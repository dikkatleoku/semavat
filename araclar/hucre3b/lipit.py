from kalabalik import *
def lipitler(n=14,tohum=5,bas=(.93,.55,.28),kuy=(.86,.78,.60)):      # fosfolipit: baş z=0 dolayında yukarıda, iki yağ asidi kuyruğu aşağıda
    g=np.random.default_rng(tohum); L_=[]
    for k in range(n):
        A=[];R=[];C=[]
        def ek_(p,r,c): A.append(p);R.append(r);C.append(c)
        eg=g.uniform(-.5,.5,2); N=np.array((3.6*np.cos(k),3.6*np.sin(k),2.2)); P_=np.array((0,0,0.))
        ek_(P_,1.95,np.array(bas)*(1.05,.95,.7))
        for d in((1.4,.4,.6),(-1.0,1.1,.5),(-.2,-1.4,-.4),(.2,.6,-1.4)): ek_(P_+d,1.5,np.array((.92,.38,.24)))
        for u in(.4,.7): ek_(P_+(N-P_)*u+g.normal(0,.25,3),1.7,np.array(bas)*.95)
        ek_(N,1.65,np.array((.60,.66,.86)))
        for d in((1.4,0,.5),(-.6,1.3,.4),(-.6,-1.2,.6)): ek_(N+d,1.75,np.array(bas)*(.98,1.04,1.06))
        for d in((.3,.2,-2.9),(1.5,.5,-3.9),(-1.1,-.3,-4.2)): ek_(P_+d,1.7,np.array(bas)*.88)
        for yon,x0 in((1,(1.9,.7,-5.2)),(-1,(-1.8,-.5,-5.5))):
            p=np.array(x0,float); ek_(p+(yon*1.1,.4,.2),1.5,np.array((.88,.40,.26))); az=g.uniform(0,6.28); u=np.zeros(2)
            eg2=g.normal(0,.16,2)
            for i in range(16):
                p=p+np.array((eg2[0],eg2[1],-1.10)); z=(.72 if i%2 else -.72); u+=g.normal(0,.24,2); 
                if g.random()<.30: az+=g.choice((-1,1))*2.1
                ek_(p+np.array((z*np.cos(az)+u[0],z*np.sin(az)+u[1],0)),1.75,np.array(kuy)*g.uniform(.9,1.06))
        L_.append((np.array(A)-(0,0,0),np.array(R),np.clip(np.array(C),0,1)))
    return L_
def duz_zar(x0,x1,y0,y1,alan=62,yari=19.5,tohum=2,engel=None,dalga=lambda x,y:0*x,bosluk=3.6):
    g=np.random.default_rng(tohum); ad=np.sqrt(alan*2/np.sqrt(3)); LL=lipitler(); X=[];R=[];C=[]
    from scipy.spatial import cKDTree
    kt=cKDTree(engel) if engel is not None else None
    for yon in(1,-1):
        for j,y in enumerate(np.arange(y0,y1,ad*.866)):
            for x in np.arange(x0,x1,ad)+(j%2)*ad/2:
                px=x+g.normal(0,1.0);py=y+g.normal(0,1.0); a,r,c=LL[g.integers(len(LL))]; t=g.uniform(0,6.28); q=a@np.array([[np.cos(t),np.sin(t),0],[-np.sin(t),np.cos(t),0],[0,0,1]]); q=q*(1,1,yon)+(px,py,yon*(yari+g.normal(0,.9))+dalga(px,py))
                if kt is not None and px**2+py**2<200**2 and kt.query(q,distance_upper_bound=bosluk)[0].min()<bosluk: continue
                X.append(q);R.append(r);C.append(c*g.uniform(.93,1.05))
    return np.concatenate(X),np.concatenate(R),np.concatenate(C)
