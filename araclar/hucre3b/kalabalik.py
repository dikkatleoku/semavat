from r3 import *
# hücre sıvısında gerçekten bol bulunan insan proteinleri (GAPDH, enolaz, piruvat kinaz, LDH, aldolaz, HSP90, proteazom, TRiC, ubikitin) ve tRNA
RENK=[(.42,.52,.66),(.36,.56,.60),(.55,.50,.66),(.62,.54,.46),(.44,.60,.52),(.64,.48,.50),(.50,.58,.70),(.58,.60,.48)]
def takim(coz=1):
    l=[]
    for i,k in enumerate(('1U8F','2PSN','1T5A','1I10','4ALD','5FWK','4R3O','7LUM','1UBQ')):
        m=oku(k); x=m.x-m.x.mean(0); c=np.array(RENK[i%8]); ch=np.unique(m.ch); tab=np.zeros((len(x),3)); g=np.random.default_rng(i)
        for q in ch: tab[m.ch==q]=c*(1+g.uniform(-.13,.13))
        l.append((kure(x,yar(m),renkle(m,tab)),float(np.sqrt((x**2).sum(1)).max()),k))
    m=oku('8G61'); q=m.ch=='At'; x=m.x[q]; l.append((kure(x-x.mean(0),yar(m)[q],renkle(m.sec(q),(.35,.62,.56))),45.,'tRNA')); return l
def donrast(g):
    q=g.normal(size=4); q/=np.linalg.norm(q); return qm(q)
def qm(q):
    w,x,y,z=q; return np.array([[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],[2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],[2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]])
def mq(R):
    from scipy.spatial.transform import Rotation as r; q=r.from_matrix(R).as_quat(); return np.array([q[3],q[0],q[1],q[2]])
def eks(e,a):
    e=norm(e); return qm(np.array([np.cos(a/2),*(np.sin(a/2)*e)]))
def slerp(a,b,u):
    d=a@b
    if d<0: b=-b;d=-d
    if d>.9995: q=a+(b-a)*u; return q/np.linalg.norm(q)
    t=np.arccos(d); return (np.sin((1-u)*t)*a+np.sin(u*t)*b)/np.sin(t)
def yum(u): u=np.clip(u,0,1); return u*u*u*(u*(u*6-15)+10)
