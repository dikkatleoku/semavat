# kullanım: python3 uret.py <sahne 0-3> ; bütün kareleri çizer, ana kopya videoyu ve yazıların izleyeceği noktaları kaydeder
import sys,json,subprocess,time,numpy as np
n=int(sys.argv[1]); FPS=30
if n==0: import s0 as S
elif n==1: import s1b as S
elif n==2: import s2 as S
else: import s3 as S
from r3 import ton,izdus,cv2
T=S.T; N=int(round(T*FPS)); iz={}
def noktalar(t,sonuc):
    k=sonuc[1]; p={}; a=2*np.pi*t/T
    if n==0:
        m=[q for q in S.MIT if q[4]=='k']
        p=dict(cekirdek=S.NM+S.KN*S.KD+np.array((20,-40,-25)),er=(-2,60,66),golgi=S.GOL+(0,30,40),mito=m[0][0]+S.KNM*2,mito2=m[1][0]+S.KNM*2,lizo=S.SEC[0][0],sentro=S.SEN,rib=(38,-120,20),zar=(470,-150,34),mt=S.YOL[0][len(S.YOL[0])//2])
    elif n==1:
        q,x=S.trna(min(.999,(t/T*S.DON)%1)); p=dict(trna=x,mrna=S.ypt([-38])[0],mrna2=S.ypt([44])[0],protein=S.ez(120),buyuk=(-90,-10,120),kucuk=(40,-10,-100))
    elif n==2: p=dict(kesecik=(-34,-150,560),mt=(-330,-90,60),sap=(6,0,250),bas=(60,0,150))
    else: p={**{a_:b[0] for a_,b in sonuc[2].items()},'zar':(-190,-14,S.ZM),'cark':(0,-28,S.ZM),'f1':(0,-40,-118),'h':(200,0,S.ZM+60)}; g={a_:float(b[1]) for a_,b in sonuc[2].items()}
    r={a_:[round(float(v),1) for v in izdus(k,b)[:2]] for a_,b in p.items()}
    if n==3:
        for a_,s_ in g.items(): r[a_].append(round(s_,2))
    return r
ff=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s','1440x792','-r',str(FPS),'-i','-','-c:v','libx264','-preset','medium','-crf','10','-pix_fmt','yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-vf','scale=out_color_matrix=bt709',f'ana{n}.mp4'],stdin=subprocess.PIPE)
b=time.time()
for i in range(N):
    t=i/FPS; s=S.kare(t); im=ton(s[0]); ff.stdin.write(im.tobytes())
    if i==0: cv2.imwrite(f'ilk{n}.png',im[...,::-1])
    if i%3==0:
        for a_,v in noktalar(t,s).items(): iz.setdefault(a_,{})[i//3]=v
    if i%30==0: print(n,i,N,round(time.time()-b),flush=True)
ff.stdin.close(); ff.wait(); json.dump(dict(T=T,n=(N+2)//3,iz={a_:[v.get(j) for j in range((N+2)//3)] for a_,v in iz.items()}),open(f'iz{n}.json','w')); print('bitti',n,round(time.time()-b),flush=True)
