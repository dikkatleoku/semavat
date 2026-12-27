# kullanım: python3 uret.py <aşama 0-9> ...  ; ana kopya videoyu (ana{n}.mp4), ilk kareyi (ilk{n}.png), yazıların izleyeceği noktaları (iz{n}.json) kaydeder
from son import *
import json,subprocess
FPS=24
for n in [int(a) for a in sys.argv[1:]]:
    S=SAHNE[n](); N=int(round(S.T*FPS)); iz={}; b=time.time(); ilk=None
    ff=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s','1440x792','-r',str(FPS),'-i','-','-c:v','libx264','-preset','medium','-crf','10','-pix_fmt','yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-vf','scale=out_color_matrix=bt709',f'ana{n}.mp4'],stdin=subprocess.PIPE)
    for i in range(N):
        t=i/FPS; img,k=S.kare(t); im=ton(img)
        if i==0: ilk=im; cv2.imwrite(f'ilk{n}.png',im[...,::-1])
        if n==1 and t>S.T-.6: u=float(yum1((t-S.T+.6)/.6)); im=cv2.addWeighted(im,1-u,ilk,u,0)       # bölünme başa yumuşakça döner
        ff.stdin.write(im.tobytes())
        if i%2==0:
            for a_,p in S.nokta().items(): iz.setdefault(a_,[]).append([round(float(q),1) for q in izdus(k,p)[:2]])
        if i%24==0: print(n,i,N,round(time.time()-b),flush=True)
    ff.stdin.close(); ff.wait(); json.dump(dict(T=N/FPS,iz=iz),open(f'iz{n}.json','w')); print('bitti',n,round(time.time()-b),flush=True)
