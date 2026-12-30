"""Sahneleri baştan sona çizer; son saniyeyi ilk saniyeyle kaynaştırıp kesintisiz döngü yapar (0. sahne karararak biter). uret.py sahne"""
import subprocess,sys,numpy as np
FPS=24; Wd,Ht=1440,792; B=Wd*Ht*3
S={0:('sis0',10),1:('sis1',10),2:('sis2',10.5),3:('yildiz',11.5),4:('ag',11.5),5:('disk',11),6:('gal',11.5)}
n=int(sys.argv[1]); p,sn=S[n]; T=int(sn*FPS); G=0 if n==0 else FPS
r=subprocess.Popen([f'./{p}','0',str(T),'1'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
ff=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s',f'{Wd}x{Ht}','-r',str(FPS),'-i','-','-c:v','libx264','-preset','medium','-crf','10','-pix_fmt','yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-vf','scale=out_color_matrix=bt709',f'ana{n}.mp4'],stdin=subprocess.PIPE)
bas=[]
for i in range(T):
    k=np.frombuffer(r.stdout.read(B),np.uint8)
    if len(k)<B: sys.exit(f'eksik kare {i}')
    if i<G: bas.append(k); continue
    if G and i>=T-G: u=(i-(T-G)+1)/(G+1); u=u*u*(3-2*u); k=(k*(1-u)+bas[i-(T-G)]*u+.5).astype(np.uint8)
    if n==0 and i>=T-20: k=(k*(max(0,(T-1-i)/20)**1.4)).astype(np.uint8)
    ff.stdin.write(k.tobytes())
ff.stdin.close(); ff.wait(); print('sahne',n,'bitti',T-G,'kare',flush=True)
