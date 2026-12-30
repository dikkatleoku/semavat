# ana videoları web boylarına çevirir, durağan kareleri webp yapar, yazıların izleyeceği noktaları evrenveri.js'ye yazar
# kullanım: python3 paket.py çalışma_klasörü [yalnız çevrilecek sahneler, ör. 2 5]
import json,os,subprocess,sys
K=sys.argv[1]; KOK=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','varliklar'); V=os.path.join(KOK,'video'); os.makedirs(V,exist_ok=True)
CRF={0:28,1:25,2:23,3:23,4:26,5:23,6:24}
for n in range(7):
    if sys.argv[2:] and str(n) not in sys.argv[2:]: continue
    for ek,en in(('',1440),('k',960)):
        subprocess.run(['ffmpeg','-v','error','-y','-i',f'{K}/ana{n}.mp4','-an','-vf',f'scale={en}:-2:flags=lanczos','-c:v','libx264','-preset','slow','-crf',str(CRF[n]),'-pix_fmt','yuv420p','-profile:v','high','-g','48','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-movflags','+faststart',f'{V}/evren-{n}{ek}.mp4'],check=True)
    subprocess.run(['ffmpeg','-v','error','-y','-ss','6' if n==0 else '0','-i',f'{K}/ana{n}.mp4','-frames:v','1','-c:v','libwebp','-quality','80',f'{V}/evren-{n}.webp'],check=True)
def iz(p,T): return json.loads('['+subprocess.run([f'./{p}','0',str(T),'6','iz'],capture_output=True,text=True,cwd=K,check=True).stdout+']')[4:]      # video ham çizimin 1. saniyesinden başlar
d={1:iz('sis1',240),5:iz('disk',264),6:iz('gal',30)[0]}
open(os.path.join(KOK,'js','evrenveri.js'),'w',encoding='utf-8').write('// araclar/evren/paket.py üretir: yazıların videoda izlediği noktalar, saniyede 4 örnek, 904×496 biriminde\nwindow.EVREN = '+json.dumps(d,separators=(',',':'))+';\n')
