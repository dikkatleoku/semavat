# ana videoları web boylarına çevirir, ilk kareleri webp yapar, yazıların izleyeceği noktaları hucre2veri.js'ye yazar
# kullanım: python3 paket.py [çalışma klasörü] [yalnız çevrilecek sahneler, ör. 2]
import json,os,subprocess,sys
from PIL import Image
K=sys.argv[1] if len(sys.argv)>1 else '.'; KOK=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','varliklar'); V=os.path.join(KOK,'video'); os.makedirs(V,exist_ok=True)
KULLAN={0:'cekirdek er golgi mito mito2 lizo rib sentro zar mt',1:'trna mrna protein',2:'kesecik sap',3:'ATP0 ATP1 ATP2 ADP0 ADP1 ADP2'}; veri=[]
for n in range(4):
    if not os.path.exists(f'{K}/iz{n}.json'): veri.append(None); continue
    d=json.load(open(f'{K}/iz{n}.json')); veri.append(dict(T=d['T'],iz={k:d['iz'][k] for k in KULLAN[n].split()}))
    if sys.argv[2:] and str(n) not in sys.argv[2:]: continue
    for ek,en in(('',1440),('k',960)):
        subprocess.run(['ffmpeg','-v','error','-y','-i',f'{K}/ana{n}.mp4','-an','-vf',f'scale={en}:-2:flags=lanczos','-c:v','libx264','-preset','slow','-crf','27','-pix_fmt','yuv420p','-profile:v','high','-g','60','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-movflags','+faststart',f'{V}/hucre2-{n}{ek}.mp4'],check=True)
    Image.open(f'{K}/ilk{n}.png').convert('RGB').save(f'{V}/hucre2-{n}.webp',quality=80,method=6)
open(os.path.join(KOK,'js','hucre2veri.js'),'w',encoding='utf-8').write('// araclar/hucre3b/paket.py üretir: yazıların videoda izlediği noktalar, saniyede 10 örnek, 904×496 biriminde [x, y(, görünürlük)]\nwindow.HUCRE2 = '+json.dumps(veri,separators=(',',':'))+';\n')
