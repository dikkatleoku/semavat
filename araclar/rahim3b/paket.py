# ana videoları web boylarına çevirir, ilk kareleri webp yapar, yazıların izleyeceği noktaları rahimveri.js'ye yazar
# kullanım: python3 paket.py [çalışma klasörü] [yalnız çevrilecek aşamalar, ör. 2 5]
import json,os,subprocess,sys
from PIL import Image
K=sys.argv[1] if len(sys.argv)>1 else '.'; KOK=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','varliklar'); V=os.path.join(KOK,'video'); veri=[]
for n in range(10):
    veri.append(json.load(open(f'{K}/iz{n}.json')))
    if sys.argv[2:] and str(n) not in sys.argv[2:]: continue
    for ek,en in(('',1440),('k',960)):
        subprocess.run(['ffmpeg','-v','error','-y','-i',f'{K}/ana{n}.mp4','-an','-vf',f'scale={en}:-2:flags=lanczos','-c:v','libx264','-preset','slow','-crf','25' if n<2 else '20','-pix_fmt','yuv420p','-profile:v','high','-g','48','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-movflags','+faststart',f'{V}/rahim-{n}{ek}.mp4'],check=True)
    Image.open(f'{K}/ilk{n}.png').convert('RGB').save(f'{V}/rahim-{n}.webp',quality=82,method=6)
open(os.path.join(KOK,'js','rahimveri.js'),'w',encoding='utf-8').write('// araclar/rahim3b/paket.py üretir: yazıların videoda izlediği noktalar, saniyede 12 örnek, 904×496 biriminde [x, y]\nwindow.RAHIM = '+json.dumps(veri,separators=(',',':'))+';\n')
