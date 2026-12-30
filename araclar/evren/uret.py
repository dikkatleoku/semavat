"""Filmi kare kare çizer (12 saniye, 24 kare/sn; ilk ve son kare birbirini izler) ve ana.mp4 yapar."""
import subprocess
r=subprocess.Popen(['./tarih','0','288','1'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
subprocess.run(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s','1920x1054','-r','24','-i','-','-c:v','libx264','-preset','medium','-crf','10','-pix_fmt','yuv420p','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-vf','scale=out_color_matrix=bt709','ana.mp4'],stdin=r.stdout,check=True); print('bitti')
