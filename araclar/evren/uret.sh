#!/bin/sh
# Evren slaytının filmini baştan üretir. Kullanım: sh uret.sh çalışma_klasörü
# Gerekenler: gcc, ffmpeg, python3 + numpy scipy pillow. İki çekirdekte yaklaşık 20 dakika sürer; 1,5 GB geçici yer ister.
set -e
B=$(cd "$(dirname "$0")" && pwd); V="$B/../../varliklar"; mkdir -p "$1"; cp "$B"/*.c "$B"/*.h "$B"/*.py "$1"; cd "$1"
O="-O3 -march=native -ffast-math -fopenmp"; gcc $O -shared -fPIC pm.c -o pm.so -lm; for p in disk tarih; do gcc $O $p.c -o $p -lm; done
python3 nbody.py; python3 doku.py "$V"; python3 hazirla.py; python3 uret.py
./tarih 0 1 1 | ffmpeg -v error -y -f rawvideo -pix_fmt rgb24 -s 1920x1054 -i - -c:v libwebp -quality 86 "$V/video/evren.webp"
for b in "1920 " "1280 k"; do set -- $b
  ffmpeg -v error -y -i ana.mp4 -an -vf "scale=$1:-2:flags=lanczos" -c:v libx264 -preset slow -crf 20 -pix_fmt yuv420p -profile:v high -g 48 -colorspace bt709 -color_primaries bt709 -color_trc bt709 -movflags +faststart "$V/video/evren$2.mp4"
done
