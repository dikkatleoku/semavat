#!/bin/sh
# Evren slaytının videolarını baştan üretir. Kullanım: sh uret.sh çalışma_klasörü
# Gerekenler: gcc, ffmpeg, python3 + numpy scipy pillow. İki çekirdekte yaklaşık yarım saat sürer; 1,5 GB geçici yer ister.
set -e
B=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1"; K=$(cd "$1" && pwd); cp "$B"/*.c "$B"/*.h "$B"/*.py "$K"; cd "$K"
O="-O3 -march=native -ffast-math -fopenmp"
gcc $O -shared -fPIC pm.c -o pm.so -lm; for p in ag yildiz disk gal; do gcc $O $p.c -o $p -lm; done; for i in 0 1 2; do gcc $O sis.c -o sis$i -lm; done
python3 nbody.py; python3 doku.py "$B/../../varliklar"
for n in 0 1 2 3 4 5 6; do python3 uret.py $n; done
python3 "$B/paket.py" "$K"
