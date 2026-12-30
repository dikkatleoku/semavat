#!/bin/sh
# Atmosfer slaytının dağ, deniz ve bulut görüntülerini baştan üretir (gcc, python3 + pillow + numpy). Süre: yaklaşık 1 dakika.
set -e
cd "$(dirname "$0")"; T=$(mktemp -d)
for p in yer bulut; do gcc -O3 -march=native -ffast-math -fopenmp $p.c -o "$T/$p" -lm; done
"$T/yer" "$T/yer.raw"; "$T/bulut" "$T/b2.raw" 420 230 8 0; "$T/bulut" "$T/b3.raw" 420 200 21 0; "$T/bulut" "$T/b4.raw" 640 400 12 1
python3 paket.py "$T"
