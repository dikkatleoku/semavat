#!/bin/sh
# 10. sayfanın (insanın ana rahmindeki serüveni) görüntülerini baştan üretir: varliklar/video/rahim-*.mp4, *.webp ve varliklar/js/rahimveri.js
# Gerekenler: git, gcc, ffmpeg, python3 + numpy scipy numba opencv-python scikit-image pillow. İki çekirdekte yaklaşık bir saat sürer.
#
# 8. haftadan sonraki bebeğin temel insan ağı MakeHuman'dandır (CC0, serbest kullanım): github.com/makehumancommunity/makehuman ; beden oranları,
# duruş, deri, damar ve saç insan.py, govde.py ve cenin.py'de verilir. Embriyolar (4. ve 6. hafta) embriyo.py'de Carnegie evrelerinin dış
# özelliklerine göre biçimlendirilmiştir. İlk günler ilk.py'de, rahmin kesiti ve bütün hareketler son.py'dedir.
# Üç boyutlu modeldir: renkler, ışık, zarın saydamlığı ve hareketlerin hızı temsilîdir.
set -e
cd "$(dirname "$0")"
if [ ! -d mh ]; then
  git clone --depth 1 --filter=blob:none --sparse https://github.com/makehumancommunity/makehuman makehuman
  git -C makehuman sparse-checkout set --no-cone '/makehuman/data/3dobjs/*' '/makehuman/data/rigs/default*' '/makehuman/data/targets/**/*.target' '/LICENSE*'
  ln -s makehuman/makehuman/data mh
fi
gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC r3.c -o libr3.so -lm
for n in 0 1 2 3 4 5 6 7 8 9; do python3 uret.py $n; done                     # ana$n.mp4, ilk$n.png, iz$n.json
python3 paket.py                                                               # web boyları
