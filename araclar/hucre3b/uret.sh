#!/bin/sh
# 9. sayfanın (hücre, gerçekçi sürüm) görüntülerini baştan üretir: varliklar/video/hucre2-*.mp4, *.webp ve varliklar/js/hucre2veri.js
# Gerekenler: gcc, ffmpeg, python3 + numpy scipy numba opencv-python scikit-image gemmi pillow. İki çekirdekte yaklaşık bir saat sürer.
#
# Atom yapıları Protein Data Bank'tan indirilir (rcsb.org, serbest kullanım):
#   ribozom      8G61 (insan ribozomu, tRNA'lar ve mRNA) · 8G5Z (eEF1A ile gelen tRNA) · 6Y57 (tRNA'lar geçiş hâlinde) · 6OLI (tünelde yeni zincir) · 6Y0G
#   kinezin      3J8Y (mikrotübül üstünde kinezin) · 6DPV (mikrotübül) · 1D7M (kinezinin sarmal sapı yerine benzer bir çift sarmal; sap kısaltılmıştır)
#   ATP sentaz   8H9S, 8H9T, 8H9U (insan enziminin birbirini izleyen üç dönme durumu)
#   hücre sıvısı 1U8F 2PSN 1T5A 1I10 4ALD 5FWK 4R3O 7LUM 1UBQ (hücrede bol bulunan proteinler)
# Temsilî olanlar: renkler, hızlar, moleküllerin gelip gittiği yollar, ribozomun dışındaki mRNA'nın kıvrımı ve bütün hücrenin yerleşimi.
set -e
cd "$(dirname "$0")"; mkdir -p pdb
for k in 8G61 8G5Z 6Y57 6Y0G 6OLI 3J8Y 6DPV 1D7M 8H9S 8H9T 8H9U 1U8F 2PSN 1T5A 1I10 4ALD 5FWK 4R3O 7LUM 1UBQ; do
  [ -f pdb/$k.cif.gz ] || curl -fsSL -o pdb/$k.cif.gz https://files.rcsb.org/download/$k.cif.gz
done
gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC r3.c -o libr3.so -lm
python3 s1hazir.py; python3 s2a.py; python3 s3hazir.py; python3 hkur.py        # yapıları üst üste oturt, hücreyi kur
for n in 0 1 2 3; do python3 uret.py $n; done                                  # ana$n.mp4, ilk$n.png, iz$n.json
python3 paket.py                                                               # web boyları
