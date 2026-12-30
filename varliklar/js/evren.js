// Big Bang'den bugüne evren, yedi aşama.
// Görselin sağ yarısına dokununca sonraki, sol yarısına dokununca önceki aşama gelir. Hiç dokunulmazsa sıra kendiliğinden ilerler;
// ilk dokunuştan sonra yalnız dokununca değişir.
// Görüntüler önceden hesaplanmış, kesintisiz dönen kısa videolardır (varliklar/video/evren-*; hepsini araclar/evren üretir), fotoğraf
// değildir. "İlk galaksiler" 3 milyon parçacıkla yapılan bir kütle çekimi hesabıdır; "İlk yıldızlar"ın gazı da aynı hesaptan gelir.
//
// Bilgilerin kaynağı: evrenin yaşı 13,8 milyar yıl, 1. saniyede 10 milyar °C, ilk 5 dakikada helyum, 380.000. yılda ilk atomlar, yaklaşık
// 200 milyon yıl süren karanlık çağ, ilk yıldızlar Güneş'in 30-300 katı: NASA, "Universe: Overview". 380.000. yılda yaklaşık 3000 °C:
// ESA, "Cosmic eras". Güneş 4,6 milyar yaşında: NASA, "Sun Facts". 9 milyar yaşından beri hızlanan genişleme: NASA, "Dark Energy".
(function () {
  var W = 904, H = 496, yumusak = Sahne.yumusak, yazi = Sahne.yazi, SURUM = '?s=1';      // görüntüler değişince SURUM artırılır
  function ara(a, b, u) { return a + (b - a) * u; }
  function kis(u) { return Math.max(0, Math.min(1, u)); }
  var sakin = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  var tuval = document.getElementById('c-evren'), bolum = document.getElementById('evren');

  // yas: evrenin yaşı (milyar yıl); sn: videonun süresi
  var A = [
    { ad: 'Büyük Patlama', ne: '13,8 milyar yıl önce', yas: 0, sn: 10, bilgi: ['Evren çok sıcak ve çok yoğun bir', 'hâlden genişlemeye başladı.', 'Boşlukta patlayan bir bomba', 'değildi: genişleyen, uzayın', 'kendisiydi.'] },
    { ad: 'İlk dakikalar', ne: '1. saniye – 5. dakika', yas: 0, sn: 9, bilgi: ['Birinci saniyede sıcaklık yaklaşık', '10 milyar °C idi. Evren genişledikçe', 'soğudu; protonlar ve nötronlar', 'birleşip helyum çekirdeklerini', 'oluşturdu.'] },
    { ad: 'İlk ışık', ne: '380.000. yıl', yas: 0.00038, sn: 9.5, bilgi: ['Sıcaklık 3000 °C’ye indi, ilk', 'atomlar oluştu. Sis dağıldı, ışık', 'yola çıktı. O ışık bugün hâlâ', 'gökyüzünün her yanından geliyor.'] },
    { ad: 'İlk yıldızlar', ne: 'yaklaşık 200 milyon yıl sonra', yas: 0.2, sn: 10.5, bilgi: ['Uzun bir karanlığın ardından gaz', 'bulutları kendi ağırlığıyla sıkıştı', 've ilk yıldızlar parladı. Güneş’ten', '30–300 kat daha ağırdılar.'] },
    { ad: 'İlk galaksiler', ne: 'birkaç yüz milyon yıl sonra', yas: 0.5, sn: 10.5, bilgi: ['Kütle çekimi maddeyi bir ağ gibi', 'ördü. Yıldızlar ağın düğümlerinde', 'toplandı, galaksiler oluştu.'] },
    { ad: 'Güneş ve Dünya', ne: '4,6 milyar yıl önce', yas: 9.2, sn: 10, bilgi: ['Samanyolu’nda dönen bir gaz ve', 'toz bulutu çöktü. Ortasında Güneş,', 'çevresindeki diskte Dünya ve öteki', 'gezegenler oluştu.'] },
    { ad: 'Bugün', ne: '13,8 milyar yaşında', yas: 13.8, sn: 10.5, bilgi: ['Evren hâlâ genişliyor: galaksiler', 'birbirinden uzaklaşıyor. Üstelik', 'genişleme yavaşlamıyor,', 'gitgide hızlanıyor.'] }];
  var N = A.length;
  // yazıların izlediği yerler, videonun başından itibaren saniyede 4 örnek
  var IZ = window.EVREN;

  // ---------------------------------------------------------------- videolar: yalnız gösterilen ve sıradaki yüklenir
  var S = A.map(function () { return { ilk: new Image(), video: null }; });
  function ilkKare(n) { if (!S[n].ilk.src) S[n].ilk.src = 'varliklar/video/evren-' + n + '.webp' + SURUM; }
  function hazirla(n) {
    var s = S[n], v; ilkKare(n); if (s.video || sakin) return;
    var kucuk = tuval.width && tuval.width < 1320 || navigator.connection && navigator.connection.saveData;      // telefonda küçük boy
    v = s.video = document.createElement('video'); v.muted = v.loop = v.playsInline = true; v.setAttribute('muted', ''); v.setAttribute('playsinline', ''); v.preload = 'auto';
    v.style.cssText = 'position:absolute;left:0;top:0;width:2px;height:2px;opacity:.01;pointer-events:none'; v.setAttribute('aria-hidden', 'true'); v.tabIndex = -1;
    v.src = 'varliklar/video/evren-' + n + (kucuk ? 'k' : '') + '.mp4' + SURUM; tuval.parentNode.insertBefore(v, tuval);
  }
  function oynat(n) { hazirla(n); var v = S[n].video; if (v && v.paused) { var p = v.play(); if (p && p.catch) p.catch(function () {}); } }
  function durdur(n) { var v = S[n].video; if (v && !v.paused) v.pause(); }
  function basaSar(n) { var v = S[n].video; if (v && v.readyState >= 1) v.currentTime = 0; }
  new MutationObserver(function () { if (!bolum.classList.contains('acik')) for (var i = 0; i < N; i++) durdur(i); }).observe(bolum, { attributes: true, attributeFilter: ['class'] });

  function resim(ctx, n, b) {                                         // videonun o anki karesi; yüklenene kadar durağan kare. b: büyütme
    var s = S[n], v = s.video, k = v && v.readyState >= 2 ? v : s.ilk;
    ctx.fillStyle = '#03050d'; ctx.fillRect(0, 0, W, H);
    if (n === 0 && k !== v && !sakin) return;                          // ilk sahne karanlıkla başlar
    if (k === v || s.ilk.complete && s.ilk.naturalWidth) ctx.drawImage(k, W * 0.5 * (1 - b), H * 0.5 * (1 - b), W * b, H * b);
  }
  function an(n) { var v = S[n].video; return v && v.readyState >= 2 ? v.currentTime % A[n].sn : sakin ? 6 : 0; }
  function yer(l, t) { var u = kis(t * 4 / (l.length - 1)) * (l.length - 1), i = Math.min(l.length - 2, Math.floor(u)), a = l[i], b = l[i + 1]; u -= i; return a.map(function (x, k) { return ara(x, b[k], u); }); }

  // ---------------------------------------------------------------- yazılar
  function ad_(ctx, s, x, y, boy, renk, a, hiza) { if (a < 0.02) return; ctx.textAlign = hiza || 'center'; yazi(ctx, s, x, y, boy, 700, 'rgba(' + renk + ',' + a.toFixed(3) + ')', a); }
  function adlar(ctx, n) {
    var t = an(n), uc = Math.min(kis(t / 0.5), kis((A[n].sn - 1 - t) / 0.5)), p;
    if (n === 1) {
      p = yer(IZ[1], t); var a = uc * kis((3.75 - t) / 0.4), b = kis((t - 4.9) / 0.6) * kis((A[1].sn - 0.6 - t) / 0.5);
      ad_(ctx, 'proton', p[0] + 24 * kis((t - 1) / 0.8), p[1] + 6 + 30 * kis((t - 1) / 0.8), 18, '255,244,232', a); ad_(ctx, 'nötron', p[2], p[3] + 6, 18, '240,246,255', a * kis((p[3] - 10) / 40)); ad_(ctx, 'helyum çekirdeği', p[4], p[5] + 148, 19, '255,232,190', b);
    }
    if (n === 5) {
      p = yer(IZ[5], t); ad_(ctx, 'Güneş', p[0], p[1] - 34, 18, '255,248,232', uc);
      if (uc > 0.02) { ctx.strokeStyle = 'rgba(255,244,230,' + (0.85 * uc).toFixed(3) + ')'; ctx.lineWidth = 1.2; ctx.beginPath(); ctx.moveTo(p[2] + 8, p[3] - 7); ctx.lineTo(p[2] + 28, p[3] - 24); ctx.stroke(); }
      ad_(ctx, 'Dünya', p[2] + 32, p[3] - 25, 18, '196,224,255', uc, 'left');
    }
    if (n === 6) ad_(ctx, 'Samanyolu', IZ[6][0], IZ[6][1] + 112, 18, '255,232,190', sakin ? 1 : kis(t / 0.6));
  }
  function perde(ctx) {                                                // yazıların arkasında yumuşak koyuluk
    var g = ctx.createLinearGradient(0, 0, 560, 0); [[0, 0.80], [0.34, 0.66], [0.52, 0.42], [0.7, 0.18], [0.86, 0.05], [1, 0]].forEach(function (d) { g.addColorStop(d[0], 'rgba(4,7,20,' + d[1] + ')'); }); ctx.fillStyle = g; ctx.fillRect(0, 0, 560, H);
    g = ctx.createLinearGradient(0, H - 96, 0, H); g.addColorStop(0, 'rgba(4,7,20,0)'); g.addColorStop(0.55, 'rgba(4,7,20,0.72)'); g.addColorStop(1, 'rgba(4,7,20,0.88)'); ctx.fillStyle = g; ctx.fillRect(0, H - 96, W, 96);
  }
  function bilgi(ctx, n) {
    var a = A[n]; ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
    yazi(ctx, a.ad, 26, 56, 30, 700, '#ffe2a0', 1); yazi(ctx, a.ne, 26, 83, 17, 700, '#a8d4ff', 1);
    a.bilgi.forEach(function (b, i) { yazi(ctx, b, 26, 112 + 23 * i, 17, 400, '#ecf2ff', 1); });
  }
  // zaman çizgisi: 13,8 milyar yıl gerçek oranıyla; ilk beş aşama çizginin en başına sığar
  var X0 = 34, X1 = 870, Y = 462; function hx(y) { return X0 + (X1 - X0) * y / 13.8; }
  function zaman(ctx, y) {
    ctx.lineCap = 'round'; ctx.lineWidth = 3; ctx.strokeStyle = 'rgba(206,222,255,0.28)'; ctx.beginPath(); ctx.moveTo(X0, Y); ctx.lineTo(X1, Y); ctx.stroke();
    ctx.strokeStyle = '#8fc0ff'; ctx.beginPath(); ctx.moveTo(X0, Y); ctx.lineTo(hx(y) + 0.01, Y); ctx.stroke();
    A.forEach(function (a) { ctx.fillStyle = a.yas <= y + 0.001 ? '#cfe3ff' : 'rgba(206,222,255,0.55)'; ctx.beginPath(); ctx.arc(hx(a.yas), Y, 3.2, 0, 6.2832); ctx.fill(); });
    ctx.fillStyle = '#ffd98a'; ctx.beginPath(); ctx.arc(hx(y), Y, 6.4, 0, 6.2832); ctx.fill(); ctx.strokeStyle = 'rgba(6,10,28,0.8)'; ctx.lineWidth = 1.5; ctx.stroke();
    ctx.textBaseline = 'alphabetic';
    [[0, 'Büyük Patlama'], [5, '5 milyar yıl'], [9.2, 'Güneş ve Dünya'], [13.8, 'bugün']].forEach(function (k) { ctx.textAlign = k[0] === 0 ? 'left' : k[0] === 13.8 ? 'right' : 'center'; yazi(ctx, k[1], k[0] === 0 ? 26 : k[0] === 13.8 ? 878 : hx(k[0]), 485, 14.5, 400, '#c8d8f6', 1); });
  }

  // ---------------------------------------------------------------- sıra
  var BEKLE = 10.5, YOL = 1.3, simdi = 0, eski = 0, sure = 0, elle = false, h0 = 0, h = 0, ara2 = document.createElement('canvas');
  function gec(d) { eski = simdi; h0 = h; simdi = (simdi + d + N) % N; sure = 0; hazirla(simdi); basaSar(simdi); }
  document.getElementById('b-evren-ileri').addEventListener('click', function () { elle = true; gec(1); oynat(simdi); });      // dokunma anında başlatmak, kendiliğinden oynatmayı kısıtlayan telefonlar içindir
  document.getElementById('b-evren-geri').addEventListener('click', function () { elle = true; if (simdi) gec(-1); oynat(simdi); });

  function ciz(ctx, n, b) { resim(ctx, n, b); perde(ctx); adlar(ctx, n); bilgi(ctx, n); }
  Sahne('c-evren', function (ctx, t, dt) {
    if (t === 0 && dt === 0) { simdi = eski = 0; h = h0 = 0; sure = YOL; elle = false; for (var j = 0; j < N; j++) basaSar(j); ilkKare(0); }      // sayfaya yeni girildi
    sure += dt; if (sakin && sure < YOL) sure = YOL;
    if (!elle && !sakin && sure > YOL + BEKLE && simdi < N - 1) gec(1);
    var u = eski === simdi ? 1 : yumusak(sure / YOL), i; h = ara(h0, A[simdi].yas, u); ctx.imageSmoothingQuality = 'high';
    for (i = 0; i < N; i++) if (i === simdi || i === eski && u < 1) oynat(i); else durdur(i);
    if (sure > 2.5) hazirla((simdi + 1) % N);                          // sıradakini önceden yükle
    if (u < 0.999) {
      ciz(ctx, eski, 1 + 0.10 * u);
      if (ara2.width !== tuval.width) { ara2.width = tuval.width; ara2.height = tuval.height; }
      var c2 = ara2.getContext('2d'), o = tuval.width / W; c2.setTransform(o, 0, 0, o, 0, 0); c2.imageSmoothingQuality = 'high'; ciz(c2, simdi, 1);
      ctx.globalAlpha = u; ctx.drawImage(ara2, 0, 0, W, H); ctx.globalAlpha = 1;
    } else ciz(ctx, simdi, 1);
    zaman(ctx, h);
  });
})();
