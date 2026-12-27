// 10. sayfa: insanın ana rahmindeki serüveni, döllenmeden doğuma on aşama.
// Görselin sağ yarısına dokununca sonraki, sol yarısına dokununca önceki aşama gelir. Hiç dokunulmazsa sıra kendiliğinden ilerler;
// ilk dokunuştan sonra yalnız dokununca değişir.
// Görüntüler önceden çizilmiş, kesintisiz dönen kısa videolardır (varliklar/video/rahim-*); yazılar burada, videonun üstüne yazılır ve
// videodaki yerlerini izler (rahimveri.js). Hepsini araclar/rahim3b üretir. Üç boyutlu modeldir, fotoğraf değildir.
//
// Haftalar döllenmeden itibaren sayılır; doktorların kullandığı gebelik haftası bundan 2 fazladır.
// Bilgilerin kaynağı: boylar ve evreler (0-8. hafta) Carnegie evreleri, UNSW Embryology; 8 haftalık embriyo 2-2,7 g, O'Rahilly ve Müller;
// yumruk, işitme, hareketin hissedilmesi, göz kapaklarının açılması MedlinePlus (gebelik 11-14, 19-21, 19-22, 27-30. hafta);
// 12, 20, 28 ve 38. haftanın boy ve ağırlıkları perinatology.com (gebelik 14, 22, 30, 40. hafta).
(function () {
  var W = 904, H = 496, yumusak = Sahne.yumusak, yazi = Sahne.yazi, VERI = window.RAHIM, SURUM = '?s=1';      // görüntüler değişince SURUM artırılır
  function ara(a, b, u) { return a + (b - a) * u; }
  var sakin = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  var tuval = document.getElementById('c-rahim'), bolum = document.getElementById('rahim');

  // hafta: zaman çizgisindeki yeri; ad: [yazı, izlenen nokta, yazının yeri x, y]
  var A = [
    { yas: '0. gün', ad: 'Döllenme', hafta: 0, bilgi: ['Babadan gelen sperm, annenin', 'yumurta hücresine girer.', '23 + 23 = 46 kromozom: yeni bir', 'insanın ilk hücresi.'], boy: '0,1 milimetre',
      adlar: [['yumurta hücresi', 'yumurta', 806, 414], ['içeri giren sperm', 'sperm', 300, 300]] },
    { yas: '1–4. gün', ad: 'Bölünme', hafta: 0.36, bilgi: ['Tek hücre bölünür: 2, 4, 8, 16…', 'Bu sırada rahme doğru yol alır.'], boy: 'hâlâ 0,1 milimetre', adlar: [] },
    { yas: '6. gün', ad: 'Rahme tutunma', hafta: 0.86, bilgi: ['Yaklaşık 100 hücre olmuştur.', 'İçteki hücreler bebeği, dıştakiler', 'plasentayı oluşturacaktır.'], boy: '0,2 milimetre',
      adlar: [['bebeği oluşturacak hücreler', 'ic', 772, 330], ['plasentayı oluşturacak hücreler', 'dis', 640, 40], ['rahmin iç zarı', 'duvar', 120, 330]] },
    { yas: '4. hafta', ad: 'Kalp atıyor', hafta: 4, bilgi: ['Kalp 22. gün dolayında atmaya', 'başlar. Omurganın taslağı, kol ve', 'bacak tomurcukları belirir.'], boy: '4 milimetre: pirinç tanesinden küçük',
      adlar: [['kalp', 'kalp', 420, 218], ['kol tomurcuğu', 'kol', 818, 172], ['omurganın taslağı', 'bel', 812, 366], ['besin kesesi', 'kese', 130, 366]] },
    { yas: '6. hafta', ad: 'Göz, el, ayak', hafta: 6, bilgi: ['Gözler renklenir; kulak, el ve', 'ayak taslakları seçilir.'], boy: '1 santimetre: nohut kadar',
      adlar: [['göz', 'goz', 400, 30], ['kulak', 'kulak', 810, 92], ['el', 'el', 392, 250], ['ayak', 'ayak', 806, 392]] },
    { yas: '8. hafta', ad: 'Küçük bir insan', hafta: 8, bilgi: ['Parmaklar ayrılmış, yüz belirmiştir.', 'Başlıca organların hepsinin temeli', 'atılmıştır.'], boy: '3 santimetre: ceviz kadar',
      adlar: [['göbek kordonu', 'kordon', 236, 372]] },
    { yas: '12. hafta', ad: 'İlk tekmeler', hafta: 12, bilgi: ['Kollarını, bacaklarını oynatır,', 'yumruk yapar. Annesi bunu', 'henüz hissetmez.'], boy: '15 santimetre · 90 gram',
      adlar: [['göbek kordonu', 'kordon', 178, 372], ['amniyon kesesi', 'kese', 178, 290]] },
    { yas: '20. hafta', ad: 'Sesleri duyuyor', hafta: 20, bilgi: ['Kulakları sesleri duymaya başlar.', 'Annesi de onun hareketlerini', 'hisseder.'], boy: '29 santimetre · yarım kilogram', adlar: [] },
    { yas: '28. hafta', ad: 'Gözlerini açıyor', hafta: 28, bilgi: ['Göz kapakları açılıp kapanır;', 'ışığı fark eder.'], boy: '40 santimetre · 1,5 kilogram', adlar: [] },
    { yas: '38. hafta', ad: 'Doğuma hazır', hafta: 38, bilgi: ['Başı aşağı döner.', 'Tek bir hücreyle başlayan yolculuk', 'doğumla tamamlanır.'], boy: '51 santimetre · 3,5 kilogram',
      adlar: [['plasenta', 'plasenta', 836, 60], ['göbek kordonu', 'kordon', 318, 40], ['rahim', 'rahim', 330, 318], ['rahim ağzı', 'agiz', 690, 412]] }];
  var N = A.length;

  // ---------------------------------------------------------------- videolar: yalnız gösterilen ve sıradaki yüklenir
  var S = A.map(function (a, n) { return { ilk: new Image(), video: null, T: VERI[n].T, iz: VERI[n].iz }; });
  function ilkKare(n) { if (!S[n].ilk.src) S[n].ilk.src = 'varliklar/video/rahim-' + n + '.webp' + SURUM; }
  function hazirla(n) {
    var s = S[n], v; ilkKare(n); if (s.video || sakin) return;
    var kucuk = tuval.width && tuval.width < 1320 || navigator.connection && navigator.connection.saveData;      // telefonda küçük boy
    v = s.video = document.createElement('video'); v.muted = v.loop = v.playsInline = true; v.setAttribute('muted', ''); v.setAttribute('playsinline', ''); v.preload = 'auto';
    v.style.cssText = 'position:absolute;left:0;top:0;width:2px;height:2px;opacity:.01;pointer-events:none'; v.setAttribute('aria-hidden', 'true'); v.tabIndex = -1;
    v.src = 'varliklar/video/rahim-' + n + (kucuk ? 'k' : '') + '.mp4' + SURUM; tuval.parentNode.insertBefore(v, tuval);
  }
  function oynat(n) { hazirla(n); var v = S[n].video; if (v && v.paused) { var p = v.play(); if (p && p.catch) p.catch(function () {}); } }
  function durdur(n) { var v = S[n].video; if (v && !v.paused) v.pause(); }
  new MutationObserver(function () { if (!bolum.classList.contains('acik')) for (var i = 0; i < N; i++) durdur(i); }).observe(bolum, { attributes: true, attributeFilter: ['class'] });
  setTimeout(function () { ilkKare(0); }, 6000);

  function resim(ctx, n, b) {                                         // videonun o anki karesi; yüklenene kadar ilk kare. b: büyütme
    var s = S[n], v = s.video, k = v && v.readyState >= 2 ? v : s.ilk;
    if (k === v || s.ilk.complete && s.ilk.naturalWidth) ctx.drawImage(k, W * 0.56 * (1 - b), H * 0.48 * (1 - b), W * b, H * b); else { ctx.fillStyle = '#1a0508'; ctx.fillRect(0, 0, W, H); }
  }
  function an(n) { var v = S[n].video; return v && v.readyState >= 2 ? v.currentTime % S[n].T : 0; }
  function yer(n, ad) {                                               // videodaki bir noktanın o anki yeri
    var l = S[n].iz[ad], u = an(n) / S[n].T * l.length, i = Math.floor(u), a = l[i % l.length], b = l[(i + 1) % l.length]; u -= i; return [ara(a[0], b[0], u), ara(a[1], b[1], u)];
  }

  // ---------------------------------------------------------------- yazılar
  function kutu(ctx, ad, x, y, boy, renk, kalin) {                    // yarı saydam koyu zemin üstünde yazı; x, y yazının ortası
    ctx.font = kalin + ' ' + boy + 'px ' + Sahne.YAZI; var g = ctx.measureText(ad).width / 2 + boy * 0.5, h = boy * 0.78; x = Math.max(g + 8, Math.min(W - g - 8, x));
    ctx.fillStyle = 'rgba(24,5,9,0.66)'; ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(x - g, y - h, 2 * g, 2 * h, h * 0.7); else ctx.rect(x - g, y - h, 2 * g, 2 * h); ctx.fill();
    ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic'; ctx.fillStyle = renk; ctx.fillText(ad, x, y + boy * 0.345); return [x, y, g, h];
  }
  function cizgi(ctx, x1, y1, x2, y2) {
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.strokeStyle = 'rgba(20,4,8,0.6)'; ctx.lineWidth = 3.2; ctx.stroke(); ctx.strokeStyle = 'rgba(255,246,240,0.92)'; ctx.lineWidth = 1.2; ctx.stroke();
    ctx.beginPath(); ctx.arc(x1, y1, 2.8, 0, 6.2832); ctx.fillStyle = '#fff'; ctx.fill(); ctx.strokeStyle = 'rgba(20,4,8,0.7)'; ctx.lineWidth = 1; ctx.stroke();
  }
  function adlar(ctx, n) {
    A[n].adlar.forEach(function (a) {
      var p = yer(n, a[1]), x = a[2], y = a[3]; ctx.font = '600 15.5px ' + Sahne.YAZI; var g = ctx.measureText(a[0]).width / 2 + 7.75, dx = p[0] - x, dy = p[1] - y, k = Math.min(1, g / Math.max(1e-3, Math.abs(dx)), 12 / Math.max(1e-3, Math.abs(dy)));
      cizgi(ctx, p[0], p[1], x + dx * k, y + dy * k); kutu(ctx, a[0], x, y, 15.5, '#fff4ec', 600);
    });
    if (n === 1) { var t = sakin ? 0 : an(1), c = t < 0.9 ? 1 : t < 2.6 ? 2 : t < 4.2 ? 4 : t < 5.7 ? 8 : 16; if (t > S[1].T - 0.3) c = 1; kutu(ctx, c + ' hücre', 545, 416, 20, '#ffe2a0', 700); }
  }
  function perde(ctx) {                                                // yazıların arkasında yumuşak koyuluk
    var g = ctx.createLinearGradient(0, 0, 430, 0); g.addColorStop(0, 'rgba(16,3,6,0.80)'); g.addColorStop(0.6, 'rgba(16,3,6,0.52)'); g.addColorStop(1, 'rgba(16,3,6,0)'); ctx.fillStyle = g; ctx.fillRect(0, 0, 430, H);
    g = ctx.createLinearGradient(0, H - 92, 0, H); g.addColorStop(0, 'rgba(16,3,6,0)'); g.addColorStop(0.55, 'rgba(16,3,6,0.74)'); g.addColorStop(1, 'rgba(16,3,6,0.88)'); ctx.fillStyle = g; ctx.fillRect(0, H - 92, W, 92);
  }
  function bilgi(ctx, n) {
    var a = A[n], y = 128; ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
    yazi(ctx, a.yas, 26, 56, 34, 700, '#ffd98a', 1); yazi(ctx, a.ad, 26, 90, 23, 700, '#ffffff', 1);
    a.bilgi.forEach(function (b, i) { yazi(ctx, b, 26, y + 23 * i, 17, 400, '#fbeae2', 1); });
    y += 23 * a.bilgi.length + 10; yazi(ctx, 'Boyu: ' + a.boy, 26, y, 16, 700, '#ffc9a8', 1);
  }
  // zaman çizgisi: 38 hafta gerçek oranıyla
  var X0 = 34, X1 = 870, Y = 466; function hx(h) { return X0 + (X1 - X0) * h / 38; }
  function zaman(ctx, h, n) {
    ctx.lineCap = 'round'; ctx.lineWidth = 3; ctx.strokeStyle = 'rgba(255,226,206,0.28)'; ctx.beginPath(); ctx.moveTo(X0, Y); ctx.lineTo(X1, Y); ctx.stroke();
    ctx.strokeStyle = '#ffb98a'; ctx.beginPath(); ctx.moveTo(X0, Y); ctx.lineTo(hx(h) + 0.01, Y); ctx.stroke();
    A.forEach(function (a, i) { ctx.fillStyle = a.hafta <= h + 0.02 ? '#ffd9b8' : 'rgba(255,226,206,0.5)'; ctx.beginPath(); ctx.arc(hx(a.hafta), Y, 3, 0, 6.2832); ctx.fill(); });
    ctx.fillStyle = '#ffd98a'; ctx.beginPath(); ctx.arc(hx(h), Y, 6.4, 0, 6.2832); ctx.fill(); ctx.strokeStyle = 'rgba(30,6,10,0.8)'; ctx.lineWidth = 1.5; ctx.stroke();
    ctx.textBaseline = 'alphabetic';
    [[0, 'döllenme'], [8, '8'], [12, '12'], [20, '20'], [28, '28'], [38, 'doğum']].forEach(function (k) { ctx.textAlign = k[0] === 0 ? 'left' : k[0] === 38 ? 'right' : 'center'; yazi(ctx, k[1] + (k[0] > 0 && k[0] < 38 ? '. hafta' : ''), hx(k[0]) + (k[0] === 0 ? -8 : k[0] === 38 ? 8 : 0), Y + 21, 14, 400, 'rgba(255,232,218,0.92)', 1); });
  }

  // ---------------------------------------------------------------- sıra
  var BEKLE = 9, YOL = 1.3, simdi = 0, eski = 0, sure = 0, elle = false, h0 = 0, h = 0, ara2 = document.createElement('canvas');
  function gec(d) { eski = simdi; h0 = h; simdi = (simdi + d + N) % N; sure = 0; hazirla(simdi); }
  document.getElementById('b-rahim-ileri').addEventListener('click', function () { elle = true; gec(1); oynat(simdi); });      // dokunma anında başlatmak, kendiliğinden oynatmayı kısıtlayan telefonlar içindir
  document.getElementById('b-rahim-geri').addEventListener('click', function () { elle = true; if (simdi) gec(-1); oynat(simdi); });

  function ciz(ctx, n, b) { resim(ctx, n, b); perde(ctx); adlar(ctx, n); bilgi(ctx, n); }
  Sahne('c-rahim', function (ctx, t, dt) {
    if (t === 0 && dt === 0) { simdi = eski = 0; h = h0 = 0; sure = YOL; elle = false; S.forEach(function (s, n) { if (n < 2) ilkKare(n); if (s.video && s.video.readyState >= 1) s.video.currentTime = 0; }); }      // sayfaya yeni girildi
    sure += dt; if (sakin && sure < YOL) sure = YOL;
    if (!elle && !sakin && sure > YOL + BEKLE && simdi < N - 1) gec(1);
    var u = eski === simdi ? 1 : yumusak(sure / YOL), i; h = ara(h0, A[simdi].hafta, u); ctx.imageSmoothingQuality = 'high';
    for (i = 0; i < N; i++) if (i === simdi || i === eski && u < 1) oynat(i); else durdur(i);
    if (sure > 2.5) { hazirla((simdi + 1) % N); if (S[(simdi + 2) % N].ilk && sure > 5) ilkKare((simdi + 2) % N); }                        // sıradakini önceden yükle
    if (u < 0.999) {
      ciz(ctx, eski, 1 + 0.10 * u);
      if (ara2.width !== tuval.width) { ara2.width = tuval.width; ara2.height = tuval.height; }
      var c2 = ara2.getContext('2d'), o = tuval.width / W; c2.setTransform(o, 0, 0, o, 0, 0); c2.imageSmoothingQuality = 'high'; ciz(c2, simdi, 1.10 - 0.10 * u);
      ctx.globalAlpha = u; ctx.drawImage(ara2, 0, 0, W, H); ctx.globalAlpha = 1;
    } else ciz(ctx, simdi, 1);
    zaman(ctx, h, simdi);
    ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic'; yazi(ctx, 'Üç boyutlu model. Haftalar döllenmeden sayılır;', 26, Y - 38, 12.5, 400, 'rgba(255,230,216,0.80)', 0.8); yazi(ctx, 'gebelik haftası 2 fazladır.', 26, Y - 22, 12.5, 400, 'rgba(255,230,216,0.80)', 0.8);
  });
})();
