// 9. sayfa: hücrenin içindeki faaliyetler, gerçekçi sürüm (8. sayfayla aynı anlatım).
// Görünümler: 0 bütün hücre · 1 ribozom · 2 kinezin · 3 ATP sentaz. Tıklayınca sıradakine geçer.
// Görüntüler önceden çizilmiş, kesintisiz dönen kısa videolardır (varliklar/video); yazılar burada, videonun üstüne yazılır ve
// videodaki yerlerini izler (hucre2veri.js). Hepsini araclar/hucre3b üretir.
// Moleküller ölçülmüş atom yapılarıdır (Protein Data Bank): insan ribozomu 8G61, 8G5Z, 6Y57, 6OLI; kinezin ve mikrotübül 3J8Y,
// 6DPV, sarmal sap 1D7M; insan ATP sentazının üç durumu 8H9S, 8H9T, 8H9U. Hücrenin bütünü bir modeldir: organellerin biçimi ve
// oranları gerçeğe yakındır, yerleşimi temsilîdir; iç görünsün diye zarın üstü, çekirdeğin ve birkaç mitokondrinin kapağı açılmıştır.
(function () {
  var W = 904, H = 496, yumusak = Sahne.yumusak, yazi = Sahne.yazi, VERI = window.HUCRE2, SURUM = '?s=2';      // görüntüler değişince SURUM artırılır
  function ara(a, b, u) { return a + (b - a) * u; }
  var sakin = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  var dugme = document.getElementById('b-hucre2'), tuval = document.getElementById('c-hucre2'), bolum = document.getElementById('hucre2');

  // ---------------------------------------------------------------- videolar: sayfa açılınca yüklenir, sıradaki önceden hazırlanır
  var SAHNE = [0, 1, 2, 3].map(function (n) {
    var i = new Image(); return { n: n, ilk: i, video: null, T: VERI[n].T, iz: VERI[n].iz };
  });
  function ilkKare(n) { if (!SAHNE[n].ilk.src) SAHNE[n].ilk.src = 'varliklar/video/hucre2-' + n + '.webp' + SURUM; }
  function hazirla(n) {
    var s = SAHNE[n], v; ilkKare(n); if (s.video || sakin) return;
    var kucuk = tuval.width && tuval.width < 1320 || navigator.connection && navigator.connection.saveData;      // telefonda küçük boy
    v = s.video = document.createElement('video'); v.muted = v.loop = v.playsInline = true; v.setAttribute('muted', ''); v.setAttribute('playsinline', ''); v.preload = 'auto';
    v.style.cssText = 'position:absolute;left:0;top:0;width:2px;height:2px;opacity:.01;pointer-events:none'; v.setAttribute('aria-hidden', 'true'); v.tabIndex = -1;
    v.src = 'varliklar/video/hucre2-' + n + (kucuk ? 'k' : '') + '.mp4' + SURUM; tuval.parentNode.insertBefore(v, tuval);
  }
  function oynat(n) { hazirla(n); var v = SAHNE[n].video; if (v && v.paused) { var p = v.play(); if (p && p.catch) p.catch(function () {}); } }
  function durdur(n) { var v = SAHNE[n].video; if (v && !v.paused) v.pause(); }
  new MutationObserver(function () { if (!bolum.classList.contains('acik')) for (var i = 0; i < 4; i++) durdur(i); }).observe(bolum, { attributes: true, attributeFilter: ['class'] });

  setTimeout(function () { ilkKare(0); }, 5000);
  function resim(ctx, s) {                                            // videonun o anki karesi; yüklenene kadar ilk kare
    var v = s.video, k = v && v.readyState >= 2 ? v : s.ilk;
    if (k === v || s.ilk.complete && s.ilk.naturalWidth) ctx.drawImage(k, 0, 0, W, H); else { ctx.fillStyle = '#081a26'; ctx.fillRect(0, 0, W, H); }
  }
  function yer(s, ad) {                                               // videodaki bir noktanın o anki yeri [x, y, görünürlük]
    var l = s.iz[ad], v = s.video, u = (v && v.readyState >= 2 ? v.currentTime : 0) / s.T % 1 * l.length, i = Math.floor(u), a = l[i % l.length], b = l[(i + 1) % l.length];
    if (!a || !b) return null; if (Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) > 90) return a; u -= i;      // döngü başındaki yer değişimi çizilmez
    return [ara(a[0], b[0], u), ara(a[1], b[1], u), a.length > 2 ? ara(a[2], b[2], u) : 1];
  }

  // ---------------------------------------------------------------- yazılar
  function baslik(ctx, ad, bilgi) {
    var g = ctx.createLinearGradient(0, 0, 0, 120); g.addColorStop(0, 'rgba(4,12,20,0.7)'); g.addColorStop(1, 'rgba(4,12,20,0)'); ctx.fillStyle = g; ctx.fillRect(0, 0, W, 120);
    ctx.save(); ctx.scale(1, 0.3); g = ctx.createRadialGradient(170, 170, 0, 170, 170, 330); g.addColorStop(0, 'rgba(4,12,20,0.7)'); g.addColorStop(0.55, 'rgba(4,12,20,0.5)'); g.addColorStop(1, 'rgba(4,12,20,0)'); ctx.fillStyle = g; ctx.fillRect(0, 0, 520, 520); ctx.restore();
    ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
    yazi(ctx, ad, 28, 44, 22, 700, '#ffe2a0', 1); yazi(ctx, bilgi, 28, 69, 16, 400, '#f0f4ff', 1);
  }
  function kutu(ctx, ad, x, y, boy, renk, kalin) {                    // yarı saydam koyu zemin üstünde yazı; x, y yazının ortası
    ctx.font = kalin + ' ' + boy + 'px ' + Sahne.YAZI; var g = ctx.measureText(ad).width / 2 + boy * 0.5, h = boy * 0.78; x = Math.max(g + 8, Math.min(W - g - 8, x)); y = Math.max(h + 8, Math.min(H - h - 8, y));
    ctx.fillStyle = 'rgba(5,14,24,0.62)'; ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(x - g, y - h, 2 * g, 2 * h, h * 0.7); else ctx.rect(x - g, y - h, 2 * g, 2 * h); ctx.fill();
    ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic'; ctx.fillStyle = renk; ctx.fillText(ad, x, y + boy * 0.345);
  }
  function cizgi(ctx, x1, y1, x2, y2) {
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.strokeStyle = 'rgba(4,10,20,0.6)'; ctx.lineWidth = 3.2; ctx.stroke(); ctx.strokeStyle = 'rgba(244,247,255,0.92)'; ctx.lineWidth = 1.2; ctx.stroke();
    ctx.beginPath(); ctx.arc(x1, y1, 2.8, 0, 6.2832); ctx.fillStyle = '#fff'; ctx.fill(); ctx.strokeStyle = 'rgba(4,10,20,0.7)'; ctx.lineWidth = 1; ctx.stroke();
  }
  function kaynak(ctx, ad) { ctx.font = '400 12px ' + Sahne.YAZI; kutu(ctx, ad, W, H, 12, 'rgba(222,232,246,0.92)', 400); }
  // bütün hücredeki yazılar hücrenin dışındaki koyu alanda durur, çizgileri yapıları izler: [ad, nokta, kayma x, y, yazının yeri x, y]
  var HUCRE = [['Çekirdek', 'cekirdek', 8, -88, 236, 38], ['Endoplazmik retikulum', 'er', 0, 0, 420, 26], ['Golgi', 'golgi', 0, 0, 588, 26], ['Lizozom', 'lizo', 0, 0, 716, 38],
    ['Ribozomlar', 'rib', -14, 36, 318, 470], ['Mikrotübüller', 'sentro', 8, 22, 478, 476], ['Mitokondri', 'mito', 0, 0, 640, 468], ['Hücre zarı', 'zar', -26, 104, 800, 440]];
  var YAZI = [
    function (ctx, s) {
      HUCRE.forEach(function (h) { var p = yer(s, h[1]); if (p) cizgi(ctx, p[0] + h[2], p[1] + h[3], h[4], h[5] + (h[5] < H / 2 ? 9 : -9)); });
      HUCRE.forEach(function (h) { kutu(ctx, h[0], h[4], h[5], 16.5, '#ffffff', 600); });
      kaynak(ctx, 'Üç boyutlu model');
    },
    function (ctx, s) {
      baslik(ctx, 'Ribozom', 'Protein üretir: saniyede yaklaşık 5 amino asit ekler');
      var p = yer(s, 'mrna'); kutu(ctx, 'mRNA', 62, p[1] + 34, 15.5, '#ffc6d2', 600);
      p = yer(s, 'protein'); cizgi(ctx, p[0], p[1], p[0] + 40, p[1] + 34); kutu(ctx, 'yeni protein', p[0] + 46, p[1] + 44, 15.5, '#ffe2a0', 600);
      p = yer(s, 'trna'); if (p) { var a = Math.max(0, Math.min(1, (p[0] - 22) / 26, (W - 26 - p[0]) / 26)); if (a > 0) { ctx.save(); ctx.globalAlpha *= a; cizgi(ctx, p[0], p[1], p[0] + 4, p[1] + 62); kutu(ctx, 'tRNA', p[0] + 4, p[1] + 72, 15.5, '#a8f0de', 600); ctx.restore(); } }
      kaynak(ctx, 'Ölçülmüş atom yapısı: insan ribozomu (PDB 8G61) · yavaşlatılmış');
    },
    function (ctx, s) {
      baslik(ctx, 'Motor protein (kinezin)', 'Yükü 8 nanometrelik adımlarla taşır');
      var p = yer(s, 'kesecik'); cizgi(ctx, p[0] + 116, p[1] - 57, p[0] + 172, p[1] - 73); kutu(ctx, 'protein dolu kesecik', p[0] + 246, p[1] - 78, 15.5, '#ffd3da', 600);
      p = yer(s, 'sap'); kutu(ctx, 'kinezin', p[0] + 56, p[1] + 8, 15.5, '#ffd9a0', 600);
      kutu(ctx, 'mikrotübül (taşıma yolu)', 122, 462, 15.5, '#d4f2e2', 600);
      kaynak(ctx, 'Ölçülmüş atom yapıları: PDB 3J8Y, 6DPV · yavaşlatılmış');
    },
    function (ctx, s) {
      baslik(ctx, 'ATP sentaz', 'Mitokondride enerji üretir: saniyede 100’den fazla tur atar');
      kutu(ctx, 'hidrojen iyonları (H⁺)', W - 100, 34, 15.5, '#ffe2a0', 600); kutu(ctx, 'mitokondri iç zarı', 92, 208, 15.5, '#ffe0c4', 600);
      ['ATP0', 'ATP1', 'ATP2', 'ADP0', 'ADP1', 'ADP2'].forEach(function (n) {
        var p = yer(s, n), a = p ? Math.max(0, Math.min(1, p[2] * 1.5 - 0.4, (p[0] - 30) / 20, (W - 30 - p[0]) / 20, (H - 24 - p[1]) / 20)) : 0; if (a < 0.02) return;
        var atp = n[1] === 'T'; ctx.save(); ctx.globalAlpha *= a; kutu(ctx, atp ? 'ATP' : 'ADP', p[0], p[1] - 24, atp ? 17 : 15, atp ? '#ffe08a' : '#d2def2', 700); ctx.restore();
      });
      kaynak(ctx, 'Ölçülmüş atom yapısı: insan ATP sentazı (PDB 8H9S) · çok yavaşlatılmış');
    }];

  // ---------------------------------------------------------------- görünümler arasında geçiş (8. sayfadakiyle aynı)
  var DAL = [null, 'rib', 'mt', 'mito2'], ADLAR = ['Ribozoma yaklaş', 'Taşıyıcı motora yaklaş', 'Enerji üretimine yaklaş', 'Bütün hücreye dön'], odak = 0, hedef = 0, z = 0, ara2 = document.createElement('canvas');
  function gec(n) { hedef = n; dugme.classList.toggle('geri-don', n === 3); dugme.setAttribute('aria-label', ADLAR[n]); hazirla(n); }
  dugme.addEventListener('click', function () { gec((hedef + 1) % 4); oynat(0); oynat(hedef); });      // dokunma anında başlatmak, kendiliğinden oynatmayı kısıtlayan telefonlar içindir
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && tuval.offsetParent && hedef) gec(0); });

  Sahne('c-hucre2', function (ctx, t, dt) {
    if (t === 0 && dt === 0) { odak = z = 0; gec(0); SAHNE.forEach(function (s) { ilkKare(s.n); if (s.video && s.video.readyState >= 1) s.video.currentTime = 0; }); }      // sayfaya yeni girildi
    var hiz = sakin ? 99 : 1;
    if (odak !== hedef) { z = Math.max(0, z - dt * hiz / 1.0); if (z === 0) odak = hedef; } else if (odak) z = Math.min(1, z + dt * hiz / 1.5);
    var e = yumusak(z), ic = odak ? yumusak((e - 0.45) / 0.4) : 0, s0 = SAHNE[0], f = odak ? yer(s0, DAL[odak]) : null;
    ctx.imageSmoothingQuality = 'high';
    if (ic < 0.999) oynat(0); else durdur(0);
    for (var i = 1; i < 4; i++) if (i === odak) oynat(i); else durdur(i);
    if (t > 2.5 && hedef < 3) hazirla(hedef + 1);                      // sıradaki görünümü önceden yükle
    if (ic < 0.999) {
      var b = Math.exp(2.3 * e); ctx.save();
      if (f) { ctx.translate(ara(f[0], W / 2, e), ara(f[1], H / 2, e)); ctx.scale(b, b); ctx.translate(-f[0], -f[1]); }
      resim(ctx, s0); var y = 1 - yumusak(z / 0.35);
      if (y > 0.01) { ctx.globalAlpha = y; YAZI[0](ctx, s0); } ctx.restore();
    }
    if (ic > 0.001) {
      if (ic < 0.999) {
        if (ara2.width !== tuval.width) { ara2.width = tuval.width; ara2.height = tuval.height; }
        var c2 = ara2.getContext('2d'), o = tuval.width / W; c2.setTransform(o, 0, 0, o, 0, 0); c2.imageSmoothingQuality = 'high'; resim(c2, SAHNE[odak]); YAZI[odak](c2, SAHNE[odak]);
        ctx.globalAlpha = ic; ctx.drawImage(ara2, 0, 0, W, H); ctx.globalAlpha = 1;
      } else { resim(ctx, SAHNE[odak]); YAZI[odak](ctx, SAHNE[odak]); }
    }
  });
})();
