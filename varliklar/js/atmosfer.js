// Atmosferin tabakaları.
// Önce bütün katlar bir arada görünür; sonra bakış sırayla her kata yaklaşır ve o katta neler olduğunu gösterir. Görselin sağ
// yarısına dokununca sonraki, sol yarısına dokununca önceki kat gelir. Hiç dokunulmazsa sıra kendiliğinden ilerler.
// Dağlar, deniz ve bulutlar bilgisayarda hesaplanmış üç boyutlu görüntülerdir (araclar/atmosfer).
// Katların kalınlıkları ölçekli değildir (gerçekte ekzosfer ötekilerin yanında çok kalındır); sınırlardaki yükseklikler gerçektir.
//
// Bilgilerin kaynağı: NASA, "Earth's Atmosphere: A Multi-layered Cake" (sınırlar 12, 50, 80, 700 ve 10.000 km; su buharının %99'u
// troposferde; mezosferin üstü ortalama −85 °C). İyonosferin kısa dalgaları yere geri göndermesi: Avustralya Uzay Havası Servisi.
(function () {
  var TAU = 2 * Math.PI, W = 904, H = 496, yumusak = Sahne.yumusak, yazi = Sahne.yazi, rasgele = Sahne.rasgele, i;
  function ara(a, b, u) { return a + (b - a) * u; }
  function kis(u) { return Math.max(0, Math.min(1, u)); }

  // ---------------------------------------------------------------- yükseklik ve eğri ufuk
  var MX = 452, R = 5200, DENIZ = 440, MY = DENIZ + R;                 // ufuk, yarıçapı R olan bir çemberdir
  var SINIR = [{ km: '12 km', y: 338 }, { km: '50 km', y: 256 }, { km: '80 km', y: 186 }, { km: '700 km', y: 80 }];
  function egri(x) { return (x - MX) * (x - MX) / (2 * R); }           // ortadan uzaklaştıkça ufuk ne kadar alçalır
  function yer(x, y) { return y + egri(x); }

  // bak: bakışın ortası [x, y] ve yakınlığı
  var K = [
    { bak: [452, 248, 1] },
    { ad: 'Troposfer', km: '0 – 12 km', bak: [553, 413.5, 2.99],
      bilgi: ['Havadaki su buharının yaklaşık', '%99’u bu kattadır. Denizden', 'yükselen su bulut olur, yağmur', 'olarak yeryüzüne geri döner.'] },
    { ad: 'Stratosfer', km: '12 – 50 km', bak: [640, 344, 2.6],
      bilgi: ['Ozon tabakası buradadır.', 'Güneş’in zararlı morötesi', 'ışınlarının çoğunu tutar,', 'görünen ışığını geçirir.'] },
    { ad: 'Mezosfer', km: '50 – 80 km', bak: [600, 263, 2.9],
      bilgi: ['Uzaydan gelen taşların çoğu', 'burada yanıp biter. Kayan yıldız', 'dediğimiz budur. En üstünde hava', 'ortalama −85 °C’dir.'] },
    { ad: 'Termosfer', km: '80 – 700 km', bak: [622, 182, 2.3],
      bilgi: ['Kutup ışıkları burada parlar.', 'Uzay İstasyonu burada döner.', 'Elektrik yüklü bölümü olan', 'iyonosfer, kısa dalga radyo', 'yayınlarını yere geri gönderir.'] },
    { ad: 'Ekzosfer', km: '700 – 10.000 km', bak: [606, 26, 2.2],
      bilgi: ['Hava o kadar seyrektir ki', 'azar azar uzaya karışır.', 'Birçok uydu burada döner.'] }];
  var N = K.length, AD_Y = [0, 392, 299, 222, 134, 36];                // genel görünüşte adların yüksekliği

  // ---------------------------------------------------------------- resimler
  var RES = {}, yarim = null;
  ['yer', 'bulut-yagmur', 'bulut-1', 'bulut-2'].forEach(function (a) {
    var r = new Image(); r.onload = function () {
      RES[a] = r; if (a !== 'yer') return;
      yarim = document.createElement('canvas'); yarim.width = r.width / 2; yarim.height = r.height / 2;                     // uzaktan bakışta titremesin diye yarı boyu
      var x = yarim.getContext('2d'); x.imageSmoothingQuality = 'high'; x.drawImage(r, 0, 0, yarim.width, yarim.height);
    };
    r.src = 'varliklar/img/atmosfer/' + a + '.webp';
  });
  function serit(en, boy, duraklar, yatay) {                           // renk geçişi bir kez çizilir, sonra resim olarak basılır
    var c = document.createElement('canvas'); c.width = en; c.height = boy;
    var x = c.getContext('2d'), g = yatay === 2 ? x.createRadialGradient(en / 2, boy / 2, 0, en / 2, boy / 2, en / 2) : x.createLinearGradient(0, 0, 0, boy);
    duraklar.forEach(function (d) { g.addColorStop(d[0], 'rgba(' + d[1] + ')'); });
    x.fillStyle = g; x.fillRect(0, 0, en, boy); return c;
  }
  var PERDE = serit(4, 160, [[0, '190,70,150,0'], [0.18, '196,72,150,0.20'], [0.42, '120,150,150,0.30'], [0.66, '70,235,150,0.62'], [0.9, '130,255,180,1'], [0.965, '120,255,190,0.55'], [1, '90,255,180,0']]);
  PERDE = (function (p) {
    var c = document.createElement('canvas'); c.width = 24; c.height = p.height; var x = c.getContext('2d'); x.drawImage(p, 0, 0, 24, p.height);
    var g = x.createLinearGradient(0, 0, 24, 0); [[0, 0], [0.18, 0.12], [0.34, 0.55], [0.5, 1], [0.66, 0.55], [0.82, 0.12], [1, 0]].forEach(function (d) { g.addColorStop(d[0], 'rgba(0,0,0,' + d[1] + ')'); });
    x.globalCompositeOperation = 'destination-in'; x.fillStyle = g; x.fillRect(0, 0, 24, p.height); return c;
  })(PERDE);
  var BUHAR = serit(64, 64, [[0, '255,255,255,0.75'], [0.45, '245,250,255,0.28'], [1, '240,248,255,0']], 2);
  var ISIK = serit(64, 64, [[0, '255,255,255,1'], [0.16, '255,246,220,0.95'], [0.36, '255,190,110,0.35'], [1, '255,140,60,0']], 2);
  var MOR = serit(64, 64, [[0, '240,220,255,0.95'], [0.3, '185,120,255,0.45'], [1, '140,80,255,0']], 2);

  // ---------------------------------------------------------------- sıra
  var BEKLE = 9, YOL = 2.3, sakin = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  var simdi = 0, eski = 0, b0 = K[0].bak, sure = 0, elle = false, B = K[0].bak;
  function bak() {
    var u = yumusak(sure / YOL), a = b0, b = K[simdi].bak, z = a[2] * Math.pow(b[2] / a[2], u);
    var v = Math.abs(b[2] - a[2]) < 0.02 ? u : (1 / a[2] - 1 / z) / (1 / a[2] - 1 / b[2]);                                 // yaklaşırken hedef ekranda düz bir yol izler
    return [ara(a[0], b[0], v), ara(a[1], b[1], v), z];
  }
  function gec(d) { b0 = bak(); eski = simdi; simdi = (simdi + d + N) % N; sure = sakin ? YOL + 9 : 0; }
  document.getElementById('b-atmosfer-ileri').addEventListener('click', function () { elle = true; gec(1); });
  document.getElementById('b-atmosfer-geri').addEventListener('click', function () { elle = true; gec(-1); });
  function agir(k) {                                                   // k katının olayı ne kadar belirgin: genelde 0,75; kendi katında 1; ötekilerde az
    function a(n) { return n === k ? 1 : n === 0 ? 0.75 : 0.22; }
    return ara(a(eski), a(simdi), eski === simdi ? 1 : yumusak(sure / YOL));
  }

  function var_(k) { var u = eski === simdi ? 1 : yumusak(sure / YOL); return (simdi === k ? u : 0) + (eski === k && eski !== simdi ? 1 - u : 0); }      // yalnız k katına yaklaşınca görünen şeyler için

  // ---------------------------------------------------------------- gök
  var r0 = rasgele(41), YILDIZ = [];
  for (i = 0; i < 420; i++) YILDIZ.push([r0() * W, -150 + r0() * 400, 0.22 + Math.pow(r0(), 5) * 0.75, r0() * TAU, 0.4 + r0() * 1.5, r0()]);
  function gok(ctx, t) {
    var g = ctx.createRadialGradient(MX, MY, R - 4, MX, MY, R + 600), k = 604;
    [[440, '#e4eff7'], [428, '#c4dff2'], [408, '#93c2ea'], [380, '#5f9edb'], [338, '#3373bd'], [300, '#1d4d94'], [256, '#11326b'], [222, '#0b2150'], [186, '#081739'], [130, '#060f29'], [60, '#050a1d'], [-100, '#040716']]
      .forEach(function (d) { g.addColorStop((DENIZ + 4 - d[0]) / k, d[1]); });
    ctx.fillStyle = g; ctx.fillRect(-20, -160, W + 40, H + 180);
    YILDIZ.forEach(function (s) {
      var a = kis((262 - s[1]) / 110) * (0.35 + 0.5 * (0.5 + 0.5 * Math.sin(t * s[4] + s[3]))); if (a < 0.02) return;
      ctx.fillStyle = (s[5] < 0.25 ? 'rgba(255,228,196,' : 'rgba(225,234,255,') + a.toFixed(3) + ')'; ctx.beginPath(); ctx.arc(s[0], s[1], s[2], 0, TAU); ctx.fill();
    });
  }
  function yay(ctx, y, x0, x1) {                                       // yeryüzüne koşut eğri
    ctx.beginPath(); for (var x = x0; x <= x1; x += 16) ctx[x === x0 ? 'moveTo' : 'lineTo'](x, yer(x, y));
  }
  function sinirlar(ctx, z) {
    ctx.lineWidth = 1.1 / z; ctx.setLineDash([5 / z, 5 / z]); ctx.strokeStyle = 'rgba(205,226,255,0.5)';
    SINIR.forEach(function (s) { yay(ctx, s.y, 0, 912); ctx.stroke(); }); ctx.setLineDash([]);
  }

  // ---------------------------------------------------------------- stratosfer: ışınlar ve ozon
  var EGIM = -0.42, OZ0 = 286, OZ1 = 328, r1 = rasgele(7), ISIN = [];    // ışınlar sağ üstten gelir; ozonun üstü ve altı
  for (i = 0; i < 18; i++) ISIN.push({ x: 586 + 300 * (i + 0.45 * r1()) / 18, mor: i % 3 !== 1, f: r1(), dur: ara(OZ0 + 9, OZ1 - 10, r1()), h: 0.9 + 0.2 * r1() });
  function ozon(ctx, a) {
    ctx.save(); ctx.globalCompositeOperation = 'lighter';
    var ic = MY - OZ1, g = ctx.createRadialGradient(MX, MY, ic, MX, MY, MY - OZ0), k;
    for (k = 0; k <= 8; k++) g.addColorStop(k / 8, 'rgba(122,128,255,' + (0.36 * a * Math.pow(Math.sin(Math.PI * k / 8), 1.5)).toFixed(3) + ')');
    ctx.strokeStyle = g; ctx.lineWidth = OZ1 - OZ0; yay(ctx, (OZ0 + OZ1) / 2, -8, 920); ctx.stroke();
    ctx.restore();
  }
  function isinlar(ctx, t, a) {
    var UST = 150, ALT = 432, HIZ = 80, ARA = 84, BOY = 34;
    function cizgi(s, y0, y1, c, a0, a1, en) {
      if (y1 <= y0) return; var xa = s.x + (y0 - 300) * EGIM, xb = s.x + (y1 - 300) * EGIM, g = ctx.createLinearGradient(xa, y0, xb, y1);
      g.addColorStop(0, 'rgba(' + c + ',' + a0.toFixed(3) + ')'); g.addColorStop(1, 'rgba(' + c + ',' + a1.toFixed(3) + ')');
      ctx.strokeStyle = g; ctx.lineWidth = en; ctx.beginPath(); ctx.moveTo(xa, yer(xa, y0)); ctx.lineTo(xb, yer(xb, y1)); ctx.stroke();
    }
    ctx.save(); ctx.globalCompositeOperation = 'lighter'; ctx.lineCap = 'round';
    ISIN.forEach(function (s) {
      ctx.globalCompositeOperation = s.mor ? 'lighter' : 'source-over';
      var son = s.mor ? s.dur : ALT, c = s.mor ? '176,104,255' : '255,216,112', y, x = s.x + (son - 300) * EGIM, vur = 0;
      cizgi(s, UST, 200, c, 0, 0.20 * a, 0.7); cizgi(s, 200, son, c, (s.mor ? 0.20 : 0.34) * a, (s.mor ? 0.30 : 0.22) * a, 0.7);
      for (y = UST + (t * HIZ * s.h + s.f * ARA) % ARA; y < son + ARA; y += ARA) {
        var al = a * kis((y - UST) / 45) * (s.mor ? 1 : kis((ALT - y) / 60));
        cizgi(s, Math.max(UST, y - BOY), Math.min(y, son), c, 0, al, 1.25);
        if (s.mor && y > son) vur = Math.max(vur, 1 - (y - son) / ARA);
      }
      if (s.mor) { var b = 5 + 6 * (1 - vur); ctx.globalAlpha = a * (0.22 + 0.7 * vur * vur); ctx.drawImage(MOR, x - b, yer(x, son) - b, 2 * b, 2 * b); ctx.globalAlpha = 1; }     // ozonda tutuldu
    });
    ctx.restore();
  }

  // ---------------------------------------------------------------- mezosfer: kayan yıldızlar
  var AKAN = [], sonAkan = 0, r2 = rasgele(19);
  function akanlar(ctx, t, dt, a) {
    if (t - sonAkan > (simdi === 3 ? 0.42 : 0.7) || t < sonAkan) { sonAkan = t; AKAN.push({ x: simdi === 3 ? 622 + 175 * r2() : 420 + 470 * r2(), y: 168 + 14 * r2(), dx: -0.95 + 0.35 * r2(), v: 62 + 34 * r2(), boy: 24 + 26 * r2(), s: 0, om: 0.75 + 0.45 * r2(), k: 0.55 + 0.75 * Math.pow(r2(), 2) }); }
    ctx.save(); ctx.globalCompositeOperation = 'lighter'; ctx.lineCap = 'round';
    AKAN = AKAN.filter(function (m) {
      m.s += dt; var u = m.s / m.om; if (u >= 1.45) return false;
      var n = Math.hypot(m.dx, 0.62), yol = Math.min(m.s, m.om) * m.v, x = m.x + m.dx / n * yol, y = yer(m.x, m.y) + 0.62 / n * yol, iz = Math.min(yol, m.boy), p = a * Math.min(1, u * 5) * (u > 1 ? Math.max(0, 1 - (u - 1) / 0.45) : 1);
      var x1 = x - m.dx / n * iz, y1 = y - 0.62 / n * iz, g = ctx.createLinearGradient(x1, y1, x, y);
      g.addColorStop(0, 'rgba(255,120,60,0)'); g.addColorStop(0.6, 'rgba(255,176,96,' + (0.4 * p).toFixed(3) + ')'); g.addColorStop(1, 'rgba(255,250,235,' + p.toFixed(3) + ')');
      ctx.strokeStyle = g; ctx.lineWidth = 1.5 * m.k; ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x, y); ctx.stroke();
      if (u < 1.1) { var b = 8.5 * m.k * (1 - 0.25 * u); ctx.globalAlpha = p; ctx.drawImage(ISIK, x - b, y - b, 2 * b, 2 * b); ctx.globalAlpha = 1; }
      return true;
    });
    ctx.restore();
  }

  // ---------------------------------------------------------------- termosfer: kutup ışığı, uzay istasyonu, radyo
  function kutup(ctx, t, a) {
    ctx.save(); ctx.globalCompositeOperation = 'lighter';
    [[628, 268, 172, 48, 0, 1], [660, 250, 164, 40, 2.4, 0.6]].forEach(function (p) {
      for (var k = 0; k < 150; k++) {
        var u = k / 149, q = u * 9 + p[4], x = p[0] + p[1] * u + 9 * Math.sin(q * 1.35 + t * 0.21) + 4 * Math.sin(q * 3.1 - t * 0.33);
        var y = yer(x, p[2]) + 5 * Math.sin(q * 0.9 + t * 0.17) + 2.5 * Math.sin(q * 2.7 - t * 0.29);
        var isin = 0.5 + 0.28 * Math.sin(q * 6.3 + t * 0.8) + 0.22 * Math.sin(q * 14.7 - t * 1.25), dal = 0.55 + 0.45 * Math.sin(q * 1.1 - t * 0.37), h = p[3] * (0.62 + 0.55 * isin);
        ctx.globalAlpha = a * p[5] * Math.min(1, Math.min(u, 1 - u) * 6) * (0.05 + 0.27 * isin * dal); ctx.drawImage(PERDE, x - 4, y - h, 8, h);
      }
    });
    ctx.restore();
  }
  function dongu(t, sn, bas, x0, x1) {                                 // iki uçta silinerek süzülen cisim: [x, görünürlük]
    var u = ((t / sn + bas) % 1 + 1) % 1; return [ara(x0, x1, u), kis(Math.min(u, 1 - u) * 14)];
  }
  function istasyon(ctx, t, a) {
    var p = dongu(t, 58, 0.36, 552, 772), x = p[0], y = yer(x, 104), k;
    ctx.save(); ctx.globalAlpha = a * p[1]; ctx.translate(x, y); ctx.rotate(-0.1); ctx.scale(0.62, 0.62);
    ctx.fillStyle = '#c9ced8'; ctx.fillRect(-21, -0.7, 42, 1.4);
    [-19.5, -14, 14, 19.5].forEach(function (v) {                      // güneş panelleri
      [-1, 1].forEach(function (s) {
        ctx.fillStyle = '#c08a3c'; ctx.fillRect(v - 2.1, s > 0 ? 1.2 : -12.2, 4.2, 11); ctx.fillStyle = 'rgba(255,226,150,0.55)'; ctx.fillRect(v - 2.1, s > 0 ? 1.2 : -12.2, 1.2, 11);
        ctx.strokeStyle = 'rgba(70,40,10,0.55)'; ctx.lineWidth = 0.35; for (k = 1; k < 5; k++) { ctx.beginPath(); ctx.moveTo(v - 2.1, (s > 0 ? 1.2 : -12.2) + k * 2.2); ctx.lineTo(v + 2.1, (s > 0 ? 1.2 : -12.2) + k * 2.2); ctx.stroke(); }
      });
    });
    ctx.fillStyle = '#dfe5ee'; ctx.fillRect(-8.6, 1.2, 3.6, 6.2); ctx.fillRect(5, 1.2, 3.6, 6.2);                         // ısı atma levhaları
    var g = ctx.createLinearGradient(0, -2.4, 0, 3); g.addColorStop(0, '#ffffff'); g.addColorStop(1, '#8d97a8'); ctx.fillStyle = g;
    ctx.strokeStyle = g; ctx.lineCap = 'round'; ctx.lineWidth = 4; ctx.beginPath(); ctx.moveTo(0.001, -6.5); ctx.lineTo(0, 7.5); ctx.stroke(); ctx.lineWidth = 3.4; ctx.beginPath(); ctx.moveTo(-3.9, -1.9); ctx.lineTo(3.9, -1.901); ctx.stroke();
    ctx.restore(); return p;
  }
  var DIREK = [508, 463], RADYO = [], TEPE = [588, 126], INIS = [676, 462], toplam = 0;                                 // radyo dalgasının yolu: yerden iyonosfere, oradan yine yere
  for (i = 0; i <= 160; i++) {
    var u0 = i / 160, x0 = ara(DIREK[0], INIS[0], u0), v0 = (x0 - TEPE[0]) / (x0 < TEPE[0] ? TEPE[0] - DIREK[0] : INIS[0] - TEPE[0]);
    RADYO.push([x0, TEPE[1] + (DIREK[1] - 20 - TEPE[1]) * (Math.sqrt(v0 * v0 + 0.04) - Math.sqrt(0.04)) / (Math.sqrt(1.04) - Math.sqrt(0.04))]);
  }
  for (i = 0; i < RADYO.length; i++) { if (i) toplam += Math.hypot(RADYO[i][0] - RADYO[i - 1][0], RADYO[i][1] - RADYO[i - 1][1]); RADYO[i][2] = toplam; }
  function radyo(ctx, t, a, z) {
    var AR = 9, n = 1, s, u, p, q, b, al; ctx.save(); ctx.lineCap = 'round';
    ctx.strokeStyle = 'rgba(255,190,110,' + (0.28 * a).toFixed(3) + ')'; ctx.lineWidth = 0.8; ctx.beginPath(); RADYO.forEach(function (p, k) { ctx[k ? 'lineTo' : 'moveTo'](p[0], p[1]); }); ctx.stroke();
    for (s = (t * 34) % AR; s < toplam; s += AR) {                     // yol boyunca ilerleyen küçük dalga yayları
      while (n < RADYO.length - 1 && RADYO[n][2] < s) n++;
      p = RADYO[n - 1]; q = RADYO[n]; u = (s - p[2]) / (q[2] - p[2]); b = Math.atan2(q[1] - p[1], q[0] - p[0]);
      var g = ((s - t * 34) % 90 + 90) % 90; al = a * kis(s / 20) * kis((toplam - s) / 20) * (g < 54 ? Math.sin(Math.PI * g / 54) : 0); if (al < 0.03) continue;
      ctx.strokeStyle = 'rgba(255,204,128,' + al.toFixed(3) + ')'; ctx.lineWidth = 1.25;
      ctx.beginPath(); ctx.arc(ara(p[0], q[0], u) - 7 * Math.cos(b), ara(p[1], q[1], u) - 7 * Math.sin(b), 7, b - 0.62, b + 0.62); ctx.stroke();
    }
    ctx.globalAlpha = Math.min(1, a * 1.3); ctx.strokeStyle = '#d9dee8'; ctx.lineWidth = 0.8;                             // verici direği
    ctx.beginPath(); ctx.moveTo(DIREK[0] - 3, DIREK[1]); ctx.lineTo(DIREK[0], DIREK[1] - 21); ctx.lineTo(DIREK[0] + 3, DIREK[1]); ctx.moveTo(DIREK[0] - 2.2, DIREK[1] - 5.5); ctx.lineTo(DIREK[0] + 1.6, DIREK[1] - 10.5); ctx.moveTo(DIREK[0] + 2.2, DIREK[1] - 5.5); ctx.lineTo(DIREK[0] - 1.6, DIREK[1] - 10.5); ctx.stroke();
    ctx.restore();
  }

  // ---------------------------------------------------------------- ekzosfer: uydular ve uzaya kaçan atomlar
  var r3 = rasgele(63), ATOM = [];
  for (i = 0; i < 170; i++) ATOM.push([430 + 460 * r3(), r3(), 0.5 + r3(), r3() * TAU, (r3() - 0.5) * 60]);
  function atomlar(ctx, t, a) {
    ATOM.forEach(function (m) {
      var u = (t * 0.034 * m[2] + m[1]) % 1, y = 84 - 230 * Math.pow(u, 1.25), al = a * kis(u * 8) * Math.pow(1 - u, 1.6); if (al < 0.02) return;
      y = yer(m[0], y);
      ctx.fillStyle = 'rgba(176,218,255,' + al.toFixed(3) + ')'; ctx.beginPath(); ctx.arc(m[0] + m[4] * u + 1.2 * Math.sin(t * 0.8 + m[3]), y, 0.85, 0, TAU); ctx.fill();
    });
  }
  function uydu(ctx, x, y, b, c, a) {
    ctx.save(); ctx.globalAlpha = a; ctx.translate(x, y); ctx.rotate(b); ctx.scale(c, c);
    [-1, 1].forEach(function (s) {
      ctx.fillStyle = '#2b4f9e'; ctx.fillRect(s > 0 ? 3.4 : -12.4, -2, 9, 4); ctx.strokeStyle = 'rgba(170,200,255,0.7)'; ctx.lineWidth = 0.35;
      for (var k = 0; k < 5; k++) { ctx.beginPath(); ctx.moveTo((s > 0 ? 3.4 : -12.4) + k * 2.25, -2); ctx.lineTo((s > 0 ? 3.4 : -12.4) + k * 2.25, 2); ctx.stroke(); }
      ctx.beginPath(); ctx.moveTo(s * 2, 0); ctx.lineTo(s * 3.4, 0); ctx.stroke();
    });
    var g = ctx.createLinearGradient(0, -3, 0, 3); g.addColorStop(0, '#ffe3a0'); g.addColorStop(1, '#a3742a'); ctx.fillStyle = g; ctx.fillRect(-2.2, -3, 4.4, 6);
    ctx.fillStyle = '#eef2f8'; ctx.beginPath(); ctx.ellipse(0, 4.4, 2.6, 1.1, 0, 0, TAU); ctx.fill(); ctx.restore();
  }
  function uydular(ctx, t, a) {
    [[74, 0.42, 520, 840, 42, 0.1, 0.72], [96, 0.30, 830, 530, 2, -0.12, 1], [130, 0.45, 545, 800, -46, 0.16, 0.8], [80, 0.7, 150, 430, 26, 0.06, 0.6]].forEach(function (s) {
      var p = dongu(t, s[0], s[1], s[2], s[3]); uydu(ctx, p[0], yer(p[0], s[4]), s[5], s[6], a * p[1]);
    });
  }

  // ---------------------------------------------------------------- troposfer: su döngüsü
  var r4 = rasgele(5), BUHARLAR = [], DAMLA = [], YAG = { x: 560, y: 341, en: 128, boy: 80 };                             // yağmur bulutunun yeri
  for (i = 0; i < 64; i++) BUHARLAR.push([400 + 118 * r4(), r4(), 0.7 + 0.6 * r4(), r4() * TAU, 5 + 6 * r4()]);
  for (i = 0; i < 360; i++) DAMLA.push([r4(), r4(), 0.85 + 0.35 * r4(), 0.35 + 0.65 * r4()]);
  function buhar(ctx, t, a) {
    BUHARLAR.forEach(function (b) {
      var u = (t * 0.085 * b[2] + b[1]) % 1, x = b[0] + 22 * u * u + 3 * Math.sin(u * 7 + b[3]), y = yer(b[0], 474 - 4 * Math.sin(b[3])) - 74 * u, r = b[4] * (0.7 + 1.1 * u);
      ctx.globalAlpha = a * 0.62 * kis(u * 5) * kis((1 - u) * 2.4); ctx.drawImage(BUHAR, x - r * 0.8, y - r, r * 1.6, 2 * r);
    }); ctx.globalAlpha = 1;
  }
  function bulut(ctx, ad, x, y, en, a) { var r = RES[ad]; if (!r || a < 0.01) return; ctx.globalAlpha = a; var boy = en * r.height / r.width; ctx.drawImage(r, x, y, en, boy); ctx.globalAlpha = 1; }
  function yagmur(ctx, t, a) {
    var x0 = YAG.x + 15, x1 = YAG.x + YAG.en - 19, y0 = YAG.y + YAG.boy - 9;
    var g = ctx.createLinearGradient(0, y0, 0, y0 + 58); g.addColorStop(0, 'rgba(70,86,110,' + (0.62 * a).toFixed(3) + ')'); g.addColorStop(1, 'rgba(120,138,164,0.05)');
    ctx.fillStyle = g; ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x1, y0); ctx.lineTo(x1 - 14, y0 + 58); ctx.lineTo(x0 - 14, y0 + 58); ctx.save(); ctx.filter = 'blur(4px)'; ctx.fill(); ctx.restore();
    ctx.lineCap = 'round'; ctx.lineWidth = 0.46;
    DAMLA.forEach(function (d) {
      var u = (t * 1.25 * d[2] + d[1]) % 1, x = ara(x0, x1, d[0]) - 14 * u, y = y0 + 58 * u; ctx.strokeStyle = 'rgba(226,240,255,' + (0.85 * a * d[3] * kis(u * 6) * kis((1 - u) * 5)).toFixed(3) + ')';
      ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + 1.15, y - 4.8); ctx.stroke();
    });
  }
  function ucak(ctx, t, a) {                                           // yolcu uçağı ve arkasında bıraktığı iz
    var p = dongu(t, 48, 0.62, 480, 900), x = p[0], y = yer(x, 347), g = ctx.createLinearGradient(x - 95, 0, x - 7, 0);
    ctx.save(); ctx.globalAlpha = a * p[1]; g.addColorStop(0, 'rgba(255,255,255,0)'); g.addColorStop(1, 'rgba(255,255,255,0.8)'); ctx.strokeStyle = g; ctx.lineWidth = 0.9; ctx.beginPath(); ctx.moveTo(x - 95, y - 0.6 - 4); ctx.lineTo(x - 7, y + 0.2); ctx.stroke();
    ctx.translate(x, y); ctx.rotate(0.05); ctx.scale(0.5, 0.5); ctx.fillStyle = '#f7f9fc';
    ctx.beginPath(); ctx.moveTo(-12, -0.9); ctx.lineTo(8, -1.7); ctx.quadraticCurveTo(12.5, -1.2, 13, 0.3); ctx.quadraticCurveTo(12, 1.7, 8, 1.7); ctx.lineTo(-8, 1.5); ctx.closePath(); ctx.fill();
    ctx.beginPath(); ctx.moveTo(-12, -0.9); ctx.lineTo(-14, -6.2); ctx.lineTo(-11.2, -6.2); ctx.lineTo(-6.6, -1.1); ctx.fill();
    ctx.fillStyle = '#c4cfdd'; ctx.beginPath(); ctx.moveTo(2.4, 0.6); ctx.lineTo(-5.4, 5.2); ctx.lineTo(-3.2, 5.2); ctx.lineTo(5.6, 0.8); ctx.fill(); ctx.restore();
  }

  // ---------------------------------------------------------------- yazılar
  function bilgi(ctx, s, a) {
    if (a < 0.01 || !s.ad) return;
    ctx.textAlign = 'left'; yazi(ctx, s.ad, 26, 56, 30, 700, 'rgba(255,226,160,' + a.toFixed(3) + ')', a);
    yazi(ctx, s.km, 26, 82, 17, 700, 'rgba(168,212,255,' + a.toFixed(3) + ')', a);
    s.bilgi.forEach(function (b, n) { yazi(ctx, b, 26, 110 + 23 * n, 17, 400, 'rgba(236,242,255,' + a.toFixed(3) + ')', a); });
  }
  function ek(z) { return function (x, y) { return [(x - B[0]) * z + W / 2, (y - B[1]) * z + H / 2]; }; }

  Sahne('c-atmosfer', function (ctx, t, dt) {
    if (t === 0 && dt === 0) { simdi = eski = 0; b0 = K[0].bak; sure = YOL; elle = false; AKAN = []; sonAkan = 0; }      // sayfaya yeni girildi
    sure += dt;
    if (!elle && !sakin && sure > YOL + BEKLE) gec(1);
    B = bak(); var z = B[2], u = eski === simdi ? 1 : yumusak(sure / YOL), genel = simdi === 0 ? kis((u - 0.6) / 0.4) : eski === 0 ? kis(1 - u / 0.3) : 0, p, k;
    var a1 = agir(1), a2 = agir(2), a3 = agir(3), a4 = agir(4), a5 = agir(5);

    ctx.fillStyle = '#040716'; ctx.fillRect(0, 0, W, H);
    ctx.save(); ctx.translate(W / 2, H / 2); ctx.scale(z, z); ctx.translate(-B[0], -B[1]); ctx.imageSmoothingQuality = 'high';
    gok(ctx, t); ozon(ctx, 0.35 + 0.65 * kis((a2 - 0.22) / 0.78)); sinirlar(ctx, z);
    atomlar(ctx, t, a5); kutup(ctx, t, 0.3 + 0.7 * a4); akanlar(ctx, t, dt, 0.25 + 0.75 * a3);
    p = dongu(t, 150, 0.35, 330, 520); bulut(ctx, 'bulut-1', p[0], yer(p[0] + 30, 398), 54, 0.95 * p[1]);
    var v2 = var_(2); if (v2 > 0.01) isinlar(ctx, t, v2);
    if (RES.yer) ctx.drawImage(z > 1.6 ? RES.yer : yarim, 0, H - 112, W, 112);
    p = dongu(t, 190, 0.5, 60, 380); bulut(ctx, 'bulut-2', p[0], yer(p[0] + 30, 394), 62, 0.92 * p[1]);
    p = dongu(t, 210, 0.45, 700, 860); bulut(ctx, 'bulut-1', p[0], yer(p[0] + 30, 366), 60, 0.92 * p[1]);
    buhar(ctx, t, 0.4 + 0.6 * a1); yagmur(ctx, t, 0.45 + 0.55 * a1); bulut(ctx, 'bulut-yagmur', YAG.x + 2 * Math.sin(t * 0.12), YAG.y, YAG.en, 1); ucak(ctx, t, 0.4 + 0.6 * a1);
    var v4 = var_(4); if (v4 > 0.01) radyo(ctx, t, v4, z);
    var iss = istasyon(ctx, t, 0.35 + 0.65 * a4); uydular(ctx, t, 0.35 + 0.65 * a5);
    ctx.restore();

    // yazıların arkası biraz koyulaşır
    var ad = eski === simdi ? (simdi ? 1 : 0) : yumusak((sure - YOL * 0.8) / 0.9), git = eski === simdi ? 0 : 1 - yumusak(sure / 0.6), koyu = Math.max(simdi ? ad : 0, eski ? git : 0, 0.55 * genel);
    if (koyu > 0.01) {
      ctx.save(); ctx.translate(110, simdi && !genel ? 118 : 248); ctx.scale(1, simdi && !genel ? 0.62 : 1.5); var g = ctx.createRadialGradient(0, 0, 0, 0, 0, 340);
      [[0, 0.60], [0.35, 0.50], [0.7, 0.18], [1, 0]].forEach(function (d) { g.addColorStop(d[0], 'rgba(4,9,30,' + (d[1] * koyu).toFixed(3) + ')'); });
      ctx.fillStyle = g; ctx.fillRect(-340, -340, 680, 680); ctx.restore();
    }
    ctx.textBaseline = 'alphabetic'; var e = ek(z);

    if (genel > 0.01) {                                                // bütün katlar: adları solda, sınırları sağda
      ctx.textAlign = 'left';
      for (k = 1; k < N; k++) { yazi(ctx, K[k].ad, 26, yer(90, AD_Y[k]), 21, 700, 'rgba(255,226,160,' + genel.toFixed(3) + ')', genel); yazi(ctx, K[k].km, 26, yer(90, AD_Y[k]) + 20, 15.5, 400, 'rgba(214,230,255,' + genel.toFixed(3) + ')', genel); }
    }
    var kat = Math.max(simdi ? ad : 0, eski ? git : 0);                // yakın bakışta sınırların yüksekliği
    if (kat > 0.01) { ctx.textAlign = 'right'; SINIR.forEach(function (s) { p = e(MX, s.y); var y = e(0, yer(B[0] + 400 / z, s.y))[1]; if (y > 4 && y < 470) yazi(ctx, s.km, 886, y < 24 ? y + 20 : y - 7, 15.5, 700, 'rgba(205,226,255,' + kat.toFixed(3) + ')', kat); }); }
    if (git > 0.01) bilgi(ctx, K[eski], git); else bilgi(ctx, K[simdi], ad);

    // görseldeki şeylerin adları
    function not(s, x, y, renk, a, hiza) { p = e(x, y); ctx.textAlign = hiza || 'left'; yazi(ctx, s, p[0], p[1], 16, 400, 'rgba(' + renk + ',' + a.toFixed(3) + ')', a); }
    [[eski, git], [simdi, git > 0.01 ? 0 : ad]].forEach(function (d) {
      var n = d[0], a = d[1]; if (a < 0.01 || !n) return;
      if (n === 1) { not('buharlaşma', 446, 487, '255,255,255', a, 'center'); not('yağmur', 604, 479, '255,255,255', a, 'center'); }
      if (n === 2) { not('morötesi ışınlar', 716, 279, '222,190,255', a, 'center'); not('ozon tabakası', 809, yer(790, 313), '222,212,255', a, 'right'); not('görünen ışık', 740, 354, '255,228,150', a, 'center'); }
      if (n === 4) { not('Uzay İstasyonu', iss[0], yer(iss[0], 104) - 11, '240,244,255', a * iss[1], 'center'); not('kutup ışığı', 722, 202, '160,255,205', a, 'center'); not('radyo dalgası', 540, 262, '255,214,150', a, 'right'); }
      if (n === 5) not('uzaya karışan hava', 790, 72, '176,218,255', a, 'right');
    });

    ctx.lineWidth = 2.5; ctx.strokeStyle = 'rgba(8,16,40,0.45)';
    for (k = 0; k < N; k++) { ctx.fillStyle = k === simdi ? '#ffd98a' : 'rgba(222,232,252,0.75)'; ctx.beginPath(); ctx.arc(W / 2 + (k - (N - 1) / 2) * 17, 481, k === simdi ? 4.2 : 3, 0, TAU); ctx.stroke(); ctx.fill(); }
  });
})();
