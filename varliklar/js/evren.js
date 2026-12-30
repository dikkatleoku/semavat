// Büyük Patlama'dan günümüze evren, tek görselde.
// Soldan sağa zaman akar: solda sıcak ve küçük başlangıç, sağda bugün. Şeklin sağa doğru açılması evrenin genişlemesidir.
// Görüntü önceden hesaplanmış, kesintisiz dönen 12 saniyelik bir videodur (varliklar/video/evren*, araclar/evren üretir), fotoğraf değildir;
// yazılar burada üstüne yazılır. Kozmik ağ, 3 milyon parçacıkla yapılan bir kütle çekimi hesabıdır.
// Aşamaların aralıkları ölçekli değildir (ölçekli olsaydı ilk dört aşama çizginin en başına sıkışırdı); altta yazan yaşlar gerçektir.
//
// Bilgilerin kaynağı: evrenin yaşı 13,8 milyar yıl, ilk 5 dakikada helyum, 380.000. yılda ilk atomlar ve ilk ışık, yaklaşık 200 milyon yıl
// süren karanlık çağ: NASA, "Universe: Overview". Bilinen ilk galaksiler yaklaşık 400 milyon yıl: NASA, "First Stars: Timeline of the
// Universe". Güneş 4,6 milyar yaşında: NASA, "Sun Facts" (13,8 − 4,6 = 9,2).
(function () {
  var W = 904, H = 496, SURUM = '?s=1';                                // görüntüler değişince SURUM artırılır
  var sakin = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  var tuval = document.getElementById('c-evren'), bolum = document.getElementById('evren');

  // x: yazının ortası; yer: aşamanın görseldeki yeri; ust, alt: çizgilerin görsele değdiği yükseklik
  var A = [
    { ad: 'Büyük Patlama', bilgi: ['Çok sıcak, çok yoğun', 'bir başlangıç'], yas: '0', x: 24, yer: 53, ust: 198, alt: 310, hiza: 'left' },
    { ad: 'İlk dakikalar', bilgi: ['Hidrojen ve helyum', 'çekirdekleri oluşur'], yas: '5 dakika', x: 231, yer: 231, ust: 190, alt: 318 },
    { ad: 'İlk ışık', bilgi: ['Sis dağılır, ışık', 'yola çıkar'], yas: '380.000 yıl', x: 350, yer: 326, ust: 184, alt: 325 },
    { ad: 'İlk yıldızlar', bilgi: ['Uzun karanlık', 'sona erer'], yas: '200 milyon yıl', x: 457, yer: 457, ust: 172, alt: 337 },
    { ad: 'İlk galaksiler', bilgi: ['Madde bir ağ gibi', 'örülür'], yas: '400 milyon yıl', x: 574, yer: 574, ust: 156, alt: 352 },
    { ad: 'Güneş ve Dünya', bilgi: ['4,6 milyar yıl önce', 'oluşur'], yas: '9,2 milyar yıl', x: 700, yer: 700, ust: 131, alt: 377 },
    { ad: 'Bugün', bilgi: ['Evren hâlâ', 'genişliyor'], yas: '13,8 milyar yıl', x: 838, yer: 838, ust: 101, alt: 408 }];

  var ilk = new Image(), v = null; ilk.src = 'varliklar/video/evren.webp' + SURUM;
  function hazirla() {
    if (v || sakin) return;
    var kucuk = tuval.width && tuval.width < 1320 || navigator.connection && navigator.connection.saveData;      // telefonda küçük boy
    v = document.createElement('video'); v.muted = v.loop = v.playsInline = true; v.setAttribute('muted', ''); v.setAttribute('playsinline', ''); v.preload = 'auto';
    v.style.cssText = 'position:absolute;left:0;top:0;width:2px;height:2px;opacity:.01;pointer-events:none'; v.setAttribute('aria-hidden', 'true'); v.tabIndex = -1;
    v.src = 'varliklar/video/evren' + (kucuk ? 'k' : '') + '.mp4' + SURUM; tuval.parentNode.insertBefore(v, tuval);
  }
  function oynat() { hazirla(); if (v && v.paused) { var p = v.play(); if (p && p.catch) p.catch(function () {}); } }
  new MutationObserver(function () { if (!bolum.classList.contains('acik') && v && !v.paused) v.pause(); }).observe(bolum, { attributes: true, attributeFilter: ['class'] });
  document.addEventListener('pointerdown', function () { if (bolum.classList.contains('acik')) oynat(); });      // kendiliğinden oynatmayı kısıtlayan telefonlar için

  function yaz(ctx, s, x, y, boy, kalin, renk) { Sahne.yazi(ctx, s, x, y, boy, kalin, renk, 1); }
  function yazilar(ctx) {
    var Y = 446; ctx.textBaseline = 'alphabetic'; ctx.lineCap = 'round';
    ctx.strokeStyle = 'rgba(190,210,250,0.55)'; ctx.lineWidth = 2; ctx.beginPath(); ctx.moveTo(53, Y); ctx.lineTo(878, Y); ctx.moveTo(870, Y - 5); ctx.lineTo(879, Y); ctx.lineTo(870, Y + 5); ctx.stroke();      // zaman oku
    A.forEach(function (a) {
      var ux = a.hiza ? a.yer : a.x;
      ctx.lineWidth = 1; ctx.strokeStyle = 'rgba(206,222,255,0.42)'; ctx.beginPath(); ctx.moveTo(ux, 84); ctx.lineTo(a.yer, a.ust); ctx.stroke();
      ctx.strokeStyle = 'rgba(206,222,255,0.24)'; ctx.setLineDash([3, 5]); ctx.beginPath(); ctx.moveTo(a.yer, a.alt); ctx.lineTo(a.yer, Y - 6); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = '#ffd98a'; ctx.beginPath(); ctx.arc(a.yer, Y, 4.2, 0, 6.2832); ctx.fill();
      ctx.textAlign = a.hiza || 'center';
      yaz(ctx, a.ad, a.x, 34, 18, 700, '#ffe2a0'); a.bilgi.forEach(function (b, i) { yaz(ctx, b, a.x, 55 + 19 * i, 15.5, 400, '#e8effc'); });
      ctx.textAlign = 'center'; yaz(ctx, a.yas, Math.min(a.yer, 832), Y + 24, 15.5, 700, '#a8d4ff');
    });
    ctx.textAlign = 'left'; yaz(ctx, 'Evrenin yaşı', 26, Y + 43, 14, 400, '#b9c9ea');
    ctx.textAlign = 'center'; yaz(ctx, 'Samanyolu', 822, 336, 15, 700, '#f3e6cc');
  }

  Sahne('c-evren', function (ctx) {
    oynat(); ctx.imageSmoothingQuality = 'high';
    var k = v && v.readyState >= 2 ? v : ilk;
    if (k === v || ilk.complete && ilk.naturalWidth) ctx.drawImage(k, 0, 0, W, H); else { ctx.fillStyle = '#010206'; ctx.fillRect(0, 0, W, H); }
    yazilar(ctx);
  });
})();
