# ============================================================================
# Değerlendiriciler arası uyum: kappa, ağırlıklı kappa, sınıf içi korelasyon (ICC) ve Bland-Altman
# Hipotez testi gücü ve örneklem büyüklüğü. n bütün testlerde kişi (birim) sayısıdır.
# Denetim: paket/tests/uyum.R
# ============================================================================

# En küçük tam sayı n: güç fonksiyonu n ile artar. Aralık ikiye katlanarak bulunur, sonra ikiye bölünür.
uyum_n_ara = function(guc, hedef, en_az){
  if(guc(en_az) >= hedef) return(en_az)
  alt = en_az
  ust = en_az * 2
  while(guc(ust) < hedef){
    alt = ust
    ust = ust * 2
    if(ust > 1e8) stop("n_cok_buyuk")
  }
  while(ust - alt > 1){
    orta = floor((alt + ust) / 2)
    if(guc(orta) >= hedef) ust = orta else alt = orta
  }
  ust
}

# ----------------------------------------------------------------------------
# Kappa: ortak korelasyon modelinde uyum iyiliği testi (serbestlik derecesi 1)
# Bütün değerlendiricilerin kategori olasılıkları aynı kabul edilir.
#   iki kategori (Donner ve Eliasziw 1992; Altaye vd. 2001): hücreler, m değerlendiriciden j tanesinin
#     birinci kategoriyi seçmesi, j = 0..m
#   üç ve daha çok kategori (Bartfay ve Donner 2001): hücreler, herkesin aynı kategoriyi seçmesi (her
#     kategori için bir hücre) ve kalan bütün durumlar
# ----------------------------------------------------------------------------
kappa_hucre = function(kappa, oranlar, m){
  if(length(oranlar) == 2){
    hucre = (1 - kappa) * dbinom(0:m, m, oranlar[1])
    hucre[1] = hucre[1] + kappa * (1 - oranlar[1])
    hucre[m + 1] = hucre[m + 1] + kappa * oranlar[1]
    return(hucre)
  }
  ayni = oranlar
  for(j in 1:(m - 1)) ayni = ayni * (oranlar * (1 - kappa) + j * kappa) / (1 - kappa + j * kappa)
  c(ayni, 1 - sum(ayni))
}

# Kişi başına merkezsellik: sum((P1 - P0)^2 / P0)
kappa_lambda = function(kappa1, kappa0, oranlar, m){
  P1 = kappa_hucre(kappa1, oranlar, m)
  P0 = kappa_hucre(kappa0, oranlar, m)
  sum((P1 - P0)^2 / P0)
}

power.kappa = function(kappa1, kappa0, oranlar, m, n=NULL, power=NULL, sig.level=0.05, alternative="two.sided"){
  if(kappa1 == kappa0) stop("gecersiz_girdi")
  lambda = kappa_lambda(kappa1, kappa0, oranlar, m)
  # 1 serbestlik dereceli ki-kare, z'nin karesidir. Tek yönlü testte yön kappa1 - kappa0 işaretidir.
  guc = function(n){
    kayma = sqrt(n * lambda)
    if(alternative == "one.sided") return(pnorm(kayma - qnorm(1 - sig.level)))
    z = qnorm(1 - sig.level / 2)
    pnorm(kayma - z) + pnorm(-kayma - z)
  }
  if(is.null(n)) n = uyum_n_ara(guc, power, 2) else power = guc(n)
  list(n=n, power=power)
}

# ----------------------------------------------------------------------------
# Ağırlıklı kappa: iki değerlendirici, sıralı kategoriler
# Sıralı değerlendirmelerin arkasında iki değişkenli normal dağılan sürekli bir değişken olduğu, kategorilerin
# bunun eşiklerle bölünmesinden oluştuğu kabul edilir. Kategori olasılıkları iki değerlendiricide aynıdır.
# Gizli korelasyon, istenen ağırlıklı kappayı verecek biçimde bulunur.
#   varyans: Fleiss, Cohen ve Everitt (1969)
#   test: z = (kw - kw0) / sqrt(V0 / n), V0 H0 altındaki varyans
# ----------------------------------------------------------------------------
kappa_agirlik = function(k, tur){
  uzaklik = abs(outer(1:k, 1:k, "-")) / (k - 1)
  if(tur == "kare") 1 - uzaklik^2 else 1 - uzaklik
}

# Çapraz tablonun hücre olasılıkları. İki değişkenli normal birikimli olasılık:
#   P(X <= a, Y <= b) = Phi(a) Phi(b) + (1 / 2 pi) x integral_0^asin(r) exp(-(a^2 + b^2 - 2 a b sin t) / (2 cos^2 t)) dt
# İntegral Simpson kuralıyla alınır.
sirali_tablo = function(r, oranlar){
  k = length(oranlar)
  birikimli = cumsum(oranlar)
  esik = qnorm(birikimli[1:(k - 1)])
  aralik = 200
  t = seq(0, asin(r), length.out=aralik + 1)
  katsayi = c(1, rep(c(4, 2), length.out=aralik - 1), 1) * asin(r) / (3 * aralik)
  B = matrix(0, k + 1, k + 1)
  B[k + 1, ] = c(0, birikimli[1:(k - 1)], 1)
  B[, k + 1] = c(0, birikimli[1:(k - 1)], 1)
  for(i in 1:(k - 1)){
    for(j in 1:(k - 1)){
      a = esik[i]
      b = esik[j]
      ek = sum(katsayi * exp(-(a^2 + b^2 - 2 * a * b * sin(t)) / (2 * cos(t)^2))) / (2 * pi)
      B[i + 1, j + 1] = pnorm(a) * pnorm(b) + ek
    }
  }
  # birikimli olasılıklardan hücre olasılıklarına
  B[-1, -1] - B[-1, -(k + 1)] - B[-(k + 1), -1] + B[-(k + 1), -(k + 1)]
}

# Tablodan ağırlıklı kappa ve kişi başına varyans (Fleiss, Cohen ve Everitt 1969)
agirlikli_kappa_tablo = function(P, W){
  satir = rowSums(P)
  sutun = colSums(P)
  Po = sum(W * P)
  Pe = sum(W * outer(satir, sutun))
  w_satir = as.vector(W %*% sutun)
  w_sutun = as.vector(t(W) %*% satir)
  ic = W * (1 - Pe) - outer(w_satir, w_sutun, "+") * (1 - Po)
  varyans = (sum(P * ic^2) - (Po * Pe - 2 * Pe + Po)^2) / (1 - Pe)^4
  list(kappa=(Po - Pe) / (1 - Pe), varyans=varyans)
}

# İstenen ağırlıklı kappayı veren tablonun varyansı
agirlikli_kappa_varyans = function(kappa, oranlar, W){
  fark = function(r) agirlikli_kappa_tablo(sirali_tablo(r, oranlar), W)$kappa - kappa
  ust = 1 - 1e-8
  if(fark(ust) <= 0) stop("gecersiz_girdi")
  r = if(kappa == 0) 0 else uniroot(fark, c(0, ust), tol=1e-10)$root
  agirlikli_kappa_tablo(sirali_tablo(r, oranlar), W)$varyans
}

power.agirlikli.kappa = function(kappa1, kappa0, oranlar, agirlik="kare", n=NULL, power=NULL, sig.level=0.05, alternative="two.sided"){
  if(kappa1 == kappa0) stop("gecersiz_girdi")
  W = kappa_agirlik(length(oranlar), agirlik)
  ss0 = sqrt(agirlikli_kappa_varyans(kappa0, oranlar, W))
  ss1 = sqrt(agirlikli_kappa_varyans(kappa1, oranlar, W))
  fark = abs(kappa1 - kappa0)
  # Tek yönlü testte yön kappa1 - kappa0 işaretidir.
  guc = function(n){
    if(alternative == "one.sided") return(pnorm((fark * sqrt(n) - qnorm(1 - sig.level) * ss0) / ss1))
    z = qnorm(1 - sig.level / 2)
    pnorm((fark * sqrt(n) - z * ss0) / ss1) + pnorm((-fark * sqrt(n) - z * ss0) / ss1)
  }
  if(is.null(n)) n = uyum_n_ara(guc, power, 2) else power = guc(n)
  list(n=n, power=power)
}

# ----------------------------------------------------------------------------
# ICC: kesin F testi (Donner ve Eliasziw 1987; McGraw ve Wong 1996)
#   F = MS_kişi / MS_hata, dağılımı C(rho) x F(sd1, sd2), C(rho) = (1 + (k - 1) rho) / (1 - rho)
#   tek_yonlu: tek yönlü rastgele etkiler modeli, ICC(1), sd2 = n (k - 1)
#   tutarlilik: iki yönlü model, ICC(C,1), sd2 = (n - 1)(k - 1)
# ----------------------------------------------------------------------------
power.icc = function(icc1, icc0, k, model="tek_yonlu", n=NULL, power=NULL, sig.level=0.05, alternative="two.sided"){
  if(icc1 == icc0) stop("gecersiz_girdi")
  carpan = function(rho) (1 + (k - 1) * rho) / (1 - rho)
  oran = carpan(icc0) / carpan(icc1)
  guc = function(n){
    sd1 = n - 1
    sd2 = if(model == "tek_yonlu") n * (k - 1) else (n - 1) * (k - 1)
    ust = function(alfa) pf(oran * qf(alfa, sd1, sd2, lower.tail=FALSE), sd1, sd2, lower.tail=FALSE)
    alt = function(alfa) pf(oran * qf(alfa, sd1, sd2), sd1, sd2)
    if(alternative == "one.sided") return(if(icc1 > icc0) ust(sig.level) else alt(sig.level))
    ust(sig.level / 2) + alt(sig.level / 2)
  }
  if(is.null(n)) n = uyum_n_ara(guc, power, 2) else power = guc(n)
  list(n=n, power=power)
}

# ----------------------------------------------------------------------------
# Bland-Altman (Lu vd. 2016): %95 uyum sınırlarının (1 - alfa) güven aralıkları -delta ile +delta
# arasında kalırsa uyum gösterilmiş sayılır.
#   karar kuralı: |ortalama fark| + c S <= delta, c = z + t_{1-alfa/2, n-1} sqrt(1/n + z^2 / (2(n - 1))), z = 1.96
# Makaledeki güç yaklaşıktır. Burada aynı kuralın gücü, S'nin dağılımı üzerinden sayısal integralle kesin hesaplanır.
# ----------------------------------------------------------------------------
ba_z = qnorm(0.975)

guc.bland.altman = function(delta, ort, ss, n, sig.level=0.05){
  sd1 = n - 1
  carpan = ba_z + qt(1 - sig.level / 2, sd1) * sqrt(1 / n + ba_z^2 / (2 * sd1))
  ust = delta / (carpan * ss)  # s = S / sigma bundan büyükse kural hiçbir ortalamada sağlanmaz
  yayilim = 12 / sqrt(2 * sd1)
  alt = max(0, 1 - yayilim)
  if(alt >= ust) return(0)
  icerik = function(s){
    pay = (delta - carpan * ss * s) * sqrt(n) / ss
    kayma = ort * sqrt(n) / ss
    (pnorm(pay - kayma) - pnorm(-pay - kayma)) * 2 * sd1 * s * dchisq(sd1 * s^2, sd1)
  }
  integrate(icerik, alt, min(ust, 1 + yayilim), rel.tol=1e-9, subdivisions=500)$value
}

power.bland.altman = function(delta, ort, ss, n=NULL, power=NULL, sig.level=0.05){
  if(is.null(n)){
    # sınır koşulu: uyum sınırları delta'nın içinde değilse güç hedefe ulaşmaz
    if(delta <= abs(ort) + ba_z * ss) stop("gecersiz_girdi")
    n = uyum_n_ara(function(n) guc.bland.altman(delta, ort, ss, n, sig.level), power, 3)
  }else{
    power = guc.bland.altman(delta, ort, ss, n, sig.level)
  }
  list(n=n, power=power)
}

# Kappa kategori olasılıkları: ilk K - 1 girilir, sonuncusu 1 - toplam
kappa_oranlar = function(p){
  ilk = c(p$kat_p1, p$kat_p2, p$kat_p3, p$kat_p4)[1:(p$kat_sayisi - 1)]
  c(ilk, 1 - sum(ilk))
}
