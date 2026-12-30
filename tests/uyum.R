# Değerlendiriciler arası uyum testlerinin denetimi (R/uyum.R): kappa, ağırlıklı kappa, ICC, Bland-Altman.
# Dış karşılaştırma değerleri kappaSize 1.2 ve SimplyAgree paketleriyle ve yayımlanmış tablolardan alınmıştır.
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript uyum.R [benzetim tekrarı]
# Beklenen: "Hata sayısı: 0"
library(wsspas)
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
argumanlar = commandArgs(trailingOnly=TRUE)
B = if(length(argumanlar) >= 1) as.numeric(argumanlar[1]) else 4000
set.seed(20261225)
hatalar = 0
kontrol = function(ad, kosul){
  if(isTRUE(kosul)) cat("TAMAM ", ad, "\n") else { cat("HATA  ", ad, "\n"); hatalar <<- hatalar + 1 }
}
hata_metni = function(ifade) tryCatch({ ifade; "" }, error=function(e) conditionMessage(e))

# 1) Kappa: kappaSize (PowerBinary, Power3Cats, Power4Cats, Power5Cats), alfa = 0.05 iki yönlü, güç 0.80
# kappa0, kappa1, değerlendirici, kategori olasılıkları, n
kappa_tablo = list(
  list(0.4, 0.6, 2, c(0.3, 0.7), 191),
  list(0.6, 0.8, 2, c(0.3, 0.7), 149),
  list(0.4, 0.7, 3, c(0.3, 0.7), 47),
  list(0.2, 0.5, 4, c(0.3, 0.7), 31),
  list(0.6, 0.4, 5, c(0.3, 0.7), 63),
  list(0.5, 0.7, 6, c(0.3, 0.7), 62),
  list(0.4, 0.6, 2, c(0.2, 0.3, 0.5), 115),
  list(0.6, 0.8, 2, c(0.2, 0.3, 0.5), 94),
  list(0.4, 0.7, 3, c(0.2, 0.3, 0.5), 28),
  list(0.2, 0.5, 4, c(0.2, 0.3, 0.5), 16),
  list(0.6, 0.4, 5, c(0.2, 0.3, 0.5), 46),
  list(0.5, 0.7, 6, c(0.2, 0.3, 0.5), 33),
  list(0.4, 0.6, 2, c(0.1, 0.2, 0.3, 0.4), 95),
  list(0.6, 0.8, 2, c(0.1, 0.2, 0.3, 0.4), 80),
  list(0.4, 0.7, 3, c(0.1, 0.2, 0.3, 0.4), 23),
  list(0.2, 0.5, 4, c(0.1, 0.2, 0.3, 0.4), 13),
  list(0.6, 0.4, 5, c(0.1, 0.2, 0.3, 0.4), 44),
  list(0.5, 0.7, 6, c(0.1, 0.2, 0.3, 0.4), 29),
  list(0.4, 0.6, 2, c(0.1, 0.15, 0.2, 0.25, 0.3), 81),
  list(0.6, 0.8, 2, c(0.1, 0.15, 0.2, 0.25, 0.3), 70),
  list(0.4, 0.7, 3, c(0.1, 0.15, 0.2, 0.25, 0.3), 20),
  list(0.2, 0.5, 4, c(0.1, 0.15, 0.2, 0.25, 0.3), 11),
  list(0.6, 0.4, 5, c(0.1, 0.15, 0.2, 0.25, 0.3), 42),
  list(0.5, 0.7, 6, c(0.1, 0.15, 0.2, 0.25, 0.3), 25)
)
farkli = 0
for(s in kappa_tablo){
  r = ss_kappa(kappa1=s[[2]], kappa0=s[[1]], raters=s[[3]], probs=s[[4]], power=0.8)
  if(r$n != s[[5]]){ farkli = farkli + 1; cat("  FARKLI", unlist(s), "bulunan", r$n, "\n") }
}
kontrol(paste("kappa: kappaSize ile aynı n,", length(kappa_tablo), "senaryo"), farkli == 0)
# Tek yönlü, yayımlanmış değerler (Epidemiology Biostatistics and Public Health 2026, 21(1), Donner sütunu)
tek = function(probs) ss_kappa(kappa1=0.6, kappa0=0.4, probs=probs, power=0.8, alternative="one.sided")$n
kontrol("kappa: yayımlanmış tek yönlü değerler (130, 135, 84, 90)",
        identical(as.numeric(c(tek(c(.5,.5)), tek(c(.6,.4)), tek(rep(1/3,3)), tek(c(.5,.25,.25)))), c(130, 135, 84, 90)))
kontrol("kappa: hücre olasılıkları toplamı 1", all(abs(sapply(kappa_tablo, function(s) sum(kappa_hucre(s[[2]], s[[4]], s[[3]]))) - 1) < 1e-12))

# Monte Carlo: iki değerlendirici, iki kategori. Uyum iyiliği testi (Donner ve Eliasziw 1992)
kappa_mc = function(kappa, kappa0, pi, n){
  x = rmultinom(B, n, kappa_hucre(kappa, c(pi, 1 - pi), 2))
  p = (2 * x[3,] + x[2,]) / (2 * n)
  beklenen = rbind((1-p)^2 + kappa0*p*(1-p), 2*(1-kappa0)*p*(1-p), p^2 + kappa0*p*(1-p)) * n
  mean(colSums((x - beklenen)^2 / beklenen) > qchisq(0.95, 1))
}
n = ss_kappa(kappa1=0.6, probs=c(0.4, 0.6), power=0.8)$n
g = kappa_mc(0.6, 0.4, 0.4, n)
kontrol(sprintf("kappa: Monte Carlo güç %.3f (hesap 0.80, n = %d)", g, n), abs(g - 0.8) < 0.035)
g = kappa_mc(0.4, 0.4, 0.4, n)
kontrol(sprintf("kappa: Monte Carlo 1. tip hata %.3f", g), abs(g - 0.05) < 0.02)

# 1b) Ağırlıklı kappa
# İki kategoride tablo kappa ile tek biçimde belirlenir. Yayımlanmış tek yönlü değer 119'dur
# (Epidemiology Biostatistics and Public Health 2026, 21(1), Flack vd. sütunu)
kontrol("ağırlıklı kappa: iki kategoride yayımlanmış n = 119",
        power.agirlikli.kappa(0.6, 0.4, c(0.5, 0.5), power=0.8, alternative="one.sided")$n == 119)
# Hücre olasılıkları: koşullu normal dağılım üzerinden bağımsız integral
tablo_bagimsiz = function(r, o){
  k = length(o)
  q = qnorm(c(0, cumsum(o)[1:(k - 1)], 1))
  P = matrix(0, k, k)
  for(i in 1:k) for(j in 1:k){
    f = function(x) dnorm(x) * (pnorm((q[j + 1] - r * x) / sqrt(1 - r^2)) - pnorm((q[j] - r * x) / sqrt(1 - r^2)))
    P[i, j] = integrate(f, max(q[i], -9), min(q[i + 1], 9), rel.tol=1e-10)$value
  }
  P
}
en_buyuk = 0
for(o in list(c(.3,.3,.4), c(.1,.2,.4,.2,.1), c(.6,.25,.1,.05))) for(r in c(0, .3, .7, .95)){
  en_buyuk = max(en_buyuk, abs(sirali_tablo(r, o) - tablo_bagimsiz(r, o)))
}
kontrol("ağırlıklı kappa: hücre olasılıkları bağımsız integralle aynı", en_buyuk < 1e-7)
# Karesel ağırlıklı kappa, kategori sıra numaralarının Pearson korelasyonudur (kenar dağılımları eşitken)
P = sirali_tablo(0.7, c(.1,.2,.4,.2,.1))
ort = sum(1:5 * rowSums(P))
pearson = sum(P * outer(1:5 - ort, 1:5 - ort)) / sum(rowSums(P) * (1:5 - ort)^2)
kontrol("ağırlıklı kappa: karesel ağırlıkta Pearson korelasyonuna eşit",
        abs(agirlikli_kappa_tablo(P, kappa_agirlik(5, "kare"))$kappa - pearson) < 1e-12)
# Monte Carlo: çapraz tablolar üretilir, z testi H0 altındaki varyansla yapılır
agirlikli_mc = function(kappa, kappa0, o, tur, n){
  k = length(o)
  W = kappa_agirlik(k, tur)
  r = uniroot(function(r) agirlikli_kappa_tablo(sirali_tablo(r, o), W)$kappa - kappa, c(0, 0.9999), tol=1e-10)$root
  v0 = agirlikli_kappa_varyans(kappa0, o, W)
  x = rmultinom(B, n, as.vector(tablo_bagimsiz(r, o)))
  z = numeric(B)
  for(b in 1:B) z[b] = (agirlikli_kappa_tablo(matrix(x[, b], k) / n, W)$kappa - kappa0) / sqrt(v0 / n)
  mean(abs(z) > qnorm(0.975))
}
for(s in list(list(.75, .6, c(.1,.2,.4,.2,.1), "kare"), list(.6, .4, rep(1/3, 3), "dogrusal"), list(.5, .7, c(.4,.3,.2,.1), "kare"))){
  n = power.agirlikli.kappa(s[[1]], s[[2]], s[[3]], s[[4]], power=0.8)$n
  g = agirlikli_mc(s[[1]], s[[2]], s[[3]], s[[4]], n)
  a = agirlikli_mc(s[[2]], s[[2]], s[[3]], s[[4]], n)
  kontrol(sprintf("ağırlıklı kappa (%s, %g / %g, n = %d): Monte Carlo güç %.3f, 1. tip hata %.3f", s[[4]], s[[2]], s[[1]], n, g, a),
          abs(g - 0.8) < 0.045 && abs(a - 0.05) < 0.02)
}
kontrol("ağırlıklı kappa: kategori sırası ters çevrilince n değişmez",
        ss_weighted_kappa(kappa1=.7, kappa0=.5, probs=c(.4,.3,.2,.1), power=.8)$n == ss_weighted_kappa(kappa1=.7, kappa0=.5, probs=c(.1,.2,.3,.4), power=.8)$n)

# 2) ICC: SimplyAgree power_icc() kesin yöntemi ve Walter vd. (1998)
kontrol("ICC: rho0 = 0.5, rho1 = 0.6, k = 2, tek yönlü, n = 301", ss_icc(icc1=0.6, icc0=0.5, power=0.8, alternative="one.sided")$n == 301)
kontrol("ICC: n = 544, rho0 = 0.2, rho1 = 0.3 gücü 0.8003",
        abs(power.icc(0.3, 0.2, 2, n=544, alternative="one.sided")$power - 0.8003) < 5e-5)
guc3 = function(n, k) power.icc(0.3, 0.2, k, n=n, alternative="one.sided")$power
kontrol("ICC: rho0 = 0.2, rho1 = 0.3 güçleri (SimplyAgree testlerindeki yayımlanmış değerler)",
        max(abs(c(guc3(50, 2), guc3(50, 3), guc3(50, 5), guc3(150, 4)) - c(0.18333, 0.29534, 0.45522, 0.74538))) < 1e-4)
kontrol("ICC: rho0 = 0.7, rho1 = 0.8, güç 0.90, n = 162", ss_icc(icc1=0.8, icc0=0.7, power=0.9, alternative="one.sided")$n == 162)
walter = function(k, r0, r1){
  t = function(r) r / (1 - r)
  1 + 2 * k * (qnorm(0.95) + qnorm(0.8))^2 / ((k - 1) * log((1 + k * t(r0)) / (1 + k * t(r1)))^2)
}
yakin = TRUE
for(s in list(c(2,.6,.8), c(2,.4,.6), c(2,.7,.9), c(2,.8,.9), c(3,.5,.7), c(5,.3,.5))){
  kesin = ss_icc(icc1=s[3], icc0=s[2], raters=s[1], power=0.8, alternative="one.sided")$n
  if(abs(kesin - walter(s[1], s[2], s[3])) > 3) yakin = FALSE
}
kontrol("ICC: Walter vd. (1998) yaklaşık formülüne 3 kişiden yakın", yakin)
icc_mc = function(rho, rho0, k, n, model){
  carpan = (1 + (k - 1) * rho0) / (1 - rho0)
  ret = 0
  for(b in 1:B){
    x = matrix(rnorm(n * k, sd=sqrt(1 - rho)), n) + rnorm(n, sd=sqrt(rho))
    if(model == "tutarlilik") x = sweep(x, 2, rnorm(k, sd=0.5), "+")
    kisi = rowMeans(x)
    sd1 = n - 1
    if(model == "tek_yonlu"){
      sd2 = n * (k - 1)
      mse = sum((x - kisi)^2) / sd2
    }else{
      sd2 = (n - 1) * (k - 1)
      mse = sum((x - outer(kisi, colMeans(x), "+") + mean(x))^2) / sd2
    }
    F = k * var(kisi) / mse / carpan
    if(F > qf(0.975, sd1, sd2) || F < qf(0.025, sd1, sd2)) ret = ret + 1
  }
  ret / B
}
for(m in c("tek_yonlu", "tutarlilik")){
  h = power.icc(0.8, 0.6, 3, model=m, n=30)$power
  g = icc_mc(0.8, 0.6, 3, 30, m)
  kontrol(sprintf("ICC (%s): Monte Carlo güç %.3f, hesap %.3f", m, g, h), abs(g - h) < 0.03)
}

# 3) Bland-Altman: Lu vd. (2016) örneği n = 83, karar kuralının benzetimi
kontrol("Bland-Altman: Lu vd. (2016) örneği n = 83", ss_bland_altman(delta=0.004, sd=0.001129, mean_diff=0.001167, power=0.8)$n == 83)
ba_mc = function(delta, ort, ss, n){
  d = rnorm(5e4, ort, ss / sqrt(n))
  s = ss * sqrt(rchisq(5e4, n - 1) / (n - 1))
  z = qnorm(0.975)
  mean(abs(d) + (z + qt(0.975, n - 1) * sqrt(1/n + z^2 / (2 * (n - 1)))) * s <= delta)
}
for(s in list(c(7, 0.5, 2.5, 60), c(3, 0, 1, 12), c(3, 0.3, 1, 20))){
  h = guc.bland.altman(s[1], s[2], s[3], s[4])
  g = ba_mc(s[1], s[2], s[3], s[4])
  kontrol(sprintf("Bland-Altman: delta %g, ortalama %g, SD %g, n %g: benzetim %.3f, hesap %.3f", s[1], s[2], s[3], s[4], g, h), abs(g - h) < 0.012)
}
kontrol("Bland-Altman: birimden bağımsız", ss_bland_altman(delta=0.007, sd=0.0025, mean_diff=0.0005, power=0.8)$n == ss_bland_altman(delta=7000, sd=2500, mean_diff=500, power=0.8)$n)
kontrol("Bland-Altman: ortalama farkın işareti sonucu değiştirmez", ss_bland_altman(delta=7, sd=2.5, mean_diff=-0.5, power=0.8)$n == ss_bland_altman(delta=7, sd=2.5, mean_diff=0.5, power=0.8)$n)

# 4) Ortak özellikler: bulunan n en küçük olandır, saptanabilir en küçük değer %80 güce karşılık gelir
for(ad in c("kappa", "agirlikli", "icc", "ba")){
  f = switch(ad, agirlikli=function(n, power=NULL) ss_weighted_kappa(kappa1=0.75, kappa0=0.6, probs=c(.1,.2,.4,.2,.1), n=n, power=power),
              kappa=function(n, power=NULL) ss_kappa(kappa1=0.7, probs=c(.2,.3,.5), raters=3, n=n, power=power),
             icc=function(n, power=NULL) ss_icc(icc1=0.8, icc0=0.6, raters=3, n=n, power=power),
             ba=function(n, power=NULL) ss_bland_altman(delta=7, sd=2.5, mean_diff=0.5, n=n, power=power))
  n = f(NULL, 0.8)$n
  g = function(n) { p = attr(f(n), "ic_girdi"); p = varsayilanlari_doldur(p); cekirdek(p, p$es, 0.05, n=n)$guc }
  kontrol(paste0(ad, ": n en küçük (n = ", n, ")"), g(n) >= 0.8 && g(n - 1) < 0.8)
}
r = ss_bland_altman(delta=7, sd=2.5, n=60)
kontrol("Bland-Altman: min_effect %80 güç verir", abs(guc.bland.altman(r$min_effect, 0, 2.5, 60) - 0.8) < 1e-3 && r$min_effect_type == "agreement_limit")
r = ss_icc(icc1=0.8, icc0=0.6, n=30, raters=3)
kontrol("ICC: min_effect %80 güç verir", abs(power.icc(r$min_effect, 0.6, 3, n=30)$power - 0.8) < 2e-3)

r = ss_weighted_kappa(kappa1=0.75, kappa0=0.6, probs=c(.3,.3,.4), n=90)
kontrol("ağırlıklı kappa: min_effect %80 güç verir", abs(power.agirlikli.kappa(r$min_effect, 0.6, c(.3,.3,.4), n=90)$power - 0.8) < 2e-3)

# 5) Yardımcı fonksiyonlar ve hata iletileri
d = dist_data(ss_icc(icc1=0.8, icc0=0.6, raters=3, power=0.8))
kontrol("ICC: dağılım grafiği gücü aynı", abs(d$power - 0.812) < 1e-9)
u = compromise_power(ss_kappa(kappa1=0.6, n=80), q=2)
kontrol("kappa: uzlaşmacı analizde beta / alfa = 2", abs(u$beta / u$alpha - 2) < 0.01)
kontrol("kappa0 = kappa1", hata_metni(ss_kappa(kappa1=0.4, power=0.8)) == "'kappa1' must differ from 'kappa0', its value under H0.")
kontrol("ağırlıklı kappa: kappa0 = kappa1", hata_metni(ss_weighted_kappa(kappa1=0.4, probs=c(.3,.3,.4), power=0.8)) == "'kappa1' must differ from 'kappa0', its value under H0.")
kontrol("ağırlıklı kappa: iki kategori kabul edilmez", grepl("3 to 5 ordered", hata_metni(ss_weighted_kappa(kappa1=0.6, probs=c(.5,.5), power=0.8)), fixed=TRUE))
kontrol("icc0 = icc1", hata_metni(ss_icc(icc1=0.5, power=0.8)) == "'icc1' must differ from 'icc0', its value under H0.")
kontrol("delta uyum sınırından küçük", grepl("expected limit of agreement", hata_metni(ss_bland_altman(delta=4, sd=2.5, power=0.8)), fixed=TRUE))
kontrol("sd eksik", hata_metni(ss_bland_altman(delta=4, power=0.8)) == "'sd' must be greater than 0.")
kontrol("raters aralığı", grepl("2 to 6", hata_metni(ss_kappa(kappa1=0.6, raters=7, power=0.8)), fixed=TRUE))
kontrol("probs toplamı", grepl("sum to 1", hata_metni(ss_kappa(kappa1=0.6, probs=c(.5,.4), power=0.8)), fixed=TRUE))
kontrol("Bland-Altman: uzlaşmacı analiz yok", grepl("not available", hata_metni(compromise_power(ss_bland_altman(delta=7, sd=2.5, n=60)))))
kontrol("Bland-Altman: dağılım grafiği yok", grepl("both limits of agreement", hata_metni(dist_data(ss_bland_altman(delta=7, sd=2.5, n=60))), fixed=TRUE))

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("uyum.R: ", hatalar, " denetim tutmadı")
