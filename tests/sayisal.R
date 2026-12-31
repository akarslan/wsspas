# Sayısal integrallerin uç durumları: büyük örneklem, 1'e yakın korelasyon, dar dağılan X.
# Dağılım çok daraldığında integral tepeyi atlamamalı, güç örneklem büyüdükçe düşmemelidir.
library(wsspas)
ad_alani = asNamespace("wsspas")
hatalar = 0
kontrol = function(ad, kosul){
  if(isTRUE(kosul)){
    cat("TAMAM ", ad, "\n")
  }else{
    cat("HATA  ", ad, "\n")
    hatalar <<- hatalar + 1
  }
}

# 1) Saptanabilir en küçük etki: ulaşılabilen değer NA dönmemeli
r = ss_weighted_kappa(kappa1=0.6, kappa0=0.4, probs=c(0.2, 0.3, 0.5), n=15)
kontrol("ağırlıklı kappa, n = 15: en küçük etki 0.914", abs(r$min_effect - 0.9141) < 1e-3)
r = ss_one_cor(rho=0.3, n=10)
kontrol("tek korelasyon, n = 10: en küçük etki 0.761", abs(r$min_effect - 0.7612) < 1e-3)

# 2) Tek korelasyon, kesin yöntem
for(n in c(10, 100, 500, 2000, 20000)) for(rho in c(0.99, 0.9999, 1 - 1e-8)){
  kontrol(sprintf("tek korelasyon: rho = %.8f, n = %d için güç 1", rho, n), ss_one_cor(rho=rho, n=n)$power > 0.99)
}
set.seed(11)
r_benzetim = replicate(20000, {
  u = rnorm(500)
  cor(u, 0.999 * u + sqrt(1 - 0.999^2) * rnorm(500))
})
kontrol("tek korelasyon: rho = 0.999, n = 500 için dağılım Monte Carlo ile aynı",
        abs(mean(r_benzetim > 0.9991) - ad_alani$kor_dagilim(0.9991, 0.999, 500, alt_kuyruk=FALSE)) < 0.01)

# 3) Eşdeğerlik: ortalama farkı ve RR, büyük örneklemde güç 1
for(tasarim in c("tek", "iki")) for(n in c(600, 1500, 5000, 100000)){
  kontrol(sprintf("eşdeğerlik (t), %s grup, n = %d için güç 1", tasarim, n), ad_alani$guc.esdeger.t(0, 0.5, n, tasarim) > 0.999)
}
for(n in c(20000, 1000000)){
  kontrol(sprintf("eşdeğerlik (RR), n = %d için güç 1", n), ad_alani$guc.marj.oranli("esdegerlik", 0, log(1.5), n, 0.5, "rr", 1, 0.05) > 0.999)
}

# 4) Regresyonda X dağılımı: varyans, bağımsız Simpson toplamıyla karşılaştırılır
simpson = function(f, a, b){
  x = seq(a, b, length.out=100001)
  sum(c(1, rep(c(4, 2), length.out=99999), 1) * f(x)) * (b - a) / 100000 / 3
}
varyans = function(agirlik, u, alt, ust, olcek){
  d = simpson(function(y) agirlik(y), alt, ust)
  e = simpson(function(y) u(y) * agirlik(y), alt, ust)
  f = simpson(function(y) u(y)^2 * agirlik(y), alt, ust)
  d / (d * f - e^2) / olcek^2
}
ayni = function(a, b) abs(a / b - 1) < 1e-6
for(m in c(-5, 0, 3.2, 5)) for(s in c(0.05, 0.15, 0.6)){
  b1 = -0.5 / (exp(m) * s)
  v = varyans(function(y) 0.1 * exp(b1 * exp(m + s * y)) * dnorm(y), function(y) expm1(s * y) / s, -14, 14, exp(m) * s)
  kontrol(sprintf("Poisson, lognormal X (%g, %g)", m, s), ayni(ad_alani$poisson_momentler(b1, 0.1, "lognormal", c(m, s)), v))
}
w = function(x, b0, b1) plogis(b0 + b1 * x) * (1 - plogis(b0 + b1 * x))
for(lam in c(0.001, 1, 200)){
  v = varyans(function(y) w(y / lam, -1, 0.7 * lam) * exp(-y), function(y) y, 0, 60, 1 / lam)
  kontrol(sprintf("lojistik, üstel X (%g)", lam), ayni(ad_alani$logit_varyans(0.7 * lam, -1, "ustel", lam), v))
}
for(s in c(0.02, 1, 40)){
  v = varyans(function(y) w(30 + s * y, -1 - 0.7 * 30 / s, 0.7 / s) * dnorm(y), function(y) y, -14, 14, s)
  kontrol(sprintf("lojistik, normal X (30, %g)", s), ayni(ad_alani$logit_varyans(0.7 / s, -1 - 0.7 * 30 / s, "normal", c(30, s)), v))
}

# 5) Bütün taban senaryolarında güç örneklemle azalmaz (kesin testlerin küçük salınımları hariç)
if(requireNamespace("jsonlite", quietly=TRUE)){
  taban = jsonlite::fromJSON("veri/taban_4.3.0.json", simplifyVector=FALSE)
  dusen = character(0)
  say = 0
  for(ad in names(taban)){
    p = ad_alani$varsayilanlari_doldur(taban[[ad]]$girdi)
    if(grepl("^pm_", p$type)) next
    say = say + 1
    gucler = numeric(0)
    for(n in c(30, 100, 300, 600, 1000, 3000, 10000, 100000)){
      g = tryCatch(ad_alani$cekirdek(p, p$es, p$alpha, n=n, power=NULL)$guc, error=function(e) NA)
      gucler = c(gucler, g)
    }
    if(any(is.na(gucler)) || any(diff(gucler) < -0.05)) dusen = c(dusen, ad)
  }
  if(length(dusen) > 0) print(dusen)
  kontrol(sprintf("güç örneklemle azalmıyor (%d senaryo)", say), length(dusen) == 0)
}

# Bulunan örneklem kendi güç modunda kabul edilmeli ve hedef güce ulaşmalı, hassasiyet tablosunda girilen
# değerin satırı dolu olmalı. Uç etki değerleri, düşük güç ve yüksek alfa çok küçük n verir.
if(requireNamespace("jsonlite", quietly=TRUE)){
  senaryolar = jsonlite::fromJSON("veri/taban_4.3.0.json", simplifyVector=FALSE)
  say = 0
  uymayan = c()
  for(ad in names(senaryolar)){
    p = lapply(senaryolar[[ad]]$girdi, unlist)
    if(!identical(p$goal, "n") || grepl("^pm_", p$type)) next
    carpanlar = c(1, 1.2, 1.5, 4)
    if(is.null(p$es)) carpanlar = 1
    for(carpan in carpanlar) for(hedef in c(0.3, 0.8)) for(alfa in c(0.05, 0.2)){
      x = p
      if(!is.null(p$es)) x$es = p$es * carpan
      x$power = hedef
      x$alpha = alfa
      r = tryCatch(ad_alani$hesapla(x), error=function(e) list(hata="hata"))
      if(!is.null(r$hata) || is.null(r$n)) next
      say = say + 1
      y = x
      y$goal = "power"
      y$n = r$n
      y$power = NULL
      g = tryCatch(ad_alani$hesapla(y), error=function(e) list(hata="hata"))
      if(!is.null(g$hata) || g$guc < hedef - 1e-6) uymayan = c(uymayan, paste(ad, carpan, hedef, alfa, "n =", r$n))
      if(hedef == 0.8 && alfa == 0.05){
        h = ad_alani$hassasiyet(x)
        if(is.null(h$hata) && any(is.na(h$matris[h$temel_satir, ]))) uymayan = c(uymayan, paste(ad, carpan, "hassasiyet"))
      }
    }
  }
  if(length(uymayan) > 0) print(uymayan)
  kontrol(sprintf("bulunan n güç modunda kabul ediliyor, temel satır dolu (%d durum)", say), length(uymayan) == 0)
}

cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("sayisal.R: ", hatalar, " denetim başarısız")
