# Kapı denetimi ve Monte Carlo: McNemar (eşleştirilmiş oranlar) üstünlük / aşağı kalmama / eşdeğerlik
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_mcnemar.R [benzetim_tekrari]
# Benzetim: çok terimli (p10, p01, uyumlu) veri, Nam (1997) / Tango (1998) skor istatistiği.
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
arg = commandArgs(trailingOnly=TRUE)
R = if(length(arg) > 0) as.integer(arg[1]) else 20000
set.seed(20261105)
hatalar = 0
kontrol = function(ad, deger, beklenen, tol=0){
  if(isTRUE(all.equal(deger, beklenen, tolerance=tol)) || (is.numeric(deger) && is.numeric(beklenen) && abs(deger - beklenen) <= tol)){
    cat("TAMAM ", ad, "\n")
  }else{
    cat("HATA  ", ad, ": bulunan", format(deger), "beklenen", format(beklenen), "\n")
    hatalar <<- hatalar + 1
  }
}
dogru = function(ad, kosul){
  if(isTRUE(kosul)) cat("TAMAM ", ad, "\n") else { cat("HATA  ", ad, "\n"); hatalar <<- hatalar + 1 }
}

# 1) Kısıtlı kestirim = sayısal en büyükleme
for(v in list(c(0.15, 0.10, -0.05), c(0.10, 0.10, -0.10), c(0.05, 0.20, 0.10), c(0.30, 0.20, 0.15))){
  p10 = v[1]; p01 = v[2]; d0 = v[3]
  f = function(q) p10 * log(q + d0) + p01 * log(q) + (1 - p10 - p01) * log(1 - 2 * q - d0)
  o = optimize(f, c(max(0, -d0) + 1e-9, (1 - d0) / 2 - 1e-9), maximum=TRUE, tol=1e-12)
  kontrol(sprintf("Kısıtlı p01 %s", paste(v, collapse=",")), nam_kisitli_p01(p10, p01, d0), o$maximum, 1e-6)
}

# 2) Kapalı biçim (EOÜ, psi 0.2, fark 0, δ 0.1, α 0.025, güç 0.8)
p01k = nam_kisitli_p01(0.1, 0.1, -0.1)
s0 = sqrt(2 * p01k - 0.1 - 0.01); s1 = sqrt(0.2)
kapali = ((qnorm(0.975) * s0 + qnorm(0.8) * s1) / 0.1)^2
kontrol("Kapalı biçim n", n.marj.genel("esit_olmayan_ustunluk", 0, 0.1, 0.8, uyumsuz=0.2, sig.level=0.025), kapali, 1e-4)

# 3) hesapla()
b = list(type="mcnemar_test", alt="two.sided")
calis = function(...) hesapla(modifyList(b, list(...)))
kontrol("EOÜ n = ceiling(kapalı biçim)", calis(goal="n", hipotez="esit_olmayan_ustunluk", p10=0.1, p01=0.1, marj=0.1, alpha=0.025, power=0.8)$n_toplam, ceiling(kapali))
kontrol("Düşük iyi: p10 ile p01 yer değiştirir", calis(goal="n", hipotez="esit_olmayan_ustunluk", p10=0.08, p01=0.12, marj=0.1, alpha=0.025, power=0.8, yuksek_iyi="dusuk")$n_toplam,
        calis(goal="n", hipotez="esit_olmayan_ustunluk", p10=0.12, p01=0.08, marj=0.1, alpha=0.025, power=0.8)$n_toplam)
r = calis(goal="power", n=300, hipotez="esit_olmayan_ustunluk", p10=0.1, p01=0.1, marj=0.1, alpha=0.025)
kontrol("Güç modu tür", r$es_min_tur, "fark")
g = function(d) guc.marj.mcnemar("esit_olmayan_ustunluk", d, 0.1, 300, 0.2, 0.025)
dogru("Saptanabilir fark: güç >= 0.8, -0.001 ile < 0.8", g(r$es_min) >= 0.8 && g(r$es_min - 0.001) < 0.8)
r = calis(goal="power", n=400, hipotez="esdegerlik", p10=0.1, p01=0.1, marj=0.1, alpha=0.05)
dogru("Eşdeğerlik aralığı: iki uçta güç >= 0.8", guc.marj.mcnemar("esdegerlik", r$es_min, 0.1, 400, 0.2, 0.05) >= 0.8 && guc.marj.mcnemar("esdegerlik", -r$es_min, 0.1, 400, 0.2, 0.05) >= 0.8)
kontrol("Uyumsuz oran eksik", calis(goal="n", hipotez="esdegerlik", p10=0.1, marj=0.1, alpha=0.05, power=0.8)$hata, "marj_mcnemar_eksik")
kontrol("Uyumsuz toplam >= 1", calis(goal="n", hipotez="esdegerlik", p10=0.5, p01=0.5, marj=0.1, alpha=0.05, power=0.8)$hata, "mcnemar_aralik")
kontrol("Eşdeğerlik |fark| >= δ", calis(goal="n", hipotez="esdegerlik", p10=0.2, p01=0.1, marj=0.1, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Eşitlik değişmedi", calis(goal="n", es=0.15, p10=0.25, p01=0.1, alpha=0.05, power=0.8, hipotez="esitlik")$n, calis(goal="n", es=0.15, p10=0.25, p01=0.1, alpha=0.05, power=0.8)$n)
p = modifyList(b, list(goal="n", hipotez="esit_olmayan_ustunluk", p10=0.1, p01=0.1, marj=0.1, alpha=0.025, power=0.8))
h = hassasiyet(p)
kontrol("Hassasiyet temel satır = ana sonuç", h$matris[h$temel_satir, 2], hesapla(p)$n_toplam)
d = dagilim_verisi(p)
kontrol("Dağılım tek yönlü", as.character(d$iki_yonlu), "FALSE")

# 4) Monte Carlo
z_istatistik = function(n10, n01, n, d0){
  p10 = n10 / n; p01 = n01 / n
  r = nam_kisitli_p01(p10, p01, d0)
  v = (2 * r + d0 - d0^2) / n
  if(v <= 0) return(0)
  ((p10 - p01) - d0) / sqrt(v)
}
benzet = function(hipotez, p10, p01, m, n, alfa){
  z = qnorm(alfa, lower.tail=FALSE)
  red = 0
  x = rmultinom(R, n, c(p10, p01, 1 - p10 - p01))
  for(i in 1:R){
    if(hipotez == "esdegerlik"){
      karar = z_istatistik(x[1, i], x[2, i], n, -m) > z && z_istatistik(x[1, i], x[2, i], n, m) < -z
    }else{
      d0 = if(hipotez == "ustunluk") m else -m
      karar = z_istatistik(x[1, i], x[2, i], n, d0) > z
    }
    if(karar) red = red + 1
  }
  red / R
}
senaryolar = list(
  list("esit_olmayan_ustunluk", 0.10, 0.10, 0.10, 171, 0.025),
  list("esit_olmayan_ustunluk", 0.25, 0.20, 0.10, 150, 0.025),
  list("ustunluk", 0.30, 0.05, 0.10, 120, 0.025),
  list("esdegerlik", 0.10, 0.10, 0.10, 250, 0.05),
  list("esdegerlik", 0.15, 0.12, 0.12, 300, 0.05),
  list("esit_olmayan_ustunluk", 0.05, 0.15, 0.10, 171, 0.025),   # H0 sınırı
  list("esdegerlik", 0.20, 0.10, 0.10, 250, 0.05)                 # H0 sınırı
)
for(s in senaryolar){
  psi = s[[2]] + s[[3]]; d = s[[2]] - s[[3]]
  formul = guc.marj.mcnemar(s[[1]], d, s[[4]], s[[5]], psi, s[[6]])
  b_ = benzet(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]])
  cat(sprintf("MC %-22s p10=%.2f p01=%.2f δ=%.2f n=%d alfa=%.3f  formül=%.4f  benzetim=%.4f\n", s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], formul, b_))
  dogru(sprintf("MC fark < 0.02 (%s, p10=%.2f, p01=%.2f)", s[[1]], s[[2]], s[[3]]), abs(formul - b_) < 0.02)
}

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_mcnemar.R: ", hatalar, " denetim başarısız")
