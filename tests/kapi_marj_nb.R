# Kapı denetimi ve Monte Carlo: negatif binom (iki grup, hız oranı) üstünlük / aşağı kalmama / eşdeğerlik
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_nb.R [benzetim_tekrari]
# Benzetim: negatif binom sayımlar (Var = m + k m^2), Wald testi log(ortalama oranı), k moment kestirimiyle.
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
arg = commandArgs(trailingOnly=TRUE)
R = if(length(arg) > 0) as.integer(arg[1]) else 10000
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
b = list(type="nb_reg", alt="two.sided", temel_hiz=1, maruziyet=1, asiri_yay=0.5, tahsis=1, hesap_yontemi="wald")
calis = function(...) hesapla(modifyList(b, list(...)))

# 1) Kapalı biçim: N = (z_a + z_b)^2 a / (log RR - log RR0)^2
a_ = 2 * ((1 / 1 + 0.5) + (1 / 1 + 0.5))
kapali = (qnorm(0.975) + qnorm(0.8))^2 * a_ / log(1.25)^2
kontrol("Kapalı biçim (RR 1, M 1.25)", calis(goal="n", hipotez="esit_olmayan_ustunluk", rr_beklenen=1, marj=1.25, alpha=0.025, power=0.8)$n_toplam, ceiling(kapali))
# Eşitlik testinin Wald formülüyle tutarlılık: M -> 1 iken üstünlük = tek yönlü eşitlik
r_es = calis(goal="n", es=0.7, alpha=0.05, power=0.8, alt="one.sided")
r_m = calis(goal="n", hipotez="ustunluk", rr_beklenen=0.7, marj=1 + 1e-9, alpha=0.05, power=0.8)
kontrol("M -> 1: üstünlük = tek yönlü eşitlik (Wald)", r_m$n_toplam, r_es$n_toplam)
kontrol("Yön simetrisi: RR 1/0.8 yüksek iyi = RR 0.8 düşük iyi",
        calis(goal="n", hipotez="esit_olmayan_ustunluk", rr_beklenen=1 / 0.8, marj=1.3, alpha=0.025, power=0.8, yuksek_iyi="yuksek", temel_hiz=1 / 1.25)$n_toplam,
        calis(goal="n", hipotez="esit_olmayan_ustunluk", rr_beklenen=0.8, marj=1.3, alpha=0.025, power=0.8, yuksek_iyi="dusuk", temel_hiz=1)$n_toplam)

# 2) Güç modu, saptanabilir RR
r = calis(goal="power", n=600, hipotez="esit_olmayan_ustunluk", rr_beklenen=1, marj=1.25, alpha=0.025)
kontrol("Güç modu tür ve yön", c(r$es_min_tur, r$es_min_yon), c("hiz", "-1"))
nbp = list(hiz0=1, maruziyet=1, k=0.5, r=1, dusuk=TRUE)
dogru("Saptanabilir RR: güç >= 0.8, +0.001 ile < 0.8",
      guc.marj.nb("esit_olmayan_ustunluk", -log(r$es_min), log(1.25), 600, nbp, 0.025) >= 0.8 &&
      guc.marj.nb("esit_olmayan_ustunluk", -log(r$es_min + 0.001), log(1.25), 600, nbp, 0.025) < 0.8)
r = calis(goal="power", n=1500, hipotez="esdegerlik", rr_beklenen=1, marj=1.25, alpha=0.05)
kontrol("Eşdeğerlik tür", r$es_min_tur, "esdeger_hiz")

# 3) Hata kodları
kontrol("RR eksik", calis(goal="n", hipotez="esdegerlik", marj=1.25, alpha=0.05, power=0.8)$hata, "marj_rr_eksik")
kontrol("RR <= 0", calis(goal="n", hipotez="esdegerlik", rr_beklenen=0, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_rr_pozitif")
kontrol("M <= 1", calis(goal="n", hipotez="esdegerlik", rr_beklenen=1, marj=0.9, alpha=0.05, power=0.8)$hata, "marj_log_bir")
kontrol("EOÜ RR >= M", calis(goal="n", hipotez="esit_olmayan_ustunluk", rr_beklenen=1.3, marj=1.25, alpha=0.025, power=0.8)$hata, "marj_fark_eou")
kontrol("Eşitlik değişmedi", calis(goal="n", es=0.7, alpha=0.05, power=0.8, hipotez="esitlik")$n_toplam, calis(goal="n", es=0.7, alpha=0.05, power=0.8)$n_toplam)
p = modifyList(b, list(goal="n", hipotez="esit_olmayan_ustunluk", rr_beklenen=1, marj=1.25, alpha=0.025, power=0.8))
h = hassasiyet(p)
kontrol("Hassasiyet temel satır = ana sonuç", h$matris[h$temel_satir, 2], hesapla(p)$n_toplam)
dogru("Hassasiyet marjları > 1", all(h$es > 1))

# 4) Monte Carlo
benzet = function(hipotez, rr, M, N, hiz0, sure, k, r, alfa, dusuk){
  z = qnorm(alfa, lower.tail=FALSE)
  m = log(M)
  n_t = round(N * r / (1 + r)); n_k = N - n_t
  mu_k = hiz0 * sure; mu_t = rr * mu_k
  red = 0
  for(i in 1:R){
    y_t = rnbinom(n_t, size=1 / k, mu=mu_t)
    y_k = rnbinom(n_k, size=1 / k, mu=mu_k)
    o_t = mean(y_t); o_k = mean(y_k)
    if(o_t == 0 || o_k == 0) next
    # aşırı yayılım: moment kestirimi, iki grup birleşik
    s2 = (sum((y_t - o_t)^2) + sum((y_k - o_k)^2)) / (n_t + n_k - 2)
    m2 = (n_t * o_t^2 + n_k * o_k^2) / (n_t + n_k)
    m1 = (n_t * o_t + n_k * o_k) / (n_t + n_k)
    k_hat = max((s2 - m1) / m2, 0)
    se = sqrt((1 / o_t + k_hat) / n_t + (1 / o_k + k_hat) / n_k)
    d = log(o_t / o_k)
    if(dusuk) d = -d
    if(hipotez == "esdegerlik"){
      karar = (d + m) / se > z && (d - m) / se < -z
    }else{
      d0 = if(hipotez == "ustunluk") m else -m
      karar = (d - d0) / se > z
    }
    if(karar) red = red + 1
  }
  red / R
}
senaryolar = list(
  list("esit_olmayan_ustunluk", 1.00, 1.25, 600, 1.0, 1, 0.5, 1, 0.025),
  list("esit_olmayan_ustunluk", 0.90, 1.20, 500, 2.0, 1, 0.8, 2, 0.025),
  list("ustunluk", 0.60, 1.20, 400, 1.5, 1, 0.4, 1, 0.025),
  list("esdegerlik", 1.00, 1.25, 1500, 1.0, 1, 0.5, 1, 0.05),
  list("esdegerlik", 0.95, 1.30, 800, 0.8, 2, 0.6, 1.5, 0.05),
  list("esit_olmayan_ustunluk", 1.25, 1.25, 600, 1.0, 1, 0.5, 1, 0.025)   # H0 sınırı
)
for(s in senaryolar){
  nbp = list(hiz0=s[[5]], maruziyet=s[[6]], k=s[[7]], r=s[[8]], dusuk=TRUE)
  formul = guc.marj.nb(s[[1]], -log(s[[2]]), log(s[[3]]), s[[4]], nbp, s[[9]])
  b_ = benzet(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], s[[9]], TRUE)
  cat(sprintf("MC %-22s RR=%.2f M=%.2f N=%d hız=%.1f süre=%g k=%.1f r=%.1f alfa=%.3f  formül=%.4f  benzetim=%.4f\n",
              s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], s[[9]], formul, b_))
  dogru(sprintf("MC fark < 0.02 (%s RR=%.2f)", s[[1]], s[[2]]), abs(formul - b_) < 0.02)
}
cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_nb.R: ", hatalar, " denetim başarısız")
