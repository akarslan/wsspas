# Kapı denetimi ve Monte Carlo: ANCOVA (iki grup) üstünlük / aşağı kalmama / eşdeğerlik
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_ancova.R [benzetim_tekrari]
# Benzetim: y = grup etkisi + kovaryatlar + hata (kovaryatların açıkladığı oran R2), lm ile düzeltilmiş grup farkı, t testi.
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
b = list(type="ancova", groups=2, cov_sayisi=1, cov_r2=0.5)
calis = function(...) hesapla(modifyList(b, list(...)))

# 1) R2 = 0 ve 1 kovaryat: bağımsız t testinden yalnız 1 sd farklı
r_a = calis(goal="power", n=64, hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, cov_r2=0)
pp = varsayilanlari_doldur(modifyList(b, list(goal="power", n=64, hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, cov_r2=0)))
beklenen = pt(qt(0.975, 64 * 2 - 3), 64 * 2 - 3, ncp=0.5 * sqrt(32) / sqrt(1 + 1 / (128 - 4)), lower.tail=FALSE)
kontrol("R2 = 0: t(sd = 2n - 3, λ = (Δ + δ)/σ·√(n/2) / √(1 + q/(N - q - 3)))", guc.marj.genel(pp$hipotez, pp$es, pp$marj_d, 64, "iki", 1, 0.025, df_eksi=1), beklenen, 1e-10)
# R2 = 0.5: SD √0.5 katına iner, n yaklaşık yarıya düşer
n_t = hesapla(list(type="num_independent_t_test", tahsis=1, goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10 * sqrt(0.5), marj=5, alpha=0.025, power=0.8))$n
n_a = calis(goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, power=0.8)$n
dogru(sprintf("R2 = 0.5: ANCOVA n (%d) = t testi n (SD·√0.5, %d) ya da en çok 2 fazlası", n_a, n_t), n_a - n_t >= 0 && n_a - n_t <= 2)
kontrol("Grup sayısı 3: hata", calis(groups=3, goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, power=0.8)$hata, "marj_ancova_grup")
kontrol("R2 >= 1: hata", calis(cov_r2=1, goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, power=0.8)$hata, "ancova_r2")
kontrol("Eşitlik değişmedi", calis(groups=3, goal="n", es=0.25, alpha=0.05, power=0.8, hipotez="esitlik")$n, calis(groups=3, goal="n", es=0.25, alpha=0.05, power=0.8)$n)
p = modifyList(b, list(goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, power=0.8))
h = hassasiyet(p)
kontrol("Hassasiyet temel satır = ana sonuç", h$matris[h$temel_satir, 2], hesapla(p)$n_toplam)
d = dagilim_verisi(p)
kontrol("Dağılım t, tek yönlü", c(d$aile, as.character(d$iki_yonlu)), c("t", "FALSE"))
r = calis(goal="power", n=40, hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025)
pp = varsayilanlari_doldur(modifyList(b, list(goal="power", n=40, hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025)))
dogru("Saptanabilir fark: güç >= 0.8", guc.marj.genel("esit_olmayan_ustunluk", r$es_min / pp$marj_olcek, pp$marj_d, 40, "iki", 1, 0.025, df_eksi=1) >= 0.8 - 1e-9)

# 2) Monte Carlo
benzet = function(hipotez, fark, sd, marj, n, q, r2, alfa){
  N = 2 * n
  g = c(rep(1, n), rep(0, n))
  red = 0
  for(i in 1:R){
    x = matrix(rnorm(N * q), N, q)
    # kovaryatların toplam açıkladığı varyans r2 * sd^2 (eşit katkı)
    y = fark * g + x %*% rep(sqrt(r2 / q) * sd, q) + rnorm(N, 0, sd * sqrt(1 - r2))
    X = cbind(1, g, x)
    f = lm.fit(X, y)
    sdf = N - 2 - q
    s2 = sum(f$residuals^2) / sdf
    se = sqrt(s2 * solve(crossprod(X))[2, 2])
    tah = f$coefficients[2]
    kritik = qt(alfa, sdf, lower.tail=FALSE)
    if(hipotez == "esdegerlik"){
      karar = (tah + marj) / se > kritik && (tah - marj) / se < -kritik
    }else{
      d0 = if(hipotez == "ustunluk") marj else -marj
      karar = (tah - d0) / se > kritik
    }
    if(karar) red = red + 1
  }
  red / R
}
senaryolar = list(
  list("esit_olmayan_ustunluk", 0, 10, 5, 33, 1, 0.5, 0.025),
  list("esit_olmayan_ustunluk", 1, 8, 4, 30, 3, 0.4, 0.025),
  list("ustunluk", 10, 10, 3, 20, 2, 0.6, 0.025),
  list("esdegerlik", 0, 10, 5, 40, 1, 0.5, 0.05),
  list("esdegerlik", 1, 6, 4, 25, 2, 0.3, 0.05),
  list("esit_olmayan_ustunluk", -5, 10, 5, 33, 1, 0.5, 0.025)   # H0 sınırı
)
for(s in senaryolar){
  pp = varsayilanlari_doldur(modifyList(b, list(goal="power", n=s[[5]], hipotez=s[[1]], fark=s[[2]], std_sapma=s[[3]], marj=s[[4]], cov_sayisi=s[[6]], cov_r2=s[[7]], alpha=s[[8]])))
  formul = guc.marj.genel(s[[1]], pp$es, pp$marj_d, s[[5]], "iki", 1, s[[8]], df_eksi=s[[6]])
  b_ = benzet(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]])
  cat(sprintf("MC %-22s fark=%g SD=%g δ=%g n=%d q=%d R2=%.1f alfa=%.3f  formül=%.4f  benzetim=%.4f\n",
              s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], formul, b_))
  dogru(sprintf("MC fark < 0.02 (%s, n=%d, q=%d)", s[[1]], s[[5]], s[[6]]), abs(formul - b_) < 0.02)
}
cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_ancova.R: ", hatalar, " denetim başarısız")
