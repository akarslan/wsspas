# Kapı denetimi ve Monte Carlo: iki ROC eğrisi (AUC farkı) üstünlük / aşağı kalmama / eşdeğerlik
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_auc.R [benzetim_tekrari]
# Benzetim: eşit varyanslı ikili normal skorlar (hasta ve sağlıklıda iki testin korelasyonu r_pos, r_neg),
# DeLong varyansıyla Wald testi.
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
arg = commandArgs(trailingOnly=TRUE)
R = if(length(arg) > 0) as.integer(arg[1]) else 5000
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

# 1) İki değişkenli normal BD: bilinen değerler
kontrol("Phi2(0, 0; 0.5) = 1/3", iki_normal_bd(0, 0, 0.5), 1 / 3, 1e-8)
kontrol("Phi2(0, 0; 0) = 1/4", iki_normal_bd(0, 0, 0), 0.25, 1e-12)
kontrol("Phi2(1, 0.5; -0.3) = mvtnorm::pmvnorm değeri (0.5582063)", iki_normal_bd(1, 0.5, -0.3), 0.5582063, 1e-6)
# 2) Tek AUC varyansı (r = 1 iken iki test özdeş → fark varyansı 0)
kontrol("Özdeş testler (r = 1 sınırı): varyans ~ 0", auc_fark_varyans(0.8, 0.8, 0.999999, 0.999999, 100, 100), 0, 1e-6)

b = list(type="aucroc", two_auc=TRUE, auc2=0.8, r_pos=0.5, r_neg=0.5, ratio=1)
calis = function(...) hesapla(modifyList(b, list(...)))
r = calis(goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025, power=0.8)
pp = varsayilanlari_doldur(modifyList(b, list(goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025, power=0.8)))
dogru(sprintf("n_pos = %d: güç >= 0.8, n - 1 altında", r$n), guc.marj.auc("esit_olmayan_ustunluk", 0, 0.05, r$n, pp$marj_auc, 0.025) >= 0.8 &&
      guc.marj.auc("esit_olmayan_ustunluk", 0, 0.05, r$n - 1, pp$marj_auc, 0.025) < 0.8)
kontrol("Negatif vaka = ceiling(oran x n)", calis(goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025, power=0.8, ratio=1.5)$n_neg,
        ceiling(1.5 * calis(goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025, power=0.8, ratio=1.5)$n))
r = calis(goal="power", n=300, hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025)
kontrol("Güç modu tür", r$es_min_tur, "fark")
r = calis(goal="power", n=400, hipotez="esdegerlik", auc_yeni=0.8, marj=0.05, alpha=0.05)
dogru("Eşdeğerlik |fark| sınırı > 0 ve marjdan küçük", r$es_min > 0 && r$es_min < 0.05)
kontrol("Tek eğride hata", hesapla(list(type="aucroc", two_auc=FALSE, auc0=0.5, ratio=1, goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, auc2=0.8, marj=0.05, alpha=0.025, power=0.8))$hata, "marj_auc_iki")
kontrol("AUC eksik", calis(goal="n", hipotez="esdegerlik", marj=0.05, alpha=0.05, power=0.8)$hata, "marj_auc_eksik")
kontrol("Eşdeğerlik |fark| >= δ", calis(goal="n", hipotez="esdegerlik", auc_yeni=0.86, marj=0.05, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Eşitlik değişmedi", calis(goal="n", es=0.85, alpha=0.05, power=0.8, alt="two.sided", hipotez="esitlik")$n_toplam, calis(goal="n", es=0.85, alpha=0.05, power=0.8, alt="two.sided")$n_toplam)
p = modifyList(b, list(goal="n", hipotez="esit_olmayan_ustunluk", auc_yeni=0.8, marj=0.05, alpha=0.025, power=0.8))
h = hassasiyet(p)
kontrol("Hassasiyet temel satır = ana sonuç", h$matris[h$temel_satir, 2], hesapla(p)$n_toplam)

# 3) Monte Carlo: DeLong (sıra tabanlı yerleşim değerleri)
delong_fark = function(x1, y1, x2, y2){
  m = length(x1); n = length(y1)
  yer = function(x, y){
    tum = rank(c(x, y))
    rx = tum[1:m]; ry = tum[(m + 1):(m + n)]
    V10 = (rx - rank(x)) / n          # sağlıklıdan küçük olanların oranı
    V01 = 1 - (ry - rank(y)) / m      # hastadan büyük olmayanların tümleyeni
    list(A=mean(V10), V10=V10, V01=V01)
  }
  a = yer(x1, y1); b_ = yer(x2, y2)
  v = (var(a$V10) + var(b_$V10) - 2 * cov(a$V10, b_$V10)) / m + (var(a$V01) + var(b_$V01) - 2 * cov(a$V01, b_$V01)) / n
  c(a$A - b_$A, v)
}
benzet = function(hipotez, a1, a2, rp, rn, n_pos, oran, m, alfa){
  z = qnorm(alfa, lower.tail=FALSE)
  n_neg = ceiling(oran * n_pos)
  mu1 = sqrt(2) * qnorm(a1); mu2 = sqrt(2) * qnorm(a2)
  red = 0
  for(i in 1:R){
    zp1 = rnorm(n_pos); zp2 = rp * zp1 + sqrt(1 - rp^2) * rnorm(n_pos)
    zn1 = rnorm(n_neg); zn2 = rn * zn1 + sqrt(1 - rn^2) * rnorm(n_neg)
    o = delong_fark(zp1 + mu1, zn1, zp2 + mu2, zn2)
    se = sqrt(o[2])
    if(hipotez == "esdegerlik"){
      karar = (o[1] + m) / se > z && (o[1] - m) / se < -z
    }else{
      d0 = if(hipotez == "ustunluk") m else -m
      karar = (o[1] - d0) / se > z
    }
    if(karar) red = red + 1
  }
  red / R
}
senaryolar = list(
  list("esit_olmayan_ustunluk", 0.80, 0.80, 0.5, 0.5, 250, 1, 0.05, 0.025),
  list("esit_olmayan_ustunluk", 0.85, 0.82, 0.6, 0.4, 150, 2, 0.05, 0.025),
  list("ustunluk", 0.90, 0.75, 0.3, 0.3, 120, 1, 0.05, 0.025),
  list("esdegerlik", 0.80, 0.80, 0.5, 0.5, 350, 1, 0.05, 0.05),
  list("esdegerlik", 0.75, 0.76, 0.0, 0.0, 600, 1.5, 0.06, 0.05),
  list("esit_olmayan_ustunluk", 0.75, 0.80, 0.5, 0.5, 250, 1, 0.05, 0.025)   # H0 sınırı
)
for(s in senaryolar){
  au = list(ref=s[[3]], r_pos=s[[4]], r_neg=s[[5]], oran=s[[7]])
  formul = guc.marj.auc(s[[1]], s[[2]] - s[[3]], s[[8]], s[[6]], au, s[[9]])
  b_ = benzet(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], s[[9]])
  cat(sprintf("MC %-22s AUC=%.2f/%.2f r=%.1f/%.1f n_pos=%d oran=%.1f δ=%.2f alfa=%.3f  formül=%.4f  benzetim=%.4f\n",
              s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], s[[9]], formul, b_))
  dogru(sprintf("MC fark < 0.02 (%s AUC=%.2f/%.2f)", s[[1]], s[[2]], s[[3]]), abs(formul - b_) < 0.02)
}
cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_auc.R: ", hatalar, " denetim başarısız")
