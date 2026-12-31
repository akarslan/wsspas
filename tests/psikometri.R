# Ölçek geliştirme testlerinin denetimi (R/psikometri.R): Cronbach alfa ve DFA (RMSEA).
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript psikometri.R [benzetim tekrarı]
# Beklenen: "Hata sayısı: 0"
library(wsspas)
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
argumanlar = commandArgs(trailingOnly=TRUE)
B = if(length(argumanlar) >= 1) as.numeric(argumanlar[1]) else 3000
set.seed(20261230)
hatalar = 0
kontrol = function(ad, kosul){
  if(isTRUE(kosul)) cat("TAMAM ", ad, "\n") else { cat("HATA  ", ad, "\n"); hatalar <<- hatalar + 1 }
}
hata_metni = function(ifade) tryCatch({ ifade; "" }, error=function(e) conditionMessage(e))

# 1) Cronbach alfa: F dağılımından doğrudan yazılan güç ile karşılaştırma
#    (1 - alfa) / (1 - kestirim) ~ F(n - 1, (n - 1)(k - 1))
cronbach_dogrudan = function(a1, a0, k, n, alfa, iki_yonlu){
  d1 = n - 1
  d2 = (n - 1) * (k - 1)
  oran = (1 - a1) / (1 - a0)
  if(iki_yonlu) return(pf(qf(1 - alfa / 2, d1, d2) * oran, d1, d2, lower.tail=FALSE) + pf(qf(alfa / 2, d1, d2) * oran, d1, d2))
  if(a1 > a0) pf(qf(1 - alfa, d1, d2) * oran, d1, d2, lower.tail=FALSE) else pf(qf(alfa, d1, d2) * oran, d1, d2)
}
en_buyuk = 0
for(k in c(2, 5, 10, 40)) for(n in c(5, 30, 150)) for(a0 in c(0, 0.5, 0.7, 0.9)) for(a1 in c(0.1, 0.6, 0.8, 0.95)) for(yon in c("two.sided", "one.sided")){
  g = power.cronbach(a1, a0, k, n=n, alternative=yon)$power
  en_buyuk = max(en_buyuk, abs(g - cronbach_dogrudan(a1, a0, k, n, 0.05, yon == "two.sided")))
}
kontrol("Cronbach alfa gücü F dağılımıyla doğrudan hesaba eşit", en_buyuk < 1e-10)

# Bulunan n en küçüktür
for(d in list(c(0.8, 0.7, 10), c(0.7, 0.6, 10), c(0.85, 0.7, 5), c(0.6, 0.8, 20))){
  n = ss_cronbach(d[1], d[2], items=d[3], power=0.80)$n
  tam = cronbach_dogrudan(d[1], d[2], d[3], n, 0.05, TRUE) >= 0.80 && cronbach_dogrudan(d[1], d[2], d[3], n - 1, 0.05, TRUE) < 0.80
  kontrol(paste0("Cronbach ", d[1], "/", d[2], ", ", d[3], " madde: n = ", n, " en küçük"), tam)
}

# Benzetim: eşit korelasyonlu normal maddeler, kestirim örneklem kovaryans matrisinden
cronbach_benzetim = function(alfa_gercek, a0, k, n){
  rho = alfa_gercek / (k - (k - 1) * alfa_gercek)
  red = 0
  alt = qf(0.025, n - 1, (n - 1) * (k - 1))
  ust = qf(0.975, n - 1, (n - 1) * (k - 1))
  for(b in seq_len(B)){
    x = sqrt(rho) * rnorm(n) + sqrt(1 - rho) * matrix(rnorm(n * k), n, k)
    S = cov(x)
    a = k / (k - 1) * (1 - sum(diag(S)) / sum(S))
    f = (1 - a0) / (1 - a)
    if(f < alt || f > ust) red = red + 1
  }
  red / B
}
pay = 4 * sqrt(0.16 / B)
kontrol("Cronbach benzetim: güç", abs(cronbach_benzetim(0.8, 0.7, 10, 104) - 0.803) < pay)
kontrol("Cronbach benzetim: 1. tip hata", abs(cronbach_benzetim(0.7, 0.7, 10, 104) - 0.05) < 4 * sqrt(0.0475 / B))

# 2) DFA: yayımlanmış değerler (MacCallum, Browne ve Sugawara 1996), güç 0.80, alfa 0.05
#    sd = 100, RMSEA 0.05 / 0.08: 132. sd = 2: yayımlanan 3488, bu n'de güç 0.7994 olduğu için en küçük n 3494
kontrol("DFA sd = 100 yakın uyum: 132", ss_cfa(0.08, 0.05, items=20, df=100, power=0.80)$n == 132)
kontrol("DFA sd = 2 yakın uyum: 3494", ss_cfa(0.08, 0.05, items=4, df=2, power=0.80)$n == 3494)
kontrol("DFA sd = 2, n = 3488: güç 0.799 (yayımlanan n)", abs(power.dfa(0.08, 0.05, 2, 5, n=3488)$power - 0.7994) < 1e-4)

# 3) DFA: R'ın merkezi olmayan ki-kare dağılımıyla karşılaştırma (yakınsadığı bölge)
en_buyuk = 0
for(sd in c(1, 5, 34, 164, 734)) for(e0 in c(0, 0.05, 0.08)) for(e1 in c(0.01, 0.06, 0.1)) for(alfa in c(0.001, 0.05, 0.5)) for(n in c(20, 100, 800)){
  ust = e1 > e0
  l0 = (n - 1) * sd * e0^2
  l1 = (n - 1) * sd * e1^2
  if(max(l0, l1) > 5000) next
  r = pchisq(qchisq(alfa, sd, ncp=l0, lower.tail=!ust), sd, ncp=l1, lower.tail=!ust)
  en_buyuk = max(en_buyuk, abs(r - power.dfa(e1, e0, sd, 5, n=n, sig.level=alfa)$power))
}
kontrol("DFA gücü R'ın dağılımıyla aynı", en_buyuk < 1e-6)

# Büyük merkezsellik parametresi: seyreltilmiş toplam, bütün terimlerin toplamına eşit
en_buyuk = 0
for(ncp in c(5000, 30000, 400000)) for(sd in c(1, 100, 5000)) for(z in c(-3, -1, 0, 2)){
  x = sd + ncp + z * sqrt(2 * (sd + 2 * ncp))
  j = seq(qpois(1e-17, ncp / 2), qpois(1e-17, ncp / 2, lower.tail=FALSE))
  tam = sum(dpois(j, ncp / 2) * pchisq(x, sd + 2 * j))
  en_buyuk = max(en_buyuk, abs(tam - mo_kikare_p(x, sd, ncp, FALSE)))
}
kontrol("Merkezi olmayan ki-kare toplamı büyük ncp'de doğru", en_buyuk < 1e-10)

# Güç n ile artar, bulunan n en küçüktür
for(d in list(c(0.08, 0.05, 34), c(0.01, 0.05, 34), c(0.05, 0, 164), c(0.052, 0.05, 700), c(0.02, 0.05, 5))){
  n = power.dfa(d[1], d[2], d[3], 11, power=0.80)$n
  g = power.dfa(d[1], d[2], d[3], 11, n=n)$power
  onceki = power.dfa(d[1], d[2], d[3], 11, n=n - 1)$power
  kontrol(paste0("DFA RMSEA ", d[1], "/", d[2], ", sd ", d[3], ": n = ", n, " en küçük"), g >= 0.80 && onceki < 0.80)
}

# 4) Serbestlik derecesi modelden: k (k + 1) / 2 - (2k + m (m - 1) / 2)
sd_model = function(k, m) dfa_sd_bul(list(sd_yontemi="model", madde_sayisi=k, dfa_faktor=m))
kontrol("sd: 4 madde 1 faktör 2, 10 madde 2 faktör 34, 20 madde 4 faktör 164, 30 madde 5 faktör 395",
        sd_model(4, 1) == 2 && sd_model(10, 2) == 34 && sd_model(20, 4) == 164 && sd_model(30, 5) == 395)
a = ss_cfa(0.08, items=10, factors=2, power=0.80)
b = ss_cfa(0.08, items=10, df=34, power=0.80)
kontrol("Modelden bulunan sd ile elle girilen sd aynı sonucu verir", a$n == b$n && a$df == 34 && b$df == 34)

# 5) Notlar
kontrol("Not: 40 maddede n < 500", grepl("not reliable", ss_cfa(0.08, items=40, factors=4, power=0.80)$message))
kontrol("Not: 40 maddede n = 500", grepl("overall model fit", ss_cfa(0.08, items=40, factors=4, n=500)$message))
kontrol("Not: 10 maddede n = 285", grepl("overall model fit", a$message))
kontrol("Cronbach alfada not yok", is.null(ss_cronbach(0.8, items=10, n=80)$message))
kontrol("Not print çıktısında", any(grepl("Note:", capture.output(print(ss_cfa(0.08, items=40, factors=4, n=100))))))
kontrol("n madde sayısını aşar", ss_cfa(0.3, items=40, factors=1, power=0.80)$n == 41)

# 6) Geçersiz girdiler ve yan hesaplar
kontrol("Hata: 3 madde 1 faktör (sd = 0)", grepl("not identified", hata_metni(ss_cfa(0.08, items=3, power=0.8))))
kontrol("Hata: faktör başına 1 madde", grepl("not identified", hata_metni(ss_cfa(0.08, items=6, factors=4, power=0.8))))
kontrol("Hata: sd üst sınırın üstünde", grepl("'df' must", hata_metni(ss_cfa(0.08, items=10, df=46, power=0.8))))
kontrol("Hata: n madde sayısı kadar", grepl("greater than 'items'", hata_metni(ss_cfa(0.08, items=10, n=10))))
kontrol("Hata: RMSEA değerleri eşit", grepl("must differ from 'rmsea0'", hata_metni(ss_cfa(0.05, items=10, power=0.8))))
kontrol("Hata: Cronbach değerleri eşit", grepl("must differ from 'cronbach0'", hata_metni(ss_cronbach(0.7, items=10, power=0.8))))
kontrol("Hata: madde sayısı yok", grepl("'items' must", hata_metni(ss_cronbach(0.8, power=0.8))))
kontrol("Dağılım grafiği DFA'da yok", grepl("noncentral", hata_metni(dist_data(a))))
kontrol("Cronbach dağılım grafiği ve uzlaşmacı analiz", is.finite(dist_data(ss_cronbach(0.8, items=10, n=80))$ncp) &&
          abs(compromise_power(ss_cronbach(0.8, items=10, n=80), q=2)$beta / compromise_power(ss_cronbach(0.8, items=10, n=80), q=2)$alpha - 2) < 0.02)
h = sensitivity_analysis(a)$table
kontrol("Hassasiyet: H0'ın öbür tarafındaki satır boş, girilen satır doğru", all(is.na(h[1, ])) && h[5, 3] == 285)
kontrol("Güç eğrisi", all(is.finite(power_curve(a)$power)))


# 7) Sınır değerleri
r = ss_cronbach(0.99, 0, items=10, power=0.79)
kontrol("Cronbach: bulunan n = 2 güç modunda ve uzlaşmacı analizde kabul edilir",
        r$n == 2 && abs(ss_cronbach(0.99, 0, items=10, n=2)$power - r$power) < 1e-9 &&
          is.finite(compromise_power(ss_cronbach(0.99, 0, items=10, n=2), q=1)$alpha))
h = sensitivity_analysis(ss_cfa(0.5, items=10, factors=2, power=0.80))
kontrol("DFA RMSEA 0.5: hassasiyet tablosunda girilen değerin satırı dolu", all(is.finite(h$table[h$base_row, ])))
kontrol("DFA RMSEA 0 kabul edilmez", grepl("must not be zero", hata_metni(ss_cfa(0, items=10, power=0.8))))

cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) quit(status=1)
