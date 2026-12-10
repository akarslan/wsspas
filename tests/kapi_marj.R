# Üstünlük / aşağı kalmama / eşdeğerlik (ortalamalar) kapı testi.
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj.R
# PowerTOST kuruluysa kesin güç değerleri onunla karşılaştırılır (logscale = FALSE, CV = SD).
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
hatalar = 0
kontrol = function(ad, deger, beklenen, tol=0){
  tamam = !is.null(deger) && length(deger) == 1 && !is.na(deger) &&
    (if(is.numeric(beklenen)) abs(deger - beklenen) <= tol else identical(deger, beklenen))
  if(tamam){
    cat("TAMAM ", ad, "\n")
  }else{
    hatalar <<- hatalar + 1
    cat("HATA  ", ad, ": bulunan", format(deger), "beklenen", format(beklenen), "\n")
  }
}

# 1) PowerTOST ile kesin güç karşılaştırması
if(requireNamespace("PowerTOST", quietly=TRUE)){
  vak = list(c(0, 0.5, 40), c(0.1, 0.5, 100), c(-0.15, 0.3, 250), c(0.25, 0.6, 30))
  for(v in vak){
    pt_ = PowerTOST::power.TOST(alpha=0.05, logscale=FALSE, theta0=v[1], theta1=-v[2], theta2=v[2], CV=1, n=v[3], design="parallel")
    kontrol(sprintf("TOST paralel d=%.2f m=%.2f N=%d (PowerTOST)", v[1], v[2], v[3]), guc.esdeger.t(v[1], v[2], v[3] / 2, "iki", 1, 0.05), pt_, 1e-9)
    pn = PowerTOST::power.noninf(alpha=0.025, logscale=FALSE, margin=-v[2], theta0=v[1], CV=1, n=v[3], design="parallel")
    kontrol(sprintf("EOÜ paralel d=%.2f m=%.2f N=%d (PowerTOST)", v[1], v[2], v[3]), guc.marj.t("esit_olmayan_ustunluk", v[1], v[2], v[3] / 2, "iki", 1, 0.025), pn, 1e-9)
    # PowerTOST "paired": CV tek ölçümün SD'si, farkların SD'si = sqrt(2) x CV
    pt2 = PowerTOST::power.TOST(alpha=0.05, logscale=FALSE, theta0=v[1], theta1=-v[2], theta2=v[2], CV=1 / sqrt(2), n=v[3], design="paired")
    kontrol(sprintf("TOST eşleştirilmiş d=%.2f m=%.2f n=%d (PowerTOST)", v[1], v[2], v[3]), guc.esdeger.t(v[1], v[2], v[3], "tek", 1, 0.05), pt2, 1e-9)
  }
}else{
  cat("UYARI PowerTOST kurulu değil; kesin güç karşılaştırması atlandı\n")
}

# 2) Benzetim sonuçları (mc_marj.R, 20 000 tekrar) ile formül: fark 0.01'den küçük olmalı
mc = list(
  list("esit_olmayan_ustunluk", 0, 0.5, 64, "iki", 1, 0.025, 0.7964),
  list("esit_olmayan_ustunluk", -0.1, 0.4, 150, "iki", 2, 0.025, 0.8500),
  list("esit_olmayan_ustunluk", 0, 0.3, 90, "tek", 1, 0.025, 0.8041),
  list("ustunluk", 0.6, 0.2, 100, "iki", 1, 0.025, 0.8020),
  list("ustunluk", 0.5, 0.1, 40, "tek", 1, 0.05, 0.8034),
  list("esdegerlik", 0, 0.5, 70, "iki", 1, 0.05, 0.8028),
  list("esdegerlik", 0.1, 0.4, 120, "iki", 1.5, 0.05, 0.8127),
  list("esdegerlik", 0, 0.6, 25, "tek", 1, 0.05, 0.7988))
for(v in mc){
  kontrol(sprintf("benzetim %s %s d=%.2f m=%.2f n1=%d", v[[1]], v[[5]], v[[2]], v[[3]], v[[4]]),
          guc.marj.genel(v[[1]], v[[2]], v[[3]], v[[4]], v[[5]], v[[6]], v[[7]]), v[[8]], 0.01)
}

# 3) Örneklem büyüklüğü en küçük: n gücü hedefe ulaştırır, n - 1 ulaştırmaz
senaryo = list(
  list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, alpha=0.025, power=0.8),
  list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, alpha=0.025, power=0.8, tahsis=2),
  list(type="num_independent_t_test", hipotez="esdegerlik", fark=1, marj=4, std_sapma=8, alpha=0.05, power=0.9),
  list(type="num_paired_t_test", hipotez="esdegerlik", fark=0, marj=3, std_sapma=6, alpha=0.05, power=0.9),
  list(type="one_sample_t_test", hipotez="ustunluk", fark=8, marj=3, std_sapma=10, alpha=0.025, power=0.8),
  list(type="one_sample_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=2, std_sapma=5, yuksek_iyi="dusuk", alpha=0.025, power=0.8))
for(s in senaryo){
  s$goal = "n"
  r = hesapla(s)
  ad = paste(s$type, s$hipotez, if(!is.null(s$tahsis)) paste0("k=", s$tahsis) else "")
  kontrol(paste(ad, ": güç >= hedef"), r$guc >= s$power, TRUE)
  p = varsayilanlari_doldur(s)
  g_eksik = cekirdek(p, p$es, p$alpha, n=r$n - 1, power=NULL)$guc
  kontrol(paste(ad, ": n - 1 hedefin altında"), g_eksik < s$power, TRUE)
}

# 4) Bilinen değerler
kontrol("EOÜ iki grup, fark 0, marj 0.5 SD, alfa 0.025, güç 0.8: grup başına 64", hesapla(modifyList(senaryo[[1]], list(goal="n")))$n, 64)
kontrol("EOÜ aynı, tahsis 2: n1 = 48, n2 = 96", hesapla(modifyList(senaryo[[2]], list(goal="n")))$n2, 96)
kontrol("Düşük değer iyi: fark işareti ters çevrilir", hesapla(list(type="one_sample_t_test", hipotez="esit_olmayan_ustunluk", fark=1, marj=2, std_sapma=5, yuksek_iyi="dusuk", goal="n"))$n,
        hesapla(list(type="one_sample_t_test", hipotez="esit_olmayan_ustunluk", fark=-1, marj=2, std_sapma=5, yuksek_iyi="yuksek", goal="n"))$n)
kontrol("Ölçek değişmezliği: fark/marj/SD x 10 aynı n", hesapla(list(type="num_paired_t_test", hipotez="esdegerlik", fark=0.5, marj=3, std_sapma=6, goal="n"))$n,
        hesapla(list(type="num_paired_t_test", hipotez="esdegerlik", fark=5, marj=30, std_sapma=60, goal="n"))$n)

# 5) Saptanabilir fark: o değerde güç >= 0.8, biraz ötesinde < 0.8
duy_kontrol = function(s, adim){
  r = hesapla(s)
  p = varsayilanlari_doldur(s)
  p2 = p
  p2$fark = r$es_min
  p2 = varsayilanlari_doldur(p2)
  g1 = cekirdek(p2, p2$es, p2$alpha, n=p2$n, power=NULL)$guc
  p3 = p
  p3$fark = r$es_min + adim
  p3 = varsayilanlari_doldur(p3)
  g2 = cekirdek(p3, p3$es, p3$alpha, n=p3$n, power=NULL)$guc
  c(g1, g2)
}
g = duy_kontrol(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=2, marj=5, std_sapma=10, goal="power", n=50), -0.01)
kontrol("EOÜ saptanabilir fark: güç >= 0.8", g[1] >= 0.8, TRUE)
kontrol("EOÜ saptanabilir fark - 0.01: güç < 0.8", g[2] < 0.8, TRUE)
g = duy_kontrol(list(type="num_paired_t_test", hipotez="esdegerlik", fark=1, marj=3, std_sapma=6, goal="power", n=60), 0.01)
kontrol("Eşdeğerlik en büyük fark: güç >= 0.8", g[1] >= 0.8, TRUE)
kontrol("Eşdeğerlik en büyük fark + 0.01: güç < 0.8", g[2] < 0.8, TRUE)
kontrol("Eşdeğerlikte ulaşılamayan güç: es_min NA", is.na(hesapla(list(type="num_paired_t_test", hipotez="esdegerlik", fark=0, marj=1, std_sapma=6, goal="power", n=10))$es_min), TRUE)

# 6) Hata kodları
kontrol("EOÜ: fark <= -marj", hesapla(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=-6, marj=5, std_sapma=10, goal="n"))$hata, "marj_fark_eou")
kontrol("Üstünlük: fark <= marj", hesapla(list(type="num_independent_t_test", hipotez="ustunluk", fark=2, marj=5, std_sapma=10, goal="n"))$hata, "marj_fark_ust")
kontrol("Eşdeğerlik: |fark| >= marj", hesapla(list(type="num_independent_t_test", hipotez="esdegerlik", fark=-5, marj=5, std_sapma=10, goal="n"))$hata, "marj_fark_esd")
kontrol("SD eksik", hesapla(list(type="num_independent_t_test", hipotez="ustunluk", fark=8, marj=5, goal="n"))$hata, "marj_eksik")
kontrol("SD sıfır", hesapla(list(type="num_independent_t_test", hipotez="ustunluk", fark=8, marj=5, std_sapma=0, goal="n"))$hata, "marj_sd")
kontrol("Marj negatif", hesapla(list(type="num_independent_t_test", hipotez="ustunluk", fark=8, marj=-5, std_sapma=10, goal="n"))$hata, "marj_pozitif")
kontrol("Geçersiz hipotez", hesapla(list(type="num_independent_t_test", hipotez="baska", es=0.5, goal="n"))$hata, "gecersiz_girdi")
kontrol("Eşitlik: hipotez alanı sonucu değiştirmez", hesapla(list(type="num_independent_t_test", hipotez="esitlik", es=0.5, goal="n"))$n, 64)

# 7) Ek çıktılar
h = hassasiyet(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, goal="n", power=0.8))
kontrol("Hassasiyet: satır türü marj", h$satir, "marj")
kontrol("Hassasiyet: temel satır, alfa 0.025 = ana sonuç (128)", h$matris[h$temel_satir, 2], 128)
d = dagilim_verisi(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, goal="n", power=0.8, alpha=0.025))
kontrol("Dağılım grafiği: tek yönlü", d$iki_yonlu, FALSE)
kontrol("Dağılım grafiği: güç ana sonuçla aynı", d$guc, 0.801, 0.001)
kontrol("Dağılım grafiği eşdeğerlikte yok", dagilim_verisi(list(type="num_paired_t_test", hipotez="esdegerlik", fark=0, marj=3, std_sapma=6, goal="n"))$hata, "dagilim_esdeger")
m = mcc(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, goal="n", power=0.8, alpha=0.025), m=2)
kontrol("Çoklu karşılaştırma: düzeltilmiş alfa 0.0125", m$alfa_duzeltilmis, 0.0125, 1e-12)
b = butce(list(type="num_independent_t_test", hipotez="esit_olmayan_ustunluk", fark=0, marj=5, std_sapma=10, goal="n", power=0.8, alpha=0.025), 15, 100)
kontrol("Bütçe: 128 / 0.85 = 151", b$n_duzeltilmis, 151)

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj.R: ", hatalar, " denetim başarısız")
