# Kapı denetimi: t testlerinde log ölçeği (geometrik ortalama oranı, CV, oran marjı M > 1)
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_log.R
# PowerTOST kuruluysa kesin güç (power.TOST, power.noninf) karşılaştırılır.
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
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

bi = list(type="num_independent_t_test", alt="two.sided", tahsis=1, olcek="oran")
bb = list(type="num_paired_t_test", alt="two.sided", olcek="oran")
# yuvarlanmamış güç (hesapla() 3 basamağa yuvarlar)
guc_wss = function(b, ...){
  p = varsayilanlari_doldur(modifyList(b, list(...)))
  tas = marj_tasarim(p)
  k = if(tas == "iki") p$tahsis else 1
  guc.marj.genel(p$hipotez, p$es, p$marj_d, p$n, tas, k, p$alpha)
}

# 1) PowerTOST ile kesin güç
if(requireNamespace("PowerTOST", quietly=TRUE)){
  for(v in list(c(0.95, 0.25, 40, 1), c(1.00, 0.30, 60, 1), c(0.90, 0.20, 30, 2), c(1.05, 0.40, 80, 0.5))){
    gmr = v[1]; cv = v[2]; n1 = v[3]; k = v[4]
    n2 = ceiling(k * n1)
    ref = PowerTOST::power.TOST(CV=cv, theta0=gmr, theta1=0.8, theta2=1.25, n=c(n1, n2), design="parallel", method="exact")
    kontrol(sprintf("Bağımsız eşdeğerlik GMR=%.2f CV=%.2f n1=%d k=%.1f", gmr, cv, n1, k),
            guc_wss(bi, hipotez="esdegerlik", gmr=gmr, cv=cv, marj=1.25, n=n1, tahsis=k, alpha=0.05), ref, 1e-7)
  }
  for(v in list(c(0.95, 0.25, 24), c(1.00, 0.15, 12), c(0.92, 0.35, 50))){
    gmr = v[1]; cv = v[2]; n = v[3]
    ref = PowerTOST::power.TOST(CV=cv, theta0=gmr, n=n, design="paired", method="exact")
    kontrol(sprintf("Bağımlı eşdeğerlik GMR=%.2f CV=%.2f n=%d", gmr, cv, n),
            guc_wss(bb, hipotez="esdegerlik", gmr=gmr, cv=cv, marj=1.25, n=n, alpha=0.05), ref, 1e-7)
  }
  # Aşağı kalmama: PowerTOST'ta margin < 1 iken H0: oran <= margin (yüksek değer lehte)
  for(v in list(c(0.95, 0.25, 40, 1.25), c(1.00, 0.30, 50, 1.20))){
    gmr = v[1]; cv = v[2]; n = v[3]; M = v[4]
    ref = PowerTOST::power.noninf(alpha=0.025, logscale=TRUE, margin=1 / M, theta0=gmr, CV=cv, n=c(n, n), design="parallel")
    kontrol(sprintf("Bağımsız EOÜ yüksek iyi GMR=%.2f M=%.2f", gmr, M),
            guc_wss(bi, hipotez="esit_olmayan_ustunluk", gmr=gmr, cv=cv, marj=M, n=n, alpha=0.025), ref, 1e-7)
    # düşük değer lehte: H0: oran >= M
    ref = PowerTOST::power.noninf(alpha=0.025, logscale=TRUE, margin=M, theta0=1 / gmr, CV=cv, n=n, design="paired")
    kontrol(sprintf("Bağımlı EOÜ düşük iyi GMR=%.3f M=%.2f", 1 / gmr, M),
            guc_wss(bb, hipotez="esit_olmayan_ustunluk", gmr=1 / gmr, cv=cv, marj=M, n=n, alpha=0.025, yuksek_iyi="dusuk"), ref, 1e-7)
  }
  # Örneklem büyüklüğü: sampleN.TOST (bağımsız: toplam, eşit grup)
  for(v in list(c(0.95, 0.25), c(0.90, 0.30))){
    ref = PowerTOST::sampleN.TOST(CV=v[2], theta0=v[1], targetpower=0.8, design="parallel", print=FALSE)[["Sample size"]]
    r = hesapla(modifyList(bi, list(goal="n", hipotez="esdegerlik", gmr=v[1], cv=v[2], marj=1.25, alpha=0.05, power=0.8)))
    # PowerTOST paralel tasarımda toplam n'yi çift sayıya yuvarlar; WSSPAS grup başına en küçük n'yi verir
    dogru(sprintf("sampleN.TOST paralel GMR=%.2f CV=%.2f: 2·n1 = %d, PowerTOST %d", v[1], v[2], 2 * r$n, ref), 2 * r$n == ref)
    ref = PowerTOST::sampleN.TOST(CV=v[2], theta0=v[1], targetpower=0.8, design="paired", print=FALSE)[["Sample size"]]
    r = hesapla(modifyList(bb, list(goal="n", hipotez="esdegerlik", gmr=v[1], cv=v[2], marj=1.25, alpha=0.05, power=0.8)))
    kontrol(sprintf("sampleN.TOST bağımlı GMR=%.2f CV=%.2f", v[1], v[2]), r$n, ref)
  }
}else{
  cat("UYARI PowerTOST kurulu değil; kesin güç karşılaştırması atlandı\n")
}

# 2) Saptanabilir GMR
r = hesapla(modifyList(bi, list(goal="power", hipotez="esit_olmayan_ustunluk", gmr=1, cv=0.3, marj=1.25, n=100, alpha=0.025)))
kontrol("Güç modu tür", r$es_min_tur, "gmr")
dogru("Saptanabilir GMR: güç >= 0.8", guc_wss(bi, hipotez="esit_olmayan_ustunluk", gmr=r$es_min, cv=0.3, marj=1.25, n=100, alpha=0.025) >= 0.8)
dogru("Saptanabilir GMR - 0.001: güç < 0.8", guc_wss(bi, hipotez="esit_olmayan_ustunluk", gmr=r$es_min - 0.001, cv=0.3, marj=1.25, n=100, alpha=0.025) < 0.8)
r = hesapla(modifyList(bb, list(goal="power", hipotez="esdegerlik", gmr=1, cv=0.25, marj=1.25, n=40, alpha=0.05)))
kontrol("Eşdeğerlik tür", r$es_min_tur, "esdeger_gmr")
dogru("Eşdeğerlik aralığı: iki uçta güç >= 0.8",
      guc_wss(bb, hipotez="esdegerlik", gmr=r$es_min, cv=0.25, marj=1.25, n=40, alpha=0.05) >= 0.8 &&
      guc_wss(bb, hipotez="esdegerlik", gmr=1 / r$es_min, cv=0.25, marj=1.25, n=40, alpha=0.05) >= 0.8)

# 3) Hata kodları
calis = function(b, ...) hesapla(modifyList(b, list(...)))
kontrol("GMR eksik", calis(bi, goal="n", hipotez="esdegerlik", cv=0.3, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_gmr_eksik")
kontrol("GMR <= 0", calis(bi, goal="n", hipotez="esdegerlik", gmr=0, cv=0.3, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_gmr_pozitif")
kontrol("CV <= 0", calis(bi, goal="n", hipotez="esdegerlik", gmr=1, cv=0, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_cv")
kontrol("M <= 1", calis(bi, goal="n", hipotez="esdegerlik", gmr=1, cv=0.3, marj=0.8, alpha=0.05, power=0.8)$hata, "marj_log_bir")
kontrol("Eşdeğerlik GMR dışarıda", calis(bi, goal="n", hipotez="esdegerlik", gmr=1.25, cv=0.3, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Tek örneklemde oran ölçeği yok", calis(list(type="one_sample_t_test", alt="two.sided", olcek="oran"), goal="n", hipotez="esdegerlik", gmr=1, cv=0.3, marj=1.25, alpha=0.05, power=0.8)$hata, "gecersiz_girdi")
kontrol("Fark ölçeği değişmedi", calis(list(type="num_independent_t_test", alt="two.sided", tahsis=1), goal="n", hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025, power=0.8)$n, 64)

# 4) Hassasiyet, eğri
p = modifyList(bi, list(goal="n", hipotez="esdegerlik", gmr=0.95, cv=0.25, marj=1.25, alpha=0.05, power=0.8))
n_ana = hesapla(p)$n_toplam
h = hassasiyet(p)
kontrol("Hassasiyet satır türü", h$satir, "marj")
kontrol("Hassasiyet temel satır (alfa 0.05) = ana sonuç", h$matris[h$temel_satir, 3], n_ana)
dogru("Hassasiyet marjları > 1", all(h$es > 1))
e = egri_verisi(p, "pow_graph", c(20, 120))
dogru("Eğri: M etiketleri", any(grepl("M=1.25", e$group, fixed=TRUE)))

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_log.R: ", hatalar, " denetim başarısız")
