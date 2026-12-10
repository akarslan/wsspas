# Etki büyüklüğü hesaplayıcıları: R sürümü, 3.6.0'daki TypeScript sürümüyle aynı çıktıyı vermeli.
# Fikstür (veri/etki_ts.json) TypeScript kodundan üretildi (gelistirme/araclar/etki_fikstur.mjs):
# 2410 hesaplayıcı durumu (geçerli, sınır ve hatalı girdiler) ve 200 Wan vd. (2014) kestirimi.
# paket/tests klasöründen (R CMD check kendiliğinden çalıştırır):
#   Rscript etki_hesaplayici.R      Beklenen: "Hata sayısı: 0"
library(wsspas)
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
if(!requireNamespace("jsonlite", quietly=TRUE)){
  cat("jsonlite yok, denetim atlandı\n")
  quit(save="no")
}
hatalar = 0
dogrula = function(ad, kosul){
  if(!isTRUE(kosul)){
    hatalar <<- hatalar + 1
    if(hatalar <= 20) cat("HATA:", ad, "\n")
  }
}

# Sayı karşılaştırması: JSON'da null, R'da sonlu olmayan değer (NaN) eşit sayılır
ayni_sayi = function(a, b){
  if(is.null(a)) return(is.null(b) || !is.finite(b))
  if(is.null(b)) return(FALSE)
  abs(a - b) < 1e-9
}

fikstur = jsonlite::fromJSON("veri/etki_ts.json", simplifyVector=FALSE)
ts_hata = c("Boş veya hatalı giriş(ler) mevcut, lütfen kontrol ediniz."="es_bos",
            "Oranlar toplamı (OT), 0<OT<1 aralığında olmalıdır."="es_oran_toplami")

for(i in seq_along(fikstur$durumlar)){
  d = fikstur$durumlar[[i]]
  beklenen = d$cikti
  r = etki_hesapla(d$test, d$v, d$tablolar)
  ad = paste0("#", i, " ", d$test)
  if(!is.null(beklenen$hata)){
    dogrula(paste(ad, "hata kodu"), identical(r$hata, unname(ts_hata[beklenen$hata])))
    next
  }
  dogrula(paste(ad, "hata yok"), is.null(r$hata))
  dogrula(paste(ad, "es"), ayni_sayi(beklenen$es, r$es))
  dogrula(paste(ad, "alan adları"), identical(sort(names(beklenen$alanlar)), sort(names(r$alanlar))))
  for(k in names(beklenen$alanlar)) dogrula(paste(ad, k), ayni_sayi(beklenen$alanlar[[k]], r$alanlar[[k]]))
}

for(i in seq_along(fikstur$wan)){
  w = fikstur$wan[[i]]
  r = wan_kestirim(w$q1, w$ortanca, w$q3, w$n)
  dogrula(paste("Wan", i, "ortalama"), ayni_sayi(w$ort, r$ort))
  dogrula(paste("Wan", i, "sd"), ayni_sayi(w$sd, r$sd))
}
dogrula("Wan n < 2 hata", identical(wan_kestirim(1, 2, 3, 1)$hata, "es_bos"))
dogrula("Wan Q3 <= Q1 hata", identical(wan_kestirim(3, 3, 3, 20)$hata, "es_bos"))
dogrula("Wan virgüllü metin", identical(wan_kestirim("1,5", "2", "3,5", "30"), wan_kestirim(1.5, 2, 3.5, 30)))

# McNemar etki büyüklüğü (çekirdek ve form aynı işlevi kullanır)
dogrula("McNemar es", isTRUE(all.equal(mcnemar_es(0.25, 0.1), 0.25 / 0.35 - 0.5)))
dogrula("McNemar es toplam 1 geçersiz", is.null(mcnemar_es(0.6, 0.4)))
dogrula("McNemar es toplam 0 geçersiz", is.null(mcnemar_es(0, 0)))
dogrula("McNemar form alanı", identical(etki_hesapla("mcnemar_oranlari", list(p10="0,25", p01=0.1))$es, 0.25 / 0.35 - 0.5))
dogrula("McNemar form alanı hata", identical(etki_hesapla("mcnemar_oranlari", list(p10=0.6, p01=0.5))$hata, "es_oran_toplami"))
dogrula("NA değer boş sayılır", identical(etki_hesapla("lin_reg", list(r2=NA))$hata, "es_bos"))

# 4.0.0'da tarayıcıdan çekirdeğe alınan diğer hesaplar
# McNemar: es verilmezse çekirdek uyumsuz oranlardan hesaplar, sonuç es verilmiş gibidir
pm = list(type="mcnemar_test", goal="n", p10=0.25, p01=0.1, alpha=0.05, power=0.8, alt="two.sided")
pm_es = pm
pm_es$es = 0.25 / 0.35 - 0.5
dogrula("McNemar es çekirdekte", identical(hesapla(pm), hesapla(pm_es)))
dogrula("McNemar sonuçta es", identical(hesapla(pm)$es, 0.25 / 0.35 - 0.5))
dogrula("McNemar es çekirdekte (eğri)", identical(egri_verisi(pm), egri_verisi(pm_es)))
dogrula("McNemar es çekirdekte (dağılım)", identical(dagilim_verisi(pm), dagilim_verisi(pm_es)))
# Tedavi ve kontrol sayıları: n_tedavi = ceiling(N k / (1 + k)), n_kontrol = N - n_tedavi
r = hesapla(list(type="logrank_test", goal="n", es=0.6, pE=0.3, pC=0.4, k=2, alpha=0.05, power=0.8, alt="two.sided"))
dogrula("log-rank k = 2 grup sayıları", r$n_toplam == 407 && r$n_tedavi == 272 && r$n_kontrol == 135)
r = hesapla(list(type="nb_reg", goal="power", n=101, es=0.7, temel_hiz=1, maruziyet=1, asiri_yay=0.5, tahsis=1, hesap_yontemi="wald", alpha=0.05, alt="two.sided"))
dogrula("negatif binom güç modunda grup sayıları", r$n_tedavi == 51 && r$n_kontrol == 50)
r = hesapla(list(type="cox_regression", goal="n", hipotez="ustunluk", hr_beklenen=0.6, marj=1.1, psi=0.5, k=1, alpha=0.025, power=0.8))
dogrula("Cox marj tasarımında grup sayıları", r$n_tedavi + r$n_kontrol == r$n_toplam && r$n_tedavi == ceiling(r$n_toplam / 2))
dogrula("t-testinde grup sayısı alanı yok", is.null(hesapla(list(type="num_independent_t_test", goal="n", es=0.5, alpha=0.05, power=0.8, alt="two.sided"))$n_tedavi))
# ANCOVA düzeltilmiş f = f / sqrt(1 - R2), 3 ondalık
r = hesapla(list(type="ancova", goal="n", es=0.25, groups=3, cov_sayisi=1, cov_r2=0.25, alpha=0.05, power=0.8, alt="two.sided"))
dogrula("ANCOVA düzeltilmiş f", identical(r$es_duzeltilmis, 0.289))
# Oran ölçeğinde eşdeğerlik: alt sınır 1 / es_min, 4 basamağa yukarı yuvarlanır (3.6.0 arayüzündeki tersHr)
r = hesapla(list(type="logrank_test", goal="power", n=3000, hipotez="esdegerlik", hr_beklenen=1, marj=1.3, pE=0.3, pC=0.3, k=1, alpha=0.05))
dogrula("eşdeğerlik HR alt sınırı", identical(r$es_min_alt, ceiling((1 / r$es_min) * 1e4 - 1e-9) / 1e4) && identical(r$es_min_alt, 0.9081))
r = hesapla(list(type="num_independent_t_test", goal="power", n=100, hipotez="esdegerlik", olcek="oran", gmr=1, cv=0.3, marj=1.25, alpha=0.05))
dogrula("eşdeğerlik GMR alt sınırı", identical(r$es_min_alt, 0.8874))
r = hesapla(list(type="num_independent_t_test", goal="power", n=100, hipotez="esdegerlik", fark=0, std_sapma=10, marj=5, alpha=0.05))
dogrula("fark ölçeğinde alt sınır alanı yok", is.null(r$es_min_alt))

cat("Denetlenen durum:", length(fikstur$durumlar), "hesaplayıcı,", length(fikstur$wan), "Wan\n")
cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop(hatalar, " denetim başarısız")
