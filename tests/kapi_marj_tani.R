# Kapı denetimi: duyarlılık ve seçicilikte üstünlük / aşağı kalmama / eşdeğerlik
# Hesap tek oran işlevleriyle aynıdır (doğrulaması kapi_marj_oran.R ve mc_marj_oran.R'de);
# burada sonuçların tek oran testiyle birebir aynı olduğu ve yalnız bu testlere özgü kurallar denetlenir.
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_tani.R
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
hatalar = 0
kontrol = function(ad, deger, beklenen){
  if(isTRUE(all.equal(deger, beklenen))){
    cat("TAMAM ", ad, "\n")
  }else{
    cat("HATA  ", ad, ": bulunan", format(deger), "beklenen", format(beklenen), "\n")
    hatalar <<- hatalar + 1
  }
}
for(tip in c("sens", "spec")){
  for(s in list(list("esit_olmayan_ustunluk", 0.85, 0.85, 0.05, 0.025), list("ustunluk", 0.95, 0.85, 0.03, 0.025), list("esdegerlik", 0.9, 0.9, 0.07, 0.05))){
    ortak = list(goal="n", hipotez=s[[1]], oran_yeni=s[[2]], oran_ref=s[[3]], marj=s[[4]], alpha=s[[5]], power=0.8)
    r_t = hesapla(c(list(type=tip, alt="two.sided"), ortak))
    r_o = hesapla(c(list(type="one_sample_proportion_test", alt="two.sided"), ortak))
    kontrol(sprintf("%s %s: n = tek oran", tip, s[[1]]), r_t$n_toplam, r_o$n_toplam)
    ortak$goal = "power"; ortak$n = 300; ortak$power = NULL
    r_t = hesapla(c(list(type=tip, alt="two.sided"), ortak))
    r_o = hesapla(c(list(type="one_sample_proportion_test", alt="two.sided"), ortak))
    kontrol(sprintf("%s %s: güç ve saptanabilir fark = tek oran", tip, s[[1]]), c(r_t$guc, r_t$es_min), c(r_o$guc, r_o$es_min))
  }
}
kontrol("Duyarlılık sınır oranı (eşdeğerlik, 0.97 + 0.05 >= 1)", hesapla(list(type="sens", goal="n", hipotez="esdegerlik", oran_yeni=0.97, oran_ref=0.97, marj=0.05, alpha=0.05, power=0.8))$hata, "marj_oran_sinir")
kontrol("Seçicilik eşitlik değişmedi", hesapla(list(type="spec", goal="n", es=0.85, p0=0.7, alpha=0.05, power=0.8, alt="two.sided", hipotez="esitlik"))$n_toplam,
        hesapla(list(type="spec", goal="n", es=0.85, p0=0.7, alpha=0.05, power=0.8, alt="two.sided"))$n_toplam)
h = hassasiyet(list(type="sens", goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.85, oran_ref=0.85, marj=0.05, alpha=0.025, power=0.8))
kontrol("Hassasiyet satır türü", h$satir, "marj")
cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_tani.R: ", hatalar, " denetim başarısız")
