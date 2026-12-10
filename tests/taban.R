# Taban (referans) senaryoları: veri/taban_4.1.0.json içindeki 132 senaryonun girdisiyle hesap ve
# hassasiyet çıktıları yeniden üretilir ve kayıtlı çıktıyla birebir (JSON metni olarak) karşılaştırılır.
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript taban.R
# Taban dosyası geliştirme paketindeki taban.R ile (yaz) üretilir. Sonucu bilerek değiştiren bir
# düzeltmeden sonra yeni taban üretilip buraya konmalıdır.
if(!requireNamespace("jsonlite", quietly=TRUE)){
  cat("UYARI jsonlite kurulu değil; taban karşılaştırması atlandı\n")
} else {
  library(wsspas)
  # iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)

  calistir = function(p){
    sonuc = list(hesapla=tryCatch(hesapla(p), error=function(e) list(hata_r=conditionMessage(e))))
    if(is.null(sonuc$hesapla$hata) && is.null(sonuc$hesapla$hata_r)){
      sonuc$hassasiyet = tryCatch(hassasiyet(p), error=function(e) list(hata_r=conditionMessage(e)))
    }
    sonuc
  }
  json = function(x) jsonlite::toJSON(x, auto_unbox=TRUE, digits=NA, null="null", na="null")

  eski = jsonlite::fromJSON("veri/taban_4.1.0.json", simplifyVector=FALSE)
  farkli = 0
  for(ad in names(eski)){
    yeni = calistir(eski[[ad]]$girdi)
    a = json(eski[[ad]]$cikti)
    b = json(jsonlite::fromJSON(json(yeni), simplifyVector=FALSE))
    if(a != b){
      farkli = farkli + 1
      cat("FARKLI:", ad, "\n")
    }
  }
  cat("senaryo:", length(eski), " farklı:", farkli, "\n")
  if(length(eski) != 132) stop("taban.R: senaryo sayısı 132 olmalı")
  if(farkli > 0) stop("taban.R: ", farkli, " senaryo taban sonuçtan farklı")
}
