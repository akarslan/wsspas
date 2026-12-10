# "R'da tekrarla" kodunun denetimi: r_kodu(p) ile üretilen wsspas çağrısı çalıştırılır.
# Çağrının iç girdisiyle yapılan hesap, p ile yapılan hesapla birebir aynı olmalıdır.
# Girdiler: web arayüzünün ürettiği p listeleri (veri/web_p.json, gelistirme/araclar/web_p_uret.mjs)
# ve taban senaryoları (veri/taban_4.1.0.json). Hesabı hata veren p atlanır (kod gösterilmez).
# paket/tests klasöründen (R CMD check kendiliğinden çalıştırır):
#   Rscript r_kodu.R      Beklenen: "Hata sayısı: 0"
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

# Sonuçların karşılaştırması: test türü alanı (2×N ve M×N çapraz tablo aynı fonksiyonu kullanır) dışında aynı.
# Fark payı sıfır: JSON'dan gelen tam sayı (50L) ile koddaki 50 aynı sayılır, başka fark kabul edilmez.
ayni_sonuc = function(a, b){
  a$tip = NULL
  b$tip = NULL
  isTRUE(all.equal(a, b, tolerance=0))
}

# R arayüzüyle ifade edilemeyen p (yalnız eski taban senaryolarında: McNemar'da es'in ayrıca verilmesi)
ifade_edilemez = 0
denetle = function(ad, p){
  beklenen = hesapla(p)
  if(!is.null(beklenen$hata)) return(FALSE)
  kod = tryCatch(r_kodu(p), error=function(e) paste("HATA", conditionMessage(e)))
  if(grepl("not expressible", kod)){
    ifade_edilemez <<- ifade_edilemez + 1
    return(FALSE)
  }
  if(startsWith(kod, "HATA")){
    dogrula(paste(ad, kod), FALSE)
    return(TRUE)
  }
  x = tryCatch(eval(parse(text=kod)), error=function(e) conditionMessage(e))
  if(!inherits(x, "wsspas")){
    dogrula(paste(ad, "kod çalışmadı:", kod, "->", x), FALSE)
    return(TRUE)
  }
  dogrula(paste(ad, "sonuç farklı:", kod), ayni_sonuc(hesapla(ic_girdi(x)), beklenen))
  TRUE
}

say = 0
web = jsonlite::fromJSON("veri/web_p.json", simplifyVector=FALSE)
for(k in web) if(denetle(k$ad, k$p)) say = say + 1
dogrula("web girdilerinin hepsi R koduyla ifade edilir", ifade_edilemez == 0)
taban = jsonlite::fromJSON("veri/taban_4.1.0.json", simplifyVector=FALSE)
for(ad in names(taban)) if(denetle(ad, taban[[ad]]$girdi)) say = say + 1
dogrula("denenen hesap sayısı", say >= 400)

# Elle denetlenebilen örnekler
dogrula("t-testi", identical(r_kodu(list(type="num_independent_t_test", goal="n", es=0.5, alpha=0.05, power=0.8,
        alt="two.sided", hipotez="esitlik", tahsis=1)), "ss_two_means(d = 0.5, power = 0.8, alpha = 0.05)"))
dogrula("uzlaşmacı", identical(r_kodu(list(type="num_independent_t_test", goal="uzlasmaci", es=0.2, n=50, q=1.5,
        alt="two.sided", hipotez="esitlik", tahsis=1)), "compromise_power(ss_two_means(d = 0.2, n = 50), q = 1.5)"))
dogrula("tek yönlü ve marj", identical(r_kodu(list(type="logrank_test", goal="n", alpha=0.025, power=0.8, hipotez="esit_olmayan_ustunluk",
        yuksek_iyi="dusuk", hr_beklenen=1, marj=1.3, pE=0.3, pC=0.3, k=1)),
        "ss_logrank(hr = 1, p_event_trt = 0.3, p_event_ctrl = 0.3, power = 0.8, alpha = 0.025, hypothesis = \"noninferiority\", margin = 1.3)"))

cat("Denenen hesap:", say, "\n")
cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop(hatalar, " denetim başarısız")
