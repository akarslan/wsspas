# Kapı denetimi: bağımsız iki oranda RR ve OR ölçeği (üstünlük / aşağı kalmama / eşdeğerlik)
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_rror.R
# gsDesign kuruluysa nBinomial (scale = "RR" / "OR") ile karşılaştırılır.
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

# 1) Kısıtlı kestirimler = sayısal en büyükleme
for(v in list(c(0.3, 0.25, 1.25, 1), c(0.6, 0.7, 0.8, 2), c(0.1, 0.12, 1.5, 0.5))){
  p1 = v[1]; p2 = v[2]; R0 = v[3]; teta = v[4]
  ll_rr = function(q2){ q1 = R0 * q2; p1 * log(q1) + (1 - p1) * log(1 - q1) + teta * (p2 * log(q2) + (1 - p2) * log(1 - q2)) }
  o = optimize(ll_rr, c(1e-9, min(1, 1 / R0) - 1e-9), maximum=TRUE, tol=1e-12)
  kontrol(sprintf("RR kısıtlı kestirim %s", paste(v, collapse=",")), fm_kisitli_rr(p1, p2, R0, teta)[2], o$maximum, 1e-6)
  ll_or = function(q2){ od = R0 * q2 / (1 - q2); q1 = od / (1 + od); p1 * log(q1) + (1 - p1) * log(1 - q1) + teta * (p2 * log(q2) + (1 - p2) * log(1 - q2)) }
  o = optimize(ll_or, c(1e-9, 1 - 1e-9), maximum=TRUE, tol=1e-12)
  kontrol(sprintf("OR kısıtlı kestirim %s", paste(v, collapse=",")), mn_kisitli_or(p1, p2, R0, teta)[2], o$maximum, 1e-6)
}

# 2) gsDesign::nBinomial (sürekli toplam N)
b = list(type="two_sample_independent_proportion_test", alt="two.sided")
n_wss = function(olcek, hip, p1, p2, M, k, a, g, dusuk){
  p = varsayilanlari_doldur(modifyList(b, list(goal="n", olcek=olcek, hipotez=hip, oran_yeni=p1, oran_ref=p2, marj=M, tahsis=k, alpha=a, power=g,
                                                yuksek_iyi=if(dusuk) "dusuk" else "yuksek")))
  n.marj.genel(hip, p$es, p$marj_d, g, "iki", k, a, p$marj_ref, oranli=olcek, dusuk=dusuk) * (1 + k)
}
if(requireNamespace("gsDesign", quietly=TRUE)){
  senaryolar = list(
    # olcek, hipotez, p1, p2, M, k, alfa, güç, düşük iyi, gsDesign H0 oranı
    list("rr", "esit_olmayan_ustunluk", 0.80, 0.80, 1.10, 1, 0.025, 0.9, FALSE, 1 / 1.10),
    list("rr", "esit_olmayan_ustunluk", 0.10, 0.10, 1.50, 1, 0.025, 0.8, TRUE, 1.50),
    list("rr", "esit_olmayan_ustunluk", 0.15, 0.20, 1.30, 2, 0.025, 0.8, TRUE, 1.30),
    list("rr", "ustunluk", 0.10, 0.20, 1.25, 1, 0.025, 0.8, TRUE, 1 / 1.25),
    list("or", "esit_olmayan_ustunluk", 0.80, 0.80, 1.50, 1, 0.025, 0.9, FALSE, 1 / 1.50),
    list("or", "esit_olmayan_ustunluk", 0.20, 0.20, 1.60, 0.5, 0.025, 0.8, TRUE, 1.60),
    list("or", "ustunluk", 0.60, 0.40, 1.20, 1, 0.05, 0.8, FALSE, 1.20)
  )
  for(s in senaryolar){
    gs = gsDesign::nBinomial(p1=s[[3]], p2=s[[4]], delta0=log(s[[10]]), alpha=s[[7]], beta=1 - s[[8]], ratio=s[[6]], sided=1, outtype=1, scale=toupper(s[[1]]))
    w = n_wss(s[[1]], s[[2]], s[[3]], s[[4]], s[[5]], s[[6]], s[[7]], s[[8]], s[[9]])
    kontrol(sprintf("gsDesign %s %s p1=%.2f p2=%.2f M=%.2f k=%.1f", toupper(s[[1]]), s[[2]], s[[3]], s[[4]], s[[5]], s[[6]]), w, gs, 1e-4)
  }
}else{
  cat("UYARI gsDesign kurulu değil; nBinomial karşılaştırması atlandı\n")
}

# 3) hesapla(): n tam sayı, güç hedefin üstünde, n - 1 altında
calis = function(...) hesapla(modifyList(b, list(...)))
for(s in list(list("rr", "esdegerlik", 0.5, 0.5, 1.25, 1, 0.05), list("or", "esdegerlik", 0.3, 0.3, 1.5, 2, 0.05), list("rr", "esit_olmayan_ustunluk", 0.1, 0.1, 1.5, 1, 0.025))){
  p = modifyList(b, list(goal="n", olcek=s[[1]], hipotez=s[[2]], oran_yeni=s[[3]], oran_ref=s[[4]], marj=s[[5]], tahsis=s[[6]], alpha=s[[7]], power=0.8,
                         yuksek_iyi=if(s[[2]] == "esit_olmayan_ustunluk") "dusuk" else "yuksek"))
  r = hesapla(p)
  pp = varsayilanlari_doldur(p)
  dus = identical(pp$yuksek_iyi, "dusuk")
  g1 = guc.marj.genel(pp$hipotez, pp$es, pp$marj_d, r$n, "iki", pp$tahsis, pp$alpha, pp$marj_ref, oranli=s[[1]], dusuk=dus)
  g0 = guc.marj.genel(pp$hipotez, pp$es, pp$marj_d, r$n - 1, "iki", pp$tahsis, pp$alpha, pp$marj_ref, oranli=s[[1]], dusuk=dus)
  dogru(sprintf("%s %s: güç >= 0.8, n - 1 altında (n1 = %d)", s[[1]], s[[2]], r$n), g1 >= 0.8 && g0 < 0.8)
}

# 4) Saptanabilir oran
r = calis(goal="power", n=500, olcek="rr", hipotez="esit_olmayan_ustunluk", oran_yeni=0.1, oran_ref=0.1, marj=1.5, alpha=0.025, yuksek_iyi="dusuk", tahsis=1)
kontrol("RR güç modu tür ve yön", c(r$es_min_tur, r$es_min_yon), c("rr", "-1"))
g_es = function(p1) guc.marj.genel("esit_olmayan_ustunluk", -log(p1 / 0.1), log(1.5), 500, "iki", 1, 0.025, 0.1, oranli="rr", dusuk=TRUE)
dogru("Saptanabilir RR: güç >= 0.8, +0.001 ile < 0.8", g_es(0.1 * r$es_min) >= 0.8 && g_es(0.1 * (r$es_min + 0.001)) < 0.8)
r = calis(goal="power", n=800, olcek="or", hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=1.5, alpha=0.05, tahsis=1)
kontrol("OR eşdeğerlik tür", r$es_min_tur, "esdeger_or")
dogru("OR eşdeğerlik aralığı > 1 ve marjdan küçük", r$es_min > 1 && r$es_min < 1.5)
r = calis(goal="power", n=200, olcek="rr", hipotez="ustunluk", oran_yeni=0.9, oran_ref=0.6, marj=1.4, alpha=0.025, tahsis=1)
dogru("RR üstünlük, geçerli bölge sınırlı (p2 = 0.6, M = 1.4): sonuç ya NA ya da 1/0.6'dan küçük", is.na(r$es_min) || r$es_min < 1 / 0.6)

# 5) Hata kodları ve eski yollar
kontrol("RR marj <= 1", calis(goal="n", olcek="rr", hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0.9, alpha=0.05, power=0.8)$hata, "marj_log_bir")
kontrol("Tek oranda RR yok", hesapla(list(type="one_sample_proportion_test", goal="n", olcek="rr", hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=1.25, alpha=0.05, power=0.8))$hata, "gecersiz_girdi")
kontrol("OR eşdeğerlik dışarıda", calis(goal="n", olcek="or", hipotez="esdegerlik", oran_yeni=0.6, oran_ref=0.5, marj=1.5, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Fark ölçeği değişmedi (EOÜ 0.8/0.8, δ 0.1)", calis(goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.9, tahsis=1)$n, 340)

# 6) Hassasiyet ve eğri
p = modifyList(b, list(goal="n", olcek="rr", hipotez="esit_olmayan_ustunluk", oran_yeni=0.1, oran_ref=0.1, marj=1.5, alpha=0.025, power=0.8, yuksek_iyi="dusuk", tahsis=1))
n_ana = hesapla(p)$n_toplam
h = hassasiyet(p)
kontrol("Hassasiyet temel satır = ana sonuç", h$matris[h$temel_satir, 2], n_ana)
dogru("Hassasiyet marjları > 1", all(h$es > 1))
e = egri_verisi(p, "pow_graph", c(500, 2000))
dogru("Eğri: M etiketleri", any(grepl("M=1.5", e$group, fixed=TRUE)))

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_rror.R: ", hatalar, " denetim başarısız")
