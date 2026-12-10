# Kapı denetimi: oranlarda üstünlük / aşağı kalmama / eşdeğerlik (Farrington-Manning)
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_oran.R
# gsDesign kuruluysa nBinomial ile karşılaştırılır.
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

# 1) Kısıtlı en çok olabilirlik: kapalı biçim = sayısal en büyükleme
for(v in list(c(0.8, 0.8, -0.1, 1), c(0.6, 0.7, 0.05, 2), c(0.3, 0.25, -0.15, 0.5), c(0.9, 0.85, 0.1, 1))){
  p1 = v[1]; p2 = v[2]; d0 = v[3]; teta = v[4]
  ll = function(x){
    q2 = x; q1 = x + d0
    p1 * log(q1) + (1 - p1) * log(1 - q1) + teta * (p2 * log(q2) + (1 - p2) * log(1 - q2))
  }
  o = optimize(ll, c(max(0, -d0) + 1e-9, min(1, 1 - d0) - 1e-9), maximum=TRUE, tol=1e-12)
  kontrol(sprintf("FM kısıtlı kestirim %s", paste(v, collapse=",")), fm_kisitli(p1, p2, d0, teta)[2], o$maximum, 1e-6)
}

# 2) gsDesign::nBinomial (Farrington-Manning, sürekli toplam N)
if(requireNamespace("gsDesign", quietly=TRUE)){
  for(v in list(list("esit_olmayan_ustunluk", 0.8, 0.8, 0.1, 1, 0.025, 0.9), list("esit_olmayan_ustunluk", 0.7, 0.65, 0.1, 1, 0.025, 0.8),
                list("esit_olmayan_ustunluk", 0.6, 0.6, 0.15, 2, 0.025, 0.8), list("esit_olmayan_ustunluk", 0.85, 0.8, 0.12, 0.5, 0.05, 0.9),
                list("ustunluk", 0.8, 0.6, 0.1, 1, 0.025, 0.9), list("ustunluk", 0.5, 0.3, 0.05, 1.5, 0.025, 0.8))){
    hip = v[[1]]; p1 = v[[2]]; p2 = v[[3]]; m = v[[4]]; k = v[[5]]; a = v[[6]]; g = v[[7]]
    d0 = if(hip == "ustunluk") m else -m
    gs = gsDesign::nBinomial(p1=p1, p2=p2, delta0=d0, alpha=a, beta=1 - g, ratio=k, sided=1, outtype=1)
    w = n.marj.genel(hip, p1 - p2, m, g, "iki", k, a, q2=p2) * (1 + k)
    kontrol(sprintf("gsDesign %s p1=%.2f p2=%.2f m=%.2f k=%.1f", hip, p1, p2, m, k), w, gs, 1e-4)
  }
}else{
  cat("UYARI gsDesign kurulu değil; nBinomial karşılaştırması atlandı\n")
}

# 3) hesapla(): n tam sayı, güç hedefin üstünde, n - 1 altında
b2 = list(type="two_sample_independent_proportion_test", alt="two.sided", tahsis=1)
b1 = list(type="one_sample_proportion_test", alt="two.sided")
calis = function(b, ...) hesapla(modifyList(b, list(...)))
senaryolar = list(
  list(b2, hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.9),
  list(modifyList(b2, list(tahsis=2)), hipotez="esit_olmayan_ustunluk", oran_yeni=0.6, oran_ref=0.6, marj=0.15, alpha=0.025, power=0.8),
  list(b2, hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0.1, alpha=0.05, power=0.8),
  list(b1, hipotez="ustunluk", oran_yeni=0.7, oran_ref=0.5, marj=0.05, alpha=0.025, power=0.8),
  list(b1, hipotez="esdegerlik", oran_yeni=0.6, oran_ref=0.6, marj=0.1, alpha=0.05, power=0.8)
)
for(s in senaryolar){
  p = modifyList(s[[1]], c(s[-1], list(goal="n")))
  r = hesapla(p)
  pp = varsayilanlari_doldur(p)
  tas = marj_tasarim(pp); k = if(tas == "iki") pp$tahsis else 1
  g1 = guc.marj.genel(pp$hipotez, pp$es, pp$marj_d, r$n, tas, k, pp$alpha, pp$marj_ref)
  g0 = guc.marj.genel(pp$hipotez, pp$es, pp$marj_d, r$n - 1, tas, k, pp$alpha, pp$marj_ref)
  dogru(sprintf("%s %s: güç >= hedef, n - 1 altında", p$type, p$hipotez), g1 >= p$power && g0 < p$power)
}
kontrol("EOÜ 0.8/0.8, m 0.1, güç 0.9: n1 = 340", calis(b2, goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.9)$n, 340)

# 4) Düşük değer iyi: p yerine 1 - p (aynı n)
r_y = calis(b2, goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.9)
r_d = calis(b2, goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.2, oran_ref=0.2, marj=0.1, alpha=0.025, power=0.9, yuksek_iyi="dusuk")
kontrol("Düşük değer iyi: 0.2/0.2 = 0.8/0.8", r_d$n, r_y$n)

# 5) Saptanabilir fark (güç modu)
p = modifyList(b2, list(goal="power", n=340, hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025))
r = hesapla(p)
kontrol("EOÜ güç modu tür", r$es_min_tur, "fark")
dogru("EOÜ saptanabilir fark: güç >= 0.8", guc.marj.oran("esit_olmayan_ustunluk", r$es_min, 0.1, 340, 0.8, "iki", 1, 0.025) >= 0.8)
dogru("EOÜ saptanabilir fark - 0.001: güç < 0.8", guc.marj.oran("esit_olmayan_ustunluk", r$es_min - 0.001, 0.1, 340, 0.8, "iki", 1, 0.025) < 0.8)
p = modifyList(b2, list(goal="power", n=600, hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0.1, alpha=0.05))
r = hesapla(p)
dogru("Eşdeğerlik saptanabilir |fark|: iki yönde güç >= 0.8",
      guc.marj.oran("esdegerlik", r$es_min, 0.1, 600, 0.5, "iki", 1, 0.05) >= 0.8 && guc.marj.oran("esdegerlik", -r$es_min, 0.1, 600, 0.5, "iki", 1, 0.05) >= 0.8)
r = calis(b2, goal="power", n=100, hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0.1, alpha=0.05)
dogru("Eşdeğerlik ulaşılamaz: es_min NA", is.na(r$es_min))

# 6) Hata kodları
kontrol("Oran eksik", calis(b2, goal="n", hipotez="ustunluk", oran_yeni=0.8, marj=0.1, alpha=0.025, power=0.8)$hata, "marj_oran_eksik")
kontrol("Oran aralık dışı", calis(b2, goal="n", hipotez="ustunluk", oran_yeni=1, oran_ref=0.5, marj=0.1, alpha=0.025, power=0.8)$hata, "oran_aralik")
kontrol("Marj >= 1", calis(b2, goal="n", hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=1, alpha=0.05, power=0.8)$hata, "marj_oran_buyuk")
kontrol("Marj 0", calis(b2, goal="n", hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0, alpha=0.05, power=0.8)$hata, "marj_pozitif")
kontrol("EOÜ fark <= -marj", calis(b2, goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.6, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.8)$hata, "marj_fark_eou")
kontrol("Üstünlük fark <= marj", calis(b2, goal="n", hipotez="ustunluk", oran_yeni=0.6, oran_ref=0.55, marj=0.1, alpha=0.025, power=0.8)$hata, "marj_fark_ust")
kontrol("Eşdeğerlik |fark| >= marj", calis(b2, goal="n", hipotez="esdegerlik", oran_yeni=0.6, oran_ref=0.5, marj=0.1, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Tek örneklem sınır oranı", calis(b1, goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.05, oran_ref=0.05, marj=0.1, alpha=0.025, power=0.8)$hata, "marj_oran_sinir")
kontrol("Eşitlik: eski hesap (h = 0.3, 0.80)", calis(b2, goal="n", es=0.3, alpha=0.05, power=0.8)$n, calis(b2, goal="n", es=0.3, alpha=0.05, power=0.8, hipotez="esitlik")$n)

# 7) Hassasiyet, dağılım, bütçe, çoklu karşılaştırma
p = modifyList(b2, list(goal="n", hipotez="esit_olmayan_ustunluk", oran_yeni=0.8, oran_ref=0.8, marj=0.1, alpha=0.025, power=0.9))
h = hassasiyet(p)
kontrol("Hassasiyet: satır türü marj", h$satir, "marj")
kontrol("Hassasiyet: temel satır, alfa 0.025 = ana sonuç (680)", h$matris[h$temel_satir, 2], 680)
d = dagilim_verisi(p)
kontrol("Dağılım: z ailesi, tek yönlü", c(d$aile, as.character(d$iki_yonlu)), c("z", "FALSE"))
kontrol("Dağılım eşdeğerlikte yok", dagilim_verisi(modifyList(p, list(hipotez="esdegerlik", oran_yeni=0.8, alpha=0.05)))$hata, "dagilim_esdeger")
kontrol("Bütçe: 680 / 0.85 = 800", butce(p, 15, 0)$n_duzeltilmis, 800)
kontrol("Çoklu karşılaştırma: alfa 0.0125", mcc(p, 2, "bonferroni")$alfa_duzeltilmis, 0.0125)
e = egri_verisi(p, "pow_graph", c(200, 400))
dogru("Eğri: marj etiketli eğriler", any(grepl("=0.1", e$group, fixed=TRUE)) && length(unique(e$group)) >= 3)

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_oran.R: ", hatalar, " denetim başarısız")
