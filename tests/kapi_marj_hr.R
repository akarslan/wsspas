# Kapı denetimi: sağkalımda (log-rank, Cox) üstünlük / aşağı kalmama / eşdeğerlik
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript kapi_marj_hr.R
# gsDesign kuruluysa nEvents (Schoenfeld, hr0) ile olay sayısı karşılaştırılır.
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

# 1) gsDesign::nEvents: H0: HR >= hr0 (düşük HR lehte), olay sayısı
if(requireNamespace("gsDesign", quietly=TRUE)){
  for(v in list(list("esit_olmayan_ustunluk", 1.0, 1.3, 1, 0.025, 0.8), list("esit_olmayan_ustunluk", 0.9, 1.25, 2, 0.025, 0.9),
                list("ustunluk", 0.6, 1.25, 1, 0.025, 0.8), list("ustunluk", 0.5, 1.2, 0.5, 0.05, 0.9))){
    hip = v[[1]]; hr = v[[2]]; M = v[[3]]; k = v[[4]]; a = v[[5]]; g = v[[6]]
    hr0 = if(hip == "ustunluk") 1 / M else M
    gs = gsDesign::nEvents(hr=hr, hr0=hr0, alpha=a, beta=1 - g, ratio=k, sided=1)
    olay = n.marj.genel(hip, -log(hr), log(M), g, "tek", k, a, olay_orani=0.5) * 0.5
    kontrol(sprintf("gsDesign nEvents %s HR=%.2f M=%.2f k=%.1f", hip, hr, M, k), olay, gs, 1e-4)
  }
}else{
  cat("UYARI gsDesign kurulu değil; nEvents karşılaştırması atlandı\n")
}

# 2) Kapalı biçim: olay = (z_a + z_b)^2 (k + 1)^2 / (k (log HR - log HR0)^2)
olay_kapali = (qnorm(0.975) + qnorm(0.8))^2 * 4 / (log(1) - log(1.3))^2
kontrol("Kapalı biçim EOÜ HR = 1, M = 1.3", n.marj.genel("esit_olmayan_ustunluk", 0, log(1.3), 0.8, "tek", 1, 0.025, olay_orani=1), olay_kapali, 1e-4)

# 3) hesapla(): n tam sayı, güç hedefin üstünde, n - 1 altında
bl = list(type="logrank_test", alt="two.sided", k=1, pE=0.4, pC=0.4)
bc = list(type="cox_regression", alt="two.sided", k=1, psi=0.4)
calis = function(b, ...) hesapla(modifyList(b, list(...)))
senaryolar = list(
  list(bl, hipotez="esit_olmayan_ustunluk", hr_beklenen=1, marj=1.3, alpha=0.025, power=0.8),
  list(modifyList(bl, list(k=2, pE=0.3, pC=0.45)), hipotez="ustunluk", hr_beklenen=0.6, marj=1.2, alpha=0.025, power=0.9),
  list(bc, hipotez="esdegerlik", hr_beklenen=1, marj=1.25, alpha=0.05, power=0.8),
  list(bc, hipotez="esit_olmayan_ustunluk", hr_beklenen=1.2, marj=1.1, alpha=0.025, power=0.8, yuksek_iyi="yuksek")
)
for(s in senaryolar){
  p = modifyList(s[[1]], c(s[-1], list(goal="n")))
  r = hesapla(p)
  pp = varsayilanlari_doldur(p)
  g1 = guc.marj.hr(pp$hipotez, pp$es, pp$marj_d, r$n, pp$marj_olay, pp$k, pp$alpha)
  g0 = guc.marj.hr(pp$hipotez, pp$es, pp$marj_d, r$n - 1, pp$marj_olay, pp$k, pp$alpha)
  dogru(sprintf("%s %s: güç >= hedef, n - 1 altında (n = %d)", p$type, p$hipotez, r$n), g1 >= p$power && g0 < p$power)
}
r = calis(bc, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=1, marj=1.3, alpha=0.025, power=0.8)
kontrol("Cox EOÜ HR 1, M 1.3, psi 0.4: n = ceiling(olay / 0.4)", r$n, ceiling(olay_kapali / 0.4))
kontrol("Cox olay sayısı = ceiling(n psi)", r$olay_sayisi, ceiling(r$n * 0.4))
r_lr = calis(bl, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=1, marj=1.3, alpha=0.025, power=0.8)
kontrol("Log-rank pE = pC = 0.4 ile Cox psi = 0.4 aynı n", r_lr$n, r$n)

# 4) Yön: olay istenen (yüksek HR lehte) = HR'nin tersi, olay istenmeyen
r_y = calis(bc, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=1 / 0.9, marj=1.3, alpha=0.025, power=0.8, yuksek_iyi="yuksek")
r_d = calis(bc, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=0.9, marj=1.3, alpha=0.025, power=0.8, yuksek_iyi="dusuk")
kontrol("Yön simetrisi: HR 1/0.9 (yüksek iyi) = HR 0.9 (düşük iyi)", r_y$n, r_d$n)
kontrol("Varsayılan yön sağkalımda düşük HR lehte", calis(bc, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=0.9, marj=1.3, alpha=0.025, power=0.8)$n, r_d$n)

# 5) Saptanabilir HR
p = modifyList(bc, list(goal="power", n=600, hipotez="esit_olmayan_ustunluk", hr_beklenen=1, marj=1.3, alpha=0.025))
r = hesapla(p)
kontrol("Güç modu tür", r$es_min_tur, "hr")
kontrol("Güç modu yön (HR <= değer)", r$es_min_yon, -1)
dogru("Saptanabilir HR: güç >= 0.8", guc.marj.hr("esit_olmayan_ustunluk", -log(r$es_min), log(1.3), 600, 0.4, 1, 0.025) >= 0.8)
dogru("Saptanabilir HR + 0.001: güç < 0.8", guc.marj.hr("esit_olmayan_ustunluk", -log(r$es_min + 0.001), log(1.3), 600, 0.4, 1, 0.025) < 0.8)
p = modifyList(bc, list(goal="power", n=2500, hipotez="esdegerlik", hr_beklenen=1, marj=1.25, alpha=0.05))
r = hesapla(p)
kontrol("Eşdeğerlik tür", r$es_min_tur, "esdeger_hr")
dogru("Eşdeğerlik sınırı: HR = değer ve 1/değer için güç >= 0.8",
      guc.marj.hr("esdegerlik", log(r$es_min), log(1.25), 2500, 0.4, 1, 0.05) >= 0.8 && guc.marj.hr("esdegerlik", -log(r$es_min), log(1.25), 2500, 0.4, 1, 0.05) >= 0.8)
dogru("Eşdeğerlik ulaşılamaz: NA", is.na(calis(bc, goal="power", n=100, hipotez="esdegerlik", hr_beklenen=1, marj=1.25, alpha=0.05)$es_min))

# 6) Hata kodları
kontrol("HR eksik", calis(bc, goal="n", hipotez="ustunluk", marj=1.2, alpha=0.025, power=0.8)$hata, "marj_hr_eksik")
kontrol("HR <= 0", calis(bc, goal="n", hipotez="ustunluk", hr_beklenen=0, marj=1.2, alpha=0.025, power=0.8)$hata, "marj_hr_pozitif")
kontrol("M <= 1", calis(bc, goal="n", hipotez="ustunluk", hr_beklenen=0.6, marj=0.8, alpha=0.025, power=0.8)$hata, "marj_hr_bir")
kontrol("EOÜ HR >= M", calis(bc, goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=1.3, marj=1.3, alpha=0.025, power=0.8)$hata, "marj_fark_eou")
kontrol("Üstünlük HR >= 1/M", calis(bc, goal="n", hipotez="ustunluk", hr_beklenen=0.8, marj=1.25, alpha=0.025, power=0.8)$hata, "marj_fark_ust")
kontrol("Eşdeğerlik HR dışarıda", calis(bc, goal="n", hipotez="esdegerlik", hr_beklenen=1.3, marj=1.25, alpha=0.05, power=0.8)$hata, "marj_fark_esd")
kontrol("Cox psi geçersiz", calis(modifyList(bc, list(psi=1.2)), goal="n", hipotez="ustunluk", hr_beklenen=0.6, marj=1.2, alpha=0.025, power=0.8)$hata, "gecersiz_girdi")
kontrol("Eşitlik: eski hesap değişmedi", calis(bl, goal="n", es=0.7, alpha=0.05, power=0.8, hipotez="esitlik")$n, calis(bl, goal="n", es=0.7, alpha=0.05, power=0.8)$n)

# 7) Hassasiyet, dağılım, bütçe, çoklu karşılaştırma, eğri
p = modifyList(bc, list(goal="n", hipotez="esit_olmayan_ustunluk", hr_beklenen=1, marj=1.3, alpha=0.025, power=0.8))
n_ana = hesapla(p)$n_toplam
h = hassasiyet(p)
kontrol("Hassasiyet: satır türü marj", h$satir, "marj")
kontrol("Hassasiyet: temel satır, alfa 0.025 = ana sonuç", h$matris[h$temel_satir, 2], n_ana)
dogru("Hassasiyet: marjlar 1'den büyük", all(h$es > 1))
d = dagilim_verisi(p)
kontrol("Dağılım: z, tek yönlü", c(d$aile, as.character(d$iki_yonlu)), c("z", "FALSE"))
kontrol("Dağılım eşdeğerlikte yok", dagilim_verisi(modifyList(p, list(hipotez="esdegerlik", alpha=0.05)))$hata, "dagilim_esdeger")
kontrol("Bütçe", butce(p, 15, 0)$n_duzeltilmis, ceiling(n_ana / 0.85))
kontrol("Çoklu karşılaştırma alfa", mcc(p, 2, "bonferroni")$alfa_duzeltilmis, 0.0125)
e = egri_verisi(p, "pow_graph", c(500, 1000))
dogru("Eğri: M etiketli eğriler", any(grepl("M=1.3", e$group, fixed=TRUE)) && length(unique(e$group)) >= 3)

cat("\nHata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("kapi_marj_hr.R: ", hatalar, " denetim başarısız")
