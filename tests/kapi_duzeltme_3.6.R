# 3.6.0 düzeltmeleri için kapı denetimi (dış kod incelemesi bulguları). paket/tests klasöründen (R CMD check kendiliğinden çalıştırır):
#   Rscript kapi_duzeltme_3.6.R      Beklenen: "Hata sayısı: 0"
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir. Ad alanını doğrudan attach() etmek, içindeki
# .__S3MethodsTable__. nesnesi yüzünden S3 çağrılarını (mean, rank, var) yaklaşık 30 kat yavaşlatır.
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
# jsonlite (Suggests) yoksa taban dosyasını okuyan bölümler atlanır
json_var = requireNamespace("jsonlite", quietly=TRUE)
if(!json_var) cat("UYARI jsonlite kurulu değil; taban senaryolarını kullanan denetimler atlandı\n")
hata = 0
dogrula = function(ad, kosul){
  if(!isTRUE(kosul)){
    hata <<- hata + 1
    cat("HATA:", ad, "\n")
  }
}

# 1. McNemar: tek yönlü güç tek yönlü kritik değerle; p01 = 0 tanımlı; eski OR biçimiyle aynı n
for(alt in c("one.sided", "two.sided")){
  for(ciftler in list(c(.25, .10), c(.10, .25), c(.30, .05), c(.12, .08))){
    p = list(type="mcnemar_test", goal="n", es=ciftler[1] - ciftler[2], p10=ciftler[1], p01=ciftler[2], alpha=0.05, power=0.8, alt=alt)
    r = hesapla(p)
    dogrula(paste("McNemar güç >= 0.8", alt, ciftler[1], ciftler[2]), r$guc >= 0.8)
    # yuvarlanmamış güç: n - 1 hedefin altında (sonuçtaki güç 3 basamağa yuvarlıdır)
    dogrula(paste("McNemar n-1 güç < 0.8", alt), power.mcnemar(ciftler[1], ciftler[2], n=r$n - 1, alternative=alt)$power < 0.8)
    OR = ciftler[1] / ciftler[2]
    PD = sum(ciftler)
    ts = if(alt == "one.sided") 1 else 2
    n_eski = (((qnorm(1 - 0.05 / ts) * (OR + 1)) + (qnorm(0.8) * sqrt(((OR + 1)^2) - (((OR - 1)^2) * PD))))^2) / (((OR - 1)^2) * PD)
    dogrula(paste("McNemar OR biçimiyle aynı n", alt), abs(power.mcnemar(ciftler[1], ciftler[2], power=0.8, alternative=alt)$n - n_eski) < 1e-8)
  }
}
# Monte Carlo (McNemar z istatistiği, 100 000 tekrar): tek ve iki yönlü güç formülle uyumlu
set.seed(1)
mc_mcnemar = function(n, p10, p01, alfa, tside, B=100000){
  x = rmultinom(B, n, c(p10, p01, 1 - p10 - p01))
  z = (x[1, ] - x[2, ]) / sqrt(x[1, ] + x[2, ])
  z[!is.finite(z)] = 0
  kr = qnorm(1 - alfa / tside)
  if(tside == 1) return(mean(z * sign(p10 - p01) > kr))
  mean(abs(z) > kr)
}
for(alt in c("one.sided", "two.sided")){
  ts = if(alt == "one.sided") 1 else 2
  g = power.mcnemar(0.25, 0.10, n=95, alternative=alt)$power
  m = mc_mcnemar(95, 0.25, 0.10, 0.05, ts)
  cat(sprintf("McNemar n=95 %s: formül %.3f, Monte Carlo %.3f\n", alt, g, m))
  dogrula(paste("McNemar Monte Carlo", alt), abs(g - m) < 0.02)
}
r = hesapla(list(type="mcnemar_test", goal="n", es=0.1, p10=0.1, p01=0, alpha=0.05, power=0.8, alt="two.sided"))
dogrula("McNemar p01 = 0 sonlu n", is.finite(r$n) && r$n == 77)
dogrula("McNemar p10 + p01 > 1 girdi hatası", identical(hesapla(list(type="mcnemar_test", goal="n", es=0.1, p10=0.6, p01=0.5, alpha=0.05, power=0.8, alt="two.sided"))$hata, "mcnemar_aralik"))

# 2. Duyarlılık / seçicilik marj tasarımında n tam sayı
for(tip in c("sens", "spec")){
  for(h in c("ustunluk", "esit_olmayan_ustunluk", "esdegerlik")){
    r = hesapla(list(type=tip, goal="n", power=0.8, hipotez=h, oran_yeni=if(h == "ustunluk") 0.92 else 0.85, oran_ref=0.80, marj=if(h == "esdegerlik") 0.1 else 0.05, alpha=0.025))
    dogrula(paste("marj n tam sayı", tip, h), r$n == round(r$n) && r$n == r$n_toplam && r$guc >= 0.8)
    pd = varsayilanlari_doldur(list(type=tip, goal="n", power=0.8, hipotez=h, oran_yeni=if(h == "ustunluk") 0.92 else 0.85, oran_ref=0.80, marj=if(h == "esdegerlik") 0.1 else 0.05, alpha=0.025))
    dogrula(paste("dağılım n tam sayı", tip, h), dagilim_n(pd) == r$n)
  }
}

# 3. Negatif etki + tek yönlü: pozitif etkiyle aynı sonuç (n, güç, en küçük etki simetrik)
temel = list(
  list(type="one_sample_t_test", es=0.5, n=30),
  list(type="num_paired_t_test", es=0.5, n=30),
  list(type="num_independent_t_test", es=0.5, n=40),
  list(type="num_independent_t_test", es=0.5, n=40, tahsis=2),
  list(type="MWW_test", es=0.5, n=40, dist="Normal"),
  list(type="MWW_test", es=0.5, n=40, dist="Laplace", tahsis=1.5),
  list(type="two_sample_independent_proportion_test", es=0.3, n=60),
  list(type="two_sample_independent_proportion_test", es=0.3, n=60, tahsis=0.5)
)
for(b in temel){
  for(g in c("n", "power")){
    a = b
    a$goal = g
    a$power = 0.8
    a$alpha = 0.05
    a$alt = "one.sided"
    e = a
    e$es = -a$es
    ra = hesapla(a)
    re = hesapla(e)
    ad = paste(a$type, format(a$tahsis), g)
    dogrula(paste("negatif tek yönlü hata yok", ad), is.null(re$hata))
    dogrula(paste("negatif tek yönlü aynı n", ad), identical(ra$n_toplam, re$n_toplam))
    dogrula(paste("negatif tek yönlü aynı güç", ad), identical(ra$guc, re$guc))
    if(g == "power") dogrula(paste("negatif tek yönlü en küçük etki simetrik", ad), isTRUE(all.equal(ra$es_min, -re$es_min)))
    da = dagilim_verisi(a)
    de = dagilim_verisi(e)
    dogrula(paste("negatif tek yönlü dağılım çizimi", ad), is.null(de$hata) && isTRUE(all.equal(da$guc, de$guc)))
    dogrula(paste("negatif tek yönlü dağılım sol kuyruk", ad), isTRUE(de$sol_kuyruk) && all(de$kritik < 0) && !isTRUE(da$sol_kuyruk) &&
              isTRUE(all.equal(de$x, -rev(da$x))) && isTRUE(all.equal(de$f1, rev(da$f1))))
  }
}

# 3b. Yön seçimi olan tüm testler (taban senaryoları): H0'a göre aynalanmış etkiyle tek yönlü dağılım çizimi
# yön seçimi olan testler (registry/tests.json, yon_secimi = true)
yonlu = c("one_sample_t_test", "num_independent_t_test", "MWW_test",
          "num_paired_t_test", "wilcoxon_sr", "one_sample_proportion_test",
          "two_sample_independent_proportion_test", "mcnemar_test", "aucroc",
          "sens", "spec", "ind_two_pearson", "dep_two_pearson", "point_biserial",
          "one_pearson", "log_reg", "poisson_reg", "ord_logit", "nb_reg",
          "logrank_test", "cox_regression")
aynali = 0
taban = list()
if(json_var) taban = jsonlite::fromJSON("veri/taban_4.1.0.json", simplifyVector=FALSE)
for(ad in names(taban)){
  g = taban[[ad]]$girdi
  if(!(g$type %in% yonlu) || g$goal != "power") next
  g$alt = "one.sided"
  pd = varsayilanlari_doldur(g)
  h0 = es_h0(pd)
  if(is.null(h0)) h0 = 0
  a = g
  if(g$type == "mcnemar_test"){
    a$p10 = g$p01
    a$p01 = g$p10
    a$es = -g$es
  }else if(g$type %in% oran_tipleri){
    a$es = h0^2 / g$es
  }else{
    a$es = 2 * h0 - g$es
  }
  if(!is.null(girdi_hatasi(varsayilanlari_doldur(a)))) next
  ilk = if(sign(g$es - h0) < 0 || (g$type == "mcnemar_test" && g$p10 < g$p01)) a else g
  ikinci = if(identical(ilk, g)) a else g
  d1 = dagilim_verisi(ilk)
  d2 = dagilim_verisi(ikinci)
  if(!is.null(d1$hata)) next
  dogrula(paste("aynalı dağılım hata yok", g$type), is.null(d2$hata))
  if(!is.null(d2$hata)) next
  aynali = aynali + 1
  dogrula(paste("aynalı dağılım sol kuyruk", g$type), !isTRUE(d1$sol_kuyruk) && (isTRUE(d2$sol_kuyruk) || !(d2$aile %in% c("t", "z"))))
  if(d2$aile %in% c("t", "z")) dogrula(paste("aynalı dağılım kritik negatif", g$type), all(d2$kritik < 0))
}

cat("Aynalı dağılım denetlenen test:", aynali, "\n")
if(json_var) dogrula("aynalı dağılım en az 15 test", aynali >= 15)

# 5. Kesirli tahsis: güç, raporlanan tam sayı n2 / n_neg ile
dogrula("n2_tamsayi kayan nokta", n2_tamsayi(1.1, 10) == 11 && n2_tamsayi(1.5, 33) == 50 && n2_tamsayi(0.7, 10) == 7)
for(k in c(0.7, 1.1, 1.5, 3)){
  p = list(type="num_independent_t_test", goal="power", n=33, tahsis=k, hipotez="esit_olmayan_ustunluk", fark=0, std_sapma=10, marj=5, alpha=0.025)
  r = hesapla(p)
  pd = varsayilanlari_doldur(p)
  n2 = ceiling(k * 33 - 1e-9)
  beklenen = guc.marj.genel(pd$hipotez, pd$es, pd$marj_d, 33, "iki", n2 / 33, 0.025, df_eksi=marj_df_eksi(pd))
  dogrula(paste("marj t güç tam sayı n2, k =", k), r$n2 == n2 && abs(r$guc - round(beklenen, 3)) < 1e-12)
  # goal = n: raporlanan güç, raporlanan n1 ve n2 ile yeniden hesaplanan güçtür
  pn = p
  pn$goal = "n"
  pn$power = 0.8
  rn = hesapla(pn)
  pg = p
  pg$n = rn$n
  dogrula(paste("marj t n -> güç tutarlı, k =", k), identical(hesapla(pg)$guc, rn$guc) && rn$n2 == ceiling(k * rn$n - 1e-9))
}
for(oran in c(0.7, 1.3, 1.5, 2.5)){
  for(iki in c(FALSE, TRUE)){
    p = list(type="aucroc", goal="n", power=0.8, es=0.85, auc0=0.5, auc2=0.75, r_pos=0.5, r_neg=0.5, ratio=oran, two_auc=iki, alpha=0.05, alt="two.sided")
    if(!iki) p$es = 0.7
    r = hesapla(p)
    dogrula(paste("AUC n_neg = ceiling(oran n_pos)", oran, iki), r$n_neg == ceiling(oran * r$n - 1e-9) && r$n_toplam == r$n + r$n_neg)
    pg = p
    pg$goal = "power"
    pg$n = r$n
    rg = hesapla(pg)
    dogrula(paste("AUC n -> güç tutarlı", oran, iki), identical(rg$guc, r$guc) && rg$n_toplam == r$n_toplam && r$guc >= 0.8)
  }
  p = list(type="aucroc", goal="power", n=40, two_auc=TRUE, hipotez="esit_olmayan_ustunluk", auc_yeni=0.85, auc2=0.85, marj=0.1, r_pos=0.5, r_neg=0.5, ratio=oran, alpha=0.025)
  r = hesapla(p)
  pd = varsayilanlari_doldur(p)
  a = pd$marj_auc
  a$oran = ceiling(oran * 40 - 1e-9) / 40
  dogrula(paste("AUC marj güç tam sayı n_neg", oran), r$n_toplam == 40 + ceiling(oran * 40 - 1e-9) && abs(r$guc - round(guc.marj.genel(pd$hipotez, pd$es, pd$marj_d, 40, "tek", 1, 0.025, auc=a), 3)) < 1e-12)
}

# 4. Eğri verisi: alt sınır testin en küçük n'ine çekilince seq hatası yok
for(p in list(list(type="one_sample_t_test", es=3, alpha=0.05, alt="two.sided", goal="n", power=0.8),
              list(type="wilcoxon_sr", es=3, dist="Normal", alpha=0.05, alt="two.sided", goal="n", power=0.8),
              list(type="lin_reg", es=0.5, lin_k=12, alpha=0.05, goal="n", power=0.8))){
  e = tryCatch(egri_verisi(p, "pow_graph", c(2, 3)), error=function(x) list(hata=conditionMessage(x)))
  dogrula(paste("eğri dar aralık", p$type), is.data.frame(e) && nrow(e) > 0)
}

# 6. Çoklu karşılaştırma düzeltmesi: düzeltilmiş alfada alt sınır yok (önceden 0.0001'de kırpılıyordu)
taban_mcc = list()
if(json_var) taban_mcc = jsonlite::fromJSON("veri/taban_4.1.0.json", simplifyVector=FALSE)
mcc_say = 0
for(ad in names(taban_mcc)){
  g = taban_mcc[[ad]]$girdi
  if(g$goal != "n") next
  g$alpha = 0.05
  if(!is.null(girdi_hatasi(varsayilanlari_doldur(g)))) next
  mcc_say = mcc_say + 1
  r500 = mcc(g, 500, "bonferroni")
  r1000 = mcc(g, 1000, "bonferroni")
  dogrula(paste("mcc m = 1000 alfa 5e-5", ad), isTRUE(all.equal(r1000$alfa_duzeltilmis, 5e-5)))
  dogrula(paste("mcc n, m = 500'den 1000'e artar", ad), r1000$n_duzeltilmis > r500$n_duzeltilmis)
  g$alpha = 0.001
  r = mcc(g, 1000, "bonferroni")
  dogrula(paste("mcc alfa 1e-6 hesaplanır", ad), is.null(r$hata) && is.finite(r$n_duzeltilmis) && isTRUE(all.equal(r$alfa_duzeltilmis, 1e-6)))
}
cat("mcc denetlenen senaryo:", mcc_say, "\n")
if(json_var) dogrula("mcc en az 80 senaryo", mcc_say >= 80)
g = list(type="one_sample_t_test", goal="n", es=0.5, power=0.8, alpha=0.05, alt="two.sided")
dogrula("mcc m = 1001 girdi hatası", identical(mcc(g, 1001)$hata, "gecersiz_girdi"))
dogrula("mcc m = 2.5 girdi hatası", identical(mcc(g, 2.5)$hata, "gecersiz_girdi"))
dogrula("mcc FDR değişmedi (m = 4)", isTRUE(all.equal(mcc(g, 4, "fdr")$alfa_duzeltilmis, 0.05 * 2 / 5)))

# 7. McNemar hassasiyet tablosu: satırlar p10 / p01 çiftleri (toplam sabit, fark değişir).
# Önceden satırlar etki büyüklüğünü değiştiriyordu ve n bundan etkilenmediği için bütün satırlar aynıydı.
for(cift in list(c(0.25, 0.10), c(0.05, 0.20), c(0.30, 0.25), c(0.30, 0.02))){
  for(g in c("n", "power")){
    p = list(type="mcnemar_test", goal=g, p10=cift[1], p01=cift[2], alpha=0.05, alt="two.sided", hipotez="esitlik")
    p$es = max(cift) / sum(cift) - 0.5
    if(g == "n") p$power = 0.8 else p$n = 150
    ana = hesapla(p)
    h = hassasiyet(p)
    ad = paste("McNemar hassasiyet", cift[1], cift[2], g)
    dogrula(paste(ad, "satır türü"), identical(h$satir, "mcnemar"))
    dogrula(paste(ad, "toplam sabit"), all(abs(h$p10 + h$p01 - sum(cift)) < 1e-3))
    dogrula(paste(ad, "temel satır p10, p01"), abs(h$p10[h$temel_satir] - cift[1]) < 1e-9 && abs(h$p01[h$temel_satir] - cift[2]) < 1e-9)
    temel = h$matris[h$temel_satir, which(abs(h$alfa - 0.05) < 1e-12)]
    beklenen = if(g == "n") ana$n_toplam else round(ana$guc * 100, 1)
    dogrula(paste(ad, "temel hücre = ana sonuç"), isTRUE(abs(temel - beklenen) < 0.051))
    sutun = h$matris[, which(abs(h$alfa - 0.05) < 1e-12)]
    fark = abs(h$p10 - h$p01)
    sira = order(fark)
    dolu = sutun[sira][!is.na(sutun[sira])]
    # fark büyüdükçe gereken n azalır, güç artar; satırlar artık aynı değil
    if(g == "n") dogrula(paste(ad, "n farkla azalır"), all(diff(dolu) <= 0) && length(unique(dolu)) > 1)
    if(g == "power") dogrula(paste(ad, "güç farkla artar"), all(diff(dolu) >= 0) && length(unique(dolu)) > 1)
    # oranlar negatif olamaz: |fark| > toplam olan satırlar tabloya konmaz
    dogrula(paste(ad, "oranlar 0 ile toplam arasında"), all(h$p10 >= 0 & h$p01 >= 0) && all(fark <= sum(cift) + 1e-9))
    dogrula(paste(ad, "bütün hücreler dolu"), !any(is.na(h$matris)))
  }
}

# 8. McNemar güç eğrileri: hassasiyet tablosu gibi p10 + p01 sabit, fark değişir.
# Önceden eğriler etki büyüklüğünü değiştiriyordu ve dört eğri üst üste çiziliyordu.
for(cift in list(c(0.25, 0.10), c(0.05, 0.20), c(0.30, 0.02))){
  p = list(type="mcnemar_test", goal="n", p10=cift[1], p01=cift[2], alpha=0.05, alt="two.sided", hipotez="esitlik", power=0.8)
  p$es = max(cift) / sum(cift) - 0.5
  ana = hesapla(p)
  e = egri_verisi(p, "pow_graph", c(round(ana$n_toplam * 0.5), round(ana$n_toplam * 1.5)))
  gruplar = unique(e$group)
  ad = paste("McNemar eğri", cift[1], cift[2])
  dogrula(paste(ad, "en az 3 eğri"), length(gruplar) >= 3)
  # her eğrinin gücü n'de farklı: eğriler üst üste değil
  orta = round(ana$n_toplam)
  guc_ortada = c()
  for(gr in gruplar) guc_ortada = c(guc_ortada, e$y[e$group == gr & e$x == orta])
  dogrula(paste(ad, "eğriler farklı"), length(unique(round(guc_ortada, 6))) == length(gruplar))
  # ilk eğri girilen çift ve hesaplanan n'de gücü ana sonuçla aynı
  dogrula(paste(ad, "ilk eğri girilen çift"), grepl(paste0("=", cift[1], "/", cift[2], "$"), gruplar[1]))
  dogrula(paste(ad, "ilk eğri ana sonuçtan geçer"), abs(guc_ortada[1] - ana$guc) < 0.0011)
  # etiketlerdeki çiftlerin toplamı sabit, oranlar negatif değil
  ciftler = sub(".*=", "", gruplar)
  p10 = as.numeric(sub("/.*", "", ciftler))
  p01 = as.numeric(sub(".*/", "", ciftler))
  dogrula(paste(ad, "toplam sabit"), all(abs(p10 + p01 - sum(cift)) < 2e-4) && all(p10 >= 0 & p01 >= 0))
  # güce karşı n eğrisinde ilk eğri 0.80'de ana sonucun n'sini verir
  e2 = egri_verisi(p, "ss_graph", c(0.5, 0.95))
  dogrula(paste(ad, "n eğrisi ana sonuçtan geçer"), e2$y[e2$group == gruplar[1] & abs(e2$x - 0.8) < 1e-9] == ana$n_toplam)
}

cat("Hata sayısı:", hata, "\n")
if(hata > 0) stop("kapi_duzeltme_3.6.R: ", hata, " denetim başarısız")
