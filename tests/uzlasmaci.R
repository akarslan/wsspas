# Uzlaşmacı güç analizi denetimi.
# 1. Taban senaryolarının (eşitlik hipotezi) hepsinde q = 0.25, 1 ve 4 için: bulunan alfada
#    beta / alfa = q ve sonuçtaki güç, aynı alfayla yapılan güç hesabıyla aynı.
# 2. Hata kodları, yardımcı fonksiyonlar ve İngilizce arayüz.
# paket/tests klasöründen (R CMD check kendiliğinden çalıştırır):
#   Rscript uzlasmaci.R      Beklenen: "Hata sayısı: 0"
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
    cat("HATA:", ad, "\n")
  }
}

# 1. Taban senaryoları
taban = jsonlite::fromJSON("veri/taban_4.3.0.json", simplifyVector=FALSE)
denenen = 0
for(ad in names(taban)){
  g = taban[[ad]]$girdi
  if(g$type %in% pm_tipleri || g$type %in% c("bland_altman", "dfa_rmsea")) next  # Bland-Altman ve DFA: uzlaşmacı analiz bilerek yok
  if(!is.null(g$hipotez) && g$hipotez != "esitlik") next
  if(g$goal == "n"){
    r0 = hesapla(g)
    if(!is.null(r0$hata)) next
    n = r0$n
  }else{
    n = g$n
  }
  for(q in c(0.25, 1, 4)){
    u = g
    u$goal = "uzlasmaci"
    u$q = q
    u$n = n
    u$power = NULL
    u$alpha = NULL
    r = hesapla(u)
    denenen = denenen + 1
    if(!is.null(r$hata)){
      dogrula(paste(ad, q, "hata", r$hata), FALSE)
      next
    }
    h = uzlasmaci_hazirla(varsayilanlari_doldur(u))
    alfa = h$p$alpha
    guc = cekirdek(h$p, h$p$es, alfa, n=h$p$n, power=NULL)$guc
    dogrula(paste(ad, q, "beta / alfa = q"), abs((1 - guc) / alfa - q) < 1e-6 * q)
    pg = u
    pg$goal = "power"
    pg$alpha = alfa
    pg$q = NULL
    dogrula(paste(ad, q, "güç hesabıyla aynı"), identical(hesapla(pg)$guc, r$guc))
    dogrula(paste(ad, q, "alanlar"), identical(r$goal, "uzlasmaci") && identical(r$alfa, signif(alfa, 4)) &&
            identical(r$beta, round(1 - guc, 3)) && is.null(r$es_min))
  }
}
dogrula("denenen senaryo sayısı", denenen >= 300)

# 2. Elle denetlenebilen örnek: iki bağımsız ortalama, d = 0.5, grup başına n = 30, q = 1
r = hesapla(list(type="num_independent_t_test", goal="uzlasmaci", q=1, es=0.5, n=30, alt="two.sided"))
dogrula("t-testi q = 1: alfa = beta", abs(r$alfa - r$beta) < 0.001)
dogrula("t-testi q = 1: kritik değer qt(1 - alfa/2, 58)", isTRUE(all.equal(as.numeric(r$kritik[2]), round(qt(1 - uzlasmaci_hazirla(varsayilanlari_doldur(list(type="num_independent_t_test", goal="uzlasmaci", q=1, es=0.5, n=30, alt="two.sided")))$p$alpha / 2, 58), 3))))
dogrula("t-testi: q büyüdükçe alfa küçülür", hesapla(list(type="num_independent_t_test", goal="uzlasmaci", q=4, es=0.5, n=30))$alfa < r$alfa)

# Dış başvuru (G*Power 3.1.9.7, kullanıcının ekran görüntüsü): bağımsız iki ortalama, iki yönlü, d = 0.2,
# grup başına 50, beta/alfa = 1.5 -> alfa = 0.3181984, beta = 0.4772976, kritik t = 1.0032762.
# İki yönlü t-testi gücü iki kuyruğu sayar (4.1.0); saymasaydı alfa 0.3281 çıkardı.
pg = list(type="num_independent_t_test", goal="uzlasmaci", q=1.5, es=0.2, n=50, alt="two.sided")
ag = uzlasmaci_hazirla(varsayilanlari_doldur(pg))$p$alpha
rg = hesapla(pg)
dogrula("dış başvuru: alfa", abs(ag - 0.3181984) < 5e-8)
dogrula("dış başvuru: beta", identical(rg$beta, 0.477))
dogrula("dış başvuru: kritik t", identical(as.numeric(rg$kritik[2]), round(1.0032762, 3)))
# Dış başvuru (G*Power 3.1.9.7): iki bağımsız Pearson r (z testi), q = 0.3, grup başına 10, beta/alfa = 1.
# İki yönlü: alfa = 0.4671055, kritik z = 0.7271966. Tek yönlü: alfa = 0.3894993, kritik z = 0.2806243.
# İki yönlü z testlerinde güç iki kuyruğu sayar (4.1.0); saymasaydı alfa 0.5279 çıkar, güç alfanın altında kalırdı.
for(yon in c("two.sided", "one.sided")){
  pk = list(type="ind_two_pearson", goal="uzlasmaci", q=1, es=0.3, n=10, alt=yon)
  ak = uzlasmaci_hazirla(varsayilanlari_doldur(pk))$p$alpha
  beklenen = if(yon == "two.sided") c(0.4671055, 0.7271966) else c(0.3894993, 0.2806243)
  dogrula(paste("dış başvuru z:", yon, "alfa"), abs(ak - beklenen[1]) < 5e-8)
  dogrula(paste("dış başvuru z:", yon, "kritik z"), identical(max(as.numeric(hesapla(pk)$kritik)), round(beklenen[2], 3)))
}
# İki yönlü testte güç hiçbir zaman alfanın altına düşmez: önceden çözümsüz kalan küçük örneklem durumları
for(tip in c("ind_two_pearson", "dep_two_pearson", "ord_logit", "nb_reg", "logrank_test", "cox_regression")){
  g = taban[[paste0(tip, "_guc")]]$girdi
  u = g; u$goal = "uzlasmaci"; u$q = 1; u$n = 10; u$alpha = NULL; u$power = NULL
  rk = hesapla(u)
  dogrula(paste(tip, "n = 10: güç >= alfa ve dağılım çizilir"), is.null(rk$hata) && rk$guc >= rk$alfa && rk$alfa < 0.5 && is.null(dagilim_verisi(u)$hata))
}
# Bağımlı t-testi, n = 50, d = 0.2, q = 1.5: dağılım grafiği çizilir (4.1.0 öncesinde güç farkı yüzünden çizilmiyordu)
dogrula("bağımlı t-testi dağılım", is.null(dagilim_verisi(list(type="num_paired_t_test", goal="uzlasmaci", q=1.5, es=0.2, n=50))$hata))

# 3. Hata kodları
dogrula("q = 0", identical(hesapla(list(type="num_independent_t_test", goal="uzlasmaci", q=0, es=0.5, n=30))$hata, "uzlasmaci_q"))
dogrula("q yok", identical(hesapla(list(type="num_independent_t_test", goal="uzlasmaci", es=0.5, n=30))$hata, "uzlasmaci_q"))
dogrula("marj tasarımı", identical(hesapla(list(type="num_independent_t_test", goal="uzlasmaci", q=1, n=30, hipotez="ustunluk", fark=1, std_sapma=2, marj=0.5))$hata, "uzlasmaci_marj"))
dogrula("tahmin modeli", identical(hesapla(list(type="pm_dev_binary", goal="uzlasmaci", q=1))$hata, "desteklenmiyor"))
pu = list(type="num_independent_t_test", goal="uzlasmaci", q=1, es=0.5, n=30)
dogrula("eğri yok", identical(egri_verisi(pu)$hata, "uzlasmaci_yok"))
dogrula("hassasiyet yok", identical(hassasiyet(pu)$hata, "uzlasmaci_yok"))
dogrula("çoklu karşılaştırma yok", identical(mcc(pu, 3)$hata, "uzlasmaci_yok"))
dogrula("bütçe yok", identical(butce(pu)$hata, "uzlasmaci_yok"))
d = dagilim_verisi(pu)
dogrula("dağılım bulunan alfayla", is.null(d$hata) && isTRUE(all.equal(d$alfa, uzlasmaci_hazirla(varsayilanlari_doldur(pu))$p$alpha)) && d$guc == r$guc)

# 4. İngilizce arayüz
x = compromise_power(ss_two_means(d=0.5, n=30), q=1)
dogrula("compromise_power alanları", identical(x$solved_for, "compromise") && identical(x$alpha, r$alfa) && identical(x$beta, r$beta) && identical(x$power, r$guc) && identical(x$q, 1))
dogrula("compromise_power girdide alfa yok", is.null(x$inputs$alpha) && identical(x$inputs$q, 1))
dogrula("compromise_power ve dist_data", isTRUE(all.equal(dist_data(x)$alpha, uzlasmaci_hazirla(varsayilanlari_doldur(pu))$p$alpha)))
ileti = function(ifade) tryCatch({ ifade; "" }, error=function(e) conditionMessage(e))
dogrula("power ile çağrılan sonuç", identical(ileti(compromise_power(ss_two_means(d=0.5, power=0.8))),
        "compromise power analysis needs a fixed sample size: call the ss_ function with n, not power"))
dogrula("q negatif", identical(ileti(compromise_power(ss_two_means(d=0.5, n=30), q=-1)), "'q' (beta / alpha) must be greater than 0."))
dogrula("marj tasarımı iletisi", identical(ileti(compromise_power(ss_two_means(n=30, hypothesis="superiority", mean_diff=1, sd=2, margin=0.5))),
        "Compromise power analysis is available only for the equality hypothesis."))
dogrula("eğri iletisi", identical(ileti(power_curve(x)), "This analysis is not available for a compromise power analysis result."))
dogrula("tahmin modeli iletisi", grepl("compromise_power", ileti(compromise_power(ss_pred_dev_binary(parameters=10, prevalence=0.3, csrsquared=0.1)))))
cikti = paste(capture.output(print(x)), collapse="\n")
dogrula("print", grepl("computed: compromise", cikti) && grepl("alpha = 0.232", cikti) && grepl("q = beta/alpha = 1", cikti))

cat("Denenen taban senaryosu:", denenen, "\n")
cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop(hatalar, " denetim başarısız")
