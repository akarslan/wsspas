# İngilizce arayüz denetimi: her senaryo hem iç girdi listesiyle (web API'nin gönderdiği biçim)
# hem de İngilizce ss_ fonksiyonuyla hesaplanır. Çekirdeğe giden iç girdi farklı olsa bile
# hesap, hassasiyet, eğri ve dağılım çıktıları birebir aynı olmalıdır.
# Senaryolar: 154 taban senaryosu (eşitlik) ve aşağıdaki marj ve ek senaryolar.
# İngilizce çağrı burada arayüz kodundan bağımsız olarak, iç alanlardan geriye doğru kurulur.
# Kullanım (paket/tests klasöründen; R CMD check kendiliğinden çalıştırır): Rscript arayuz.R
library(wsspas)
# iç fonksiyonlar: ad alanının kopyası eklenir (ad alanını doğrudan attach() etmek S3 çağrılarını yavaşlatır)
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
hatalar = 0
denetim = 0
dogrula = function(ad, kosul){
  denetim <<- denetim + 1
  if(!isTRUE(kosul)){
    hatalar <<- hatalar + 1
    cat("HATA:", ad, "\n")
  }
}

hipotez_en = c(esitlik="equality", ustunluk="superiority", esit_olmayan_ustunluk="noninferiority", esdegerlik="equivalence")
yon_en = c(yuksek="higher", dusuk="lower")

# Ortak argümanlar: hesaplanacak büyüklük, alfa
ortak = function(g){
  a = list(alpha=g$alpha)
  if(g$goal == "n") a$power = g$power else a$n = g$n
  a
}
# Hipotez ve lehte yön (marj tasarımı)
hipotez_arg = function(a, g){
  h = if(is.null(g$hipotez)) "esitlik" else g$hipotez
  a$hypothesis = unname(hipotez_en[h])
  if(!is.null(g$yuksek_iyi) && h %in% c("ustunluk", "esit_olmayan_ustunluk")) a$better = unname(yon_en[g$yuksek_iyi])
  a
}
marj_mi_ic = function(g) !is.null(g$hipotez) && g$hipotez != "esitlik"
yon_arg = function(a, g){
  if(!is.null(g$alt)) a$alternative = g$alt
  a
}

# İç girdi -> list(fonksiyon, argümanlar)
ingilizce = function(g){
  t = g$type
  a = ortak(g)
  if(t %in% c("one_sample_t_test", "num_paired_t_test", "num_independent_t_test")){
    fn = switch(t, one_sample_t_test="ss_one_mean", num_paired_t_test="ss_paired_means", num_independent_t_test="ss_two_means")
    a = hipotez_arg(a, g)
    if(t == "num_independent_t_test" && !is.null(g$tahsis)) a$ratio = g$tahsis
    if(marj_mi_ic(g)){
      if(identical(g$olcek, "oran")){
        a$scale = "ratio"
        a$gmr = g$gmr
        a$cv = g$cv
      }else{
        a$mean_diff = g$fark
        a$sd = g$std_sapma
      }
      a$margin = g$marj
    }else{
      a$d = g$es
      a = yon_arg(a, g)
    }
    return(list(fn, a))
  }
  if(t %in% c("MWW_test", "wilcoxon_sr")){
    a$d = g$es
    a = yon_arg(a, g)
    if(!is.null(g$dist)) a$dist = tolower(g$dist)
    if(t == "MWW_test" && !is.null(g$tahsis)) a$ratio = g$tahsis
    return(list(if(t == "MWW_test") "ss_mann_whitney" else "ss_wilcoxon_signed_rank", a))
  }
  if(t == "independent_one_way_anova") return(list("ss_anova_oneway", c(a, list(f=g$es, groups=g$groups))))
  if(t == "repeated_anova"){
    a$f = g$es
    a$effect = switch(g$effect_type, wthn_effect="within", btwn_effect="between", interaction_effect="interaction")
    a$groups = g$groups
    a$measurements = g$olcum_sayisi
    a$corr = g$cor_meas
    if(!is.null(g$epsilon)) a$epsilon = g$epsilon
    return(list("ss_anova_rm", a))
  }
  if(t == "ancova"){
    a$groups = g$groups
    a$covariates = g$cov_sayisi
    a$r2_cov = g$cov_r2
    a = hipotez_arg(a, g)
    if(marj_mi_ic(g)){
      a$mean_diff = g$fark
      a$sd = g$std_sapma
      a$margin = g$marj
    }else{
      a$f = g$es
    }
    return(list("ss_ancova", a))
  }
  if(t == "factorial_anova"){
    a$f = g$es
    a$levels = c(g$a_duzey, g$b_duzey)
    if(identical(as.numeric(g$faktor_sayisi), 3)) a$levels = c(a$levels, g$c_duzey)
    a$effect = g$faktor_etki
    return(list("ss_anova_factorial", a))
  }
  if(t == "manova_one_way") return(list("ss_manova", c(a, list(f2=g$es, groups=g$groups, responses=g$manova_p))))
  if(t == "one_sample_proportion_test"){
    a = hipotez_arg(a, g)
    if(marj_mi_ic(g)){
      a$p = g$oran_yeni
      a$p0 = g$oran_ref
      a$margin = g$marj
    }else{
      a$h = g$es
      a = yon_arg(a, g)
    }
    return(list("ss_one_prop", a))
  }
  if(t == "two_sample_independent_proportion_test"){
    a = hipotez_arg(a, g)
    if(!is.null(g$tahsis)) a$ratio = g$tahsis
    if(marj_mi_ic(g)){
      if(!is.null(g$olcek)) a$scale = if(g$olcek == "fark") "difference" else g$olcek
      a$p1 = g$oran_yeni
      a$p2 = g$oran_ref
      a$margin = g$marj
    }else{
      a$h = g$es
      a = yon_arg(a, g)
    }
    return(list("ss_two_props", a))
  }
  if(t %in% c("contingency_table_2xn", "contingency_table_mxn")) return(list("ss_chisq", c(a, list(w=g$es, df=g$df))))
  if(t == "mcnemar_test"){
    a$p10 = g$p10
    a$p01 = g$p01
    a = hipotez_arg(a, g)
    if(marj_mi_ic(g)) a$margin = g$marj else a = yon_arg(a, g)
    return(list("ss_mcnemar", a))
  }
  if(t == "multiple_independent_proportions") return(list("ss_k_props", c(a, list(es=g$es, groups=g$groups))))
  if(t == "cochranq") return(list("ss_cochran_q", c(a, list(w=g$es, groups=g$groups))))
  if(t == "aucroc"){
    if(isTRUE(g$two_auc)){
      a$auc2 = g$auc2
      if(!is.null(g$r_pos)) a$r_pos = g$r_pos
      if(!is.null(g$r_neg)) a$r_neg = g$r_neg
      if(!is.null(g$ratio)) a$ratio = g$ratio
      a = hipotez_arg(a, g)
      if(marj_mi_ic(g)){
        a$auc1 = g$auc_yeni
        a$margin = g$marj
      }else{
        a$auc1 = g$es
        a = yon_arg(a, g)
      }
      return(list("ss_two_aucs", a))
    }
    a$auc = g$es
    if(!is.null(g$auc0)) a$auc0 = g$auc0
    if(!is.null(g$ratio)) a$ratio = g$ratio
    a = yon_arg(a, g)
    return(list("ss_auc", a))
  }
  if(t %in% c("sens", "spec")){
    a = hipotez_arg(a, g)
    deger = if(marj_mi_ic(g)) g$oran_yeni else g$es
    deger0 = if(marj_mi_ic(g)) g$oran_ref else g$p0
    if(t == "sens"){
      a$se = deger
      a$se0 = deger0
    }else{
      a$sp = deger
      a$sp0 = deger0
    }
    if(marj_mi_ic(g)) a$margin = g$marj else a = yon_arg(a, g)
    return(list(if(t == "sens") "ss_sensitivity" else "ss_specificity", a))
  }
  if(t == "ind_two_pearson") return(list("ss_two_cors", yon_arg(c(a, list(q=g$es)), g)))
  if(t == "dep_two_pearson") return(list("ss_two_dep_cors", yon_arg(c(a, list(r12=g$es, r13=g$r13, r23=g$r23)), g)))
  if(t == "point_biserial") return(list("ss_point_biserial", yon_arg(c(a, list(r=g$es)), g)))
  if(t == "one_pearson"){
    a = c(a, list(rho=g$es, rho0=g$rho0, method=if(identical(g$hesap_yontemi, "fisher")) "fisher" else "exact"))
    return(list("ss_one_cor", yon_arg(a, g)))
  }
  if(t == "kappa_uyum"){
    k = as.numeric(g$kat_sayisi)
    olas = numeric(0)
    for(i in 1:(k - 1)) olas = c(olas, as.numeric(g[[paste0("kat_p", i)]]))
    a = c(a, list(kappa1=g$es, kappa0=g$kappa0, raters=g$degerlendirici, probs=c(olas, 1 - sum(olas))))
    return(list("ss_kappa", yon_arg(a, g)))
  }
  if(t == "agirlikli_kappa"){
    k = as.numeric(g$kat_sayisi)
    olas = numeric(0)
    for(i in 1:(k - 1)) olas = c(olas, as.numeric(g[[paste0("kat_p", i)]]))
    a = c(a, list(kappa1=g$es, kappa0=g$kappa0, probs=c(olas, 1 - sum(olas)), weights=if(g$agirlik_turu == "dogrusal") "linear" else "quadratic"))
    return(list("ss_weighted_kappa", yon_arg(a, g)))
  }
  if(t == "icc_uyum"){
    a = c(a, list(icc1=g$es, icc0=g$icc0, raters=g$degerlendirici, model=if(g$icc_model == "tutarlilik") "consistency" else "oneway"))
    return(list("ss_icc", yon_arg(a, g)))
  }
  if(t == "bland_altman") return(list("ss_bland_altman", c(a, list(delta=g$es, sd=g$ba_sd, mean_diff=g$ba_ort))))
  if(t == "cronbach_alfa") return(list("ss_cronbach", yon_arg(c(a, list(cronbach1=g$es, cronbach0=g$cronbach0, items=g$madde_sayisi)), g)))
  if(t == "dfa_rmsea"){
    a = c(a, list(rmsea1=g$es, rmsea0=g$rmsea0, items=g$madde_sayisi))
    if(g$sd_yontemi == "elle") a$df = g$dfa_sd else a$factors = g$dfa_faktor
    return(list("ss_cfa", a))
  }
  if(t == "lin_reg") return(list("ss_linreg", c(a, list(f2=g$es, predictors=g$lin_k))))
  if(t == "lin_reg_artis") return(list("ss_linreg_r2change", c(a, list(f2=g$es, predictors=g$lin_k, tested=g$lin_test))))
  if(t %in% c("log_reg", "poisson_reg")){
    x_en = c(binom="binomial", ustel="exponential", lognormal="lognormal", normal="normal", poisson="poisson", duzgun="uniform")
    a$x_dist = unname(x_en[g$x_dagilim])
    if(!is.null(g$x_oran)) a$x_prob = g$x_oran
    if(!is.null(g$x_lambda)) a$x_lambda = g$x_lambda
    if(!is.null(g$x_ort)) a$x_mean = g$x_ort
    if(!is.null(g$x_sd)) a$x_sd = g$x_sd
    if(!is.null(g$x_alt)) a$x_min = g$x_alt
    if(!is.null(g$x_ust)) a$x_max = g$x_ust
    a$method = g$hesap_yontemi
    a = yon_arg(a, g)
    if(t == "log_reg"){
      a = c(a, list(or=g$es, p0=g$P0, r2_other=g$R2))
      return(list("ss_logistic", a))
    }
    a = c(a, list(rr=g$es, base_rate=g$temel_hiz, exposure=g$maruziyet, r2_other=g$poi_r2))
    return(list("ss_poisson", a))
  }
  if(t == "ord_logit"){
    k = as.numeric(g$ord_sayisi)
    olas = c()
    for(i in 1:(k - 1)) olas = c(olas, g[[paste0("ord_p", i)]])
    a = c(a, list(or=g$es, probs=c(olas, 1 - sum(olas))))
    if(!is.null(g$tahsis)) a$ratio = g$tahsis
    return(list("ss_ordinal", yon_arg(a, g)))
  }
  if(t == "nb_reg"){
    a = c(a, list(base_rate=g$temel_hiz, exposure=g$maruziyet, dispersion=g$asiri_yay))
    if(!is.null(g$tahsis)) a$ratio = g$tahsis
    a = hipotez_arg(a, g)
    if(marj_mi_ic(g)){
      a$rr = g$rr_beklenen
      a$margin = g$marj
    }else{
      a$rr = g$es
      if(!is.null(g$hesap_yontemi)) a$method = if(g$hesap_yontemi == "skor") "score" else "wald"
      a = yon_arg(a, g)
    }
    return(list("ss_negbin", a))
  }
  if(t %in% c("logrank_test", "cox_regression")){
    if(t == "logrank_test") a = c(a, list(p_event_trt=g$pE, p_event_ctrl=g$pC)) else a$p_event = g$psi
    if(!is.null(g$k)) a$ratio = g$k
    a = hipotez_arg(a, g)
    if(marj_mi_ic(g)){
      a$hr = g$hr_beklenen
      a$margin = g$marj
    }else{
      a$hr = g$es
      a = yon_arg(a, g)
    }
    return(list(if(t == "logrank_test") "ss_logrank" else "ss_cox", a))
  }
  # tahmin modeli: yalnız örneklem büyüklüğü, alfa ve güç yok
  yontem = if(is.null(g$pm_yontem)) NULL else if(g$pm_yontem == "hepsi") "all" else g$pm_yontem
  perf = function(a){
    if(is.null(g$pm_r2_turu) || is.null(g$pm_r2)) return(a)
    ad = switch(g$pm_r2_turu, cs="csrsquared", nag="nagrsquared", cstat="cstatistic")
    a[[ad]] = g$pm_r2
    a
  }
  if(t == "pm_dev_binary") return(list("ss_pred_dev_binary", perf(list(parameters=g$pm_param, prevalence=g$pm_prev, method=yontem))))
  if(t == "pm_dev_continuous") return(list("ss_pred_dev_continuous", list(parameters=g$pm_param, rsquared=g$pm_r2, intercept=g$pm_ort, sd=g$pm_sd)))
  if(t == "pm_dev_survival") return(list("ss_pred_dev_survival", perf(list(parameters=g$pm_param, rate=g$pm_oran, timepoint=g$pm_zaman, meanfup=g$pm_takip, method=yontem))))
  if(t == "pm_val_binary"){
    a = list(prevalence=g$pm_prev, cstatistic=g$pm_cstat, method=yontem)
    if(!is.null(g$pm_oe_g)) a$oeciwidth = g$pm_oe_g
    if(!is.null(g$pm_egim_g)) a$csciwidth = g$pm_egim_g
    if(!is.null(g$pm_c_g)) a$cstatciwidth = g$pm_c_g
    if(!is.null(g$pm_esik)) a$threshold = g$pm_esik
    if(!is.null(g$pm_esik_g)) a$thresholdciwidth = g$pm_esik_g
    if(!is.null(g$pm_nb_g)) a$nbciwidth = g$pm_nb_g
    return(list("ss_pred_val_binary", a))
  }
  if(t == "pm_val_continuous"){
    a = list(rsquared=g$pm_r2, sd=g$pm_sd)
    if(!is.null(g$pm_r2_g)) a$r2ciwidth = g$pm_r2_g
    if(!is.null(g$pm_citl_g)) a$citlciwidth = g$pm_citl_g
    if(!is.null(g$pm_egim_g)) a$csciwidth = g$pm_egim_g
    return(list("ss_pred_val_continuous", a))
  }
  stop("bilinmeyen tür: ", t)
}

# Aynı çıktıyı verir mi: hesap ve (tahmin modeli dışında) hassasiyet, eğri, dağılım
karsilastir = function(ad, g){
  # McNemar eşitlikte web arayüzü etki büyüklüğünü uyumsuz oranlardan hesaplayıp gönderir
  # (taban senaryolarında es = p10 − p01 yazılı): karşılaştırma arayüzün gönderdiğiyle yapılır
  if(g$type == "mcnemar_test" && !marj_mi_ic(g)) g$es = max(g$p10, g$p01) / (g$p10 + g$p01) - 0.5
  cagri = ingilizce(g)
  # NULL argümanlar çağrıya konmaz (varsayılan kullanılır)
  arg = list()
  for(k in names(cagri[[2]])) if(!is.null(cagri[[2]][[k]])) arg[[k]] = cagri[[2]][[k]]
  beklenen = tryCatch(hesapla(g), error=function(e) list(hata=paste("R:", conditionMessage(e))))
  if(!is.null(beklenen$hata)){
    # iç hesap hata veriyorsa İngilizce çağrı da hata vermeli
    r = tryCatch(do.call(cagri[[1]], arg), error=function(e) e)
    dogrula(paste(ad, "hata durumu korunur"), inherits(r, "error"))
    hatali_senaryo <<- hatali_senaryo + 1
    return(invisible(NULL))
  }
  r = tryCatch(do.call(cagri[[1]], arg), error=function(e) e)
  if(inherits(r, "error")){
    dogrula(paste(ad, cagri[[1]], "çağrı hatası:", conditionMessage(r)), FALSE)
    return(invisible(NULL))
  }
  p_en = attr(r, "ic_girdi")
  bulunan = hesapla(p_en)
  beklenen$tip = NULL
  bulunan$tip = NULL
  dogrula(paste(ad, cagri[[1]], "hesap"), identical(bulunan, beklenen))
  # İngilizce sonuç alanları iç sonuçla aynı değerleri taşır
  dogrula(paste(ad, "n_total"), identical(r$n_total, beklenen$n_toplam))
  dogrula(paste(ad, "power"), identical(r$power, beklenen$guc))
  dogrula(paste(ad, "n"), identical(r$n, beklenen$n))
  if(startsWith(cagri[[1]], "ss_pred_")) return(invisible(NULL))
  h1 = tryCatch(hassasiyet(g), error=function(e) conditionMessage(e))
  h2 = tryCatch(hassasiyet(p_en), error=function(e) conditionMessage(e))
  dogrula(paste(ad, "hassasiyet"), identical(h1, h2))
  d1 = tryCatch(dagilim_verisi(g), error=function(e) conditionMessage(e))
  d2 = tryCatch(dagilim_verisi(p_en), error=function(e) conditionMessage(e))
  dogrula(paste(ad, "dağılım"), identical(d1, d2))
  n_taban = if(!is.null(beklenen$n)) beklenen$n else g$n
  aralik = c(max(2, round(n_taban * 0.5)), max(round(n_taban * 0.5) + 8, round(n_taban * 1.5)))
  e1 = tryCatch(egri_verisi(g, "pow_graph", aralik), error=function(e) conditionMessage(e))
  e2 = tryCatch(egri_verisi(p_en, "pow_graph", aralik), error=function(e) conditionMessage(e))
  dogrula(paste(ad, "eğri"), identical(e1, e2))
}

hatali_senaryo = 0

# 1) 154 taban senaryosu
if(requireNamespace("jsonlite", quietly=TRUE)){
  taban = jsonlite::fromJSON("veri/taban_4.3.0.json", simplifyVector=FALSE)
  for(ad in names(taban)) karsilastir(ad, taban[[ad]]$girdi)
  cat("Taban senaryosu:", length(taban), "\n")
}else{
  cat("UYARI jsonlite kurulu değil; taban senaryoları atlandı\n")
}

# 2) Marj tasarımları ve taban dışı seçenekler (iç girdi, web arayüzünün gönderdiği biçimde)
ek = list(
  list(type="one_sample_t_test", goal="n", power=0.8, alpha=0.025, hipotez="esit_olmayan_ustunluk", yuksek_iyi="yuksek", fark=0, std_sapma=10, marj=3),
  list(type="one_sample_t_test", goal="power", n=40, alpha=0.05, hipotez="esdegerlik", fark=1, std_sapma=10, marj=5),
  list(type="num_paired_t_test", goal="n", power=0.8, alpha=0.025, hipotez="ustunluk", yuksek_iyi="dusuk", olcek="fark", fark=-5, std_sapma=10, marj=1),
  list(type="num_paired_t_test", goal="n", power=0.9, alpha=0.05, hipotez="esdegerlik", olcek="oran", gmr=0.95, cv=0.25, marj=1.25),
  list(type="num_independent_t_test", goal="n", power=0.8, alpha=0.025, tahsis=1.5, hipotez="esit_olmayan_ustunluk", yuksek_iyi="yuksek", olcek="fark", fark=0, std_sapma=10, marj=4),
  list(type="num_independent_t_test", goal="power", n=30, alpha=0.05, tahsis=1, hipotez="esdegerlik", olcek="oran", gmr=1.05, cv=0.3, marj=1.25),
  list(type="num_independent_t_test", goal="n", power=0.8, alpha=0.05, tahsis=2, es=-0.4, alt="one.sided"),
  list(type="MWW_test", goal="n", power=0.8, alpha=0.05, es=0.5, alt="two.sided", dist="Laplace", tahsis=0.7),
  list(type="wilcoxon_sr", goal="power", n=25, alpha=0.05, es=0.5, alt="one.sided", dist="Logistic"),
  list(type="repeated_anova", goal="n", power=0.8, alpha=0.05, es=0.25, effect_type="btwn_effect", groups=3, olcum_sayisi=4, cor_meas=0.4),
  list(type="repeated_anova", goal="n", power=0.8, alpha=0.05, es=0.2, effect_type="interaction_effect", groups=2, olcum_sayisi=3, cor_meas=0.5, epsilon=0.7),
  list(type="ancova", goal="n", power=0.8, alpha=0.025, groups=2, cov_sayisi=2, cov_r2=0.3, hipotez="esit_olmayan_ustunluk", yuksek_iyi="yuksek", fark=0, std_sapma=8, marj=3),
  list(type="ancova", goal="n", power=0.8, alpha=0.05, groups=2, cov_sayisi=1, cov_r2=0.2, hipotez="esitlik", es=0.3),
  list(type="factorial_anova", goal="n", power=0.8, alpha=0.05, es=0.25, faktor_sayisi=3, a_duzey=2, b_duzey=3, c_duzey=2, faktor_etki="BC"),
  list(type="one_sample_proportion_test", goal="n", power=0.8, alpha=0.025, hipotez="ustunluk", yuksek_iyi="yuksek", oran_yeni=0.85, oran_ref=0.7, marj=0.05),
  list(type="one_sample_proportion_test", goal="power", n=200, alpha=0.05, hipotez="esdegerlik", oran_yeni=0.5, oran_ref=0.5, marj=0.1),
  list(type="two_sample_independent_proportion_test", goal="n", power=0.8, alpha=0.025, tahsis=1, hipotez="esit_olmayan_ustunluk", yuksek_iyi="yuksek", olcek="fark", oran_yeni=0.8, oran_ref=0.8, marj=0.1),
  list(type="two_sample_independent_proportion_test", goal="n", power=0.8, alpha=0.025, tahsis=2, hipotez="esit_olmayan_ustunluk", yuksek_iyi="dusuk", olcek="rr", oran_yeni=0.2, oran_ref=0.2, marj=1.25),
  list(type="two_sample_independent_proportion_test", goal="power", n=300, alpha=0.05, tahsis=1, hipotez="esdegerlik", olcek="or", oran_yeni=0.3, oran_ref=0.3, marj=1.5),
  list(type="mcnemar_test", goal="n", power=0.8, alpha=0.025, hipotez="esit_olmayan_ustunluk", yuksek_iyi="yuksek", p10=0.1, p01=0.1, marj=0.1),
  list(type="mcnemar_test", goal="power", n=95, alpha=0.05, hipotez="esitlik", p10=0.25, p01=0.1, es=0.25 / 0.35 - 0.5, alt="one.sided"),
  list(type="aucroc", goal="n", power=0.8, alpha=0.025, two_auc=TRUE, hipotez="esit_olmayan_ustunluk", auc_yeni=0.85, auc2=0.85, r_pos=0.5, r_neg=0.5, ratio=1.5, marj=0.1),
  list(type="aucroc", goal="n", power=0.8, alpha=0.05, two_auc=TRUE, hipotez="esitlik", es=0.85, auc2=0.75, r_pos=0.4, r_neg=0.3, ratio=2, alt="two.sided"),
  list(type="aucroc", goal="power", n=60, alpha=0.05, two_auc=FALSE, es=0.7, auc0=0.55, ratio=1.3, alt="one.sided"),
  list(type="sens", goal="n", power=0.8, alpha=0.025, hipotez="esit_olmayan_ustunluk", oran_yeni=0.85, oran_ref=0.8, marj=0.05),
  list(type="spec", goal="power", n=300, alpha=0.05, hipotez="esdegerlik", oran_yeni=0.9, oran_ref=0.9, marj=0.05),
  list(type="kappa_uyum", goal="n", power=0.9, alpha=0.05, es=0.7, kappa0=0.5, degerlendirici=4, kat_sayisi=4, kat_p1=0.4, kat_p2=0.3, kat_p3=0.2, alt="one.sided"),
  list(type="agirlikli_kappa", goal="n", power=0.9, alpha=0.05, es=0.5, kappa0=0.7, agirlik_turu="dogrusal", kat_sayisi=5, kat_p1=0.1, kat_p2=0.2, kat_p3=0.4, kat_p4=0.2, alt="one.sided"),
  list(type="icc_uyum", goal="power", n=40, alpha=0.05, es=0.8, icc0=0.65, degerlendirici=3, icc_model="tutarlilik", alt="two.sided"),
  list(type="bland_altman", goal="power", n=80, alpha=0.05, es=7, ba_ort=-0.4, ba_sd=2.7),
  list(type="cronbach_alfa", goal="n", power=0.9, alpha=0.05, es=0.6, cronbach0=0.8, madde_sayisi=20, alt="one.sided"),
  list(type="dfa_rmsea", goal="n", power=0.8, alpha=0.05, es=0.01, rmsea0=0.05, madde_sayisi=20, sd_yontemi="model", dfa_faktor=4),
  list(type="dfa_rmsea", goal="power", n=250, alpha=0.05, es=0.05, rmsea0=0, madde_sayisi=12, sd_yontemi="elle", dfa_sd=50),
  list(type="one_pearson", goal="n", power=0.8, alpha=0.05, es=0.4, rho0=0.2, hesap_yontemi="fisher", alt="one.sided"),
  list(type="log_reg", goal="n", power=0.8, alpha=0.05, es=1.5, P0=0.2, R2=0.1, hesap_yontemi="hsieh", x_dagilim="binom", x_oran=0.4, alt="two.sided"),
  list(type="log_reg", goal="power", n=300, alpha=0.05, es=1.3, P0=0.3, R2=0, hesap_yontemi="h0h1", x_dagilim="duzgun", x_alt=0, x_ust=2, alt="two.sided"),
  list(type="poisson_reg", goal="n", power=0.8, alpha=0.05, es=1.4, temel_hiz=0.5, maruziyet=2, poi_r2=0.1, hesap_yontemi="signorini", x_dagilim="normal", x_ort=0, x_sd=1, alt="two.sided"),
  list(type="poisson_reg", goal="n", power=0.8, alpha=0.05, es=1.3, temel_hiz=1, maruziyet=1, poi_r2=0, hesap_yontemi="demidenko", x_dagilim="ustel", x_lambda=2, alt="two.sided"),
  list(type="ord_logit", goal="n", power=0.8, alpha=0.05, es=2, ord_sayisi=3, ord_p1=0.2, ord_p2=0.5, tahsis=1.5, alt="two.sided"),
  list(type="ord_logit", goal="power", n=150, alpha=0.05, es=1.8, ord_sayisi=6, ord_p1=0.1, ord_p2=0.2, ord_p3=0.3, ord_p4=0.2, ord_p5=0.1, tahsis=1, alt="two.sided"),
  list(type="nb_reg", goal="n", power=0.8, alpha=0.025, hipotez="esit_olmayan_ustunluk", yuksek_iyi="dusuk", temel_hiz=1, maruziyet=1, asiri_yay=0.5, tahsis=1, rr_beklenen=1, marj=1.25),
  list(type="nb_reg", goal="n", power=0.8, alpha=0.05, hipotez="esitlik", temel_hiz=0.8, maruziyet=1.5, asiri_yay=0.4, tahsis=2, es=0.7, hesap_yontemi="skor", alt="two.sided"),
  list(type="logrank_test", goal="n", power=0.8, alpha=0.025, hipotez="esit_olmayan_ustunluk", yuksek_iyi="dusuk", pE=0.5, pC=0.5, k=1, hr_beklenen=1, marj=1.3),
  list(type="logrank_test", goal="power", n=400, alpha=0.05, hipotez="esdegerlik", pE=0.6, pC=0.6, k=2, hr_beklenen=1, marj=1.4),
  list(type="cox_regression", goal="n", power=0.8, alpha=0.025, hipotez="ustunluk", yuksek_iyi="yuksek", psi=0.5, k=1, hr_beklenen=1.6, marj=1.1),
  list(type="pm_dev_binary", goal="n", pm_yontem="hepsi", pm_param=12, pm_prev=0.15, pm_r2_turu="nag", pm_r2=0.25),
  list(type="pm_dev_binary", goal="n", pm_yontem="peduzzi", pm_param=8, pm_prev=0.3),
  list(type="pm_dev_survival", goal="n", pm_yontem="riley", pm_param=10, pm_oran=0.1, pm_zaman=5, pm_takip=3, pm_r2_turu="cs", pm_r2=0.1),
  list(type="pm_val_binary", goal="n", pm_yontem="riley", pm_prev=0.2, pm_cstat=0.8, pm_oe_g=0.2, pm_egim_g=0.2, pm_c_g=0.1, pm_esik=0.3, pm_esik_g=0.1, pm_nb_g=0.2),
  list(type="pm_val_binary", goal="n", pm_yontem="collins", pm_prev=0.2),
  list(type="pm_val_continuous", goal="n", pm_r2=0.5, pm_sd=10, pm_r2_g=0.1, pm_citl_g=2, pm_egim_g=0.2)
)
for(i in seq_along(ek)) karsilastir(paste0("ek_", i, "_", ek[[i]]$type), ek[[i]])
cat("Ek senaryo:", length(ek), "\n")
# senaryoların hiçbiri hata vermemeli (hepsi gerçekten hesaplanarak karşılaştırılmış olsun)
dogrula("hata veren senaryo yok", hatali_senaryo == 0)

# 3) Kurallar
r = ss_two_means(d=0.5, power=0.8, ratio=1.5)
dogrula("sınıf", inherits(r, "wsspas") && r$test == "ss_two_means" && r$solved_for == "n")
dogrula("n ve power ikisi birden hata", inherits(tryCatch(ss_two_means(d=0.5, n=30, power=0.8), error=function(e) e), "error"))
dogrula("n ve power ikisi de yok hata", inherits(tryCatch(ss_two_means(d=0.5), error=function(e) e), "error"))
dogrula("sayı olmayan argüman hata", inherits(tryCatch(ss_two_means(d="0.5", power=0.8), error=function(e) e), "error"))
dogrula("yanlış seçenek hata", inherits(tryCatch(ss_two_means(d=0.5, power=0.8, hypothesis="inferiority"), error=function(e) e), "error"))
dogrula("eksik marj girdisi hata", inherits(tryCatch(ss_two_means(hypothesis="equivalence", mean_diff=0, sd=10, power=0.8), error=function(e) e), "error"))
dogrula("aşağı kalmamada varsayılan alfa 0.025", identical(ss_one_prop(hypothesis="noninferiority", p=0.8, p0=0.8, margin=0.1, power=0.8)$inputs$alpha, 0.025))
dogrula("eşdeğerlikte varsayılan alfa 0.05", identical(ss_one_prop(hypothesis="equivalence", p=0.5, p0=0.5, margin=0.1, power=0.8)$inputs$alpha, 0.05))
# ki-kare: 2×N ve M×N aynı sonuç
for(df in c(1, 3)){
  a = hesapla(list(type="contingency_table_2xn", goal="n", es=0.3, df=df, alpha=0.05, power=0.8))
  b = ss_chisq(w=0.3, df=df, power=0.8)
  dogrula(paste("ki-kare 2xN = ss_chisq, df =", df), identical(a$n_toplam, b$n_total) && identical(a$guc, b$power))
}
# İngilizce sonuçta Türkçe alan adı kalmaz
for(r in list(ss_two_means(d=0.5, n=30), ss_logrank(hr=0.7, p_event_trt=0.5, p_event_ctrl=0.6, n=300),
              ss_pred_dev_binary(parameters=10, prevalence=0.2, cstatistic=0.8))){
  izinli = c("test", "solved_for", "inputs", "n", "n2", "n_total", "n_pos", "n_neg", "n_each", "power", "events",
             "min_effect", "min_effect_power", "min_effect_type", "min_effect_direction",
             "binding_criterion", "criteria", "csrsquared", "events_per_parameter",
             "n_treatment", "n_control", "f_adjusted", "effect_size", "min_effect_lower")
  dogrula(paste(r$test, "alan adları"), all(names(r) %in% izinli))
}
# yardımcılar
pc = power_curve(r <- ss_two_means(d=0.5, power=0.8))
dogrula("power_curve sütunları", identical(names(pc), c("n", "power", "curve")) && nrow(pc) > 0)
pc2 = power_curve(r, vary="power")
dogrula("power_curve vary = power", identical(names(pc2), c("power", "n", "curve")) && nrow(pc2) > 0)
sa = sensitivity_analysis(r)
dogrula("sensitivity_analysis", is.matrix(sa$table) && sa$varied == "effect" && sa$table[sa$base_row, "alpha=0.05"] == r$n_total)
m = mcc_adjust(r, 4)
dogrula("mcc_adjust", isTRUE(all.equal(m$alpha_adjusted, 0.0125)) && m$n_original == r$n_total)
b = budget(r, dropout=20, cost_per_case=10)
dogrula("budget", b$n_adjusted == ceiling(r$n_total / 0.8) && b$total_cost == 10 * b$n_adjusted)
dd = dist_data(r)
dogrula("dist_data", dd$family == "t" && dd$two_sided && length(dd$x) == length(dd$f1))
dl = dist_data(ss_one_mean(d=-0.5, n=30, alternative="one.sided"))
dogrula("dist_data sol kuyruk", isTRUE(dl$left_tail) && all(dl$critical < 0))
pm = ss_pred_dev_binary(parameters=10, prevalence=0.2, cstatistic=0.8)
dogrula("tahmin modelinde eğri yok", inherits(tryCatch(power_curve(pm), error=function(e) e), "error"))
dogrula("tahmin modeli ölçütleri", is.data.frame(pm$criteria) && pm$binding_criterion %in% pm$criteria$criterion)
dogrula("tahmin modeli tek performans girdisi", inherits(tryCatch(ss_pred_dev_binary(parameters=10, prevalence=0.2, cstatistic=0.8, csrsquared=0.1), error=function(e) e), "error"))
grDevices::pdf(NULL)
dogrula("plot çalışır", is.list(tryCatch(plot(r), error=function(e) NULL)))
grDevices::dev.off()
cikti = capture.output(print(r))
dogrula("print", any(grepl("Independent two-sample t-test", cikti)) && any(grepl("n_total = ", cikti)))

cat("Denetim:", denetim, "\n")
cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop("arayuz.R: ", hatalar, " denetim başarısız")
