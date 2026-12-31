# ============================================================================
# İç girdi listesinden (p, web arayüzünün API'ye gönderdiği liste) aynı hesabı
# yapan wsspas çağrısı (R kodu) üretilir. Web arayüzündeki "R'da tekrarla" için.
# Kural: etki argümanı, n ya da power ve alpha her zaman yazılır. Diğer
# argümanlar yalnız fonksiyonun varsayılanından farklıysa yazılır.
# Denetim: paket/tests/r_kodu.R (kod çalıştırılır, sonuç hesapla(p) ile aynı olmalı).
# ============================================================================

# Tek bir değerin R yazımı: sayı 15 anlamlı basamakla, metin tırnak içinde, vektör c(...)
r_deger = function(x){
  if(is.character(x)){
    parcalar = paste0("\"", x, "\"")
  }else if(is.logical(x)){
    parcalar = ifelse(x, "TRUE", "FALSE")
  }else{
    parcalar = as.character(signif(as.numeric(x), 15))
  }
  if(length(parcalar) == 1) return(parcalar)
  paste0("c(", paste(parcalar, collapse=", "), ")")
}

# İç değer -> İngilizce değer (ters çeviri)
r_ters = function(deger, tablo){
  ad = names(tablo)[match(deger, tablo)]
  if(is.na(ad)) stop("r_kodu: unknown value '", deger, "'", call.=FALSE)
  ad
}

r_kodu = function(p){
  tip = p$type
  esitlik = is.null(p$hipotez) || identical(p$hipotez, "esitlik")
  a = list()

  # marj tasarımında hipotez ve (üstünlük, aşağı kalmamada) lehte yön
  marj_yaz = function(a, yonlu=TRUE){
    a$hypothesis = r_ters(p$hipotez, hipotez_ic)
    if(yonlu && !is.null(p$yuksek_iyi) && p$hipotez %in% c("ustunluk", "esit_olmayan_ustunluk")){
      a$better = r_ters(p$yuksek_iyi, yon_ic)
    }
    a$margin = p$marj
    a
  }
  # t-testlerinde marj tasarımı: fark ya da oran ölçeği
  t_marj_yaz = function(a){
    a = marj_yaz(a)
    if(identical(p$olcek, "oran")){
      a$scale = "ratio"
      a$gmr = p$gmr
      a$cv = p$cv
    }else{
      a$mean_diff = p$fark
      a$sd = p$std_sapma
    }
    a
  }
  # lojistik ve Poisson regresyonda X dağılımı
  x_yaz = function(a){
    x_dist = r_ters(p$x_dagilim, x_dagilim_ic)
    a$x_dist = x_dist
    if(x_dist == "binomial") a$x_prob = p$x_oran
    if(x_dist %in% c("exponential", "poisson")) a$x_lambda = p$x_lambda
    if(x_dist %in% c("lognormal", "normal")){
      a$x_mean = p$x_ort
      a$x_sd = p$x_sd
    }
    if(x_dist == "uniform"){
      a$x_min = p$x_alt
      a$x_max = p$x_ust
    }
    a
  }
  # tahmin modellerinde beklenen performans
  performans_yaz = function(a){
    if(identical(p$pm_r2_turu, "cs")) a$csrsquared = p$pm_r2
    if(identical(p$pm_r2_turu, "nag")) a$nagrsquared = p$pm_r2
    if(identical(p$pm_r2_turu, "cstat")) a$cstatistic = p$pm_r2
    a
  }

  if(tip == "one_sample_t_test"){
    fn = "ss_one_mean"
    if(esitlik){
      a$d = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a)
      a$mean_diff = p$fark
      a$sd = p$std_sapma
    }
  }else if(tip %in% c("num_paired_t_test", "num_independent_t_test")){
    fn = if(tip == "num_paired_t_test") "ss_paired_means" else "ss_two_means"
    if(tip == "num_independent_t_test") a$ratio = p$tahsis
    if(esitlik){
      a$d = p$es
      a$alternative = p$alt
    }else{
      a = t_marj_yaz(a)
    }
  }else if(tip == "MWW_test"){
    fn = "ss_mann_whitney"
    a$d = p$es
    a$ratio = p$tahsis
    a$alternative = p$alt
    a$dist = r_ters(p$dist, dagilim_ic)
  }else if(tip == "wilcoxon_sr"){
    fn = "ss_wilcoxon_signed_rank"
    a$d = p$es
    a$alternative = p$alt
    a$dist = r_ters(p$dist, dagilim_ic)
  }else if(tip == "independent_one_way_anova"){
    fn = "ss_anova_oneway"
    a$f = p$es
    a$groups = p$groups
  }else if(tip == "repeated_anova"){
    fn = "ss_anova_rm"
    a$f = p$es
    a$effect = r_ters(p$effect_type, c(within="wthn_effect", between="btwn_effect", interaction="interaction_effect"))
    a$groups = p$groups
    a$measurements = p$olcum_sayisi
    a$corr = p$cor_meas
    if(a$effect != "between") a$epsilon = p$epsilon
  }else if(tip == "ancova"){
    fn = "ss_ancova"
    a$groups = p$groups
    a$covariates = p$cov_sayisi
    a$r2_cov = p$cov_r2
    if(esitlik){
      a$f = p$es
    }else{
      a = marj_yaz(a)
      a$mean_diff = p$fark
      a$sd = p$std_sapma
    }
  }else if(tip == "factorial_anova"){
    fn = "ss_anova_factorial"
    a$f = p$es
    duzeyler = c(p$a_duzey, p$b_duzey)
    if(identical(as.numeric(p$faktor_sayisi), 3)) duzeyler = c(duzeyler, p$c_duzey)
    a$levels = duzeyler
    a$effect = p$faktor_etki
  }else if(tip == "manova_one_way"){
    fn = "ss_manova"
    a$f2 = p$es
    a$groups = p$groups
    a$responses = p$manova_p
  }else if(tip == "one_sample_proportion_test"){
    fn = "ss_one_prop"
    if(esitlik){
      a$h = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a)
      a$p = p$oran_yeni
      a$p0 = p$oran_ref
    }
  }else if(tip == "two_sample_independent_proportion_test"){
    fn = "ss_two_props"
    a$ratio = p$tahsis
    if(esitlik){
      a$h = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a)
      if(!is.null(p$olcek)) a$scale = if(p$olcek == "fark") "difference" else p$olcek
      a$p1 = p$oran_yeni
      a$p2 = p$oran_ref
    }
  }else if(tip %in% c("contingency_table_2xn", "contingency_table_mxn")){
    fn = "ss_chisq"
    a$w = p$es
    a$df = p$df
  }else if(tip == "mcnemar_test"){
    fn = "ss_mcnemar"
    # ss_mcnemar etki büyüklüğünü uyumsuz oranlardan hesaplar: farklı bir es verilmişse kod yazılamaz
    # (web arayüzü McNemar'da es göndermez)
    if(!is.null(p$es) && !isTRUE(all.equal(as.numeric(p$es), mcnemar_es(p$p10, p$p01)))){
      stop("r_kodu: not expressible (McNemar es differs from the discordant proportions)", call.=FALSE)
    }
    a$p10 = p$p10
    a$p01 = p$p01
    if(esitlik) a$alternative = p$alt else a = marj_yaz(a)
  }else if(tip == "multiple_independent_proportions"){
    fn = "ss_k_props"
    a$es = p$es
    a$groups = p$groups
  }else if(tip == "cochranq"){
    fn = "ss_cochran_q"
    a$w = p$es
    a$groups = p$groups
  }else if(tip == "aucroc" && !isTRUE(as.logical(p$two_auc))){
    fn = "ss_auc"
    a$auc = p$es
    a$auc0 = p$auc0
    a$ratio = p$ratio
    a$alternative = p$alt
  }else if(tip == "aucroc"){
    fn = "ss_two_aucs"
    a$auc2 = p$auc2
    a$r_pos = p$r_pos
    a$r_neg = p$r_neg
    a$ratio = p$ratio
    if(esitlik){
      a$auc1 = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a, yonlu=FALSE)
      a$auc1 = p$auc_yeni
    }
  }else if(tip %in% c("sens", "spec")){
    fn = if(tip == "sens") "ss_sensitivity" else "ss_specificity"
    ad = if(tip == "sens") c("se", "se0") else c("sp", "sp0")
    if(esitlik){
      a[[ad[1]]] = p$es
      a[[ad[2]]] = p$p0
      a$alternative = p$alt
    }else{
      a = marj_yaz(a, yonlu=FALSE)
      a[[ad[1]]] = p$oran_yeni
      a[[ad[2]]] = p$oran_ref
    }
  }else if(tip == "ind_two_pearson"){
    fn = "ss_two_cors"
    a$q = p$es
    a$alternative = p$alt
  }else if(tip == "dep_two_pearson"){
    fn = "ss_two_dep_cors"
    a$r12 = p$es
    a$r13 = p$r13
    a$r23 = p$r23
    a$alternative = p$alt
  }else if(tip == "point_biserial"){
    fn = "ss_point_biserial"
    a$r = p$es
    a$alternative = p$alt
  }else if(tip == "one_pearson"){
    fn = "ss_one_cor"
    a$rho = p$es
    a$rho0 = p$rho0
    a$alternative = p$alt
    if(!is.null(p$hesap_yontemi)) a$method = if(p$hesap_yontemi == "kesin") "exact" else "fisher"
  }else if(tip == "kappa_uyum"){
    fn = "ss_kappa"
    a$kappa1 = p$es
    a$kappa0 = p$kappa0
    a$raters = p$degerlendirici
    k = if(is.null(p$kat_sayisi)) 2 else as.numeric(p$kat_sayisi)
    olasiliklar = numeric(0)
    for(i in 1:(k - 1)) olasiliklar = c(olasiliklar, as.numeric(p[[paste0("kat_p", i)]]))
    # son kategori çekirdekteki gibi 1 - toplam
    a$probs = c(olasiliklar, 1 - sum(olasiliklar))
    a$alternative = p$alt
  }else if(tip == "agirlikli_kappa"){
    fn = "ss_weighted_kappa"
    a$kappa1 = p$es
    a$kappa0 = p$kappa0
    k = if(is.null(p$kat_sayisi)) 3 else as.numeric(p$kat_sayisi)
    olasiliklar = numeric(0)
    for(i in 1:(k - 1)) olasiliklar = c(olasiliklar, as.numeric(p[[paste0("kat_p", i)]]))
    # son kategori çekirdekteki gibi 1 - toplam
    a$probs = c(olasiliklar, 1 - sum(olasiliklar))
    if(!is.null(p$agirlik_turu)) a$weights = r_ters(p$agirlik_turu, kappa_agirlik_ic)
    a$alternative = p$alt
  }else if(tip == "icc_uyum"){
    fn = "ss_icc"
    a$icc1 = p$es
    a$icc0 = p$icc0
    a$raters = p$degerlendirici
    if(!is.null(p$icc_model)) a$model = r_ters(p$icc_model, icc_model_ic)
    a$alternative = p$alt
  }else if(tip == "bland_altman"){
    fn = "ss_bland_altman"
    a$delta = p$es
    a$sd = p$ba_sd
    a$mean_diff = p$ba_ort
  }else if(tip == "cronbach_alfa"){
    fn = "ss_cronbach"
    a$cronbach1 = p$es
    a$cronbach0 = p$cronbach0
    a$items = p$madde_sayisi
    a$alternative = p$alt
  }else if(tip == "dfa_rmsea"){
    fn = "ss_cfa"
    a$rmsea1 = p$es
    a$rmsea0 = p$rmsea0
    a$items = p$madde_sayisi
    if(identical(p$sd_yontemi, "elle")) a$df = p$dfa_sd else a$factors = p$dfa_faktor
  }else if(tip == "lin_reg"){
    fn = "ss_linreg"
    a$f2 = p$es
    a$predictors = p$lin_k
  }else if(tip == "lin_reg_artis"){
    fn = "ss_linreg_r2change"
    a$f2 = p$es
    a$predictors = p$lin_k
    a$tested = p$lin_test
  }else if(tip == "log_reg"){
    fn = "ss_logistic"
    a$or = p$es
    a$p0 = p$P0
    a$r2_other = p$R2
    a$alternative = p$alt
    a$method = p$hesap_yontemi
    a = x_yaz(a)
  }else if(tip == "poisson_reg"){
    fn = "ss_poisson"
    a$rr = p$es
    a$base_rate = p$temel_hiz
    a$exposure = p$maruziyet
    a$r2_other = p$poi_r2
    a$alternative = p$alt
    a$method = p$hesap_yontemi
    a = x_yaz(a)
  }else if(tip == "ord_logit"){
    fn = "ss_ordinal"
    a$or = p$es
    k = as.numeric(p$ord_sayisi)
    olasiliklar = numeric(0)
    for(i in 1:(k - 1)) olasiliklar = c(olasiliklar, as.numeric(p[[paste0("ord_p", i)]]))
    # son kategori çekirdekteki gibi 1 − toplam
    a$probs = c(olasiliklar, 1 - sum(olasiliklar))
    a$ratio = p$tahsis
    a$alternative = p$alt
  }else if(tip == "nb_reg"){
    fn = "ss_negbin"
    a$base_rate = p$temel_hiz
    a$exposure = p$maruziyet
    a$dispersion = p$asiri_yay
    a$ratio = p$tahsis
    if(esitlik){
      a$rr = p$es
      a$alternative = p$alt
      if(!is.null(p$hesap_yontemi)) a$method = if(p$hesap_yontemi == "skor") "score" else "wald"
    }else{
      a = marj_yaz(a)
      a$rr = p$rr_beklenen
    }
  }else if(tip == "logrank_test"){
    fn = "ss_logrank"
    a$p_event_trt = p$pE
    a$p_event_ctrl = p$pC
    a$ratio = p$k
    if(esitlik){
      a$hr = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a)
      a$hr = p$hr_beklenen
    }
  }else if(tip == "cox_regression"){
    fn = "ss_cox"
    a$p_event = p$psi
    a$ratio = p$k
    if(esitlik){
      a$hr = p$es
      a$alternative = p$alt
    }else{
      a = marj_yaz(a)
      a$hr = p$hr_beklenen
    }
  }else if(tip == "pm_dev_binary"){
    fn = "ss_pred_dev_binary"
    a$parameters = p$pm_param
    a$prevalence = p$pm_prev
    a$method = r_ters(p$pm_yontem, pm_yontem_ic)
    if(a$method != "peduzzi") a = performans_yaz(a)
  }else if(tip == "pm_dev_continuous"){
    fn = "ss_pred_dev_continuous"
    a$parameters = p$pm_param
    a$rsquared = p$pm_r2
    a$intercept = p$pm_ort
    a$sd = p$pm_sd
  }else if(tip == "pm_dev_survival"){
    fn = "ss_pred_dev_survival"
    a$parameters = p$pm_param
    a$rate = p$pm_oran
    a$meanfup = p$pm_takip
    a$method = r_ters(p$pm_yontem, pm_yontem_ic)
    if(a$method != "peduzzi"){
      a$timepoint = p$pm_zaman
      a = performans_yaz(a)
    }
  }else if(tip == "pm_val_binary"){
    fn = "ss_pred_val_binary"
    a$prevalence = p$pm_prev
    a$method = r_ters(p$pm_yontem, pm_yontem_ic)
    if(a$method %in% c("riley", "all")){
      a$cstatistic = p$pm_cstat
      a$oeciwidth = p$pm_oe_g
      a$csciwidth = p$pm_egim_g
      a$cstatciwidth = p$pm_c_g
      a$threshold = p$pm_esik
      a$thresholdciwidth = p$pm_esik_g
      a$nbciwidth = p$pm_nb_g
    }
  }else if(tip == "pm_val_continuous"){
    fn = "ss_pred_val_continuous"
    a$rsquared = p$pm_r2
    a$sd = p$pm_sd
    a$r2ciwidth = p$pm_r2_g
    a$citlciwidth = p$pm_citl_g
    a$csciwidth = p$pm_egim_g
  }else{
    stop("r_kodu: unknown test '", tip, "'", call.=FALSE)
  }

  # n ya da power ve alpha (tahmin modellerinde yok, uzlaşmacı analizde alpha sonuçtur)
  uzlasmaci = identical(p$goal, "uzlasmaci")
  if(!(tip %in% pm_tipleri)){
    if(identical(p$goal, "n")) a$power = p$power else a$n = p$n
    if(!uzlasmaci) a$alpha = p$alpha
  }

  # Argümanlar fonksiyondaki sırayla. İlk argüman (etki), n, power ve alpha her zaman,
  # diğerleri yalnız varsayılandan farklıysa yazılır.
  bicimsel = formals(get(fn))
  her_zaman = c(names(bicimsel)[1], "n", "power", "alpha")
  parcalar = character(0)
  for(ad in names(bicimsel)){
    deger = a[[ad]]
    if(is.null(deger)) next
    if(!(ad %in% her_zaman)){
      varsayilan = eval(bicimsel[[ad]])
      if(!is.null(varsayilan) && length(varsayilan) >= 1){
        if(is.character(varsayilan) && identical(as.character(deger), varsayilan[1])) next
        if(is.numeric(varsayilan) && length(deger) == length(varsayilan) &&
           isTRUE(all(as.numeric(deger) == varsayilan))) next
      }
    }
    parcalar = c(parcalar, paste0(ad, " = ", r_deger(deger)))
  }
  fazla = setdiff(names(a), names(bicimsel))
  if(length(fazla) > 0) stop("r_kodu: unknown argument for ", fn, ": ", paste(fazla, collapse=", "), call.=FALSE)
  kod = paste0(fn, "(", paste(parcalar, collapse=", "), ")")
  if(uzlasmaci) kod = paste0("compromise_power(", kod, ", q = ", r_deger(p$q), ")")
  kod
}
