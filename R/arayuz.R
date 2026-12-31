# ============================================================================
# wsspas İngilizce dışa açık arayüz
# Her test için bir ss_ fonksiyonu: İngilizce argümanları çekirdeğin iç girdi
# listesine (p) çevirir, hesapla() ile hesaplar ve sonucu İngilizce adlarla
# "wsspas" sınıfında döndürür. Çekirdek ve web API değişmez.
# Ad tablosu: Kasım 2026'da onaylanan "wsspas İngilizce Ad Tablosu".
# Kural: n ve power argümanlarından boş bırakılan hesaplanır.
# ============================================================================

# ---------------------------------------------------------------------------
# Ortak yardımcılar
# ---------------------------------------------------------------------------

# İngilizce seçenek değerleri -> iç değerler
hipotez_ic = c(equality="esitlik", superiority="ustunluk",
               noninferiority="esit_olmayan_ustunluk", equivalence="esdegerlik")
yon_ic = c(higher="yuksek", lower="dusuk")

# Hesaplanacak büyüklük: n ve power'dan boş bırakılan
hedef_bul = function(n, power){
  if(is.null(n) && is.null(power)) stop("give n (to compute power) or power (to compute n)", call.=FALSE)
  if(!is.null(n) && !is.null(power)) stop("give either n or power, not both: the one left NULL is computed", call.=FALSE)
  if(is.null(n)) return("n")
  "power"
}

# Sayısal argümanlar: verilmişse tek, sonlu bir sayı olmalı
sayilari_denetle = function(girdiler, adlar){
  for(ad in adlar){
    deger = girdiler[[ad]]
    if(is.null(deger)) next
    if(!is.numeric(deger) || length(deger) != 1 || !is.finite(deger)){
      stop("'", ad, "' must be a single finite number", call.=FALSE)
    }
  }
}

# Ortak iç girdi listesi: test türü, hedef, alfa, güç ya da n
temel_p = function(tip, n, power, alpha){
  p = list(type=tip, goal=hedef_bul(n, power), alpha=alpha)
  if(is.null(n)) p$power = power else p$n = n
  p
}

# Alfa verilmemişse: üstünlük ve aşağı kalmamada tek yönlü 0.025, diğerlerinde 0.05
# (web arayüzündeki varsayılanla aynı)
alfa_varsayilan = function(alpha, hypothesis){
  if(!is.null(alpha)) return(alpha)
  if(hypothesis %in% c("superiority", "noninferiority")) return(0.025)
  0.05
}

# Marj tasarımı mı (üstünlük, aşağı kalmama, eşdeğerlik)
marj_mi = function(hypothesis){
  hypothesis != "equality"
}

# Marj tasarımında ortak alanlar: hipotez ve (üstünlük, aşağı kalmamada) lehte yön
marj_alanlari = function(p, hypothesis, better){
  p$hipotez = unname(hipotez_ic[hypothesis])
  if(hypothesis %in% c("superiority", "noninferiority")) p$yuksek_iyi = unname(yon_ic[better])
  p
}

# Çekirdek hata kodu -> İngilizce ileti (Kasım 2026'da onaylanan "wsspas Hata İletileri" tablosu)
# {effect}: çağrılan fonksiyonun etki argümanı (ilk argümanı), {h0}: H0 altındaki karşılaştırma argümanı
hata_iletileri = c(
  es_yok = "Give the effect size '{effect}'.",
  es_sifir = "The effect size '{effect}' must not be zero.",
  aralik_disi = "The effect size '{effect}' is outside the allowed range for this test.",
  desteklenmiyor = "This calculation is not available for this test.",
  gecersiz_girdi = "Invalid input. Check that the arguments are within their valid ranges (see the help page).",
  h0_esit = "'{effect}' must differ from '{h0}', its value under H0.",
  hr_bir = "'hr' must not be 1 (its value under H0).",
  lin_n_az = "'n' must be greater than 'predictors' + 1.",
  manova_n_az = "'n' must be at least 'groups' + 'responses'.",
  pm_r2_buzulme = "The anticipated R-squared ('csrsquared' or 'rsquared') must be less than 0.9, the target shrinkage factor.",
  rm_grup_az = "'groups' must be at least 2 for the between-subjects and interaction effects.",
  rm_korelasyon = "'corr' must be strictly between -1 and 1 (and for the between-subjects effect, 1 + (measurements - 1) * corr must be greater than 0).",
  rm_epsilon = "'epsilon' must be between 1/(measurements - 1) and 1.",
  ancova_r2 = "'r2_cov' must be at least 0 and less than 1.",
  ancova_df = "The sample size is too small for the number of groups and covariates (total n - groups - covariates must be greater than 0).",
  faktoriyel_etki = "'effect' is not part of this design. With two factors, choose \"A\", \"B\" or \"AB\".",
  tahsis_aralik = "'ratio' must be between 0.1 and 10.",
  wsr_az = "The sample is too small: with so few pairs the Wilcoxon signed-rank test cannot reach the chosen alpha (at alpha = 0.05 at least 6 pairs are needed for a two-sided test and 5 for a one-sided test).",
  oran_aralik = "Proportions must be between 0 and 1 (exclusive).",
  auc_aralik = "AUC values must be between 0 and 1.",
  mcnemar_eksik = "Give 'p10' and 'p01'.",
  mcnemar_aralik = "'p10' and 'p01' must be 0 or greater, and their sum must be greater than 0 and less than 1.",
  mcnemar_esit = "'p10' and 'p01' must differ. Equal discordant proportions mean no effect.",
  kor_esit = "'rho' must differ from 'rho0'.",
  lin_test_fazla = "'tested' must not exceed 'predictors'.",
  or_bir = "'or' must not be 1 (its value under H0).",
  rr_bir = "'rr' must not be 1 (its value under H0).",
  poisson_rr_bir = "'rr' must not be 1 (its value under H0).",
  poisson_r2 = "'r2_other' must be at least 0 and less than 1.",
  hsieh_dagilim = "method = \"hsieh\" supports only x_dist = \"binomial\" or \"normal\".",
  poisson_param = "The parameters of the X distribution (x_prob, x_lambda, x_mean, x_sd, x_min, x_max) are invalid.",
  poisson_ustel = "With x_dist = \"exponential\", log(rr) must be smaller than 'x_lambda'. Otherwise the expected value is infinite.",
  poisson_lognormal = "With x_dist = \"lognormal\", 'rr' must not be greater than 1. Otherwise the expected value is infinite.",
  ord_olasilik = "'probs' must contain 3 to 6 positive category probabilities that sum to 1.",
  marj_eksik = "Superiority, non-inferiority and equivalence designs need 'mean_diff', 'sd' and 'margin'.",
  marj_sd = "'sd' must be greater than 0.",
  marj_pozitif = "'margin' must be greater than 0.",
  marj_aralik = "The expected effect or 'margin' is too extreme on the standardized or log scale (its absolute value must not exceed 20).",
  marj_fark_eou = "For non-inferiority, the expected difference must lie on the favourable side of the limit set by 'margin'. Otherwise power cannot exceed alpha.",
  marj_fark_ust = "For superiority, the expected difference must exceed 'margin' in the favourable direction. Otherwise power cannot exceed alpha.",
  marj_fark_esd = "For equivalence, the absolute expected difference must be smaller than 'margin'.",
  marj_gmr_eksik = "With scale = \"ratio\", give 'gmr', 'cv' and 'margin'.",
  marj_gmr_pozitif = "'gmr' must be greater than 0.",
  marj_cv = "'cv' must be greater than 0.",
  marj_log_bir = "For ratio-scale designs (ratio of means, rate ratio, relative risk or odds ratio), 'margin' (M) must be greater than 1.",
  marj_ancova_grup = "Superiority, non-inferiority and equivalence are available in ANCOVA only with groups = 2.",
  marj_auc_iki = "Superiority, non-inferiority and equivalence are available only when comparing two ROC curves (ss_two_aucs).",
  marj_auc_eksik = "Give 'auc1', 'auc2' and 'margin'.",
  marj_mcnemar_eksik = "Give 'p10', 'p01' and 'margin'.",
  marj_rr_eksik = "Give 'rr' and 'margin'.",
  marj_rr_pozitif = "'rr' must be greater than 0.",
  marj_hr_eksik = "Give 'hr' and 'margin'.",
  marj_hr_pozitif = "'hr' must be greater than 0.",
  marj_hr_bir = "'margin' is an HR margin M and must be greater than 1.",
  marj_oran_eksik = "Give the expected and reference proportions ('p' and 'p0', 'p1' and 'p2', 'se' and 'se0' or 'sp' and 'sp0') and 'margin'.",
  marj_oran_buyuk = "For a difference in proportions, 'margin' must be less than 1.",
  marj_oran_sinir = "The H0 boundary set by the margin (reference proportion +/- margin) must be between 0 and 1. Reduce 'margin'.",
  kappa_olasilik = "'probs' must contain positive category probabilities that sum to 1.",
  ba_sinir = "'delta' must be greater than |mean_diff| + 1.96 * sd, the expected limit of agreement. Otherwise agreement cannot be shown at any sample size.",
  madde_sayisi = "'items' must be a whole number from 2 (3 for ss_cfa) to 200.",
  dfa_model = "The model is not identified: each factor needs at least 2 items and the model at least 1 degree of freedom (a one-factor model needs at least 4 items). For another model give 'df'.",
  dfa_sd_aralik = "'df' must be a whole number from 1 to items * (items - 1) / 2.",
  dfa_n_az = "'n' must be greater than 'items'. Otherwise the sample covariance matrix is singular and the model cannot be estimated by maximum likelihood.",
  pm_r2_ust = "'csrsquared' must be below the maximum value attainable at this 'prevalence'.",
  yalniz_n_hesabi = "This adjustment is only available when n was computed (call the ss_ function with power, not n).",
  uzlasmaci_marj = "Compromise power analysis is available only for the equality hypothesis.",
  uzlasmaci_q = "'q' (beta / alpha) must be greater than 0.",
  uzlasmaci_cozulemedi = "No alpha with beta / alpha = q could be found for these inputs.",
  uzlasmaci_yok = "This analysis is not available for a compromise power analysis result.",
  dagilim_esdeger = "The distribution plot is not available for equivalence designs, because the two one-sided tests are evaluated together.",
  dagilim_ba = "The distribution plot is not available for the Bland-Altman method, because the confidence intervals of both limits of agreement are evaluated together.",
  dagilim_dfa = "The distribution plot is not available for the RMSEA-based test, because the distribution under H0 is also noncentral.",
  dagilim_tutarsiz = "The distribution plot could not be drawn consistently with the calculated power.",
  dagilim_yok = "The distribution plot is not available for this test."
)

# H0 altındaki karşılaştırma argümanı (h0_esit iletisi için)
h0_argumani = c(ss_two_aucs="auc2", ss_two_dep_cors="r13", ss_sensitivity="se0", ss_specificity="sp0",
                ss_kappa="kappa0", ss_weighted_kappa="kappa0", ss_icc="icc0", ss_cronbach="cronbach0", ss_cfa="rmsea0")

# Çekirdek hata kodu -> R hatası. fonksiyon: hatayı veren ss_ fonksiyonunun adı
hata_ver = function(kod, fonksiyon){
  if(!(kod %in% names(hata_iletileri))) stop("wsspas: unknown error code '", kod, "'", call.=FALSE)
  ileti = hata_iletileri[[kod]]
  etki = names(formals(get(fonksiyon, mode="function")))[1]
  ileti = sub("{effect}", etki, ileti, fixed=TRUE)
  if(fonksiyon %in% names(h0_argumani)) ileti = sub("{h0}", h0_argumani[[fonksiyon]], ileti, fixed=TRUE)
  stop(ileti, call.=FALSE)
}

# En küçük etki türü (es_min_tur) -> İngilizce
etki_turu_en = c(fark="difference", esdeger_fark="equivalence_difference",
                 hr="hr", esdeger_hr="equivalence_hr", gmr="gmr", esdeger_gmr="equivalence_gmr",
                 rr="rr", esdeger_rr="equivalence_rr", or="or", esdeger_or="equivalence_or",
                 hiz="rate_ratio", esdeger_hiz="equivalence_rate_ratio", uyum="agreement_limit")

# Tahmin modeli ölçüt kodları -> İngilizce
olcut_en = c(pm_buzulme="shrinkage", pm_iyimserlik="optimism", pm_genel_risk="overall_risk",
             pm_r2_fark="optimism_r2", pm_kalan_sd="residual_sd", pm_ortalama="mean_outcome",
             pm_oe="oe", pm_egim="calibration_slope", pm_cstat="cstatistic",
             pm_net_yarar="net_benefit", pm_dogruluk="accuracy", pm_duyarlilik="sensitivity",
             pm_secicilik="specificity", pm_ppv="ppv", pm_npv="npv", pm_epv="events_per_parameter",
             pm_vergouwe="vergouwe", pm_collins="collins", pm_r2_dogr="r2", pm_citl="citl",
             pm_artik_varyans="residual_variance")
yontem_en = c(riley="riley", peduzzi="peduzzi", vergouwe="vergouwe", collins="collins", hepsi="all")

# DFA notları (sonuçta "message")
uyari_en = c(
  dfa_uzun = "With 30 or more items and fewer than 500 subjects, RMSEA-based tests of fit are not reliable. Do not justify the sample size by this result alone.",
  dfa_genel = "This result is only for the test of overall model fit. Stable estimates of the factor loadings may need a larger sample.")

# Kod çevirisi: tabloda yoksa kod olduğu gibi kalır
kod_cevir = function(kod, tablo){
  if(is.null(kod)) return(NULL)
  if(kod %in% names(tablo)) return(unname(tablo[kod]))
  kod
}

# İç sonuç alanları -> İngilizce adlar
sonuc_adlari = c(n="n", n2="n2", n_toplam="n_total", n_pos="n_pos", n_neg="n_neg", n_each="n_each",
                 guc="power", olay_sayisi="events", es_min="min_effect", es_min_guc="min_effect_power",
                 es_min_tur="min_effect_type", es_min_yon="min_effect_direction",
                 bagliyici="binding_criterion", olcutler="criteria", r2cs="csrsquared",
                 olay_basina_parametre="events_per_parameter",
                 n_tedavi="n_treatment", n_kontrol="n_control", es_duzeltilmis="f_adjusted",
                 es="effect_size", es_min_alt="min_effect_lower",
                 sd_model="df", uyari="message",
                 q="q", alfa="alpha", beta="beta", kritik="critical", kritik_aile="critical_family")

# Çekirdeği çalıştırır ve sonucu İngilizce adlarla "wsspas" nesnesine çevirir
calistir = function(p, fonksiyon, girdiler){
  r = tryCatch(hesapla(p), error=function(e) stop("wsspas calculation failed: ", conditionMessage(e), call.=FALSE))
  if(!is.null(r$hata)) hata_ver(r$hata, fonksiyon)
  sonuc = list(test=fonksiyon, solved_for=if(identical(p$goal, "uzlasmaci")) "compromise" else p$goal)
  for(ad in names(r)){
    if(ad %in% c("hata", "tip", "goal", "asgari")) next
    if(!(ad %in% names(sonuc_adlari))) stop("wsspas: untranslated result field '", ad, "'", call.=FALSE)
    deger = r[[ad]]
    if(ad == "es_min_tur") deger = kod_cevir(deger, etki_turu_en)
    if(ad == "uyari") deger = kod_cevir(deger, uyari_en)
    if(ad == "bagliyici") deger = kod_cevir(deger, olcut_en)
    if(ad == "olcutler"){
      kod = character(0)
      n = numeric(0)
      yontem = character(0)
      for(o in deger){
        kod = c(kod, kod_cevir(o$kod, olcut_en))
        n = c(n, o$n)
        yontem = c(yontem, kod_cevir(o$yontem, yontem_en))
      }
      deger = data.frame(criterion=kod, n=n, method=yontem, stringsAsFactors=FALSE)
    }
    sonuc[[sonuc_adlari[[ad]]]] = deger
  }
  sonuc$inputs = girdiler
  structure(sonuc, class="wsspas", ic_girdi=p)
}

# İç girdi listesi (yardımcı fonksiyonlar için)
ic_girdi = function(x){
  if(!inherits(x, "wsspas")) stop("'x' must be a result of an ss_ function", call.=FALSE)
  attr(x, "ic_girdi")
}

# ---------------------------------------------------------------------------
# Ortalamalar
# ---------------------------------------------------------------------------

ss_one_mean = function(d=NULL, n=NULL, power=NULL, alpha=NULL,
                       alternative=c("two.sided", "one.sided"),
                       hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                       mean_diff=NULL, sd=NULL, margin=NULL, better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("d", "n", "power", "alpha", "mean_diff", "sd", "margin"))
  p = temel_p("one_sample_t_test", n, power, alpha)
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$fark = mean_diff
    p$std_sapma = sd
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = d
    p$alt = alternative
  }
  calistir(p, "ss_one_mean", girdiler)
}

# İki ortalama (bağımsız ya da bağımlı): marj tasarımında fark ya da oran ölçeği
t_marj_alanlari = function(p, scale, mean_diff, sd, gmr, cv, margin){
  p$olcek = if(scale == "ratio") "oran" else "fark"
  if(scale == "ratio"){
    p$gmr = gmr
    p$cv = cv
  }else{
    p$fark = mean_diff
    p$std_sapma = sd
  }
  p$marj = margin
  p
}

ss_paired_means = function(d=NULL, n=NULL, power=NULL, alpha=NULL,
                           alternative=c("two.sided", "one.sided"),
                           hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                           scale=c("difference", "ratio"), mean_diff=NULL, sd=NULL,
                           gmr=NULL, cv=NULL, margin=NULL, better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  scale = match.arg(scale)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("d", "n", "power", "alpha", "mean_diff", "sd", "gmr", "cv", "margin"))
  p = temel_p("num_paired_t_test", n, power, alpha)
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p = t_marj_alanlari(p, scale, mean_diff, sd, gmr, cv, margin)
  }else{
    p$hipotez = "esitlik"
    p$es = d
    p$alt = alternative
  }
  calistir(p, "ss_paired_means", girdiler)
}

ss_two_means = function(d=NULL, n=NULL, power=NULL, alpha=NULL, ratio=1,
                        alternative=c("two.sided", "one.sided"),
                        hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                        scale=c("difference", "ratio"), mean_diff=NULL, sd=NULL,
                        gmr=NULL, cv=NULL, margin=NULL, better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  scale = match.arg(scale)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("d", "n", "power", "alpha", "ratio", "mean_diff", "sd", "gmr", "cv", "margin"))
  p = temel_p("num_independent_t_test", n, power, alpha)
  p$tahsis = ratio
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p = t_marj_alanlari(p, scale, mean_diff, sd, gmr, cv, margin)
  }else{
    p$hipotez = "esitlik"
    p$es = d
    p$alt = alternative
  }
  calistir(p, "ss_two_means", girdiler)
}

# Mann-Whitney ve Wilcoxon: dağılım adları
dagilim_ic = c(normal="Normal", laplace="Laplace", logistic="Logistic")

ss_mann_whitney = function(d=NULL, n=NULL, power=NULL, alpha=0.05, ratio=1,
                           alternative=c("two.sided", "one.sided"),
                           dist=c("normal", "laplace", "logistic")){
  alternative = match.arg(alternative)
  dist = match.arg(dist)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("d", "n", "power", "alpha", "ratio"))
  p = temel_p("MWW_test", n, power, alpha)
  p$es = d
  p$alt = alternative
  p$dist = unname(dagilim_ic[dist])
  p$tahsis = ratio
  calistir(p, "ss_mann_whitney", girdiler)
}

ss_wilcoxon_signed_rank = function(d=NULL, n=NULL, power=NULL, alpha=0.05,
                                   alternative=c("two.sided", "one.sided"),
                                   dist=c("normal", "laplace", "logistic")){
  alternative = match.arg(alternative)
  dist = match.arg(dist)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("d", "n", "power", "alpha"))
  p = temel_p("wilcoxon_sr", n, power, alpha)
  p$es = d
  p$alt = alternative
  p$dist = unname(dagilim_ic[dist])
  calistir(p, "ss_wilcoxon_signed_rank", girdiler)
}

# ---------------------------------------------------------------------------
# Varyans analizleri
# ---------------------------------------------------------------------------

ss_anova_oneway = function(f=NULL, groups=3, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f", "groups", "n", "power", "alpha"))
  p = temel_p("independent_one_way_anova", n, power, alpha)
  p$es = f
  p$groups = groups
  calistir(p, "ss_anova_oneway", girdiler)
}

ss_anova_rm = function(f=NULL, effect=c("within", "between", "interaction"), groups=2,
                       measurements=3, corr=0.5, epsilon=1, n=NULL, power=NULL, alpha=0.05){
  effect = match.arg(effect)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f", "groups", "measurements", "corr", "epsilon", "n", "power", "alpha"))
  p = temel_p("repeated_anova", n, power, alpha)
  p$es = f
  p$effect_type = switch(effect, within="wthn_effect", between="btwn_effect", interaction="interaction_effect")
  p$groups = groups
  p$olcum_sayisi = measurements
  p$cor_meas = corr
  # küresellik düzeltmesi gruplar arası etkide kullanılmaz
  if(effect != "between") p$epsilon = epsilon
  calistir(p, "ss_anova_rm", girdiler)
}

ss_ancova = function(f=NULL, groups=3, covariates=1, r2_cov=0.25, n=NULL, power=NULL, alpha=NULL,
                     hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                     mean_diff=NULL, sd=NULL, margin=NULL, better=c("higher", "lower")){
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f", "groups", "covariates", "r2_cov", "n", "power", "alpha", "mean_diff", "sd", "margin"))
  p = temel_p("ancova", n, power, alpha)
  p$groups = groups
  p$cov_sayisi = covariates
  p$cov_r2 = r2_cov
  if(marj_mi(hypothesis)){
    # marj tasarımları yalnız iki grupta (çekirdek aksi halde marj_ancova_grup hatası verir)
    p = marj_alanlari(p, hypothesis, better)
    p$fark = mean_diff
    p$std_sapma = sd
    p$marj = margin
  }else{
    if(groups == 2) p$hipotez = "esitlik"
    p$es = f
  }
  calistir(p, "ss_ancova", girdiler)
}

ss_anova_factorial = function(f=NULL, levels=c(2, 3), effect="A", n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f", "n", "power", "alpha"))
  if(!is.numeric(levels) || !(length(levels) %in% c(2, 3)) || any(!is.finite(levels))){
    stop("'levels' must give the number of levels of 2 or 3 factors, e.g. c(2, 3)", call.=FALSE)
  }
  etkiler = c("A", "B", "AB")
  if(length(levels) == 3) etkiler = c("A", "B", "C", "AB", "AC", "BC", "ABC")
  if(!is.character(effect) || length(effect) != 1 || !(effect %in% etkiler)){
    stop("'effect' must be one of: ", paste(etkiler, collapse=", "), call.=FALSE)
  }
  p = temel_p("factorial_anova", n, power, alpha)
  p$es = f
  p$faktor_sayisi = length(levels)
  p$a_duzey = levels[1]
  p$b_duzey = levels[2]
  if(length(levels) == 3) p$c_duzey = levels[3]
  p$faktor_etki = effect
  calistir(p, "ss_anova_factorial", girdiler)
}

ss_manova = function(f2=NULL, groups=2, responses=2, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f2", "groups", "responses", "n", "power", "alpha"))
  p = temel_p("manova_one_way", n, power, alpha)
  p$es = f2
  p$groups = groups
  p$manova_p = responses
  calistir(p, "ss_manova", girdiler)
}

# ---------------------------------------------------------------------------
# Oranlar ve çapraz tablolar
# ---------------------------------------------------------------------------

ss_one_prop = function(h=NULL, n=NULL, power=NULL, alpha=NULL,
                       alternative=c("two.sided", "one.sided"),
                       hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                       p=NULL, p0=NULL, margin=NULL, better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("h", "n", "power", "alpha", "p", "p0", "margin"))
  q = temel_p("one_sample_proportion_test", n, power, alpha)
  if(marj_mi(hypothesis)){
    q = marj_alanlari(q, hypothesis, better)
    q$oran_yeni = p
    q$oran_ref = p0
    q$marj = margin
  }else{
    q$hipotez = "esitlik"
    q$es = h
    q$alt = alternative
  }
  calistir(q, "ss_one_prop", girdiler)
}

ss_two_props = function(h=NULL, n=NULL, power=NULL, alpha=NULL, ratio=1,
                        alternative=c("two.sided", "one.sided"),
                        hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                        scale=c("difference", "rr", "or"), p1=NULL, p2=NULL, margin=NULL,
                        better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  scale = match.arg(scale)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("h", "n", "power", "alpha", "ratio", "p1", "p2", "margin"))
  p = temel_p("two_sample_independent_proportion_test", n, power, alpha)
  p$tahsis = ratio
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$olcek = if(scale == "difference") "fark" else scale
    p$oran_yeni = p1
    p$oran_ref = p2
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = h
    p$alt = alternative
  }
  calistir(p, "ss_two_props", girdiler)
}

ss_chisq = function(w=NULL, df=NULL, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("w", "df", "n", "power", "alpha"))
  # 2×N ve M×N çapraz tablo aynı hesap fonksiyonunu kullanır (power.chisq)
  p = temel_p("contingency_table_mxn", n, power, alpha)
  p$es = w
  p$df = df
  calistir(p, "ss_chisq", girdiler)
}

ss_mcnemar = function(p10=NULL, p01=NULL, n=NULL, power=NULL, alpha=NULL,
                      alternative=c("two.sided", "one.sided"),
                      hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                      margin=NULL, better=c("higher", "lower")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("p10", "p01", "n", "power", "alpha", "margin"))
  p = temel_p("mcnemar_test", n, power, alpha)
  p$p10 = p10
  p$p01 = p01
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    # etki büyüklüğünü çekirdek uyumsuz oranlardan hesaplar (mcnemar_es)
    p$alt = alternative
  }
  calistir(p, "ss_mcnemar", girdiler)
}

ss_k_props = function(es=NULL, groups=3, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("es", "groups", "n", "power", "alpha"))
  p = temel_p("multiple_independent_proportions", n, power, alpha)
  p$es = es
  p$groups = groups
  calistir(p, "ss_k_props", girdiler)
}

ss_cochran_q = function(w=NULL, groups=3, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("w", "groups", "n", "power", "alpha"))
  p = temel_p("cochranq", n, power, alpha)
  p$es = w
  p$groups = groups
  calistir(p, "ss_cochran_q", girdiler)
}

# ---------------------------------------------------------------------------
# Tanı testleri
# ---------------------------------------------------------------------------

ss_auc = function(auc=NULL, auc0=0.5, ratio=1, n=NULL, power=NULL, alpha=0.05,
                  alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("auc", "auc0", "ratio", "n", "power", "alpha"))
  p = temel_p("aucroc", n, power, alpha)
  p$two_auc = FALSE
  p$es = auc
  p$auc0 = auc0
  p$ratio = ratio
  p$alt = alternative
  calistir(p, "ss_auc", girdiler)
}

ss_two_aucs = function(auc1=NULL, auc2=NULL, r_pos=0, r_neg=0, ratio=1, n=NULL, power=NULL, alpha=NULL,
                       alternative=c("two.sided", "one.sided"),
                       hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                       margin=NULL){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("auc1", "auc2", "r_pos", "r_neg", "ratio", "n", "power", "alpha", "margin"))
  p = temel_p("aucroc", n, power, alpha)
  p$two_auc = TRUE
  p$auc2 = auc2
  p$r_pos = r_pos
  p$r_neg = r_neg
  p$ratio = ratio
  if(marj_mi(hypothesis)){
    p$hipotez = unname(hipotez_ic[hypothesis])
    p$auc_yeni = auc1
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = auc1
    p$alt = alternative
  }
  calistir(p, "ss_two_aucs", girdiler)
}

# Duyarlılık ve seçicilik: eşitlikte H0 değeri, marj tasarımında referans değer
tani_p = function(tip, deger, deger0, n, power, alpha, alternative, hypothesis, margin){
  p = temel_p(tip, n, power, alpha)
  if(marj_mi(hypothesis)){
    p$hipotez = unname(hipotez_ic[hypothesis])
    p$oran_yeni = deger
    p$oran_ref = deger0
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = deger
    p$p0 = deger0
    p$alt = alternative
  }
  p
}

ss_sensitivity = function(se=NULL, se0=NULL, n=NULL, power=NULL, alpha=NULL,
                          alternative=c("two.sided", "one.sided"),
                          hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                          margin=NULL){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("se", "se0", "n", "power", "alpha", "margin"))
  p = tani_p("sens", se, se0, n, power, alpha, alternative, hypothesis, margin)
  calistir(p, "ss_sensitivity", girdiler)
}

ss_specificity = function(sp=NULL, sp0=NULL, n=NULL, power=NULL, alpha=NULL,
                          alternative=c("two.sided", "one.sided"),
                          hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                          margin=NULL){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("sp", "sp0", "n", "power", "alpha", "margin"))
  p = tani_p("spec", sp, sp0, n, power, alpha, alternative, hypothesis, margin)
  calistir(p, "ss_specificity", girdiler)
}

# ---------------------------------------------------------------------------
# Korelasyon
# ---------------------------------------------------------------------------

ss_two_cors = function(q=NULL, n=NULL, power=NULL, alpha=0.05, alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("q", "n", "power", "alpha"))
  p = temel_p("ind_two_pearson", n, power, alpha)
  p$es = q
  p$alt = alternative
  calistir(p, "ss_two_cors", girdiler)
}

ss_two_dep_cors = function(r12=NULL, r13=NULL, r23=0, n=NULL, power=NULL, alpha=0.05,
                           alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("r12", "r13", "r23", "n", "power", "alpha"))
  p = temel_p("dep_two_pearson", n, power, alpha)
  p$es = r12
  p$r13 = r13
  p$r23 = r23
  p$alt = alternative
  calistir(p, "ss_two_dep_cors", girdiler)
}

ss_point_biserial = function(r=NULL, n=NULL, power=NULL, alpha=0.05, alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("r", "n", "power", "alpha"))
  p = temel_p("point_biserial", n, power, alpha)
  p$es = r
  p$alt = alternative
  calistir(p, "ss_point_biserial", girdiler)
}

ss_one_cor = function(rho=NULL, rho0=0, n=NULL, power=NULL, alpha=0.05,
                      alternative=c("two.sided", "one.sided"), method=c("exact", "fisher")){
  alternative = match.arg(alternative)
  method = match.arg(method)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("rho", "rho0", "n", "power", "alpha"))
  p = temel_p("one_pearson", n, power, alpha)
  p$es = rho
  p$rho0 = rho0
  p$hesap_yontemi = if(method == "exact") "kesin" else "fisher"
  p$alt = alternative
  calistir(p, "ss_one_cor", girdiler)
}

# ---------------------------------------------------------------------------
# Değerlendiriciler arası uyum: n kişi (birim) sayısıdır
# ---------------------------------------------------------------------------

ss_kappa = function(kappa1=NULL, kappa0=0.4, probs=c(0.5, 0.5), raters=2, n=NULL, power=NULL, alpha=0.05,
                    alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("kappa1", "kappa0", "raters", "n", "power", "alpha"))
  # probs: bütün kategorilerin olasılıkları (2 ile 5 kategori), toplamı 1
  if(!is.numeric(probs) || !(length(probs) %in% 2:5) || any(!is.finite(probs)) || any(probs <= 0)){
    stop("'probs' must give positive probabilities of 2 to 5 categories", call.=FALSE)
  }
  if(abs(sum(probs) - 1) > 1e-8) stop("'probs' must sum to 1", call.=FALSE)
  if(!(raters %in% 2:6)) stop("'raters' must be a whole number from 2 to 6", call.=FALSE)
  p = temel_p("kappa_uyum", n, power, alpha)
  p$es = kappa1
  p$alt = alternative
  p$kappa0 = kappa0
  p$degerlendirici = raters
  p$kat_sayisi = length(probs)
  # çekirdek son kategoriyi 1 - toplam olarak hesaplar: ilk K - 1 olasılık gönderilir
  for(i in 1:(length(probs) - 1)) p[[paste0("kat_p", i)]] = probs[i]
  calistir(p, "ss_kappa", girdiler)
}

kappa_agirlik_ic = c(quadratic="kare", linear="dogrusal")

ss_weighted_kappa = function(kappa1=NULL, kappa0=0.4, probs=NULL, n=NULL, power=NULL, alpha=0.05,
                             weights=c("quadratic", "linear"), alternative=c("two.sided", "one.sided")){
  weights = match.arg(weights)
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("kappa1", "kappa0", "n", "power", "alpha"))
  # probs: bütün sıralı kategorilerin olasılıkları (3 ile 5 kategori), toplamı 1
  if(!is.numeric(probs) || !(length(probs) %in% 3:5) || any(!is.finite(probs)) || any(probs <= 0)){
    stop("'probs' must give positive probabilities of 3 to 5 ordered categories", call.=FALSE)
  }
  if(abs(sum(probs) - 1) > 1e-8) stop("'probs' must sum to 1", call.=FALSE)
  p = temel_p("agirlikli_kappa", n, power, alpha)
  p$es = kappa1
  p$alt = alternative
  p$kappa0 = kappa0
  p$agirlik_turu = unname(kappa_agirlik_ic[weights])
  p$kat_sayisi = length(probs)
  # çekirdek son kategoriyi 1 - toplam olarak hesaplar: ilk K - 1 olasılık gönderilir
  for(i in 1:(length(probs) - 1)) p[[paste0("kat_p", i)]] = probs[i]
  calistir(p, "ss_weighted_kappa", girdiler)
}

icc_model_ic = c(oneway="tek_yonlu", consistency="tutarlilik")

ss_icc = function(icc1=NULL, icc0=0.5, raters=2, n=NULL, power=NULL, alpha=0.05,
                  model=c("oneway", "consistency"), alternative=c("two.sided", "one.sided")){
  model = match.arg(model)
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("icc1", "icc0", "raters", "n", "power", "alpha"))
  if(raters < 2 || raters > 50 || raters != round(raters)) stop("'raters' must be a whole number from 2 to 50", call.=FALSE)
  p = temel_p("icc_uyum", n, power, alpha)
  p$es = icc1
  p$alt = alternative
  p$icc0 = icc0
  p$degerlendirici = raters
  p$icc_model = unname(icc_model_ic[model])
  calistir(p, "ss_icc", girdiler)
}

ss_bland_altman = function(delta=NULL, sd=NULL, mean_diff=0, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("delta", "sd", "mean_diff", "n", "power", "alpha"))
  p = temel_p("bland_altman", n, power, alpha)
  p$es = delta
  p$ba_ort = mean_diff
  p$ba_sd = sd
  calistir(p, "ss_bland_altman", girdiler)
}

# ---------------------------------------------------------------------------
# Ölçek geliştirme (psikometri)
# ---------------------------------------------------------------------------

ss_cronbach = function(cronbach1=NULL, cronbach0=0.7, items=NULL, n=NULL, power=NULL, alpha=0.05,
                       alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("cronbach1", "cronbach0", "items", "n", "power", "alpha"))
  p = temel_p("cronbach_alfa", n, power, alpha)
  p$es = cronbach1
  p$alt = alternative
  p$cronbach0 = cronbach0
  p$madde_sayisi = items
  calistir(p, "ss_cronbach", girdiler)
}

ss_cfa = function(rmsea1=NULL, rmsea0=0.05, items=NULL, factors=1, df=NULL, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("rmsea1", "rmsea0", "items", "factors", "df", "n", "power", "alpha"))
  p = temel_p("dfa_rmsea", n, power, alpha)
  p$es = rmsea1
  p$rmsea0 = rmsea0
  p$madde_sayisi = items
  # df verilirse factors kullanılmaz
  if(is.null(df)){
    p$sd_yontemi = "model"
    p$dfa_faktor = factors
  }else{
    p$sd_yontemi = "elle"
    p$dfa_sd = df
  }
  calistir(p, "ss_cfa", girdiler)
}

# ---------------------------------------------------------------------------
# Regresyon
# ---------------------------------------------------------------------------

ss_linreg = function(f2=NULL, predictors=1, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f2", "predictors", "n", "power", "alpha"))
  p = temel_p("lin_reg", n, power, alpha)
  p$es = f2
  p$lin_k = predictors
  calistir(p, "ss_linreg", girdiler)
}

ss_linreg_r2change = function(f2=NULL, predictors=3, tested=1, n=NULL, power=NULL, alpha=0.05){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("f2", "predictors", "tested", "n", "power", "alpha"))
  p = temel_p("lin_reg_artis", n, power, alpha)
  p$es = f2
  p$lin_k = predictors
  p$lin_test = tested
  calistir(p, "ss_linreg_r2change", girdiler)
}

# Lojistik ve Poisson regresyonda X tahminleyicisinin dağılımı ve parametreleri
x_dagilim_ic = c(binomial="binom", exponential="ustel", lognormal="lognormal",
                 normal="normal", poisson="poisson", uniform="duzgun")
x_alanlari = function(p, x_dist, x_prob, x_lambda, x_mean, x_sd, x_min, x_max){
  p$x_dagilim = unname(x_dagilim_ic[x_dist])
  if(x_dist == "binomial") p$x_oran = x_prob
  if(x_dist %in% c("exponential", "poisson")) p$x_lambda = x_lambda
  if(x_dist %in% c("lognormal", "normal")){
    p$x_ort = x_mean
    p$x_sd = x_sd
  }
  if(x_dist == "uniform"){
    p$x_alt = x_min
    p$x_ust = x_max
  }
  p
}

ss_logistic = function(or=NULL, p0=NULL, r2_other=0, n=NULL, power=NULL, alpha=0.05,
                       alternative=c("two.sided", "one.sided"), method=c("demidenko", "h0h1", "hsieh"),
                       x_dist=c("normal", "binomial", "exponential", "lognormal", "poisson", "uniform"),
                       x_prob=0.5, x_lambda=1, x_mean=0, x_sd=1, x_min=0, x_max=1){
  alternative = match.arg(alternative)
  method = match.arg(method)
  x_dist = match.arg(x_dist)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("or", "p0", "r2_other", "n", "power", "alpha", "x_prob", "x_lambda", "x_mean", "x_sd", "x_min", "x_max"))
  p = temel_p("log_reg", n, power, alpha)
  p$es = or
  p$P0 = p0
  p$R2 = r2_other
  p$hesap_yontemi = method
  p$alt = alternative
  p = x_alanlari(p, x_dist, x_prob, x_lambda, x_mean, x_sd, x_min, x_max)
  calistir(p, "ss_logistic", girdiler)
}

ss_poisson = function(rr=NULL, base_rate=1, exposure=1, r2_other=0, n=NULL, power=NULL, alpha=0.05,
                      alternative=c("two.sided", "one.sided"), method=c("demidenko", "signorini"),
                      x_dist=c("binomial", "exponential", "lognormal", "normal", "poisson", "uniform"),
                      x_prob=0.5, x_lambda=1, x_mean=0, x_sd=1, x_min=0, x_max=1){
  alternative = match.arg(alternative)
  method = match.arg(method)
  x_dist = match.arg(x_dist)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("rr", "base_rate", "exposure", "r2_other", "n", "power", "alpha", "x_prob", "x_lambda", "x_mean", "x_sd", "x_min", "x_max"))
  p = temel_p("poisson_reg", n, power, alpha)
  p$es = rr
  p$temel_hiz = base_rate
  p$maruziyet = exposure
  p$poi_r2 = r2_other
  p$hesap_yontemi = method
  p$alt = alternative
  p = x_alanlari(p, x_dist, x_prob, x_lambda, x_mean, x_sd, x_min, x_max)
  calistir(p, "ss_poisson", girdiler)
}

ss_ordinal = function(or=NULL, probs=c(0.3, 0.3, 0.2, 0.2), ratio=1, n=NULL, power=NULL, alpha=0.05,
                      alternative=c("two.sided", "one.sided")){
  alternative = match.arg(alternative)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("or", "ratio", "n", "power", "alpha"))
  # probs: bütün kategorilerin olasılıkları (3 ile 6 kategori), toplamı 1
  if(!is.numeric(probs) || !(length(probs) %in% 3:6) || any(!is.finite(probs)) || any(probs <= 0)){
    stop("'probs' must give positive probabilities of 3 to 6 categories", call.=FALSE)
  }
  if(abs(sum(probs) - 1) > 1e-8) stop("'probs' must sum to 1", call.=FALSE)
  p = temel_p("ord_logit", n, power, alpha)
  p$es = or
  p$alt = alternative
  p$tahsis = ratio
  p$ord_sayisi = length(probs)
  # çekirdek son kategoriyi 1 − toplam olarak hesaplar: ilk k − 1 olasılık gönderilir
  for(i in 1:(length(probs) - 1)) p[[paste0("ord_p", i)]] = probs[i]
  calistir(p, "ss_ordinal", girdiler)
}

ss_negbin = function(rr=NULL, base_rate=1, exposure=1, dispersion=0.5, ratio=1, n=NULL, power=NULL, alpha=NULL,
                     alternative=c("two.sided", "one.sided"),
                     hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                     margin=NULL, better=c("lower", "higher"), method=c("wald", "score")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  method = match.arg(method)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("rr", "base_rate", "exposure", "dispersion", "ratio", "n", "power", "alpha", "margin"))
  p = temel_p("nb_reg", n, power, alpha)
  p$temel_hiz = base_rate
  p$maruziyet = exposure
  p$asiri_yay = dispersion
  p$tahsis = ratio
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$rr_beklenen = rr
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = rr
    p$alt = alternative
    p$hesap_yontemi = if(method == "score") "skor" else "wald"
  }
  calistir(p, "ss_negbin", girdiler)
}

# ---------------------------------------------------------------------------
# Sağkalım
# ---------------------------------------------------------------------------

ss_logrank = function(hr=NULL, p_event_trt=NULL, p_event_ctrl=NULL, ratio=1, n=NULL, power=NULL, alpha=NULL,
                      alternative=c("two.sided", "one.sided"),
                      hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                      margin=NULL, better=c("lower", "higher")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("hr", "p_event_trt", "p_event_ctrl", "ratio", "n", "power", "alpha", "margin"))
  p = temel_p("logrank_test", n, power, alpha)
  p$pE = p_event_trt
  p$pC = p_event_ctrl
  p$k = ratio
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$hr_beklenen = hr
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = hr
    p$alt = alternative
  }
  calistir(p, "ss_logrank", girdiler)
}

ss_cox = function(hr=NULL, p_event=NULL, ratio=1, n=NULL, power=NULL, alpha=NULL,
                  alternative=c("two.sided", "one.sided"),
                  hypothesis=c("equality", "superiority", "noninferiority", "equivalence"),
                  margin=NULL, better=c("lower", "higher")){
  alternative = match.arg(alternative)
  hypothesis = match.arg(hypothesis)
  alpha = alfa_varsayilan(alpha, hypothesis)
  better = match.arg(better)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("hr", "p_event", "ratio", "n", "power", "alpha", "margin"))
  p = temel_p("cox_regression", n, power, alpha)
  p$psi = p_event
  p$k = ratio
  if(marj_mi(hypothesis)){
    p = marj_alanlari(p, hypothesis, better)
    p$hr_beklenen = hr
    p$marj = margin
  }else{
    p$hipotez = "esitlik"
    p$es = hr
    p$alt = alternative
  }
  calistir(p, "ss_cox", girdiler)
}

# ---------------------------------------------------------------------------
# Tahmin modeli planlaması (yalnız örneklem büyüklüğü)
# ---------------------------------------------------------------------------

# Beklenen model performansı: csrsquared, nagrsquared ya da cstatistic'ten biri
performans_alanlari = function(p, csrsquared, nagrsquared, cstatistic){
  verilen = 0
  if(!is.null(csrsquared)){
    p$pm_r2_turu = "cs"
    p$pm_r2 = csrsquared
    verilen = verilen + 1
  }
  if(!is.null(nagrsquared)){
    p$pm_r2_turu = "nag"
    p$pm_r2 = nagrsquared
    verilen = verilen + 1
  }
  if(!is.null(cstatistic)){
    p$pm_r2_turu = "cstat"
    p$pm_r2 = cstatistic
    verilen = verilen + 1
  }
  if(verilen != 1) stop("give exactly one of csrsquared, nagrsquared and cstatistic", call.=FALSE)
  p
}

pm_yontem_ic = c(riley="riley", peduzzi="peduzzi", vergouwe="vergouwe", collins="collins", all="hepsi")

ss_pred_dev_binary = function(parameters=NULL, prevalence=NULL, csrsquared=NULL, nagrsquared=NULL,
                              cstatistic=NULL, method=c("riley", "peduzzi", "all")){
  method = match.arg(method)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("parameters", "prevalence", "csrsquared", "nagrsquared", "cstatistic"))
  p = list(type="pm_dev_binary", goal="n", pm_yontem=unname(pm_yontem_ic[method]),
           pm_param=parameters, pm_prev=prevalence)
  if(method != "peduzzi") p = performans_alanlari(p, csrsquared, nagrsquared, cstatistic)
  calistir(p, "ss_pred_dev_binary", girdiler)
}

ss_pred_dev_continuous = function(parameters=NULL, rsquared=NULL, intercept=NULL, sd=NULL){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("parameters", "rsquared", "intercept", "sd"))
  p = list(type="pm_dev_continuous", goal="n", pm_param=parameters, pm_r2=rsquared, pm_ort=intercept, pm_sd=sd)
  calistir(p, "ss_pred_dev_continuous", girdiler)
}

ss_pred_dev_survival = function(parameters=NULL, rate=NULL, timepoint=NULL, meanfup=NULL, csrsquared=NULL,
                                nagrsquared=NULL, cstatistic=NULL, method=c("riley", "peduzzi", "all")){
  method = match.arg(method)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("parameters", "rate", "timepoint", "meanfup", "csrsquared", "nagrsquared", "cstatistic"))
  p = list(type="pm_dev_survival", goal="n", pm_yontem=unname(pm_yontem_ic[method]),
           pm_param=parameters, pm_oran=rate, pm_takip=meanfup)
  if(method != "peduzzi"){
    p$pm_zaman = timepoint
    p = performans_alanlari(p, csrsquared, nagrsquared, cstatistic)
  }
  calistir(p, "ss_pred_dev_survival", girdiler)
}

ss_pred_val_binary = function(prevalence=NULL, cstatistic=NULL, oeciwidth=0.2, csciwidth=0.2, cstatciwidth=0.1,
                              threshold=NULL, thresholdciwidth=0.1, nbciwidth=0.2,
                              method=c("riley", "vergouwe", "collins", "all")){
  method = match.arg(method)
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("prevalence", "cstatistic", "oeciwidth", "csciwidth", "cstatciwidth",
                               "threshold", "thresholdciwidth", "nbciwidth"))
  p = list(type="pm_val_binary", goal="n", pm_yontem=unname(pm_yontem_ic[method]), pm_prev=prevalence)
  if(method %in% c("riley", "all")){
    p$pm_cstat = cstatistic
    p$pm_oe_g = oeciwidth
    p$pm_egim_g = csciwidth
    p$pm_c_g = cstatciwidth
    p$pm_esik = threshold
    p$pm_esik_g = thresholdciwidth
    p$pm_nb_g = nbciwidth
  }
  calistir(p, "ss_pred_val_binary", girdiler)
}

ss_pred_val_continuous = function(rsquared=NULL, sd=NULL, r2ciwidth=0.1, citlciwidth=NULL, csciwidth=0.2){
  girdiler = as.list(environment())
  sayilari_denetle(girdiler, c("rsquared", "sd", "r2ciwidth", "citlciwidth", "csciwidth"))
  p = list(type="pm_val_continuous", goal="n", pm_r2=rsquared, pm_sd=sd, pm_r2_g=r2ciwidth,
           pm_citl_g=citlciwidth, pm_egim_g=csciwidth)
  calistir(p, "ss_pred_val_continuous", girdiler)
}

# ---------------------------------------------------------------------------
# Sonuç nesnesi üzerinde çalışan yardımcılar
# ---------------------------------------------------------------------------

# Tahmin modeli sonuçlarında eğri, dağılım, hassasiyet, düzeltme ve bütçe yoktur
pm_degil = function(x, islem){
  if(startsWith(x$test, "ss_pred_")) stop(islem, " is not available for prediction model sample sizes", call.=FALSE)
}

power_curve = function(x, vary=c("n", "power"), range=NULL){
  vary = match.arg(vary)
  pm_degil(x, "power_curve()")
  p = ic_girdi(x)
  if(vary == "n"){
    # varsayılan aralık: bulunan ya da girilen n'nin yarısından 1.5 katına (Word raporundaki gibi)
    if(is.null(range)){
      taban = x$n
      alt = max(2, round(taban * 0.5))
      range = c(alt, max(alt + 8, round(taban * 1.5)))
    }
    y_eksen = "pow_graph"
  }else{
    if(is.null(range)) range = c(0.5, 0.95)
    y_eksen = "ss_graph"
  }
  if(!is.numeric(range) || length(range) != 2 || any(!is.finite(range)) || range[1] >= range[2]){
    stop("'range' must be two increasing numbers", call.=FALSE)
  }
  if(vary == "power" && (range[1] <= 0 || range[2] >= 1)) stop("power 'range' must lie inside (0, 1)", call.=FALSE)
  e = egri_verisi(p, y_eksen, range)
  if(!is.data.frame(e)) hata_ver(e$hata, x$test)
  # x: n (gruplu testlerde toplam, diğerlerinde testin kendi n birimi) ya da güç; group: eğri etiketi
  if(vary == "n") return(data.frame(n=e$x, power=e$y, curve=e$group, stringsAsFactors=FALSE))
  data.frame(power=e$x, n=e$y, curve=e$group, stringsAsFactors=FALSE)
}

dist_data = function(x){
  pm_degil(x, "dist_data()")
  d = dagilim_verisi(ic_girdi(x))
  if(!is.null(d$hata)) hata_ver(d$hata, x$test)
  list(family=switch(d$aile, t="t", F="F", khi2="chisq", z="z", d$aile),
       df1=d$df1, df2=d$df2, ncp=d$ncp,
       ncp_source=if(identical(d$ncp_kaynak, "kuramsal")) "theoretical" else "from_power",
       two_sided=d$iki_yonlu, left_tail=d$sol_kuyruk, critical=as.numeric(d$kritik),
       alpha=d$alfa, power=d$guc, beta=d$beta, approximate=d$yaklasik, clipped=d$kirpildi,
       y_max=d$y_ust, n=d$n, x=d$x, f0=d$f0, f1=d$f1)
}

sensitivity_analysis = function(x, range=50, steps=8){
  pm_degil(x, "sensitivity_analysis()")
  sayilari_denetle(list(range=range, steps=steps), c("range", "steps"))
  if(range < 10 || range > 100 || steps < 4 || steps > 20) stop("'range' must be 10 to 100 and 'steps' 4 to 20", call.=FALSE)
  h = hassasiyet(ic_girdi(x), range, steps)
  if(!is.null(h$hata)) hata_ver(h$hata, x$test)
  tablo = h$matris
  satir_adi = "effect"
  satir_etiketleri = signif(h$es, 4)
  if(identical(h$satir, "marj")) satir_adi = "margin"
  # McNemar: satırlar p10 / p01 çiftleri (p10 + p01 sabit, fark değişir)
  if(identical(h$satir, "mcnemar")){
    satir_adi = "p10/p01"
    satir_etiketleri = paste0(h$p10, "/", h$p01)
  }
  dimnames(tablo) = list(satir_etiketleri, paste0("alpha=", h$alfa))
  names(dimnames(tablo)) = c(satir_adi, "alpha")
  list(varied=satir_adi, unit=if(identical(h$birim, "n")) "n" else "power_pct",
       table=tablo, base_row=h$temel_satir)
}

mcc_adjust = function(x, m, method=c("bonferroni", "fdr")){
  method = match.arg(method)
  pm_degil(x, "mcc_adjust()")
  m_sayi = is.numeric(m) && length(m) == 1 && is.finite(m)
  if(!m_sayi || m < 2 || m > 1000 || m != round(m)) stop("'m' must be a whole number from 2 to 1000", call.=FALSE)
  r = mcc(ic_girdi(x), m, method)
  if(!is.null(r$hata)) hata_ver(r$hata, x$test)
  list(method=r$yontem, alpha_adjusted=r$alfa_duzeltilmis, n_original=r$n_orijinal,
       n_adjusted=r$n_duzeltilmis, n_extra=r$ek_n)
}

# Uzlaşmacı güç analizi: n ve etki büyüklüğü sabit, q = beta / alpha oranından alpha ve beta
compromise_power = function(x, q=1){
  pm_degil(x, "compromise_power()")
  sayilari_denetle(list(q=q), "q")
  p = ic_girdi(x)
  if(!identical(p$goal, "power")) stop("compromise power analysis needs a fixed sample size: call the ss_ function with n, not power", call.=FALSE)
  p$goal = "uzlasmaci"
  p$q = q
  p$alpha = NULL
  p$power = NULL
  girdiler = x$inputs
  girdiler$alpha = NULL
  girdiler$q = q
  calistir(p, x$test, girdiler)
}

budget = function(x, dropout=15, cost_per_case=0){
  pm_degil(x, "budget()")
  sayilari_denetle(list(dropout=dropout, cost_per_case=cost_per_case), c("dropout", "cost_per_case"))
  if(dropout < 0 || dropout > 60) stop("'dropout' must be a percentage from 0 to 60", call.=FALSE)
  if(cost_per_case < 0) stop("'cost_per_case' must not be negative", call.=FALSE)
  r = butce(ic_girdi(x), dropout, cost_per_case)
  if(!is.null(r$hata)) hata_ver(r$hata, x$test)
  list(n_base=r$n_temel, n_adjusted=r$n_duzeltilmis, total_cost=r$toplam_maliyet)
}

# ---------------------------------------------------------------------------
# print ve plot
# ---------------------------------------------------------------------------

test_basliklari = c(
  ss_one_mean="One-sample t-test", ss_paired_means="Paired t-test", ss_two_means="Independent two-sample t-test",
  ss_mann_whitney="Mann-Whitney U test", ss_wilcoxon_signed_rank="Wilcoxon signed-rank test",
  ss_anova_oneway="One-way ANOVA", ss_anova_rm="Repeated measures ANOVA", ss_ancova="ANCOVA",
  ss_anova_factorial="Factorial ANOVA", ss_manova="One-way MANOVA", ss_one_prop="One-sample proportion test",
  ss_two_props="Two independent proportions", ss_chisq="Chi-square test (contingency table)",
  ss_mcnemar="McNemar test", ss_k_props="Several independent proportions", ss_cochran_q="Cochran Q test",
  ss_auc="Area under the ROC curve (one curve)", ss_two_aucs="Two ROC curves", ss_sensitivity="Sensitivity",
  ss_specificity="Specificity", ss_two_cors="Two independent correlations", ss_two_dep_cors="Two dependent correlations",
  ss_point_biserial="Point-biserial correlation", ss_one_cor="One correlation (Pearson)",
  ss_linreg="Linear regression", ss_linreg_r2change="Linear regression, R-squared change",
  ss_logistic="Logistic regression", ss_poisson="Poisson regression", ss_ordinal="Ordinal logistic regression (two groups)",
  ss_negbin="Negative binomial regression (two groups)", ss_logrank="Log-rank test", ss_cox="Cox regression",
  ss_kappa="Kappa coefficient (interrater agreement)", ss_weighted_kappa="Weighted kappa (interrater agreement)", ss_icc="Intraclass correlation coefficient (ICC)",
  ss_bland_altman="Bland-Altman limits of agreement",
  ss_cronbach="Cronbach's alpha", ss_cfa="Confirmatory factor analysis, RMSEA-based test of model fit",
  ss_pred_dev_binary="Prediction model development, binary outcome",
  ss_pred_dev_continuous="Prediction model development, continuous outcome",
  ss_pred_dev_survival="Prediction model development, survival outcome",
  ss_pred_val_binary="Prediction model validation, binary outcome",
  ss_pred_val_continuous="Prediction model validation, continuous outcome")

print.wsspas = function(x, ...){
  cat(test_basliklari[[x$test]], "\n", sep="")
  girdi = x$inputs
  ayar = character(0)
  if(!is.null(girdi$hypothesis)) ayar = c(ayar, paste0("hypothesis: ", girdi$hypothesis))
  if(!is.null(girdi$alternative) && identical(girdi$hypothesis, "equality")) ayar = c(ayar, paste0("alternative: ", girdi$alternative))
  if(!is.null(girdi$alternative) && is.null(girdi$hypothesis)) ayar = c(ayar, paste0("alternative: ", girdi$alternative))
  if(!is.null(girdi$alpha)) ayar = c(ayar, paste0("alpha = ", girdi$alpha))
  if(!is.null(girdi$q)) ayar = c(ayar, paste0("q = beta/alpha = ", girdi$q))
  if(length(ayar) > 0) cat("  ", paste(ayar, collapse=", "), "\n", sep="")
  cat("  computed: ", x$solved_for, "\n", sep="")
  # iki grupta n grup 1'in örneklemidir
  etiketler = c(n="n", n2="n2", n_pos="n_pos", n_neg="n_neg", n_treatment="n_treatment", n_control="n_control",
                n_total="n_total", events="events", alpha="alpha", beta="beta", power="power", critical="critical",
                df="df", effect_size="effect_size", f_adjusted="f_adjusted",
                min_effect_lower="min_effect_lower", min_effect="min_effect", binding_criterion="binding_criterion")
  if(!is.null(x$n2)) etiketler["n"] = "n1"
  for(ad in names(etiketler)){
    deger = x[[ad]]
    if(is.null(deger) || (length(deger) == 1 && is.na(deger))) next
    cat("  ", etiketler[[ad]], " = ", format(deger), "\n", sep="")
  }
  if(is.data.frame(x$criteria)){
    cat("  criteria:\n")
    print(x$criteria, row.names=FALSE)
  }
  if(!is.null(x$message)) cat(strwrap(paste0("Note: ", x$message), width=80, indent=2, exdent=4), sep="\n")
  invisible(x)
}

plot.wsspas = function(x, ...){
  d = dist_data(x)
  kr = d$critical
  y_ust = d$y_max * 1.1
  graphics::plot(d$x, d$f0, type="n", ylim=c(0, y_ust), xlab=paste0(d$family, " statistic"), ylab="density",
                 main=paste0(test_basliklari[[x$test]], ": power = ", round(d$power, 3)), ...)
  # kritik bölge: iki yönlüde iki kuyruk, tek yönlüde üst (negatif yönde alt) kuyruk
  if(d$two_sided){
    kritik = d$x <= -max(kr) | d$x >= max(kr)
  }else if(d$left_tail){
    kritik = d$x <= max(kr)
  }else{
    kritik = d$x >= max(kr)
  }
  # güç: H1 yoğunluğunun kritik bölgedeki alanı, alfa: H0 yoğunluğunun kritik bölgedeki alanı
  guc_rengi = grDevices::adjustcolor("steelblue", alpha.f=0.35)
  alfa_rengi = grDevices::adjustcolor("firebrick", alpha.f=0.45)
  parcalar = split(seq_along(d$x), cumsum(c(1, diff(kritik) != 0)))
  for(i in parcalar){
    if(!kritik[i[1]]) next
    graphics::polygon(c(d$x[i[1]], d$x[i], d$x[i[length(i)]]), c(0, d$f1[i], 0), col=guc_rengi, border=NA)
    graphics::polygon(c(d$x[i[1]], d$x[i], d$x[i[length(i)]]), c(0, d$f0[i], 0), col=alfa_rengi, border=NA)
  }
  graphics::lines(d$x, d$f0, lwd=2, col="grey30")
  graphics::lines(d$x, d$f1, lwd=2, col="steelblue")
  graphics::abline(v=kr, lty=2, col="grey40")
  graphics::legend("topright", bty="n",
                   legend=c("H0", "H1", paste0("power = ", round(d$power, 3)), paste0("alpha = ", d$alpha)),
                   col=c("grey30", "steelblue", guc_rengi, alfa_rengi), lwd=c(2, 2, 8, 8))
  invisible(d)
}
