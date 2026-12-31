# ============================================================================
# WSSPAS hesap çekirdeği
# Shiny'den bağımsızdır. Girdi ve çıktılar düz listelerdir.
# wsspas paketinin parçasıdır (paket/R). Paket kurulup yüklenince power.R, tahmin_modeli.R ve
# dagilim.R ile aynı ad alanında çalışır; yükleme sırası önemli değildir.
#
# Girdi listesi (p) alanları:
#   type     test türü (24 türden biri)          goal    "n" (örneklem) ya da "power" (güç)
#   es       etki büyüklüğü                       alpha   anlamlılık düzeyi
#   alt      "two.sided" / "one.sided"            power   hedef güç (goal="n" iken)
#   n        verilen örneklem (goal="power" iken)
#            genel hipotez testlerinde grup başına, logrank/cox'ta toplam,
#            aucroc'ta pozitif grup, ind_two_pearson'da grup başına
#   groups   grup sayısı (ANOVA, çoklu oran, Cochran Q, MANOVA)
#   df       serbestlik derecesi (2xn çapraz tablo)
#   p10,p01  McNemar uyumsuz oranlar              dist    MWW üst dağılım
#   pE,pC,k  logrank                              psi,k   cox
#   auc0, auc2, two_auc, ratio, r_pos, r_neg      aucroc
#   manova_p, lin_k, P0, R2, r13, r23, p0  ilgili testler
#   kappa0, degerlendirici, kat_sayisi, kat_p1..kat_p4  kappa_uyum
#   kappa0, agirlik_turu, kat_sayisi, kat_p1..kat_p4    agirlikli_kappa
#   icc0, degerlendirici, icc_model        icc_uyum
#   ba_ort, ba_sd (es = kabul edilebilir en büyük fark)  bland_altman
#   cronbach0, madde_sayisi (es = beklenen alfa)         cronbach_alfa
#   rmsea0, madde_sayisi, sd_yontemi, dfa_faktor, dfa_sd (es = H1 altındaki RMSEA)  dfa_rmsea
# ============================================================================

ozel_tipler = c("logrank_test","cox_regression","aucroc","manova_one_way","lin_reg","log_reg","poisson_reg","lin_reg_artis","ord_logit","nb_reg",
                "ind_two_pearson","dep_two_pearson","point_biserial","one_pearson","sens","spec","kappa_uyum","agirlikli_kappa","icc_uyum","bland_altman",
                "cronbach_alfa","dfa_rmsea")

# yukarı yuvarlanan türler: genel hipotez testleri + logrank + cox
yuvarlanmayan_tipler = c("aucroc","manova_one_way","lin_reg","log_reg","poisson_reg","lin_reg_artis","ord_logit","nb_reg",
                         "ind_two_pearson","dep_two_pearson","point_biserial","one_pearson","sens","spec","kappa_uyum","agirlikli_kappa","icc_uyum","bland_altman",
                "cronbach_alfa","dfa_rmsea")

varsayilanlari_doldur = function(p){
  if(is.null(p$alpha)) p$alpha = 0.05
  if(is.null(p$alt)) p$alt = "two.sided"
  if(is.null(p$power)) p$power = 0.8
  if(is.null(p$effect_type)) p$effect_type = "wthn_effect"
  if(is.null(p$cov_sayisi)) p$cov_sayisi = 1
  if(is.null(p$lin_test)) p$lin_test = 1
  if(is.null(p$tahsis)) p$tahsis = 1
  if(is.null(p$asiri_yay)) p$asiri_yay = 0.5
  if(is.null(p$ord_sayisi)) p$ord_sayisi = 4
  if(is.null(p$ord_p1)) p$ord_p1 = 0.3
  if(is.null(p$ord_p2)) p$ord_p2 = 0.3
  if(is.null(p$ord_p3)) p$ord_p3 = 0.2
  if(is.null(p$ord_p4)) p$ord_p4 = 0.1
  if(is.null(p$ord_p5)) p$ord_p5 = 0.05
  if(is.null(p$temel_hiz)) p$temel_hiz = 1
  if(is.null(p$maruziyet)) p$maruziyet = 1
  if(is.null(p$poi_r2)) p$poi_r2 = 0
  if(is.null(p$hesap_yontemi)) p$hesap_yontemi = if(identical(p$type, "one_pearson")) "kesin" else "demidenko"
  if(is.null(p$rho0)) p$rho0 = 0
  if(is.null(p$kappa0)) p$kappa0 = 0.4
  if(is.null(p$icc0)) p$icc0 = 0.5
  if(is.null(p$degerlendirici)) p$degerlendirici = 2
  if(is.null(p$agirlik_turu)) p$agirlik_turu = "kare"
  if(is.null(p$kat_sayisi)) p$kat_sayisi = if(identical(p$type, "agirlikli_kappa")) 3 else 2
  if(is.null(p$kat_p1)) p$kat_p1 = 0.5
  if(is.null(p$icc_model)) p$icc_model = "tek_yonlu"
  if(is.null(p$ba_ort)) p$ba_ort = 0
  if(is.null(p$cronbach0)) p$cronbach0 = 0.7
  if(is.null(p$rmsea0)) p$rmsea0 = 0.05
  if(is.null(p$sd_yontemi)) p$sd_yontemi = "model"
  if(is.null(p$dfa_faktor)) p$dfa_faktor = 1
  if(is.null(p$x_dagilim)) p$x_dagilim = "binom"
  if(is.null(p$x_oran)) p$x_oran = 0.5
  if(is.null(p$x_lambda)) p$x_lambda = 1
  if(is.null(p$x_ort)) p$x_ort = 0
  if(is.null(p$x_sd)) p$x_sd = 1
  if(is.null(p$x_alt)) p$x_alt = 0
  if(is.null(p$x_ust)) p$x_ust = 1
  if(is.null(p$cov_r2)) p$cov_r2 = 0.25
  if(is.null(p$olcum_sayisi)) p$olcum_sayisi = 3
  if(is.null(p$cor_meas)) p$cor_meas = 0.5
  if(is.null(p$epsilon)) p$epsilon = 1
  if(is.null(p$faktor_sayisi)) p$faktor_sayisi = 2
  if(is.null(p$a_duzey)) p$a_duzey = 2
  if(is.null(p$b_duzey)) p$b_duzey = 3
  if(is.null(p$c_duzey)) p$c_duzey = 2
  if(is.null(p$faktor_etki)) p$faktor_etki = "A"
  if(is.null(p$groups)){
    # MANOVA: grup sayısı verilmezse k=2 (eski sürümlerde sabit k=2 idi)
    p$groups = 3
    if(identical(p$type, "manova_one_way")) p$groups = 2
    if(identical(p$type, "repeated_anova")) p$groups = 2
  }
  if(is.null(p$k)) p$k = 1
  if(is.null(p$dist)) p$dist = "Normal"
  if(is.null(p$auc0)) p$auc0 = 0.5
  if(is.null(p$two_auc)) p$two_auc = FALSE
  if(is.null(p$ratio)) p$ratio = 1
  if(is.null(p$r_pos)) p$r_pos = 0
  if(is.null(p$r_neg)) p$r_neg = 0
  if(is.null(p$manova_p)) p$manova_p = 2
  if(is.null(p$lin_k)) p$lin_k = 1
  if(is.null(p$R2)) p$R2 = 0
  if(is.null(p$r23)) p$r23 = 0
  if(is.null(p$p0)) p$p0 = 0.7
  if(is.null(p$hipotez)) p$hipotez = "esitlik"
  # sağkalımda olay çoğunlukla istenmeyen bir sonuçtur: düşük HR lehte
  if(is.null(p$yuksek_iyi)){
    p$yuksek_iyi = "yuksek"
    if(isTRUE(p$type %in% c("logrank_test", "cox_regression", "nb_reg"))) p$yuksek_iyi = "dusuk"
  }
  # Üstünlük / aşağı kalmama / eşdeğerlik: fark, marj ve SD ham birimde girilir;
  # çekirdek SD birimine çevrilmiş değerlerle çalışır:
  #   es     = işaret x fark / SD (işaret: düşük değer iyiyse -1; böylece es > 0 her zaman lehte)
  #   marj_d = marj / SD
  #   marj_olcek = SD (sonuçlar ham birime marj_olcek ile çevrilir)
  # Oranlarda (oran farkı ölçeği) büyüklükler ham orandır, marj_olcek = 1:
  #   düşük değer iyiyse oranlar 1 - p'ye çevrilir (fark işaret değiştirir, varyans aynı kalır)
  #   es = q_yeni - q_ref, marj_d = marj, marj_ref = q_ref (güç işlevlerine referans oran olarak gider)
  # t testlerinde log ölçeği (olcek = "oran"): geometrik ortalama oranı (gmr), CV ve oran marjı M > 1
  #   log ölçekte SD = sqrt(log(1 + CV^2)); bağımlı testte CV birey içi CV'dir, farkların SD'si sqrt(2) katıdır
  #   es = işaret x log(gmr) / SD_log, marj_d = log(M) / SD_log, marj_olcek = SD_log
  if(is.null(p$olcek)) p$olcek = "fark"
  if(marj_uygula(p) && marj_aile(p) == "t" && p$olcek == "oran" && is.numeric(p$gmr) && is.numeric(p$cv) && is.numeric(p$marj) && p$gmr > 0 && p$cv > 0 && p$marj > 1){
    isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
    sd_log = sqrt(log(1 + p$cv^2))
    if(p$type == "num_paired_t_test") sd_log = sqrt(2) * sd_log
    p$es = isaret * log(p$gmr) / sd_log
    p$marj_d = log(p$marj) / sd_log
    p$marj_olcek = sd_log
  }
  if(marj_uygula(p) && marj_aile(p) == "t" && p$olcek == "fark" && is.numeric(p$fark) && is.numeric(p$std_sapma) && is.numeric(p$marj) && p$std_sapma > 0){
    isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
    sd_etkin = p$std_sapma
    # ANCOVA (iki grup): kovaryat düzeltmesi SD'yi sqrt(1 - R2) kadar küçültür, kovaryat sayısı kadar sd düşer
    if(p$type == "ancova" && is.numeric(p$cov_r2) && p$cov_r2 >= 0 && p$cov_r2 < 1){
      sd_etkin = p$std_sapma * sqrt(1 - p$cov_r2)
      p$tahsis = 1
      p$marj_df_eksi = p$cov_sayisi
    }
    p$es = isaret * p$fark / sd_etkin
    p$marj_d = p$marj / sd_etkin
    p$marj_olcek = sd_etkin
  }
  # Bağımsız iki oranda RR ya da OR ölçeği (olcek = "rr" / "or"): oranlar çevrilmez, log ölçekte çalışılır
  #   es = işaret x log(gerçek RR ya da OR), marj_d = log(M), M > 1, marj_ref = referans oran (ham)
  if(marj_uygula(p) && marj_aile(p) == "oran" && p$olcek %in% c("rr", "or") && is.numeric(p$oran_yeni) && is.numeric(p$oran_ref) && is.numeric(p$marj) &&
     p$oran_yeni > 0 && p$oran_yeni < 1 && p$oran_ref > 0 && p$oran_ref < 1 && p$marj > 1){
    isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
    if(p$olcek == "rr"){
      gercek = p$oran_yeni / p$oran_ref
    }else{
      gercek = (p$oran_yeni / (1 - p$oran_yeni)) / (p$oran_ref / (1 - p$oran_ref))
    }
    p$es = isaret * log(gercek)
    p$marj_d = log(p$marj)
    p$marj_ref = p$oran_ref
    p$marj_olcek = 1
    p$marj_oranli = p$olcek
  }
  if(marj_uygula(p) && marj_aile(p) == "oran" && p$olcek == "fark" && is.numeric(p$oran_yeni) && is.numeric(p$oran_ref) && is.numeric(p$marj)){
    q_yeni = p$oran_yeni
    q_ref = p$oran_ref
    if(identical(p$yuksek_iyi, "dusuk")){
      q_yeni = 1 - q_yeni
      q_ref = 1 - q_ref
    }
    p$es = q_yeni - q_ref
    p$marj_d = p$marj
    p$marj_ref = q_ref
    p$marj_olcek = 1
  }
  # İki ROC eğrisi: AUC farkı, yüksek AUC lehte; marj AUC farkı (0-1)
  if(marj_uygula(p) && marj_aile(p) == "auc" && is.numeric(p$auc_yeni) && is.numeric(p$auc2) && is.numeric(p$marj)){
    p$es = p$auc_yeni - p$auc2
    p$marj_d = p$marj
    p$marj_olcek = 1
    p$marj_auc = list(ref=p$auc2, r_pos=p$r_pos, r_neg=p$r_neg, oran=p$ratio)
  }
  # Negatif binom (iki grup): log(RR) ölçeği, lehte yön pozitif; marj M > 1
  if(marj_uygula(p) && marj_aile(p) == "nb" && is.numeric(p$rr_beklenen) && is.numeric(p$marj) && p$rr_beklenen > 0 && p$marj > 1){
    isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
    p$es = isaret * log(p$rr_beklenen)
    p$marj_d = log(p$marj)
    p$marj_olcek = 1
    p$marj_nb = list(hiz0=p$temel_hiz, maruziyet=p$maruziyet, k=p$asiri_yay, r=p$tahsis, dusuk=identical(p$yuksek_iyi, "dusuk"))
  }
  # McNemar (eşleştirilmiş oranlar): p10 yeni olumlu / referans olumsuz, p01 tersi; fark = p10 - p01
  #   düşük değer iyiyse p10 ile p01 yer değiştirir (fark işaret değiştirir)
  #   es = fark (lehte pozitif), marj_d = marj, marj_uyumsuz = p10 + p01, marj_olcek = 1
  if(marj_uygula(p) && marj_aile(p) == "eslesik" && is.numeric(p$p10) && is.numeric(p$p01) && is.numeric(p$marj)){
    q10 = p$p10
    q01 = p$p01
    if(identical(p$yuksek_iyi, "dusuk")){
      q10 = p$p01
      q01 = p$p10
    }
    p$es = q10 - q01
    p$marj_d = p$marj
    p$marj_uyumsuz = q10 + q01
    p$marj_olcek = 1
  }
  # Sağkalımda (tehlike oranı) büyüklükler log(HR) ölçeğindedir, lehte yön pozitif:
  #   es = ±log(HR) (olay istenmiyorsa -log(HR)), marj_d = log(M), M > 1
  #   marj_olay = beklenen olay oranı (log-rank: (k pE + pC) / (k + 1), Cox: psi)
  if(marj_uygula(p) && marj_aile(p) == "hr" && is.numeric(p$hr_beklenen) && is.numeric(p$marj) && p$hr_beklenen > 0 && p$marj > 1){
    isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
    p$es = isaret * log(p$hr_beklenen)
    p$marj_d = log(p$marj)
    p$marj_olcek = 1
    if(p$type == "logrank_test" && is.numeric(p$pE) && is.numeric(p$pC)){
      p$marj_olay = (p$k * p$pE + p$pC) / (p$k + 1)
    }
    if(p$type == "cox_regression" && is.numeric(p$psi)){
      p$marj_olay = p$psi
    }
  }
  # McNemar eşitlik: etki büyüklüğü verilmemişse uyumsuz oranlardan hesaplanır
  # (etki_hesaplayici.R, mcnemar_es). Oranlar geçersizse es boş kalır, girdi_hatasi bildirir.
  if(identical(p$type, "mcnemar_test") && identical(p$hipotez, "esitlik") && is.null(p$es)){
    p$es = mcnemar_es(p$p10, p$p01)
  }
  p
}

# Üstünlük, aşağı kalmama ve eşdeğerlik tasarımlarının desteklendiği testler
marj_tipleri = c("one_sample_t_test", "num_paired_t_test", "num_independent_t_test",
                 "one_sample_proportion_test", "two_sample_independent_proportion_test",
                 "logrank_test", "cox_regression", "mcnemar_test", "sens", "spec", "nb_reg", "ancova", "aucroc")
marj_hipotezleri = c("ustunluk", "esit_olmayan_ustunluk", "esdegerlik")
marj_uygula = function(p){
  isTRUE(p$type %in% marj_tipleri) && isTRUE(p$hipotez %in% marj_hipotezleri)
}
marj_tasarim = function(p){
  if(p$type %in% c("num_independent_t_test", "two_sample_independent_proportion_test", "ancova")) return("iki")
  "tek"
}
# ANCOVA'da serbestlik derecesinden düşülecek kovaryat sayısı (diğer testlerde 0)
marj_df_eksi = function(p){
  if(is.null(p$marj_df_eksi)) return(0)
  p$marj_df_eksi
}

# Marj log ölçekte mi (M > 1, sonuçlar oran olarak): sağkalım ve t testlerinde oran ölçeği
marj_logolcek = function(p){
  if(marj_aile(p) %in% c("hr", "nb")) return(TRUE)
  if(marj_aile(p) == "oran" && isTRUE(p$olcek %in% c("rr", "or"))) return(TRUE)
  marj_aile(p) == "t" && identical(p$olcek, "oran")
}

# "t": ortalamalar (SD birimi), "oran": oran farkı, "hr": tehlike oranı (log ölçek)
marj_aile = function(p){
  # duyarlılık ve seçicilik: hasta (ya da sağlıklı) grubunda tek oran
  if(p$type %in% c("one_sample_proportion_test", "two_sample_independent_proportion_test", "sens", "spec")) return("oran")
  if(p$type %in% c("logrank_test", "cox_regression")) return("hr")
  if(p$type == "mcnemar_test") return("eslesik")
  if(p$type == "nb_reg") return("nb")
  if(p$type == "aucroc") return("auc")
  "t"
}

# Shiny'deki weight$nog karşılığı: toplam örneklem = grup_sayisi * grup başına n
grup_sayisi = function(p){
  # DEĞİŞİKLİK (taban çizgisine göre): bağımsız iki oran testi eklendi.
  # power.2p.test2'deki n grup başınadır (Cohen h=0.3, güç 0.8 -> 175/grup, pwr.2p.test ile aynı);
  # Shiny'de bu test için çarpan 1 olduğundan toplam örneklem yarı değerde gösteriliyordu.
  if(p$type %in% c("num_independent_t_test","MWW_test","two_sample_independent_proportion_test")) return(2)
  if(p$type %in% c("independent_one_way_anova","multiple_independent_proportions","repeated_anova","ancova")) return(p$groups)
  if(p$type == "factorial_anova") return(faktoriyel_duzen(p)$hucre)
  1
}

# Çok faktörlü ANOVA: hücre sayısı ve test edilen etkinin serbestlik derecesi
# faktor_etki: "A", "B", "C" (ana etkiler), "AB", "AC", "BC", "ABC" (etkileşimler)
faktoriyel_duzen = function(p){
  duzeyler = c(A=p$a_duzey, B=p$b_duzey)
  if(p$faktor_sayisi == 3) duzeyler = c(duzeyler, C=p$c_duzey)
  harfler = strsplit(p$faktor_etki, "")[[1]]
  df1 = 1
  for(h in harfler) df1 = df1 * (duzeyler[[h]] - 1)
  list(hucre=prod(duzeyler), df1=df1)
}

faktoriyel_etkiler = function(faktor_sayisi){
  if(faktor_sayisi == 3) return(c("A","B","C","AB","AC","BC","ABC"))
  c("A","B","AB")
}

# ----------------------------------------------------------------------------
# Girdi denetimi: sorun yoksa NULL, varsa hata kodu döner
# ----------------------------------------------------------------------------
# Poisson regresyonda X dagiliminin parametreleri
poisson_x_par = function(p){
  aile = p$x_dagilim
  if(aile == "binom") return(p$x_oran)
  if(aile %in% c("ustel","poisson")) return(p$x_lambda)
  if(aile %in% c("lognormal","normal")) return(c(p$x_ort, p$x_sd))
  c(p$x_alt, p$x_ust)
}

# Sıralı lojistik regresyonda kategori olasılıkları: ilk K-1 değer girilir, sonuncusu kalandır
ord_olasiliklar = function(p){
  kat = p$ord_sayisi
  ilk = c(p$ord_p1, p$ord_p2, p$ord_p3, p$ord_p4, p$ord_p5)[1:(kat - 1)]
  c(ilk, 1 - sum(ilk))
}

girdi_hatasi = function(p){
  tip = p$type
  es = p$es
  guc_modu = (p$goal == "power")

  if(!(p$alt %in% c("two.sided","one.sided"))) return("gecersiz_girdi")
  if(p$alpha <= 0 || p$alpha >= 1) return("gecersiz_girdi")
  if(!guc_modu && (p$power <= 0 || p$power >= 1)) return("gecersiz_girdi")

  if(!is.null(p$hipotez) && !(p$hipotez %in% c("esitlik", marj_hipotezleri))) return("gecersiz_girdi")
  # Sınır karşılaştırmalarında 1e-10 pay: ondalık farklar (0.6 - 0.5 = 0.0999...) marja eşit sayılır
  if(marj_uygula(p) && marj_aile(p) == "auc"){
    if(!isTRUE(p$two_auc)) return("marj_auc_iki")
    if(!is.numeric(p$auc_yeni) || !is.numeric(p$auc2) || !is.numeric(p$marj)) return("marj_auc_eksik")
    if(!is.finite(p$auc_yeni) || !is.finite(p$auc2) || !is.finite(p$marj)) return("marj_auc_eksik")
    if(p$auc_yeni <= 0 || p$auc_yeni >= 1 || p$auc2 <= 0 || p$auc2 >= 1) return("auc_aralik")
    if(!is.numeric(p$r_pos) || !is.numeric(p$r_neg) || abs(p$r_pos) >= 1 || abs(p$r_neg) >= 1) return("gecersiz_girdi")
    if(!is.numeric(p$ratio) || p$ratio <= 0) return("gecersiz_girdi")
    if(p$marj <= 0) return("marj_pozitif")
    if(p$marj >= 1) return("marj_oran_buyuk")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }else if(marj_uygula(p) && marj_aile(p) == "nb"){
    if(!is.numeric(p$rr_beklenen) || !is.numeric(p$marj)) return("marj_rr_eksik")
    if(!is.finite(p$rr_beklenen) || !is.finite(p$marj)) return("marj_rr_eksik")
    if(p$rr_beklenen <= 0) return("marj_rr_pozitif")
    if(p$marj <= 1) return("marj_log_bir")
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(!is.numeric(p$temel_hiz) || !is.numeric(p$maruziyet) || !is.numeric(p$asiri_yay) || !is.numeric(p$tahsis)) return("gecersiz_girdi")
    if(p$temel_hiz <= 0 || p$maruziyet <= 0 || p$asiri_yay < 0) return("gecersiz_girdi")
    if(abs(es) > 20 || p$marj_d > 20) return("marj_aralik")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }else if(marj_uygula(p) && marj_aile(p) == "eslesik"){
    if(!is.numeric(p$p10) || !is.numeric(p$p01) || !is.numeric(p$marj)) return("marj_mcnemar_eksik")
    if(!is.finite(p$p10) || !is.finite(p$p01) || !is.finite(p$marj)) return("marj_mcnemar_eksik")
    if(p$p10 < 0 || p$p01 < 0 || p$p10 + p$p01 <= 0 || p$p10 + p$p01 >= 1) return("mcnemar_aralik")
    if(p$marj <= 0) return("marj_pozitif")
    if(p$marj >= 1) return("marj_oran_buyuk")
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }else if(marj_uygula(p) && marj_aile(p) == "hr"){
    if(!is.numeric(p$hr_beklenen) || !is.numeric(p$marj)) return("marj_hr_eksik")
    if(!is.finite(p$hr_beklenen) || !is.finite(p$marj)) return("marj_hr_eksik")
    if(p$hr_beklenen <= 0) return("marj_hr_pozitif")
    if(p$marj <= 1) return("marj_hr_bir")
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(p$type == "logrank_test"){
      if(!is.numeric(p$pE) || !is.numeric(p$pC)) return("gecersiz_girdi")
      if(p$pE <= 0 || p$pE >= 1 || p$pC <= 0 || p$pC >= 1) return("gecersiz_girdi")
    }
    if(p$type == "cox_regression"){
      if(!is.numeric(p$psi) || p$psi <= 0 || p$psi >= 1) return("gecersiz_girdi")
    }
    if(!is.numeric(p$k) || p$k <= 0) return("gecersiz_girdi")
    if(abs(es) > 20 || p$marj_d > 20) return("marj_aralik")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }else if(marj_uygula(p) && marj_aile(p) == "oran"){
    if(!is.numeric(p$oran_yeni) || !is.numeric(p$oran_ref) || !is.numeric(p$marj)) return("marj_oran_eksik")
    if(!is.finite(p$oran_yeni) || !is.finite(p$oran_ref) || !is.finite(p$marj)) return("marj_oran_eksik")
    if(p$oran_yeni <= 0 || p$oran_yeni >= 1 || p$oran_ref <= 0 || p$oran_ref >= 1) return("oran_aralik")
    if(p$olcek %in% c("rr", "or")){
      if(p$type != "two_sample_independent_proportion_test") return("gecersiz_girdi")
      if(p$marj <= 1) return("marj_log_bir")
    }else if(p$olcek == "fark"){
      if(p$marj <= 0) return("marj_pozitif")
      if(p$marj >= 1) return("marj_oran_buyuk")
    }else{
      return("gecersiz_girdi")
    }
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
    # tek örneklemde H0 sınırındaki oran (referans ± marj) 0 ile 1 arasında olmalı
    if(marj_tasarim(p) == "tek"){
      if(p$hipotez != "ustunluk" && p$marj_ref - p$marj_d <= 0) return("marj_oran_sinir")
      if(p$hipotez != "esit_olmayan_ustunluk" && p$marj_ref + p$marj_d >= 1) return("marj_oran_sinir")
    }
  }else if(marj_uygula(p) && identical(p$olcek, "oran")){
    if(!(p$type %in% c("num_paired_t_test", "num_independent_t_test"))) return("gecersiz_girdi")
    if(!is.numeric(p$gmr) || !is.numeric(p$cv) || !is.numeric(p$marj)) return("marj_gmr_eksik")
    if(!is.finite(p$gmr) || !is.finite(p$cv) || !is.finite(p$marj)) return("marj_gmr_eksik")
    if(p$gmr <= 0) return("marj_gmr_pozitif")
    if(p$cv <= 0) return("marj_cv")
    if(p$marj <= 1) return("marj_log_bir")
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(abs(es) > 20 || p$marj_d > 20) return("marj_aralik")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }else if(marj_uygula(p)){
    if(p$type == "ancova"){
      if(!isTRUE(p$groups == 2)) return("marj_ancova_grup")
      if(!is.numeric(p$cov_r2) || p$cov_r2 < 0 || p$cov_r2 >= 1) return("ancova_r2")
      if(!is.numeric(p$cov_sayisi) || p$cov_sayisi < 1) return("gecersiz_girdi")
    }
    if(!is.numeric(p$fark) || !is.numeric(p$marj) || !is.numeric(p$std_sapma)) return("marj_eksik")
    if(!is.finite(p$fark) || !is.finite(p$marj) || !is.finite(p$std_sapma)) return("marj_eksik")
    if(p$std_sapma <= 0) return("marj_sd")
    if(p$marj <= 0) return("marj_pozitif")
    if(!(p$yuksek_iyi %in% c("yuksek", "dusuk"))) return("gecersiz_girdi")
    if(abs(es) > 20 || p$marj_d > 20) return("marj_aralik")
    if(p$hipotez == "esit_olmayan_ustunluk" && es + p$marj_d <= 1e-10) return("marj_fark_eou")
    if(p$hipotez == "ustunluk" && es - p$marj_d <= 1e-10) return("marj_fark_ust")
    if(p$hipotez == "esdegerlik" && abs(es) >= p$marj_d - 1e-10) return("marj_fark_esd")
  }
  if(marj_uygula(p)){
    if(marj_aile(p) != "hr" && marj_tasarim(p) == "iki" && (p$tahsis < 0.1 || p$tahsis > 10)) return("tahsis_aralik")
    if(marj_aile(p) == "nb" && (p$tahsis < 0.1 || p$tahsis > 10)) return("tahsis_aralik")
    if(guc_modu){
      if(is.null(p$n) || !is.numeric(p$n)) return("gecersiz_girdi")
      if(p$n < 2) return("gecersiz_girdi")
    }
    return(NULL)
  }
  # McNemar eşitlik: etki büyüklüğü uyumsuz oranlardan hesaplandığı için önce oranlar denetlenir
  if(tip == "mcnemar_test"){
    if(is.null(p$p10) || is.null(p$p01) || is.na(p$p10) || is.na(p$p01)) return("mcnemar_eksik")
    if(p$p10 < 0 || p$p01 < 0 || p$p10 + p$p01 <= 0 || p$p10 + p$p01 >= 1) return("mcnemar_aralik")
    if(p$p10 == p$p01) return("mcnemar_esit")
  }
  if(is.null(es) || is.na(es)) return("es_yok")
  if(es == 0) return("es_sifir")

  if(tip == "logrank_test"){
    if(is.null(p$pE) || is.null(p$pC)) return("gecersiz_girdi")
    if(p$pE <= 0 || p$pE >= 1 || p$pC <= 0 || p$pC >= 1 || p$k <= 0) return("gecersiz_girdi")
    if(es < 0) return("aralik_disi")
    if(es == 1) return("hr_bir")
  }else if(tip == "cox_regression"){
    if(is.null(p$psi)) return("gecersiz_girdi")
    if(p$psi <= 0 || p$psi >= 1 || p$k <= 0) return("gecersiz_girdi")
    if(es < 0) return("aralik_disi")
    if(es == 1) return("hr_bir")
  }else if(tip == "aucroc"){
    if(es <= 0 || es >= 1 || p$ratio <= 0) return("gecersiz_girdi")
    if(p$two_auc){
      if(is.null(p$auc2) || p$auc2 <= 0 || p$auc2 >= 1) return("gecersiz_girdi")
      if(es == p$auc2) return("h0_esit")
    }
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "repeated_anova"){
    # grup içi: en az 2 ölçüm; gruplar arası: en az 2 grup; etkileşim: ikisi de en az 2
    g = p$groups
    m = p$olcum_sayisi
    if(!(p$effect_type %in% c("wthn_effect","btwn_effect","interaction_effect"))) return("gecersiz_girdi")
    if(g < 1 || g != round(g) || m < 2 || m != round(m)) return("gecersiz_girdi")
    if(p$effect_type != "wthn_effect" && g < 2) return("rm_grup_az")
    # ölçümler arası korelasyon: grup içi/etkileşimde rho < 1, gruplar arasında 1 + (m-1) rho > 0 de gerekir
    if(p$cor_meas >= 1 || p$cor_meas <= -1) return("rm_korelasyon")
    if(p$effect_type == "btwn_effect" && 1 + (m - 1) * p$cor_meas <= 0) return("rm_korelasyon")
    if(p$effect_type != "btwn_effect" && (p$epsilon < 1 / (m - 1) - 1e-9 || p$epsilon > 1)) return("rm_epsilon")
    if(es < 1e-6 || es > 50) return("aralik_disi")
    if(guc_modu && (is.null(p$n) || p$n <= 1)) return("gecersiz_girdi")
  }else if(tip == "factorial_anova"){
    if(!(p$faktor_sayisi %in% c(2, 3))) return("gecersiz_girdi")
    duzeyler = c(p$a_duzey, p$b_duzey)
    if(p$faktor_sayisi == 3) duzeyler = c(duzeyler, p$c_duzey)
    if(any(duzeyler < 2) || any(duzeyler > 10) || any(duzeyler != round(duzeyler))) return("gecersiz_girdi")
    if(!(p$faktor_etki %in% faktoriyel_etkiler(p$faktor_sayisi))) return("faktoriyel_etki")
    if(es < 1e-6 || es > 50) return("aralik_disi")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "wilcoxon_sr"){
    if(!(p$dist %in% c("Normal","Laplace","Logistic"))) return("gecersiz_girdi")
    if(es < -20 || es > 20) return("aralik_disi")
    if(guc_modu && (is.null(p$n) || p$n != round(p$n))) return("gecersiz_girdi")
    if(guc_modu && p$n < wsr_en_az(p$alpha, p$alt)) return("wsr_az")
  }else if(tip == "ancova"){
    g = p$groups
    cv = p$cov_sayisi
    if(g < 2 || g != round(g) || cv < 1 || cv != round(cv)) return("gecersiz_girdi")
    if(p$cov_r2 < 0 || p$cov_r2 >= 1) return("ancova_r2")
    if(es < 1e-6 || es > 50) return("aralik_disi")
    # güç modunda serbestlik derecesi pozitif kalmalı: g * n - g - kovaryat > 0
    if(guc_modu && (is.null(p$n) || g * p$n - g - cv <= 0)) return("ancova_df")
  }else if(tip == "manova_one_way"){
    if(es < 0) return("aralik_disi")
    k_deger = max(2, p$groups)
    if(guc_modu && (is.null(p$n) || p$n < k_deger + p$manova_p)) return("manova_n_az")
  }else if(tip == "lin_reg"){
    if(es < 0) return("aralik_disi")
    if(guc_modu && (is.null(p$n) || p$n <= p$lin_k + 1)) return("lin_n_az")
  }else if(tip == "lin_reg_artis"){
    if(es < 0) return("aralik_disi")
    if(p$lin_k < 1 || p$lin_k != round(p$lin_k) || p$lin_test < 1 || p$lin_test != round(p$lin_test)) return("gecersiz_girdi")
    if(p$lin_test > p$lin_k) return("lin_test_fazla")
    if(guc_modu && (is.null(p$n) || p$n <= p$lin_k + 1)) return("lin_n_az")
  }else if(tip == "log_reg"){
    if(es < 0) return("aralik_disi")
    if(es == 1) return("or_bir")
    if(is.null(p$P0) || p$P0 <= 0 || p$P0 >= 1) return("gecersiz_girdi")
    if(p$R2 < 0 || p$R2 >= 1) return("poisson_r2")
    if(!(p$x_dagilim %in% c("binom","ustel","lognormal","normal","poisson","duzgun"))) return("gecersiz_girdi")
    if(!(p$hesap_yontemi %in% c("demidenko","h0h1","hsieh"))) return("gecersiz_girdi")
    aile = p$x_dagilim
    if(p$hesap_yontemi == "hsieh" && !(aile %in% c("binom","normal"))) return("hsieh_dagilim")
    if(aile == "binom" && (p$x_oran <= 0 || p$x_oran >= 1)) return("poisson_param")
    if(aile %in% c("ustel","poisson") && p$x_lambda <= 0) return("poisson_param")
    if(aile %in% c("lognormal","normal") && p$x_sd <= 0) return("poisson_param")
    if(aile == "duzgun" && p$x_alt >= p$x_ust) return("poisson_param")
    if(guc_modu && (is.null(p$n) || p$n * (1 - p$R2) <= 0)) return("gecersiz_girdi")
  }else if(tip == "ord_logit"){
    if(es < 0) return("aralik_disi")
    if(es == 1) return("or_bir")
    if(p$tahsis <= 0) return("gecersiz_girdi")
    if(!(p$ord_sayisi %in% 3:6)) return("gecersiz_girdi")
    ilk = c(p$ord_p1, p$ord_p2, p$ord_p3, p$ord_p4, p$ord_p5)[1:(p$ord_sayisi - 1)]
    if(any(ilk <= 0) || sum(ilk) >= 1) return("ord_olasilik")
    if(guc_modu && (is.null(p$n) || p$n <= 0)) return("gecersiz_girdi")
  }else if(tip == "nb_reg"){
    if(es < 0) return("aralik_disi")
    if(es == 1) return("rr_bir")
    if(p$temel_hiz <= 0 || p$maruziyet <= 0 || p$asiri_yay < 0 || p$tahsis <= 0) return("gecersiz_girdi")
    if(!(p$hesap_yontemi %in% c("wald","skor","demidenko"))) return("gecersiz_girdi")
    if(guc_modu && (is.null(p$n) || p$n <= 0)) return("gecersiz_girdi")
  }else if(tip == "poisson_reg"){
    if(es < 0) return("aralik_disi")
    if(es == 1) return("poisson_rr_bir")
    if(p$temel_hiz <= 0 || p$maruziyet <= 0) return("gecersiz_girdi")
    if(p$poi_r2 < 0 || p$poi_r2 >= 1) return("poisson_r2")
    if(!(p$x_dagilim %in% c("binom","ustel","lognormal","normal","poisson","duzgun"))) return("gecersiz_girdi")
    if(!(p$hesap_yontemi %in% c("demidenko","signorini"))) return("gecersiz_girdi")
    aile = p$x_dagilim
    if(aile == "binom" && (p$x_oran <= 0 || p$x_oran >= 1)) return("poisson_param")
    if(aile %in% c("ustel","poisson") && p$x_lambda <= 0) return("poisson_param")
    if(aile %in% c("lognormal","normal") && p$x_sd <= 0) return("poisson_param")
    if(aile == "duzgun" && p$x_alt >= p$x_ust) return("poisson_param")
    # beta1 = ln(RR) icin momentlerin sonlu olmasi gerekir
    if(aile == "ustel" && log(es) >= p$x_lambda) return("poisson_ustel")
    if(aile == "lognormal" && es > 1) return("poisson_lognormal")
    if(guc_modu && (is.null(p$n) || p$n * (1 - p$poi_r2) <= 0)) return("gecersiz_girdi")
  }else if(tip %in% c("ind_two_pearson","dep_two_pearson","point_biserial")){
    if(tip != "ind_two_pearson" && (es <= -1 || es >= 1)) return("gecersiz_girdi")
    if(tip == "dep_two_pearson"){
      if(is.null(p$r13) || is.na(p$r13)) return("gecersiz_girdi")
      if(es == p$r13) return("h0_esit")
    }
    if(guc_modu && (is.null(p$n) || p$n < 4)) return("gecersiz_girdi")
  }else if(tip == "one_pearson"){
    if(es <= -1 || es >= 1 || p$rho0 <= -1 || p$rho0 >= 1) return("gecersiz_girdi")
    if(es == p$rho0) return("kor_esit")
    if(!(p$hesap_yontemi %in% c("kesin","fisher"))) return("gecersiz_girdi")
    if(guc_modu && (is.null(p$n) || p$n < 4)) return("gecersiz_girdi")
  }else if(tip == "kappa_uyum"){
    if(es < 0 || es >= 1) return("aralik_disi")
    if(p$kappa0 < 0 || p$kappa0 >= 1) return("gecersiz_girdi")
    if(es == p$kappa0) return("h0_esit")
    if(!(p$degerlendirici %in% 2:6) || !(p$kat_sayisi %in% 2:5)) return("gecersiz_girdi")
    for(i in 1:(p$kat_sayisi - 1)) if(is.null(p[[paste0("kat_p", i)]])) return("kappa_olasilik")
    if(any(kappa_oranlar(p) <= 1e-9)) return("kappa_olasilik")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "agirlikli_kappa"){
    if(es < 0 || es > 0.999) return("aralik_disi")
    if(p$kappa0 < 0 || p$kappa0 > 0.999) return("gecersiz_girdi")
    if(es == p$kappa0) return("h0_esit")
    if(!(p$agirlik_turu %in% c("kare", "dogrusal")) || !(p$kat_sayisi %in% 3:5)) return("gecersiz_girdi")
    for(i in 1:(p$kat_sayisi - 1)) if(is.null(p[[paste0("kat_p", i)]])) return("kappa_olasilik")
    if(any(kappa_oranlar(p) <= 1e-9)) return("kappa_olasilik")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "icc_uyum"){
    if(es < 0 || es >= 1) return("aralik_disi")
    if(p$icc0 < 0 || p$icc0 >= 1) return("gecersiz_girdi")
    if(es == p$icc0) return("h0_esit")
    if(p$degerlendirici < 2 || p$degerlendirici > 50 || p$degerlendirici != round(p$degerlendirici)) return("gecersiz_girdi")
    if(!(p$icc_model %in% c("tek_yonlu", "tutarlilik"))) return("gecersiz_girdi")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "bland_altman"){
    if(es < 0) return("aralik_disi")
    if(is.null(p$ba_sd) || p$ba_sd <= 0) return("marj_sd")
    # uyum sınırları H1 altında delta'nın içinde olmalı, yoksa güç hiçbir örneklemde hedefe ulaşmaz
    if(es <= abs(p$ba_ort) + ba_z * p$ba_sd) return("ba_sinir")
    if(guc_modu && (is.null(p$n) || p$n < 3)) return("gecersiz_girdi")
  }else if(tip == "cronbach_alfa"){
    if(es <= 0 || es >= 1) return("aralik_disi")
    if(p$cronbach0 < 0 || p$cronbach0 >= 1) return("gecersiz_girdi")
    if(es == p$cronbach0) return("h0_esit")
    if(is.null(p$madde_sayisi) || p$madde_sayisi < 2 || p$madde_sayisi > 200 || p$madde_sayisi != round(p$madde_sayisi)) return("madde_sayisi")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else if(tip == "dfa_rmsea"){
    if(es <= 0 || es > 0.5) return("aralik_disi")
    if(p$rmsea0 < 0 || p$rmsea0 > 0.5) return("gecersiz_girdi")
    if(es == p$rmsea0) return("h0_esit")
    if(is.null(p$madde_sayisi) || p$madde_sayisi < 3 || p$madde_sayisi > 200 || p$madde_sayisi != round(p$madde_sayisi)) return("madde_sayisi")
    if(!(p$sd_yontemi %in% c("model", "elle"))) return("gecersiz_girdi")
    if(p$sd_yontemi == "model"){
      # tanımlanabilirlik: faktör başına en az 2 madde, serbestlik derecesi en az 1
      if(p$dfa_faktor < 1 || p$dfa_faktor != round(p$dfa_faktor) || p$madde_sayisi < 2 * p$dfa_faktor) return("dfa_model")
      if(dfa_sd_bul(p) < 1) return("dfa_model")
    }else{
      # en büyük serbestlik derecesi: maddelerin ilişkisiz olduğu model, k (k - 1) / 2
      if(is.null(p$dfa_sd) || p$dfa_sd < 1 || p$dfa_sd != round(p$dfa_sd) || p$dfa_sd > p$madde_sayisi * (p$madde_sayisi - 1) / 2) return("dfa_sd_aralik")
    }
    # n madde sayısını aşmazsa örneklem kovaryans matrisi tekildir, en çok olabilirlik kestirimi yapılamaz
    if(guc_modu && (is.null(p$n) || p$n <= p$madde_sayisi)) return("dfa_n_az")
  }else if(tip == "sens" || tip == "spec"){
    if(es <= 0 || es >= 1 || p$p0 <= 0 || p$p0 >= 1) return("gecersiz_girdi")
    if(es == p$p0) return("h0_esit")
    if(guc_modu && (is.null(p$n) || p$n < 2)) return("gecersiz_girdi")
  }else{
    if(tip %in% tahsis_tipleri && (is.null(p$tahsis) || !is.finite(p$tahsis) || p$tahsis < 0.1 || p$tahsis > 10)) return("tahsis_aralik")
    aralik = effect_size_range(tip)
    if(is.null(aralik)) return("desteklenmiyor")
    if(es < aralik[1] || es > aralik[2]) return("aralik_disi")
    if(guc_modu && is.null(p$n)) return("gecersiz_girdi")
  }
  NULL
}

# İkinci grubun tam sayı örneklemi: ceiling(k n1). Kayan nokta hatası (1.1 x 10 = 11.000000000000002)
# yukarı yuvarlamayı bir artırmasın diye küçük tolerans çıkarılır.
n2_tamsayi = function(k, n1){
  ceiling(k * n1 - 1e-9)
}

# Eşit olmayan grup dağılımı (tahsis oranı k = n2 / n1) desteklenen testler
tahsis_tipleri = c("num_independent_t_test","MWW_test","two_sample_independent_proportion_test")
tahsis_uygula = function(p){
  p$type %in% tahsis_tipleri && !is.null(p$tahsis) && p$tahsis != 1
}

# Grup 1 örnekleminden toplam örnekleme (eğri ekseni için)
n1den_toplam = function(p, n1){
  if(tahsis_uygula(p)) return(n1 + n2_tamsayi(p$tahsis, n1))
  grup_sayisi(p) * n1
}

# ----------------------------------------------------------------------------
# Tek hesap: verilen es ve alpha için n (power verilirse) ya da güç (n verilirse)
# Dönüş listesi: n (testin başlık n birimi, ham), guc, gerektiğinde n_neg, n_toplam, n_each, OR
# Genel hipotez testlerinde n grup başına; MWW'de n, w ile çarpılmış olarak döner.
# ----------------------------------------------------------------------------
cekirdek = function(p, es, alpha, n=NULL, power=NULL){
  tip = p$type
  alt = p$alt
  sonuc = list()

  # İki ROC eğrisi: n pozitif vaka sayısıdır, negatif vaka = ceiling(oran x n)
  if(marj_uygula(p) && marj_aile(p) == "auc"){
    if(is.null(n)){
      n_pos = ceiling(n.marj.genel(p$hipotez, es, p$marj_d, power, "tek", 1, alpha, auc=p$marj_auc))
      sonuc$n = n_pos
    }else{
      n_pos = n
      sonuc$n = n
      # güç, raporlanan tam sayı n_neg = ceiling(oran x n_pos) ile hesaplanır
      auc_tam = p$marj_auc
      auc_tam$oran = n2_tamsayi(p$ratio, n) / n
      sonuc$guc = guc.marj.genel(p$hipotez, es, p$marj_d, n, "tek", 1, alpha, auc=auc_tam)
    }
    sonuc$n_neg = n2_tamsayi(p$ratio, n_pos)
    sonuc$n_toplam = n_pos + sonuc$n_neg
    return(sonuc)
  }

  # Negatif binom: n toplam örneklemdir (yukarı yuvarlanır; mevcut testle aynı birim)
  if(marj_uygula(p) && marj_aile(p) == "nb"){
    if(is.null(n)){
      sonuc$n = ceiling(n.marj.genel(p$hipotez, es, p$marj_d, power, "tek", 1, alpha, nb=p$marj_nb))
    }else{
      sonuc$n = n
      sonuc$guc = guc.marj.genel(p$hipotez, es, p$marj_d, n, "tek", 1, alpha, nb=p$marj_nb)
    }
    return(sonuc)
  }

  # McNemar: n çift sayısıdır
  if(marj_uygula(p) && marj_aile(p) == "eslesik"){
    if(is.null(n)){
      sonuc$n = n.marj.genel(p$hipotez, es, p$marj_d, power, "tek", 1, alpha, uyumsuz=p$marj_uyumsuz)
      sonuc$n_toplam = ceiling(sonuc$n)
    }else{
      sonuc$n = n
      sonuc$n_toplam = n
      sonuc$guc = guc.marj.genel(p$hipotez, es, p$marj_d, n, "tek", 1, alpha, uyumsuz=p$marj_uyumsuz)
    }
    return(sonuc)
  }

  # Sağkalım: n toplam örneklemdir (testin kendi birimi), tahsis oranı k
  if(marj_uygula(p) && marj_aile(p) == "hr"){
    if(is.null(n)){
      sonuc$n = n.marj.genel(p$hipotez, es, p$marj_d, power, "tek", p$k, alpha, olay_orani=p$marj_olay)
    }else{
      sonuc$n = n
      sonuc$guc = guc.marj.genel(p$hipotez, es, p$marj_d, n, "tek", p$k, alpha, olay_orani=p$marj_olay)
    }
    return(sonuc)
  }

  if(marj_uygula(p)){
    tasarim = marj_tasarim(p)
    k = if(tasarim == "iki") p$tahsis else 1
    if(is.null(n)){
      sonuc$n = n.marj.genel(p$hipotez, es, p$marj_d, power, tasarim, k, alpha, p$marj_ref, oranli=p$marj_oranli, dusuk=identical(p$yuksek_iyi, "dusuk"), df_eksi=marj_df_eksi(p))
      n1c = ceiling(sonuc$n)
    }else{
      n1c = n
      sonuc$n = n
      # güç, raporlanan tam sayı n2 = ceiling(k n1) ile hesaplanır
      if(tasarim == "iki") k = n2_tamsayi(k, n) / n
      sonuc$guc = guc.marj.genel(p$hipotez, es, p$marj_d, n, tasarim, k, alpha, p$marj_ref, oranli=p$marj_oranli, dusuk=identical(p$yuksek_iyi, "dusuk"), df_eksi=marj_df_eksi(p))
    }
    if(tasarim == "iki"){
      sonuc$n2 = n2_tamsayi(p$tahsis, n1c)
      sonuc$n_toplam = n1c + sonuc$n2
    }else{
      sonuc$n_toplam = n1c
    }
    return(sonuc)
  }

  # Yön seçimi yoktur: tek yönlü testte sınanan yön etki büyüklüğünün işaretidir.
  # Bu testlerin güç fonksiyonları pozitif etki bekler.
  if(identical(alt, "one.sided") && tip %in% c("one_sample_t_test", "num_independent_t_test", "MWW_test",
                                               "num_paired_t_test", "two_sample_independent_proportion_test")){
    es = abs(es)
  }

  if(tip == "logrank_test"){
    r = power.logrank(HR=es, pE=p$pE, pC=p$pC, k=p$k, n=n, power=power,
                      sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "cox_regression"){
    r = power.cox(HR=es, psi=p$psi, k=p$k, n=n, power=power,
                  sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "aucroc" && p$two_auc){
    r = power.aucroc2(auc1=es, auc2=p$auc2, r_pos=p$r_pos, r_neg=p$r_neg,
                      ratio=p$ratio, n=n, power=power,
                      sig.level=alpha, alternative=alt)
    # güç modu en az 2 hasta ister, bulunan n de en az 2'dir
    if(is.null(n) && r$n_pos < 2) r = power.aucroc2(auc1=es, auc2=p$auc2, r_pos=p$r_pos, r_neg=p$r_neg,
                                                    ratio=p$ratio, n=2, sig.level=alpha, alternative=alt)
    sonuc$n = r$n_pos
    sonuc$n_neg = r$n_neg
    sonuc$n_toplam = r$n
    sonuc$guc = r$power

  }else if(tip == "aucroc"){
    r = power.aucroc(auc=es, auc0=p$auc0, r=p$ratio, n=n, power=power,
                     sig.level=alpha, alternative=alt)
    if(is.null(n) && r$n_pos < 2) r = power.aucroc(auc=es, auc0=p$auc0, r=p$ratio, n=2, sig.level=alpha, alternative=alt)
    sonuc$n = r$n_pos
    sonuc$n_neg = r$n_neg
    sonuc$n_toplam = r$n
    sonuc$guc = r$power

  }else if(tip == "manova_one_way"){
    k_deger = max(2, p$groups)
    r = power.manova(f2=es, k=k_deger, p=p$manova_p, n=n, power=power, sig.level=alpha)
    sonuc$n = r$n
    sonuc$n_each = r$n_each
    sonuc$guc = r$power

  }else if(tip == "lin_reg"){
    r = power.linreg(f2=es, k=p$lin_k, n=n, power=power, sig.level=alpha)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "lin_reg_artis"){
    r = power.linreg.artis(f2=es, k=p$lin_k, kt=p$lin_test, n=n, power=power, sig.level=alpha)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "log_reg"){
    r = power.logreg.x(OR=es, P0=p$P0, R2=p$R2, aile=p$x_dagilim, par=poisson_x_par(p),
                       yontem=p$hesap_yontemi, n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "ord_logit"){
    r = power.ord.whitehead(OR=es, p=ord_olasiliklar(p), tahsis=p$tahsis, n=n, power=power,
                            sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "nb_reg"){
    r = power.nb.iki(RR=es, hiz0=p$temel_hiz, maruziyet=p$maruziyet, k=p$asiri_yay, tahsis=p$tahsis,
                     yontem=if(p$hesap_yontemi == "skor") "skor" else "wald", n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "poisson_reg"){
    r = power.poisson.reg(rr=es, taban=p$temel_hiz, maruziyet=p$maruziyet, R2=p$poi_r2,
                          aile=p$x_dagilim, par=poisson_x_par(p), yontem=p$hesap_yontemi,
                          n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "ind_two_pearson"){
    r = power.cor.q(q=es, n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n_each
    sonuc$n_toplam = r$n_total
    sonuc$guc = r$power

  }else if(tip == "dep_two_pearson"){
    r = power.cor.dep(r12=es, r13=p$r13, r23=p$r23, n=n, power=power,
                      sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "point_biserial"){
    r = power.cor.pb(r_pb=es, n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "kappa_uyum"){
    r = power.kappa(kappa1=es, kappa0=p$kappa0, oranlar=kappa_oranlar(p), m=p$degerlendirici,
                    n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "agirlikli_kappa"){
    r = power.agirlikli.kappa(kappa1=es, kappa0=p$kappa0, oranlar=kappa_oranlar(p), agirlik=p$agirlik_turu,
                              n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "icc_uyum"){
    r = power.icc(icc1=es, icc0=p$icc0, k=p$degerlendirici, model=p$icc_model,
                  n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "cronbach_alfa"){
    r = power.cronbach(alfa1=es, alfa0=p$cronbach0, k=p$madde_sayisi, n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "dfa_rmsea"){
    r = power.dfa(rmsea1=es, rmsea0=p$rmsea0, sd=dfa_sd_bul(p), en_az=p$madde_sayisi + 1, n=n, power=power, sig.level=alpha)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "bland_altman"){
    r = power.bland.altman(delta=es, ort=p$ba_ort, ss=p$ba_sd, n=n, power=power, sig.level=alpha)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "one_pearson"){
    r = power.cor.tek(rho1=es, rho0=p$rho0, n=n, power=power, sig.level=alpha,
                      yontem=p$hesap_yontemi, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "sens" || tip == "spec"){
    r = power.diag(p1=es, p0=p$p0, n=n, power=power, sig.level=alpha, alternative=alt)
    if(is.null(n) && ceiling(r$n) < 2) r = power.diag(p1=es, p0=p$p0, n=2, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "wilcoxon_sr"){
    r = power.wsr(d=es, dagilim=p$dist, n=n, power=power, sig.level=alpha, alternative=alt)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "factorial_anova"){
    dz = faktoriyel_duzen(p)
    r = power.anova.faktoriyel(f=es, df1=dz$df1, hucre=dz$hucre, sig.level=alpha, n=n, power=power)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tip == "contingency_table_mxn" || tip == "cochranq"){
    # Taban çizgisindeki funcCaller bu iki tür için NULL döndürüyordu.
    # Hesap, 2xn ile aynı power.chisq fonksiyonudur.
    df_deger = p$df
    if(tip == "cochranq") df_deger = p$groups - 1
    r = power.chisq(es=es, df=df_deger, sig.level=alpha, n=n, power=power)
    sonuc$n = r$n
    sonuc$guc = r$power

  }else if(tahsis_uygula(p)){
    # n grup 1 örneklemidir; grup 2 = tahsis oranı x grup 1 (yukarı yuvarlanır)
    w = 1
    if(tip == "MWW_test") w = switch(p$dist, Normal=pi/3, Laplace=2/3, Logistic=9/(pi^2))
    tur = if(tip == "two_sample_independent_proportion_test") "z" else "t"
    k = p$tahsis
    if(is.null(n)){
      sonuc$n = n1.iki.tahsis(tur, es, k, power, w, alpha, alt)
      n1c = ceiling(sonuc$n)
    }else{
      n1c = n
      sonuc$guc = guc.iki.tahsis(tur, es, n, n2_tamsayi(k, n), w, alpha, alt)
    }
    sonuc$n2 = n2_tamsayi(k, n1c)
    sonuc$n_toplam = n1c + sonuc$n2

  }else{
    w = 1
    if(tip == "MWW_test") w = switch(p$dist, Normal=pi/3, Laplace=2/3, Logistic=9/(pi^2))
    alt_giris = alt
    df_deger = NULL
    if(tip == "contingency_table_2xn"){
      alt_giris = NULL
      df_deger = p$df
    }
    # MWW: n_MWW = n_t * w. Güç hesabında t-testine eşdeğer n, n / w'dir.
    n_giris = n
    if(!is.null(n_giris)) n_giris = n_giris / w
    deger = funcCaller(type=tip, sig.level=alpha, alternative=alt_giris,
                       df=df_deger, es=es, n=n_giris, power=power,
                       nog=grup_sayisi(p), p10=p$p10, p01=p$p01, rm=p)
    if(is.null(n)){
      sonuc$n = deger * w
    }else{
      sonuc$guc = deger
    }
  }

  if(!is.null(n)) sonuc$n = n
  sonuc
}

# ----------------------------------------------------------------------------
# Saptanabilir en küçük etki büyüklüğü (duyarlılık): verilen n ve alfa ile hedef güce
# ulaşan etki büyüklüğü. Arama, girilen etki büyüklüğünün H0 değerine göre olan yönündedir.
# ----------------------------------------------------------------------------
oran_tipleri = c("log_reg","poisson_reg","ord_logit","nb_reg","logrank_test","cox_regression")

es_h0 = function(p){
  tip = p$type
  if(tip == "mcnemar_test") return(NULL)  # etki p10 ve p01 ile tanımlı, tek bir etki büyüklüğü yok
  if(tip %in% oran_tipleri) return(1)
  if(tip == "aucroc") return(if(isTRUE(p$two_auc)) p$auc2 else p$auc0)
  if(tip %in% c("sens","spec")) return(p$p0)
  if(tip == "one_pearson") return(p$rho0)
  if(tip == "kappa_uyum" || tip == "agirlikli_kappa") return(p$kappa0)
  if(tip == "icc_uyum") return(p$icc0)
  if(tip == "cronbach_alfa") return(p$cronbach0)
  if(tip == "dfa_rmsea") return(p$rmsea0)
  # Bland-Altman: gerçek uyum sınırı, delta bundan büyük olmalıdır
  if(tip == "bland_altman") return(abs(p$ba_ort) + ba_z * p$ba_sd)
  if(tip == "dep_two_pearson") return(p$r13)
  0
}

en_kucuk_es = function(p, hedef=0.8){
  tip = p$type
  h0 = es_h0(p)
  if(is.null(h0) || is.null(p$es) || p$es == h0) return(NULL)
  yon = sign(p$es - h0)
  log_olcek = tip %in% oran_tipleri
  aralik = effect_size_range(tip)
  if(is.null(aralik)) return(NULL)

  # uzaklık t > 0 -> etki büyüklüğü
  donustur = function(t){
    if(log_olcek) return(exp(log(h0) + yon * t))
    h0 + yon * t
  }
  if(log_olcek){
    t_ust = log(1e6)
  }else{
    sinir = if(yon > 0) aralik[2] else aralik[1]
    t_ust = if(is.finite(sinir)) abs(sinir - h0) * (1 - 1e-9) else 10
    # delta ham birimdedir: arama sınırı standart sapmaya göre
    if(tip == "bland_altman") t_ust = 1000 * p$ba_sd
  }
  guc = function(t){
    pe = p
    pe$es = donustur(t)
    if(!is.null(girdi_hatasi(pe))) return(NA)
    tryCatch(cekirdek(pe, pe$es, p$alpha, n=p$n, power=NULL)$guc, error=function(e) NA)
  }

  t0 = if(log_olcek) abs(log(p$es) - log(h0)) else abs(p$es - h0)
  g0 = guc(t0)
  if(is.na(g0)) return(NULL)
  if(g0 >= hedef){
    ust = t0
    alt = t0 / 2
    deneme = 0
    repeat{
      g = guc(alt)
      if(!is.na(g) && g < hedef) break
      ust = alt
      alt = alt / 2
      deneme = deneme + 1
      if(deneme > 60) return(NULL)
    }
  }else{
    alt = t0
    ust = min(t0 * 2, t_ust)
    repeat{
      g = guc(ust)
      if(!is.na(g) && g >= hedef) break
      if(!is.na(g)) alt = ust
      if(ust >= t_ust){
        if(is.na(g)) return(NULL)            # sınırda güç hesaplanamadı: sonuç verilmez
        return(list(deger=NA, yon=yon))      # bu n ile hedef güce ulaşılamıyor
      }
      ust = min(ust * 2, t_ust)
    }
  }
  kok = tryCatch(uniroot(function(t) guc(t) - hedef, c(alt, ust), tol=1e-9)$root,
                 error=function(e) NA)
  if(is.na(kok)) return(NULL)
  list(deger=donustur(kok), yon=yon)
}

# Üstünlük / aşağı kalmama / eşdeğerlikte duyarlılık, ham fark biriminde:
#   üstünlük ve aşağı kalmama: %80 güce ulaşan en küçük lehte gerçek fark
#   eşdeğerlik: %80 güçle eşdeğerliğin gösterilebileceği en büyük |gerçek fark|
# Dönüş: deger (ham birim; eşdeğerlikte mutlak değer), yon (+1: fark >= değer, -1: fark <= değer, 0: |fark| <= değer)
en_kucuk_fark = function(p, hedef=0.8){
  if(marj_aile(p) == "oran") return(en_kucuk_fark_oran(p, hedef))
  if(marj_aile(p) %in% c("hr", "nb")) return(en_kucuk_hr(p, hedef))
  if(marj_aile(p) == "eslesik") return(en_kucuk_mcnemar(p, hedef))
  if(marj_aile(p) == "auc") return(en_kucuk_auc(p, hedef))
  tasarim = marj_tasarim(p)
  k = if(tasarim == "iki") p$tahsis else 1
  m = p$marj_d
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, tasarim, k, p$alpha, df_eksi=marj_df_eksi(p))
  isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
  # log ölçekte sonuç oran olarak döner (eşdeğerlikte değer >= 1, aralık 1/değer - değer)
  logolcek = marj_logolcek(p)
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    d = uniroot(function(d) guc(d) - hedef, c(0, m * (1 - 1e-9)), tol=1e-10)$root
    if(logolcek) return(list(deger=exp(d * p$marj_olcek), yon=0))
    return(list(deger=d * p$marj_olcek, yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  ust = d0 + 1
  while(guc(ust) < hedef){
    ust = d0 + (ust - d0) * 2
    if(ust - d0 > 40) return(list(deger=NA, yon=isaret))
  }
  d = uniroot(function(d) guc(d) - hedef, c(d0, ust), tol=1e-10)$root
  if(logolcek) return(list(deger=exp(isaret * d * p$marj_olcek), yon=isaret))
  list(deger=isaret * d * p$marj_olcek, yon=isaret)
}

# Sağkalımda: log(HR) ölçeğinde çözülür, HR olarak döner.
#   üstünlük / aşağı kalmama: %80 güce ulaşan HR (olay istenmiyorsa HR <= değer, yon -1)
#   eşdeğerlik: %80 güçle eşdeğerliğin gösterilebileceği en büyük |log HR|; değer exp(.) >= 1,
#   aralık 1/değer ile değer arası (yon 0)
en_kucuk_hr = function(p, hedef=0.8){
  m = p$marj_d
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, "tek", p$k, p$alpha, olay_orani=p$marj_olay)
  # negatif binom: aynı log ölçek, varyans gerçek RR'ye bağlı
  if(marj_aile(p) == "nb") guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, "tek", 1, p$alpha, nb=p$marj_nb)
  isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    d = uniroot(function(d) guc(d) - hedef, c(0, m * (1 - 1e-9)), tol=1e-10)$root
    return(list(deger=exp(d), yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  ust = d0 + 1
  while(guc(ust) < hedef){
    ust = d0 + (ust - d0) * 2
    if(ust - d0 > 20) return(list(deger=NA, yon=isaret))
  }
  d = uniroot(function(d) guc(d) - hedef, c(d0, ust), tol=1e-10)$root
  list(deger=exp(isaret * d), yon=isaret)
}

# RR ve OR ölçeğinde: referans oran sabit, log oran değişir; sonuç oran olarak döner.
# Geçersiz bölgede (yeni oran 0-1 dışında) güç NA olur ve o yönde sınır bulunamaz.
# Eşdeğerlikte iki yön ayrı çözülür, küçük |log oran| verilir (aralık 1/değer - değer).
en_kucuk_oranli = function(p, hedef=0.8){
  m = p$marj_d
  dusuk = identical(p$yuksek_iyi, "dusuk")
  isaret = if(dusuk) -1 else 1
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, "iki", p$tahsis, p$alpha, p$marj_ref, oranli=p$marj_oranli, dusuk=dusuk)
  kok = function(bas, son) uniroot(function(d) guc(d) - hedef, c(bas, son), tol=1e-10)$root
  # geçerli bölge: RR'de yeni oran = referans x exp(isaret x d) < 1, yani isaret x d < -log(referans)
  # (OR'de her d geçerlidir). sinir(+1): d'nin üst sınırı, sinir(-1): alt sınırı
  pay = 1e-9
  sinir = function(yon){
    if(p$marj_oranli != "rr") return(yon * Inf)
    if(yon * isaret > 0) return(yon * (-log(p$marj_ref) - pay))
    yon * Inf
  }
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    sinirlar = c()
    for(yon in c(1, -1)){
      uc = yon * min(m * (1 - 1e-9), abs(sinir(yon)))
      if(guc(uc) >= hedef){
        sinirlar = c(sinirlar, abs(uc))
      }else{
        sinirlar = c(sinirlar, abs(kok(min(0, uc), max(0, uc))))
      }
    }
    return(list(deger=exp(min(sinirlar)), yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  ust_sinir = min(sinir(1), d0 + 20)
  if(ust_sinir <= d0) return(list(deger=NA, yon=isaret))
  ust = min(d0 + 0.5, ust_sinir)
  while(guc(ust) < hedef){
    if(ust >= ust_sinir) return(list(deger=NA, yon=isaret))
    ust = min(d0 + (ust - d0) * 2, ust_sinir)
  }
  d = kok(d0, ust)
  list(deger=exp(isaret * d), yon=isaret)
}

# İki ROC eğrisi: referans AUC sabit, yeni AUC = referans + d (0 ile 1 arasında)
en_kucuk_auc = function(p, hedef=0.8){
  m = p$marj_d
  ref = p$auc2
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, "tek", 1, p$alpha, auc=p$marj_auc)
  kok = function(bas, son) uniroot(function(d) guc(d) - hedef, c(bas, son), tol=1e-10)$root
  pay = 1e-6
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    sinirlar = c()
    for(yon in c(1, -1)){
      uc = if(yon > 0) min(m, 1 - ref) - pay else min(m, ref) - pay
      if(guc(yon * uc) >= hedef){
        sinirlar = c(sinirlar, uc)
      }else{
        sinirlar = c(sinirlar, abs(kok(min(0, yon * uc), max(0, yon * uc))))
      }
    }
    return(list(deger=min(sinirlar), yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  bas = max(d0, -ref + pay)
  son = 1 - ref - pay
  if(bas >= son || guc(son) < hedef) return(list(deger=NA, yon=1))
  if(guc(bas) >= hedef) return(list(deger=bas, yon=1))
  list(deger=kok(bas, son), yon=1)
}

# McNemar: toplam uyumsuz oran sabit, fark -psi ile psi arasında değişir
en_kucuk_mcnemar = function(p, hedef=0.8){
  m = p$marj_d
  psi = p$marj_uyumsuz
  isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, "tek", 1, p$alpha, uyumsuz=psi)
  kok = function(bas, son) uniroot(function(d) guc(d) - hedef, c(bas, son), tol=1e-10)$root
  pay = 1e-9
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    uc = min(m, psi) - pay
    sinirlar = c()
    for(yon in c(1, -1)){
      if(guc(yon * uc) >= hedef){
        sinirlar = c(sinirlar, uc)
      }else{
        sinirlar = c(sinirlar, abs(kok(min(0, yon * uc), max(0, yon * uc))))
      }
    }
    return(list(deger=min(sinirlar), yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  bas = max(d0, -psi + pay)
  son = psi - pay
  if(bas >= son || guc(son) < hedef) return(list(deger=NA, yon=isaret))
  if(guc(bas) >= hedef) return(list(deger=isaret * bas, yon=isaret))
  d = kok(bas, son)
  list(deger=isaret * d, yon=isaret)
}

# Oranlarda: referans oran sabit, yeni grubun oranı değişir (q1 = q_ref + d, 0 < q1 < 1).
# Eşdeğerlikte güç iki yönde farklıdır (varyans orana bağlı); küçük olan (temkinli) sınır verilir.
en_kucuk_fark_oran = function(p, hedef=0.8){
  if(!is.null(p$marj_oranli)) return(en_kucuk_oranli(p, hedef))
  tasarim = marj_tasarim(p)
  k = if(tasarim == "iki") p$tahsis else 1
  m = p$marj_d
  q2 = p$marj_ref
  guc = function(d) guc.marj.genel(p$hipotez, d, m, p$n, tasarim, k, p$alpha, q2)
  isaret = if(identical(p$yuksek_iyi, "dusuk")) -1 else 1
  pay = 1e-9
  if(p$hipotez == "esdegerlik"){
    if(guc(0) < hedef) return(list(deger=NA, yon=0))
    # yukarı yön (yeni oran referanstan büyük)
    ust = min(m, 1 - q2) - pay
    if(guc(ust) >= hedef){
      sinir_ust = ust
    }else{
      sinir_ust = uniroot(function(d) guc(d) - hedef, c(0, ust), tol=1e-10)$root
    }
    # aşağı yön (yeni oran referanstan küçük)
    alt = -(min(m, q2) - pay)
    if(guc(alt) >= hedef){
      sinir_alt = -alt
    }else{
      sinir_alt = -uniroot(function(d) guc(d) - hedef, c(alt, 0), tol=1e-10)$root
    }
    return(list(deger=min(sinir_ust, sinir_alt), yon=0))
  }
  d0 = if(p$hipotez == "ustunluk") m else -m
  bas = max(d0, -q2 + pay)
  son = 1 - q2 - pay
  if(bas >= son || guc(son) < hedef) return(list(deger=NA, yon=isaret))
  if(guc(bas) >= hedef) return(list(deger=isaret * bas, yon=isaret))
  d = uniroot(function(d) guc(d) - hedef, c(bas, son), tol=1e-10)$root
  list(deger=isaret * d, yon=isaret)
}

# Toplam örneklem büyüklüğü (bütçe ve çoklu karşılaştırma için tek tanım)
toplam_n = function(p, r){
  if(!is.null(r$n_toplam)) return(ceiling(r$n_toplam))
  if(p$type %in% ozel_tipler) return(ceiling(r$n))
  grup_sayisi(p) * ceiling(r$n)
}

# ----------------------------------------------------------------------------
# Ana hesap: Shiny'deki results() karşılığı
# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------
# Uzlaşmacı güç analizi (Erdfelder 1984; Faul vd. 2007)
# ----------------------------------------------------------------------------
# n ve etki büyüklüğü sabittir, q = beta / alfa oranı verilir. alfa, (1 - güç(alfa)) = q * alfa
# denkleminin köküdür. alfa büyüdükçe beta küçüldüğü için sol taraf eksi sağ taraf azalan bir
# fonksiyondur ve (0, 1) aralığında tek kökü vardır.
# Dönüş: list(p = goal "power" ve bulunan alfa ile girdi, hata = NULL) ya da list(hata = kod)
uzlasmaci_hazirla = function(p){
  if(p$type %in% pm_tipleri) return(list(hata="desteklenmiyor"))
  if(marj_uygula(p)) return(list(hata="uzlasmaci_marj"))
  # Bland-Altman kararı güven aralıklarına dayanır, alfa 1. tip hata olasılığı değildir
  if(p$type == "bland_altman") return(list(hata="desteklenmiyor"))
  # DFA: kritik değer ve dağılım grafiği verilmediği için uzlaşmacı analiz sunulmaz
  if(p$type == "dfa_rmsea") return(list(hata="desteklenmiyor"))
  q = p$q
  if(!is.numeric(q) || length(q) != 1 || !is.finite(q) || q <= 0) return(list(hata="uzlasmaci_q"))
  # Girdi denetimi güç hesabı biçiminde yapılır, alfa için geçici olarak 0.5 kullanılır
  p$goal = "power"
  p$alpha = 0.5
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))

  fark = function(alfa){
    guc = tryCatch(suppressWarnings(cekirdek(p, p$es, alfa, n=p$n, power=NULL)$guc), error=function(e) NA)
    (1 - guc) - q * alfa
  }
  kok = tryCatch(uniroot(fark, c(1e-10, 1 - 1e-10), tol=1e-12)$root, error=function(e) NA)
  if(!is.finite(kok)) return(list(hata="uzlasmaci_cozulemedi"))
  p$alpha = kok
  # Bulunan alfa ile denetim yeniden yapılır (ör. Wilcoxon'da en küçük örneklem alfaya bağlıdır)
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))
  list(p=p, hata=NULL)
}

hesapla = function(p){
  # Tahmin modeli planlaması (tahmin_modeli.R): hipotez testi değildir, ayrı hesap yolu
  if(p$type %in% pm_tipleri && !identical(p$goal, "uzlasmaci")) return(pm_hesapla(p))
  p = varsayilanlari_doldur(p)
  uzlasmaci = identical(p$goal, "uzlasmaci")
  if(uzlasmaci){
    u = uzlasmaci_hazirla(p)
    if(!is.null(u$hata)) return(list(hata=u$hata))
    p = u$p
  }
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))

  tip = p$type
  cikti = list(hata=NULL, tip=tip, goal=p$goal)

  if(p$goal == "n"){
    r1 = cekirdek(p, p$es, p$alpha, n=NULL, power=p$power)

    if(tip %in% yuvarlanmayan_tipler && !marj_uygula(p)){
      n_baslik = r1$n
    }else{
      n_baslik = ceiling(r1$n)
    }

    r2 = cekirdek(p, p$es, p$alpha, n=n_baslik, power=NULL)

    cikti$n = n_baslik
    cikti$guc = round(r2$guc, 3)
    cikti$n_toplam = toplam_n(p, r1)
    if(!is.null(r1$n_neg)) cikti$n_neg = r1$n_neg
    if(!is.null(r1$n_each)) cikti$n_each = r1$n_each
    if(!is.null(r1$n2)) cikti$n2 = r1$n2
    if(!is.null(r1$OR)) cikti$OR = r1$OR
    if(tip == "ind_two_pearson") cikti$n_each = r1$n
    if(tip == "cox_regression") cikti$olay_sayisi = ceiling(n_baslik * p$psi)

  }else{
    r = cekirdek(p, p$es, p$alpha, n=p$n, power=NULL)
    cikti$guc = round(r$guc, 3)
    cikti$n_toplam = toplam_n(p, r)
    if(!is.null(r$n2)) cikti$n2 = r$n2
    if(uzlasmaci){
      # Uzlaşmacı analiz: bulunan alfa, beta ve kritik değer. Saptanabilir en küçük etki verilmez.
      cikti$goal = "uzlasmaci"
      cikti$q = p$q
      cikti$alfa = signif(p$alpha, 4)
      cikti$beta = round(1 - r$guc, 3)
      duy = NULL
      d = tryCatch(dagilim_verisi(p), error=function(e) list(hata="dagilim_yok"))
      if(is.null(d$hata)){
        cikti$kritik = I(round(as.numeric(d$kritik), 3))
        cikti$kritik_aile = d$aile
      }
    }else if(marj_uygula(p)){
      duy = tryCatch(en_kucuk_fark(p, 0.8), error=function(e) NULL)
      cikti$es_min_tur = if(p$hipotez == "esdegerlik") "esdeger_fark" else "fark"
      if(marj_aile(p) == "hr") cikti$es_min_tur = if(p$hipotez == "esdegerlik") "esdeger_hr" else "hr"
      if(marj_aile(p) == "nb") cikti$es_min_tur = if(p$hipotez == "esdegerlik") "esdeger_hiz" else "hiz"
      if(marj_aile(p) == "t" && identical(p$olcek, "oran")) cikti$es_min_tur = if(p$hipotez == "esdegerlik") "esdeger_gmr" else "gmr"
      if(!is.null(p$marj_oranli)) cikti$es_min_tur = if(p$hipotez == "esdegerlik") paste0("esdeger_", p$marj_oranli) else p$marj_oranli
    }else{
      duy = if(uzlasmaci) NULL else tryCatch(en_kucuk_es(p, 0.8), error=function(e) NULL)
      if(tip == "bland_altman" && !is.null(duy)) cikti$es_min_tur = "uyum"
    }
    if(!is.null(duy) && marj_uygula(p) && p$hipotez == "esdegerlik"){
      # eşdeğerlikte mutlak değer aşağı yuvarlanır (gösterilen değerde güç en az %80)
      cikti$es_min = if(is.na(duy$deger)) NA else floor(duy$deger * 1e4 + 1e-9) / 1e4
      # oran ölçeğinde eşdeğerlik aralığının alt sınırı 1 / es_min (yukarı yuvarlanır, aralık içeride kalır)
      if(cikti$es_min_tur %in% c("esdeger_hr", "esdeger_gmr", "esdeger_rr", "esdeger_hiz", "esdeger_or")){
        cikti$es_min_alt = if(is.na(cikti$es_min)) NA else ceiling((1 / cikti$es_min) * 1e4 - 1e-9) / 1e4
      }
      cikti$es_min_yon = 0
      cikti$es_min_guc = 0.8
      duy = NULL
    }
    if(!is.null(duy)){
      # 4 basamağa H0'dan uzaklaşan yönde yuvarlanır; böylece gösterilen değerde güç en az %80'dir
      if(is.na(duy$deger)){
        cikti$es_min = NA
      }else if(duy$yon > 0){
        cikti$es_min = ceiling(duy$deger * 1e4 - 1e-9) / 1e4
      }else{
        cikti$es_min = floor(duy$deger * 1e4 + 1e-9) / 1e4
      }
      cikti$es_min_yon = duy$yon
      cikti$es_min_guc = 0.8
    }
  }
  # İki grubun tedavi ve kontrol sayıları (tahsis oranı k = n_tedavi / n_kontrol)
  if(tip %in% c("logrank_test", "cox_regression", "nb_reg", "ord_logit")){
    k = if(tip %in% c("logrank_test", "cox_regression")) p$k else p$tahsis
    cikti$n_tedavi = ceiling((cikti$n_toplam * k) / (1 + k))
    cikti$n_kontrol = cikti$n_toplam - cikti$n_tedavi
  }
  # McNemar eşitlik: kullanılan etki büyüklüğü (uyumsuz oranlardan hesaplanır, sonuç cümlesinde gösterilir)
  if(tip == "mcnemar_test" && !marj_uygula(p)) cikti$es = p$es
  # DFA: kullanılan serbestlik derecesi ve uyarı
  if(tip == "dfa_rmsea"){
    cikti$sd_model = dfa_sd_bul(p)
    cikti$uyari = dfa_uyari(p$madde_sayisi, cikti$n_toplam)
  }
  # ANCOVA: kovaryatlarla düzeltilmiş etki büyüklüğü f / sqrt(1 - R2) (sonuç cümlesinde gösterilir)
  if(tip == "ancova" && !marj_uygula(p)){
    cikti$es_duzeltilmis = yuvarla_basamak(p$es / sqrt(1 - p$cov_r2), 3)
  }
  cikti
}

# ----------------------------------------------------------------------------
# Eğri grafiği için referans değerleri
# ----------------------------------------------------------------------------
# Kullanıcının değeri her zaman ilk sırada, sonra adaylardan en çok üç tanesi
ilk_dort = function(kullanici, adaylar){
  adaylar = adaylar[!is.na(adaylar)]
  adaylar = adaylar[abs(adaylar - kullanici) > 1e-9]
  adaylar = unique(adaylar)
  sonuc = c(kullanici, adaylar)
  sonuc[1:min(4, length(sonuc))]
}

# theoretical_effect_sizes() yalnız 6 test için değer veriyordu; diğerleri için
# eğri çizimi es=NA ile hata veriyordu. Eksik türler için Cohen sınıflaması eklendi.
referans_es = function(tip){
  deger = theoretical_effect_sizes(tip)
  if(!is.null(deger)) return(deger)
  switch(tip,
         num_paired_t_test=c(0.2,0.5,0.8),
         MWW_test=c(0.2,0.5,0.8),
         one_sample_proportion_test=c(0.2,0.5,0.8),
         two_sample_independent_proportion_test=c(0.2,0.5,0.8),
         multiple_independent_proportions=c(0.1,0.3,0.5),
         cochranq=c(0.1,0.3,0.5),
         repeated_anova=c(0.1,0.25,0.4),
         ancova=c(0.1,0.25,0.4),
         factorial_anova=c(0.1,0.25,0.4),
         wilcoxon_sr=c(0.2,0.5,0.8),
         c(0.1,0.3,0.5))
}

# Dönüş: alan (p içinde değiştirilecek alan adı), degerler, etiketler
referans_listesi = function(p){
  tip = p$type
  es = p$es

  if(marj_uygula(p)){
    # Yunan harfleri \u kaçışıyla: sunucunun yerel ayarı UTF-8 olmasa da doğru kodlanır
    m = p$marj_d
    adaylar = m * c(0.75, 1.25, 1.5)
    if(p$hipotez == "esdegerlik") adaylar = adaylar[adaylar > abs(es)]
    if(p$hipotez == "ustunluk") adaylar = m * c(0.5, 0.75, 0.25)
    deg = ilk_dort(m, adaylar)
    if(marj_logolcek(p)) return(list(alan="marj_d", degerler=deg, etiketler=paste0("M=", signif(exp(deg * p$marj_olcek), 4))))
    return(list(alan="marj_d", degerler=deg, etiketler=paste0("\u03b4=", signif(deg * p$marj_olcek, 4))))
  }

  # McNemar (eşitlik): n ve güç p10 ve p01'den hesaplanır, etki büyüklüğü eğriyi değiştirmez.
  # Eğriler hassasiyet tablosundaki gibi: toplam psi = p10 + p01 sabit, fark D = p10 - p01
  # kullanıcının değeri ve 0.75, 1.25, 1.5 katı. Bir oranı negatif yapanlar çıkarılır, yerine 0.5 ve 0.25 katı gelir.
  if(tip == "mcnemar_test"){
    psi = p$p10 + p$p01
    d = p$p10 - p$p01
    adaylar = d * c(0.75, 1.25, 1.5, 0.5, 0.25)
    adaylar = adaylar[abs(adaylar) <= psi + 1e-12]
    deg = ilk_dort(d, adaylar)
    etiket = paste0("p\u2081\u2080/p\u2080\u2081=", round((psi + deg) / 2, 4), "/", round((psi - deg) / 2, 4))
    return(list(alan="mcnemar_fark", degerler=deg, etiketler=etiket))
  }

  if(tip == "aucroc" && p$two_auc){
    adaylar = c(p$auc2 - 0.2, p$auc2 - 0.1, p$auc2 + 0.1, p$auc2 + 0.2)
    adaylar = adaylar[adaylar > 0 & adaylar < 1 & abs(adaylar - es) > 1e-9]
    deg = ilk_dort(p$auc2, adaylar)
    return(list(alan="auc2", degerler=deg, etiketler=paste0("AUC2=", round(deg,3))))
  }
  if(tip == "aucroc"){
    adaylar = c(0.65, 0.70, 0.80, 0.90)
    adaylar = adaylar[adaylar > p$auc0 & adaylar < 1]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("AUC=", round(deg,3))))
  }
  if(tip == "manova_one_way" || tip == "lin_reg" || tip == "lin_reg_artis"){
    deg = ilk_dort(es, c(0.02, 0.15, 0.35, 0.5))
    return(list(alan="es", degerler=deg, etiketler=paste0("f2=", round(deg,3))))
  }
  if(tip == "log_reg" || tip == "ord_logit"){
    deg = ilk_dort(es, c(1.5, 2, 3, 5))
    return(list(alan="es", degerler=deg, etiketler=paste0("OR=", round(deg,3))))
  }
  if(tip == "poisson_reg" || tip == "nb_reg"){
    deg = ilk_dort(es, c(1.2, 1.5, 2, 3))
    return(list(alan="es", degerler=deg, etiketler=paste0("RR=", round(deg,3))))
  }
  if(tip == "ind_two_pearson"){
    deg = ilk_dort(es, c(0.1, 0.3, 0.5, 0.7))
    return(list(alan="es", degerler=deg, etiketler=paste0("q=", round(deg,3))))
  }
  if(tip == "dep_two_pearson"){
    adaylar = p$r13 + c(-0.2, -0.1, 0.1, 0.2)
    adaylar = adaylar[adaylar > -1 & adaylar < 1 & abs(adaylar - es) > 1e-9]
    deg = ilk_dort(p$r13, adaylar)
    return(list(alan="r13", degerler=deg, etiketler=paste0("r13=", round(deg,2))))
  }
  if(tip == "one_pearson"){
    adaylar = p$rho0 + sign(es - p$rho0) * c(0.1, 0.3, 0.5)
    adaylar = adaylar[adaylar > -1 & adaylar < 1]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("\u03c1=", round(deg,2))))
  }
  if(tip %in% c("kappa_uyum", "agirlikli_kappa", "icc_uyum")){
    h0 = es_h0(p)
    adaylar = h0 + sign(es - h0) * c(0.1, 0.2, 0.3, 0.4)
    adaylar = adaylar[adaylar > 0 & adaylar < 1]
    deg = ilk_dort(es, adaylar)
    simge = if(tip == "icc_uyum") "ICC=" else "\u03ba="
    return(list(alan="es", degerler=deg, etiketler=paste0(simge, round(deg,3))))
  }
  if(tip == "cronbach_alfa"){
    adaylar = p$cronbach0 + sign(es - p$cronbach0) * c(0.05, 0.1, 0.15, 0.2)
    adaylar = adaylar[adaylar > 0 & adaylar < 1]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("\u03b1=", round(deg,3))))
  }
  if(tip == "dfa_rmsea"){
    adaylar = p$rmsea0 + sign(es - p$rmsea0) * c(0.02, 0.03, 0.04, 0.05)
    adaylar = adaylar[adaylar > 1e-9]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("RMSEA=", round(deg,3))))
  }
  if(tip == "bland_altman"){
    adaylar = es * c(0.9, 1.1, 1.25)
    adaylar = adaylar[adaylar > es_h0(p)]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("\u0394=", signif(deg, 4))))
  }
  if(tip == "point_biserial"){
    deg = ilk_dort(es, c(0.1, 0.3, 0.5, 0.7))
    return(list(alan="es", degerler=deg, etiketler=paste0("r_pb=", round(deg,2))))
  }
  if(tip == "sens" || tip == "spec"){
    yon = sign(es - p$p0)
    adaylar = es - yon * c(0.05, 0.10, 0.15)
    adaylar = adaylar[adaylar > 0 & adaylar < 1 & abs(adaylar - p$p0) > 1e-9]
    deg = ilk_dort(es, adaylar)
    return(list(alan="es", degerler=deg, etiketler=paste0("p1=", round(deg,3))))
  }
  if(tip == "logrank_test" || tip == "cox_regression"){
    deg = ilk_dort(es, c(0.5, 0.65, 0.8))
    return(list(alan="es", degerler=deg, etiketler=paste0("HR=", round(deg,3))))
  }
  deg = ilk_dort(es, referans_es(tip))
  list(alan="es", degerler=deg, etiketler=as.character(round(deg,3)))
}

# Güç eğrisinde kullanılabilecek en küçük n
en_kucuk_n = function(p, istenen){
  tip = p$type
  alt_sinir = 1
  if(tip == "aucroc") alt_sinir = 2
  if(tip == "manova_one_way") alt_sinir = max(2, p$groups) + p$manova_p
  if(tip == "repeated_anova") alt_sinir = 2
  if(tip == "factorial_anova") alt_sinir = 2
  if(tip == "wilcoxon_sr") alt_sinir = wsr_en_az(p$alpha, p$alt)
  if(tip == "ancova") alt_sinir = ceiling((p$groups + p$cov_sayisi) / p$groups) + 1
  if(tip == "lin_reg") alt_sinir = p$lin_k + 2
  if(tip == "poisson_reg" || tip == "log_reg" || tip == "ord_logit" || tip == "nb_reg") alt_sinir = 4
  if(tip == "lin_reg_artis") alt_sinir = p$lin_k + 2
  if(tip %in% c("ind_two_pearson","dep_two_pearson","point_biserial","one_pearson")) alt_sinir = 4
  if(tip %in% c("sens", "spec", "kappa_uyum", "agirlikli_kappa", "icc_uyum", "cronbach_alfa")) alt_sinir = 2
  if(tip == "dfa_rmsea") alt_sinir = p$madde_sayisi + 1
  if(tip == "bland_altman") alt_sinir = 3
  max(alt_sinir, istenen)
}

# ----------------------------------------------------------------------------
# Eğri verisi: Shiny'deki multiple_results() karşılığı
#   y_eksen = "ss_graph": x = güç, y = örneklem
#   y_eksen başka: x = örneklem, y = güç
#   x_aralik: güç grafiğinde güç aralığı, diğerinde n aralığı (genel testlerde grup başına)
# Dönüş: data.frame(x, group, y)
# ----------------------------------------------------------------------------
egri_verisi = function(p, y_eksen="ss_graph", x_aralik=c(0.5, 0.95)){
  if(identical(p$goal, "uzlasmaci")) return(list(hata="uzlasmaci_yok"))
  p = varsayilanlari_doldur(p)
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))

  tip = p$type
  nog = 1
  if(!(tip %in% ozel_tipler)) nog = grup_sayisi(p)

  ref = referans_listesi(p)

  if(y_eksen == "ss_graph"){
    x_degerleri = seq(x_aralik[1], x_aralik[2], 0.01)
  }else{
    # alt sınır testin en küçük n'ine çekilince üst sınırın altında kalmasın (seq hatası)
    bas = en_kucuk_n(p, x_aralik[1])
    son = max(x_aralik[2], bas + 1)
    x_degerleri = seq(bas, son, 1)
  }

  tablo = data.frame()
  for(j in seq_along(ref$degerler)){
    pj = p
    if(ref$alan == "mcnemar_fark"){
      # McNemar: toplam sabit, fark değişir (etki büyüklüğü web arayüzündeki tanımla)
      psi = p$p10 + p$p01
      pj$p10 = (psi + ref$degerler[j]) / 2
      pj$p01 = (psi - ref$degerler[j]) / 2
      pj$es = max(pj$p10, pj$p01) / psi - 0.5
    }else{
      pj[[ref$alan]] = ref$degerler[j]
    }
    y_degerleri = rep(NA_real_, length(x_degerleri))

    for(i in seq_along(x_degerleri)){
      if(y_eksen == "ss_graph"){
        r = tryCatch(cekirdek(pj, pj$es, pj$alpha, n=NULL, power=x_degerleri[i]),
                     error=function(e) NULL)
        if(!is.null(r)){
          # Ana sonuçla aynı yuvarlama: özel testlerde testin kendi n birimi, diğerlerinde
          # grup başına n yukarı yuvarlanıp grup sayısıyla çarpılır
          if(tip %in% ozel_tipler){
            y_degerleri[i] = ceiling(r$n)
          }else{
            y_degerleri[i] = toplam_n(p, r)
          }
        }
      }else{
        r = tryCatch(cekirdek(pj, pj$es, pj$alpha, n=x_degerleri[i], power=NULL),
                     error=function(e) NULL)
        if(!is.null(r)) y_degerleri[i] = r$guc
      }
    }

    if(y_eksen == "ss_graph"){
      x_cikti = x_degerleri
    }else{
      x_cikti = n1den_toplam(p, x_degerleri)
    }
    parca = data.frame(x=x_cikti, group=ref$etiketler[j], y=y_degerleri, stringsAsFactors=FALSE)
    tablo = rbind(tablo, parca)
  }
  tablo
}

# ----------------------------------------------------------------------------
# Etki büyüklüğü hassasiyet tablosu
#   Dönüş: es (etki büyüklükleri), alfa, matris (satır: es, sütun: alfa),
#          temel_satir (mevcut es'in sırası), birim ("n" ya da "guc_yuzde")
# ----------------------------------------------------------------------------
hassasiyet = function(p, aralik_yuzde=50, adim=8){
  if(identical(p$goal, "uzlasmaci")) return(list(hata="uzlasmaci_yok"))
  p = varsayilanlari_doldur(p)
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))

  tip = p$type
  nog = 1
  if(!(tip %in% ozel_tipler)) nog = grup_sayisi(p)

  # Temel satır kullanıcının girdiği etki büyüklüğünün kendisidir (yuvarlanmaz); böylece
  # tablodaki değer ana sonuçla aynı çıkar. Diğer satırlar 4 basamağa yuvarlanır.
  if(marj_uygula(p)) return(hassasiyet_marj(p, aralik_yuzde, adim))
  if(tip == "mcnemar_test") return(hassasiyet_mcnemar(p, aralik_yuzde, adim))

  es_temel = p$es
  yuzde = aralik_yuzde / 100
  alfalar = c(0.001, 0.01, 0.05, 0.10)

  aralik = effect_size_range(tip)
  es_dizi = round(seq(es_temel * (1 - yuzde), es_temel * (1 + yuzde), length.out=adim), 4)
  if(!any(abs(es_dizi - es_temel) < 1e-12)) es_dizi = sort(c(es_dizi, es_temel))
  gecerli = es_dizi > aralik[1] & es_dizi < aralik[2]
  # DFA: H0 değerinin öbür tarafı başka bir testtir (yakın uyum / yakın olmayan uyum), o satırlar boş bırakılır
  if(tip == "dfa_rmsea") gecerli = gecerli & sign(es_dizi - p$rmsea0) == sign(es_temel - p$rmsea0)

  # Temel satır girdi_hatasi'ndan geçmiştir, aralığın tam sınırında olsa da (ör. RMSEA 0.5) hesaplanır
  gecerli[abs(es_dizi - es_temel) < 1e-12] = TRUE

  matris = matrix(NA_real_, nrow=length(es_dizi), ncol=length(alfalar))
  for(a in seq_along(alfalar)){
    for(i in seq_along(es_dizi)){
      if(!gecerli[i]) next
      if(p$goal == "n"){
        r = tryCatch(cekirdek(p, es_dizi[i], alfalar[a], n=NULL, power=p$power),
                     error=function(e) NULL)
        # Ana sonuçtaki toplam örneklemle aynı tanım: grup başına n önce yukarı yuvarlanır,
        # sonra grup sayısıyla çarpılır (toplam_n)
        if(!is.null(r)) matris[i, a] = toplam_n(p, r)
      }else{
        r = tryCatch(cekirdek(p, es_dizi[i], alfalar[a], n=p$n, power=NULL),
                     error=function(e) NULL)
        if(!is.null(r)) matris[i, a] = round(r$guc * 100, 1)
      }
    }
  }

  birim = "n"
  if(p$goal != "n") birim = "guc_yuzde"
  temel_satir = which(abs(es_dizi - es_temel) < 1e-12)
  list(es=es_dizi, alfa=alfalar, matris=matris, temel_satir=temel_satir, birim=birim)
}

# McNemar (eşitlik) hassasiyeti: n ve güç doğrudan p10 ve p01'den hesaplanır, tek bir etki
# büyüklüğünü değiştirmek sonucu değiştirmez. Satırlarda uyumsuz oranların toplamı
# psi = p10 + p01 sabit tutulur, fark D = p10 - p01 mevcut değerin ±aralik_yuzde kadarı
# değişir: p10 = (psi + D) / 2, p01 = (psi - D) / 2. D'nin işareti korunur. D = 0 ya da
# |D| > psi olan satırlar (bir oran negatif olurdu) tabloya konmaz. Sütunlar alfa. Temel satır
# kullanıcının p10, p01 çiftidir.
hassasiyet_mcnemar = function(p, aralik_yuzde=50, adim=8){
  psi = p$p10 + p$p01
  d_temel = p$p10 - p$p01
  yuzde = aralik_yuzde / 100
  alfalar = c(0.001, 0.01, 0.05, 0.10)

  d_dizi = round(seq(d_temel * (1 - yuzde), d_temel * (1 + yuzde), length.out=adim), 4)
  if(!any(abs(d_dizi - d_temel) < 1e-12)) d_dizi = sort(c(d_dizi, d_temel))
  if(d_temel < 0) d_dizi = sort(d_dizi, decreasing=TRUE)
  d_dizi = d_dizi[abs(d_dizi) > 1e-12 & abs(d_dizi) <= psi + 1e-12]
  p10_dizi = (psi + d_dizi) / 2
  p01_dizi = (psi - d_dizi) / 2

  matris = matrix(NA_real_, nrow=length(d_dizi), ncol=length(alfalar))
  for(a in seq_along(alfalar)){
    for(i in seq_along(d_dizi)){
      pi = p
      pi$p10 = p10_dizi[i]
      pi$p01 = p01_dizi[i]
      # etki büyüklüğü web arayüzündeki tanımla (n ve gücü etkilemez)
      es_i = max(pi$p10, pi$p01) / psi - 0.5
      if(p$goal == "n"){
        r = tryCatch(cekirdek(pi, es_i, alfalar[a], n=NULL, power=p$power), error=function(e) NULL)
        if(!is.null(r)) matris[i, a] = toplam_n(pi, r)
      }else{
        r = tryCatch(cekirdek(pi, es_i, alfalar[a], n=p$n, power=NULL), error=function(e) NULL)
        if(!is.null(r)) matris[i, a] = round(r$guc * 100, 1)
      }
    }
  }

  birim = "n"
  if(p$goal != "n") birim = "guc_yuzde"
  temel_satir = which(abs(d_dizi - d_temel) < 1e-12)
  list(es=d_dizi, alfa=alfalar, matris=matris, temel_satir=temel_satir, birim=birim, satir="mcnemar",
       p10=round(p10_dizi, 4), p01=round(p01_dizi, 4))
}

# Üstünlük / aşağı kalmama / eşdeğerlikte hassasiyet: satırlar marj (ham birim),
# sütunlar tek yönlü alfa. Temel satır kullanıcının marjıdır.
hassasiyet_marj = function(p, aralik_yuzde=50, adim=8){
  yuzde = aralik_yuzde / 100
  alfalar = c(0.01, 0.025, 0.05, 0.10)
  marj_temel = p$marj
  marj_dizi = round(seq(marj_temel * (1 - yuzde), marj_temel * (1 + yuzde), length.out=adim), 4)
  # sağkalımda marj (M > 1) log ölçekte değiştirilir: log(M) ± %
  if(marj_logolcek(p)){
    marj_dizi = round(exp(seq(log(marj_temel) * (1 - yuzde), log(marj_temel) * (1 + yuzde), length.out=adim)), 4)
  }
  if(!any(abs(marj_dizi - marj_temel) < 1e-12)) marj_dizi = sort(c(marj_dizi, marj_temel))
  marj_dizi = marj_dizi[marj_dizi > 0]
  if(marj_logolcek(p)) marj_dizi = marj_dizi[marj_dizi > 1]
  matris = matrix(NA_real_, nrow=length(marj_dizi), ncol=length(alfalar))
  for(a in seq_along(alfalar)){
    for(i in seq_along(marj_dizi)){
      pe = p
      pe$marj = marj_dizi[i]
      if(marj_logolcek(p)){
        pe$marj_d = log(marj_dizi[i]) / p$marj_olcek
      }else{
        pe$marj_d = marj_dizi[i] / p$marj_olcek
      }
      pe$alpha = alfalar[a]
      if(!is.null(girdi_hatasi(pe))) next
      if(p$goal == "n"){
        r = tryCatch(cekirdek(pe, pe$es, alfalar[a], n=NULL, power=p$power), error=function(e) NULL)
        if(!is.null(r)) matris[i, a] = toplam_n(pe, r)
      }else{
        r = tryCatch(cekirdek(pe, pe$es, alfalar[a], n=p$n, power=NULL), error=function(e) NULL)
        if(!is.null(r)) matris[i, a] = round(r$guc * 100, 1)
      }
    }
  }
  birim = if(p$goal == "n") "n" else "guc_yuzde"
  temel_satir = which(abs(marj_dizi - marj_temel) < 1e-12)
  list(es=marj_dizi, alfa=alfalar, matris=matris, temel_satir=temel_satir, birim=birim, satir="marj")
}

# ----------------------------------------------------------------------------
# Çoklu karşılaştırma düzeltmesi (yalnızca goal="n")
# ----------------------------------------------------------------------------
mcc = function(p, m=2, yontem="bonferroni"){
  if(identical(p$goal, "uzlasmaci")) return(list(hata="uzlasmaci_yok"))
  p = varsayilanlari_doldur(p)
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))
  if(p$goal != "n") return(list(hata="yalniz_n_hesabi"))
  if(m < 2 || m > 1000 || m != round(m)) return(list(hata="gecersiz_girdi"))

  if(yontem == "bonferroni"){
    alfa_duzeltilmis = p$alpha / m
  }else{
    alfa_duzeltilmis = p$alpha * 2 / (m + 1)
  }
  # Alt sınır yok: en küçük girdi (α = 0.001, m = 1000) 1e-6 verir ve tüm testler bu düzeyde hesaplanır.

  sonuc_orijinal = hesapla(p)
  r = cekirdek(p, p$es, alfa_duzeltilmis, n=NULL, power=p$power)
  n_duzeltilmis = toplam_n(p, r)

  list(hata=NULL, yontem=yontem, alfa_duzeltilmis=alfa_duzeltilmis,
       n_orijinal=sonuc_orijinal$n_toplam, n_duzeltilmis=n_duzeltilmis,
       ek_n=n_duzeltilmis - sonuc_orijinal$n_toplam)
}

# ----------------------------------------------------------------------------
# Bütçe tahmini
# ----------------------------------------------------------------------------
butce = function(p, kayip_yuzde=15, vaka_maliyeti=100){
  if(identical(p$goal, "uzlasmaci")) return(list(hata="uzlasmaci_yok"))
  sonuc = hesapla(p)
  if(!is.null(sonuc$hata)) return(list(hata=sonuc$hata))
  n_temel = sonuc$n_toplam
  n_duzeltilmis = ceiling(n_temel / (1 - kayip_yuzde / 100))
  list(hata=NULL, n_temel=n_temel, n_duzeltilmis=n_duzeltilmis,
       toplam_maliyet=n_duzeltilmis * vaka_maliyeti)
}
