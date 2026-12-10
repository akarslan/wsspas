# ============================================================================
# Etki büyüklüğü hesaplayıcıları
# Web arayüzündeki "Etki büyüklüğünün hesaplanması" penceresinin hesapları.
# 3.6.0'a kadar tarayıcıda (web/src/hesaplayici.ts) yapılıyordu, 4.0.0'da pakete
# taşındı. Formüller ve denetimler o kodla aynıdır (paket/tests/etki_hesaplayici.R
# TypeScript çıktılarıyla birebir karşılaştırır). Sonuç 5 ondalığa yuvarlanır.
# Hata kodları: es_bos (boş ya da geçersiz giriş), es_oran_toplami (McNemar)
# Ek tür "mcnemar_oranlari": girdi formunda p10 ve p01'den McNemar etki büyüklüğü
# ============================================================================

# Boş ya da sayı olmayan değer NaN olur, virgül ondalık ayracı kabul edilir
sayi = function(x){
  if(is.null(x) || length(x) != 1 || is.na(x)) return(NaN)
  if(is.numeric(x)) return(as.numeric(x))
  if(!is.character(x)) return(NaN)
  metin = sub(",", ".", trimws(x), fixed=TRUE)
  if(metin == "") return(NaN)
  deger = suppressWarnings(as.numeric(metin))
  if(is.na(deger)) return(NaN)
  deger
}

# JavaScript Math.round ile aynı yuvarlama (yarım değer yukarı)
yuvarla_basamak = function(x, basamak){
  floor(x * 10^basamak + 0.5) / 10^basamak
}

yuvarla5 = function(x){
  yuvarla_basamak(x, 5)
}

gecerli = function(...){
  degerler = c(...)
  all(is.finite(degerler))
}

# Tablo: satır listesi (her satır metin ya da sayı vektörü) ya da matris -> sayı satırları
tablo_sayilari = function(tablo){
  if(is.null(tablo) || length(tablo) == 0) return(NULL)
  satirlar = list()
  if(is.matrix(tablo)){
    for(i in seq_len(nrow(tablo))) satirlar[[i]] = tablo[i, ]
  }else{
    for(i in seq_along(tablo)) satirlar[[i]] = unlist(tablo[[i]])
  }
  sonuc = list()
  for(i in seq_along(satirlar)){
    satir = satirlar[[i]]
    yeni = numeric(length(satir))
    for(j in seq_along(satir)) yeni[j] = sayi(satir[[j]])
    sonuc[[i]] = yeni
  }
  sonuc
}

tablo_gecerli = function(t){
  for(satir in t){
    if(!all(is.finite(satir))) return(FALSE)
  }
  TRUE
}

# McNemar etki büyüklüğü uyumsuz oranlardan: max(p10, p01) / (p10 + p01) - 0.5
# Oranlar geçersizse NULL
mcnemar_es = function(p10, p01){
  if(!is.numeric(p10) || !is.numeric(p01) || length(p10) != 1 || length(p01) != 1) return(NULL)
  if(!is.finite(p10) || !is.finite(p01)) return(NULL)
  toplam = p10 + p01
  if(toplam <= 0 || toplam >= 1) return(NULL)
  max(p10, p01) / toplam - 0.5
}

# Wan vd. (2014): ortanca ve çeyreklerden ortalama ve standart sapma (4 ondalık)
wan_kestirim = function(q1, ortanca, q3, n){
  q1 = sayi(q1)
  ortanca = sayi(ortanca)
  q3 = sayi(q3)
  n = sayi(n)
  if(!gecerli(q1, ortanca, q3, n) || n < 2 || q3 <= q1) return(list(hata="es_bos"))
  ort = (q1 + ortanca + q3) / 3
  sd = (q3 - q1) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
  list(ort=yuvarla_basamak(ort, 4), sd=yuvarla_basamak(sd, 4))
}

# Varyanslardan Cohen f = sqrt(gruplar arası varyans / grup içi varyans)
f_varyanstan = function(v){
  vb = sayi(v$vb)
  vw = sayi(v$vw)
  if(!gecerli(vb, vw) || vb < 0 || vw <= 0) return(NULL)
  yuvarla5(sqrt(vb / vw))
}

# ---------------------------------------------------------------------------
# Ana işlev: tip (test kimliği), v (alan değerleri), tablolar (ad -> tablo)
# Sonuç: list(es=, alanlar=list(...)) ya da list(hata=kod)
# ---------------------------------------------------------------------------
etki_hesapla = function(tip, v, tablolar=list()){
  hata = list(hata="es_bos")
  if(is.null(v)) v = list()
  if(is.null(tablolar)) tablolar = list()

  if(identical(tip, "one_sample_t_test")){
    kitle = sayi(v$kitle_ort)
    ornek = sayi(v$ornek_ort)
    sd = sayi(v$sd)
    if(!gecerli(kitle, ornek, sd) || sd <= 0) return(hata)
    return(list(es=yuvarla5(abs((kitle - ornek) / sd))))
  }

  if(tip %in% c("num_independent_t_test", "MWW_test")){
    m1 = sayi(v$m1)
    m2 = sayi(v$m2)
    sd1 = sayi(v$sd1)
    sd2 = sayi(v$sd2)
    if(!gecerli(m1, m2, sd1, sd2)) return(hata)
    ortak_sd = sqrt((sd1 * sd1 + sd2 * sd2) / 2)
    if(ortak_sd <= 0) return(hata)
    return(list(es=yuvarla5(abs((m1 - m2) / ortak_sd))))
  }

  if(identical(tip, "factorial_anova")){
    if(identical(v$yontem, "varyans")){
      f = f_varyanstan(v)
      if(is.null(f)) return(hata)
      return(list(es=f))
    }
    eta2 = sayi(v$eta2)
    if(!gecerli(eta2) || eta2 <= 0 || eta2 >= 1) return(hata)
    return(list(es=yuvarla5(sqrt(eta2 / (1 - eta2)))))
  }

  if(tip %in% c("num_paired_t_test", "wilcoxon_sr")){
    if(identical(v$yontem, "bilinen")){
      fark = sayi(v$fark_ort)
      sd = sayi(v$fark_sd)
      if(!gecerli(fark, sd) || sd <= 0) return(hata)
      return(list(es=yuvarla5(abs(fark / sd))))
    }
    m1 = sayi(v$m1)
    m2 = sayi(v$m2)
    sd1 = sayi(v$sd1)
    sd2 = sayi(v$sd2)
    r = sayi(v$r)
    if(!gecerli(m1, m2, sd1, sd2, r)) return(hata)
    fark_var = sd1 * sd1 + sd2 * sd2 - 2 * sd1 * sd2 * r
    if(fark_var <= 0) return(hata)
    return(list(es=yuvarla5(abs((m1 - m2) / sqrt(fark_var)))))
  }

  if(identical(tip, "repeated_anova")){
    if(identical(v$yontem, "ortalama")){
      # satır: grup, sütun: ölçüm. Etki tipi ana formdaki seçimdir (v$etki).
      t = tablo_sayilari(tablolar$rm_ort)
      sd = sayi(v$sd)
      if(is.null(t) || !tablo_gecerli(t) || !gecerli(sd) || sd <= 0) return(hata)
      g = length(t)
      m = length(t[[1]])
      satir_ort = numeric(g)
      sutun_ort = numeric(m)
      for(i in 1:g) satir_ort[i] = mean(t[[i]])
      for(j in 1:m){
        top = 0
        for(i in 1:g) top = top + t[[i]][j]
        sutun_ort[j] = top / g
      }
      genel = mean(satir_ort)
      kare_ort = 0
      if(identical(v$etki, "btwn_effect")){
        for(i in 1:g) kare_ort = kare_ort + (satir_ort[i] - genel)^2
        kare_ort = kare_ort / g
      }else if(identical(v$etki, "interaction_effect")){
        for(i in 1:g){
          for(j in 1:m) kare_ort = kare_ort + (t[[i]][j] - satir_ort[i] - sutun_ort[j] + genel)^2
        }
        kare_ort = kare_ort / (g * m)
      }else{
        for(j in 1:m) kare_ort = kare_ort + (sutun_ort[j] - genel)^2
        kare_ort = kare_ort / m
      }
      return(list(es=yuvarla5(sqrt(kare_ort) / sd)))
    }
    f = f_varyanstan(v)
    if(is.null(f)) return(hata)
    return(list(es=f))
  }

  if(identical(tip, "ancova")){
    # Etki büyüklüğü kovaryatsız (düzeltilmemiş) Cohen f'dir. R2 girilirse forma aktarılır.
    cikti = list(es=0)
    if(identical(v$yontem, "ortalama")){
      t = tablo_sayilari(tablolar$ancova_ort)
      sd = sayi(v$sd)
      if(is.null(t) || !tablo_gecerli(t) || !gecerli(sd) || sd <= 0) return(hata)
      ort = t[[1]]
      genel = mean(ort)
      kare_ort = 0
      for(i in seq_along(ort)) kare_ort = kare_ort + (ort[i] - genel)^2
      kare_ort = kare_ort / length(ort)
      cikti$es = yuvarla5(sqrt(kare_ort) / sd)
    }else{
      f = f_varyanstan(v)
      if(is.null(f)) return(hata)
      cikti$es = f
    }
    r2_metni = if(is.null(v$r2)) "" else trimws(as.character(v$r2))
    if(r2_metni != ""){
      r2 = sayi(v$r2)
      if(!gecerli(r2) || r2 < 0 || r2 >= 1) return(hata)
      cikti$alanlar = list(cov_r2=yuvarla5(r2))
    }
    return(cikti)
  }

  if(identical(tip, "independent_one_way_anova")){
    if(identical(v$yontem, "varyans")){
      f = f_varyanstan(v)
      if(is.null(f)) return(hata)
      return(list(es=f))
    }
    if(identical(v$yontem, "ortalama")){
      t = tablo_sayilari(tablolar$anova_ort)
      if(is.null(t) || length(t) < 3 || !tablo_gecerli(t)) return(hata)
      ortalamalar = t[[1]]
      sdler = t[[2]]
      nler = t[[3]]
      g = length(ortalamalar)
      n_toplam = sum(nler)
      if(n_toplam <= 0) return(hata)
      genel_ort = 0
      for(i in 1:g) genel_ort = genel_ort + (nler[i] / n_toplam) * ortalamalar[i]
      arasi = 0
      icinde = 0
      for(i in 1:g){
        arasi = arasi + (nler[i] / n_toplam) * (ortalamalar[i] - genel_ort)^2
        icinde = icinde + sdler[i]^2
      }
      sd_arasi = sqrt(arasi)
      sd_ici = sqrt(icinde / g)
      if(sd_ici <= 0) return(hata)
      return(list(es=yuvarla5(sd_arasi / sd_ici)))
    }
    # ortalamaların dağılım aralığı
    t = tablo_sayilari(tablolar$anova_sd)
    aralik = sayi(v$aralik)
    if(is.null(t) || length(t) < 2 || !tablo_gecerli(t) || !gecerli(aralik)) return(hata)
    sdler = t[[1]]
    nler = t[[2]]
    g = length(sdler)
    pay = 0
    for(i in 1:g) pay = pay + (nler[i] - 1) * sdler[i]^2
    payda = sum(nler) - g
    if(payda <= 0 || pay <= 0) return(hata)
    return(list(es=yuvarla5(aralik / sqrt(pay / payda))))
  }

  if(tip %in% c("one_sample_proportion_test", "two_sample_independent_proportion_test")){
    if(tip == "one_sample_proportion_test"){
      a = sayi(v$ornek_oran)
      b = sayi(v$kitle_oran)
    }else{
      a = sayi(v$oran1)
      b = sayi(v$oran2)
    }
    if(!gecerli(a, b) || a < 0 || a > 1 || b < 0 || b > 1) return(hata)
    return(list(es=yuvarla5(abs(2 * asin(sqrt(a)) - 2 * asin(sqrt(b))))))
  }

  if(tip %in% c("contingency_table_mxn", "contingency_table_2xn")){
    t = tablo_sayilari(tablolar$capraz)
    if(is.null(t) || !tablo_gecerli(t)) return(hata)
    satir = length(t)
    sutun = length(t[[1]])
    for(s in t){
      if(any(s <= 0)) return(hata)
    }
    # Pearson ki-kare, düzeltmesiz
    satir_toplam = numeric(satir)
    sutun_toplam = numeric(sutun)
    genel = 0
    for(i in 1:satir){
      satir_toplam[i] = sum(t[[i]])
      for(j in 1:sutun){
        sutun_toplam[j] = sutun_toplam[j] + t[[i]][j]
        genel = genel + t[[i]][j]
      }
    }
    ki_kare = 0
    for(i in 1:satir){
      for(j in 1:sutun){
        beklenen = (satir_toplam[i] * sutun_toplam[j]) / genel
        ki_kare = ki_kare + (t[[i]][j] - beklenen)^2 / beklenen
      }
    }
    return(list(es=yuvarla5(sqrt(ki_kare / genel)), alanlar=list(df=(satir - 1) * (sutun - 1))))
  }

  if(identical(tip, "mcnemar_test")){
    # 2x2 çapraz tablo: p10 = [1,2] hücresi, p01 = [2,1] hücresi (toplama bölünmüş)
    t = tablo_sayilari(tablolar$mcnemar)
    if(is.null(t) || length(t) < 2 || !tablo_gecerli(t)) return(hata)
    genel = t[[1]][1] + t[[1]][2] + t[[2]][1] + t[[2]][2]
    if(genel <= 0 || t[[1]][2] < 0 || t[[2]][1] < 0) return(hata)
    p10 = t[[1]][2] / genel
    p01 = t[[2]][1] / genel
    od = p10 + p01
    if(od <= 0 || od >= 1) return(list(hata="es_oran_toplami"))
    return(list(alanlar=list(p10=yuvarla5(p10), p01=yuvarla5(p01))))
  }

  if(identical(tip, "multiple_independent_proportions")){
    t = tablo_sayilari(tablolar$oranlar)
    if(is.null(t) || !tablo_gecerli(t)) return(hata)
    oranlar = t[[1]]
    g = length(oranlar)
    if(any(oranlar <= 0 | oranlar >= 1)) return(hata)
    ort = mean(oranlar)
    toplam_deger = 0
    for(i in 1:g){
      pi = oranlar[i]
      parca = (pi * (log(ort) - log(pi)) + (1 - pi) * (log(1 - ort) - log(1 - pi))) / (g * (g - 1))
      toplam_deger = toplam_deger + -2 * parca
    }
    return(list(es=yuvarla5(sqrt(toplam_deger))))
  }

  if(identical(tip, "cochranq")){
    t = tablo_sayilari(tablolar$oranlar)
    if(is.null(t) || !tablo_gecerli(t)) return(hata)
    oranlar = t[[1]]
    if(length(oranlar) < 3) return(hata)
    if(any(oranlar <= 0 | oranlar >= 1)) return(hata)
    ort = mean(oranlar)
    kareler = 0
    for(o in oranlar) kareler = kareler + (o - ort)^2
    return(list(es=yuvarla5(sqrt(kareler / (ort * (1 - ort))))))
  }

  if(identical(tip, "manova_one_way")){
    eta2 = sayi(v$eta2)
    if(!gecerli(eta2) || eta2 < 0 || eta2 >= 1) return(hata)
    return(list(es=yuvarla5(eta2 / (1 - eta2))))
  }

  if(identical(tip, "lin_reg")){
    r2 = sayi(v$r2)
    if(!gecerli(r2) || r2 < 0 || r2 >= 1) return(hata)
    return(list(es=yuvarla5(r2 / (1 - r2))))
  }

  if(identical(tip, "lin_reg_artis")){
    # f2 = (R2_tam - R2_küçük) / (1 - R2_tam)
    tam = sayi(v$r2_tam)
    kucuk = sayi(v$r2_kucuk)
    if(!gecerli(tam, kucuk) || kucuk < 0 || tam >= 1 || tam <= kucuk) return(hata)
    return(list(es=yuvarla5((tam - kucuk) / (1 - tam))))
  }

  if(identical(tip, "log_reg")){
    # OR = (P1/(1-P1)) / (P0/(1-P0)); P0 ayrıca forma aktarılır
    p0 = sayi(v$P0)
    p1 = sayi(v$P1)
    if(!gecerli(p0, p1) || p0 <= 0 || p0 >= 1 || p1 <= 0 || p1 >= 1 || p0 == p1) return(hata)
    or = p1 / (1 - p1) / (p0 / (1 - p0))
    return(list(es=yuvarla5(or), alanlar=list(P0=yuvarla5(p0))))
  }

  if(identical(tip, "poisson_reg")){
    # RR = hız(X=1) / hız(X=0); X = 0 grubundaki hız temel hız olarak forma aktarılır
    h0 = sayi(v$hiz0)
    h1 = sayi(v$hiz1)
    if(!gecerli(h0, h1) || h0 <= 0 || h1 <= 0 || h0 == h1) return(hata)
    return(list(es=yuvarla5(h1 / h0), alanlar=list(temel_hiz=yuvarla5(h0))))
  }

  if(identical(tip, "ind_two_pearson")){
    r1 = sayi(v$r1)
    r2 = sayi(v$r2)
    if(!gecerli(r1, r2) || abs(r1) >= 1 || abs(r2) >= 1 || r1 == r2) return(hata)
    return(list(es=yuvarla5(atanh(r1) - atanh(r2))))
  }

  if(identical(tip, "dep_two_pearson")){
    r12 = sayi(v$r12)
    r13 = sayi(v$r13)
    if(!gecerli(r12, r13) || abs(r12) >= 1 || abs(r13) >= 1 || r12 == r13) return(hata)
    return(list(es=yuvarla5(r12), alanlar=list(r13=yuvarla5(r13))))
  }

  if(identical(tip, "point_biserial")){
    m1 = sayi(v$m1)
    m0 = sayi(v$m0)
    sd = sayi(v$sd)
    p = sayi(v$p)
    if(!gecerli(m1, m0, sd, p) || sd <= 0 || p <= 0 || p >= 1) return(hata)
    return(list(es=yuvarla5(((m1 - m0) / sd) * sqrt(p * (1 - p)))))
  }

  if(identical(tip, "sens")){
    tp = sayi(v$tp)
    fn = sayi(v$fn)
    if(!gecerli(tp, fn) || tp < 0 || fn < 0 || tp + fn <= 0) return(hata)
    return(list(es=yuvarla5(tp / (tp + fn))))
  }

  if(identical(tip, "spec")){
    tn = sayi(v$tn)
    fp = sayi(v$fp)
    if(!gecerli(tn, fp) || tn < 0 || fp < 0 || tn + fp <= 0) return(hata)
    return(list(es=yuvarla5(tn / (tn + fp))))
  }

  if(identical(tip, "aucroc")){
    hasta = sayi(v$ort_hasta)
    saglikli = sayi(v$ort_saglikli)
    sd = sayi(v$sd)
    if(!gecerli(hasta, saglikli, sd) || sd <= 0) return(hata)
    return(list(es=yuvarla5(pnorm((hasta - saglikli) / (sd * sqrt(2))))))
  }

  if(tip %in% c("logrank_test", "cox_regression")){
    if(identical(v$yontem, "ortanca")){
      tedavi = sayi(v$med_tedavi)
      kontrol = sayi(v$med_kontrol)
      if(!gecerli(tedavi, kontrol) || tedavi <= 0 || kontrol <= 0) return(hata)
      hr = kontrol / tedavi
    }else{
      tedavi = sayi(v$sag_tedavi)
      kontrol = sayi(v$sag_kontrol)
      if(!gecerli(tedavi, kontrol) || tedavi <= 0 || tedavi >= 1 || kontrol <= 0 || kontrol >= 1) return(hata)
      hr = log(tedavi) / log(kontrol)
    }
    return(list(es=yuvarla5(hr)))
  }

  # Girdi formundaki McNemar alanı: uyumsuz oranlardan etki büyüklüğü (yuvarlanmaz, çekirdekle aynı)
  if(identical(tip, "mcnemar_oranlari")){
    es = mcnemar_es(sayi(v$p10), sayi(v$p01))
    if(is.null(es)) return(list(hata="es_oran_toplami"))
    return(list(es=es))
  }

  hata
}
