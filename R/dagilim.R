# ============================================================================
# Güç, 1. tip hata (alfa) ve 2. tip hata (beta) ilişkisini gösteren dağılım verisi
# H0 altındaki ve H1 altındaki test istatistiği dağılımı, kritik değer(ler) ve alanlar.
#
# t, F ve ki-kare testlerinde dağılım parametreleri (serbestlik derecesi ve merkezsellik
# parametresi) hesap fonksiyonlarındaki formüllerle aynıdır.
# Diğer testlerde (z yaklaşımı) kayma değeri, hesaplanan güçten geri çözülür; bu çizim
# "yaklaşık"tır ve kayma testin gerçek parametresi değildir.
# wsspas paketinin parçasıdır (paket/R), diğer çekirdek dosyalarıyla aynı ad alanında çalışır.
# ============================================================================

# Örneklem: hesapla() ile aynı kural (goal = "n" ise bulunan n, değilse girilen n)
dagilim_n = function(p){
  if(p$goal != "n") return(p$n)
  r1 = cekirdek(p, p$es, p$alpha, n=NULL, power=p$power)
  if(p$type %in% yuvarlanmayan_tipler && !marj_uygula(p)) return(r1$n)
  ceiling(r1$n)
}

# Test türüne göre dağılım ailesi ve parametreleri.
# Dönüş: list(aile = "t" | "F" | "khi2" | "z", df1, df2, ncp (z ailesinde NA), yaklasik)
dagilim_parametreleri = function(p, n){
  tip = p$type
  es = p$es

  if(tip == "one_sample_t_test" || tip == "num_paired_t_test"){
    return(list(aile="t", df1=n - 1, df2=NA, ncp=es * sqrt(n), yaklasik=FALSE))
  }
  # n grup 1 örneklemidir; grup 2 = ceiling(tahsis x n) (tahsis 1 iken n)
  if(tip == "num_independent_t_test" || tip == "MWW_test"){
    k = if(is.null(p$tahsis)) 1 else p$tahsis
    n2 = if(k == 1) n else n2_tamsayi(k, n)
    w = 1
    if(tip == "MWW_test") w = switch(p$dist, Normal=pi/3, Laplace=2/3, Logistic=9/(pi^2))
    n1e = n / w
    n2e = n2 / w
    return(list(aile="t", df1=n1e + n2e - 2, df2=NA, ncp=es * sqrt(n1e * n2e / (n1e + n2e)),
                yaklasik=(tip == "MWW_test")))
  }
  if(tip == "independent_one_way_anova"){
    g = p$groups
    return(list(aile="F", df1=g - 1, df2=(n - 1) * g, ncp=g * n * es^2, yaklasik=FALSE))
  }
  if(tip == "repeated_anova"){
    g = p$groups
    m = p$olcum_sayisi
    rho = p$cor_meas
    eps = p$epsilon
    N = g * n
    if(p$effect_type == "btwn_effect"){
      df1 = g - 1
      df2 = N - g
      ncp = es^2 * N * m / (1 + (m - 1) * rho)
    }else{
      if(p$effect_type == "wthn_effect") df1 = (m - 1) * eps else df1 = (g - 1) * (m - 1) * eps
      df2 = (N - g) * (m - 1) * eps
      ncp = es^2 * N * m * eps / (1 - rho)
    }
    return(list(aile="F", df1=df1, df2=df2, ncp=ncp, yaklasik=FALSE))
  }
  if(tip == "factorial_anova"){
    dz = faktoriyel_duzen(p)
    N = dz$hucre * n
    return(list(aile="F", df1=dz$df1, df2=N - dz$hucre, ncp=es^2 * N, yaklasik=FALSE))
  }
  if(tip == "ancova"){
    g = p$groups
    N = g * n
    return(list(aile="F", df1=g - 1, df2=N - g - p$cov_sayisi,
                ncp=(es / sqrt(1 - p$cov_r2))^2 * N, yaklasik=FALSE))
  }
  if(tip == "manova_one_way"){
    # Pillai izi tek F yaklaşımı (Muller ve Peterson 1984; Muller vd. 1992): s = min(p, k-1), sd2 = s(n-k-p+s), ncp = f2 * sd2
    k = max(2, p$groups)
    pp = p$manova_p
    s_deger = min(pp, k - 1)
    df2 = s_deger * (n - k - pp + s_deger)
    return(list(aile="F", df1=pp * (k - 1), df2=df2, ncp=es * df2, yaklasik=FALSE))
  }
  if(tip == "lin_reg"){
    return(list(aile="F", df1=p$lin_k, df2=n - p$lin_k - 1, ncp=es * n, yaklasik=FALSE))
  }
  if(tip == "lin_reg_artis"){
    return(list(aile="F", df1=p$lin_test, df2=n - p$lin_k - 1, ncp=es * n, yaklasik=FALSE))
  }
  if(tip == "contingency_table_2xn" || tip == "contingency_table_mxn"){
    return(list(aile="khi2", df1=p$df, df2=NA, ncp=n * es^2, yaklasik=FALSE))
  }
  if(tip == "cochranq"){
    return(list(aile="khi2", df1=p$groups - 1, df2=NA, ncp=n * es^2, yaklasik=TRUE))
  }
  if(tip == "multiple_independent_proportions"){
    g = p$groups
    return(list(aile="khi2", df1=g - 1, df2=NA, ncp=n * g * (g - 1) * es^2, yaklasik=FALSE))
  }
  # Kalan testler normal (z) yaklaşımıyla çalışır; kayma güçten çözülür
  list(aile="z", df1=NA, df2=NA, ncp=NA, yaklasik=TRUE)
}

# Aile ve parametrelere göre yoğunluk, dağılım ve kantil işlevleri (H0: ncp = 0, H1: ncp)
dagilim_yogunluk = function(aile, x, df1, df2, ncp){
  if(aile == "t") return(dt(x, df=df1, ncp=ncp))
  if(aile == "F") return(df(x, df1=df1, df2=df2, ncp=ncp))
  if(aile == "khi2") return(dchisq(x, df=df1, ncp=ncp))
  dnorm(x, mean=ncp, sd=1)
}

dagilim_sag_kuyruk = function(aile, c0, df1, df2, ncp){
  if(aile == "t") return(pt(c0, df=df1, ncp=ncp, lower.tail=FALSE))
  if(aile == "F") return(pf(c0, df1=df1, df2=df2, ncp=ncp, lower.tail=FALSE))
  if(aile == "khi2") return(pchisq(c0, df=df1, ncp=ncp, lower.tail=FALSE))
  pnorm(c0, mean=ncp, sd=1, lower.tail=FALSE)
}

dagilim_sol_kuyruk = function(aile, c0, df1, df2, ncp){
  if(aile == "t") return(pt(c0, df=df1, ncp=ncp, lower.tail=TRUE))
  pnorm(c0, mean=ncp, sd=1, lower.tail=TRUE)
}

dagilim_kantil = function(aile, olasilik, df1, df2, ncp){
  # Merkezil olmayan t kantilinde "tam duyarlılık sağlanamadı" uyarısı çizim aralığı için önemsizdir
  if(aile == "t") return(suppressWarnings(qt(olasilik, df=df1, ncp=ncp)))
  if(aile == "F") return(qf(olasilik, df1=df1, df2=df2, ncp=ncp))
  if(aile == "khi2") return(qchisq(olasilik, df=df1, ncp=ncp))
  qnorm(olasilik, mean=ncp, sd=1)
}

# Kritik değer: H0 altında, iki yönlü testte alfa/2 her kuyrukta
dagilim_kritik = function(aile, alfa, iki_yonlu, df1, df2){
  if(aile %in% c("F", "khi2")) iki_yonlu = FALSE
  if(iki_yonlu) return(dagilim_kantil(aile, 1 - alfa / 2, df1, df2, 0))
  dagilim_kantil(aile, 1 - alfa, df1, df2, 0)
}

# Grafikteki güç: H1 altında kritik bölgenin olasılığı
dagilim_guc = function(aile, kritik, iki_yonlu, df1, df2, ncp){
  if(aile %in% c("F", "khi2")) iki_yonlu = FALSE
  guc = dagilim_sag_kuyruk(aile, kritik, df1, df2, ncp)
  if(iki_yonlu) guc = guc + dagilim_sol_kuyruk(aile, -kritik, df1, df2, ncp)
  guc
}

# z ailesi: hesaplanan güçten kayma (merkezsellik) değerini çözer; çözülemezse NA
dagilim_kayma_coz = function(guc, alfa, iki_yonlu){
  kritik = dagilim_kritik("z", alfa, iki_yonlu, NA, NA)
  fark = function(delta) dagilim_guc("z", kritik, iki_yonlu, NA, NA, delta) - guc
  if(!is.finite(guc) || guc <= alfa * 0.5 || guc >= 1 - 1e-9) return(NA)
  if(fark(0) > 0) return(NA)
  tryCatch(uniroot(fark, c(0, 60))$root, error=function(e) NA)
}

# Ana işlev: dönüş list(hata=kod) ya da çizim verisi
dagilim_verisi = function(p){
  if(p$type %in% pm_tipleri) return(list(hata="desteklenmiyor"))
  p = varsayilanlari_doldur(p)
  # Uzlaşmacı analiz: dağılım, bulunan alfa ile güç hesabı gibi çizilir
  if(identical(p$goal, "uzlasmaci")){
    u = uzlasmaci_hazirla(p)
    if(!is.null(u$hata)) return(list(hata=u$hata))
    p = u$p
  }
  hata = girdi_hatasi(p)
  if(!is.null(hata)) return(list(hata=hata))

  # Eşdeğerlik (iki tek yönlü test): iki kritik değerli çizim henüz yok
  if(marj_uygula(p) && p$hipotez == "esdegerlik") return(list(hata="dagilim_esdeger"))
  # Bland-Altman: karar iki uyum sınırının güven aralığına birlikte dayanır, tek bir test istatistiği yoktur
  if(p$type == "bland_altman") return(list(hata="dagilim_ba"))
  # DFA: H0 altındaki dağılım da merkezi olmayan ki-karedir, bu grafik merkezi H0 dağılımı içindir
  if(p$type == "dfa_rmsea") return(list(hata="dagilim_dfa"))

  n = dagilim_n(p)
  guc_rapor = cekirdek(p, p$es, p$alpha, n=n, power=NULL)$guc
  alfa = p$alpha
  iki_yonlu = (p$alt == "two.sided")
  if(marj_uygula(p)){
    # Üstünlük / aşağı kalmama: H0 sınırına (d0) göre kaydırılmış tek yönlü t testi
    iki_yonlu = FALSE
    d0 = if(p$hipotez == "ustunluk") p$marj_d else -p$marj_d
    p$es = p$es - d0
  }
  # Tek yönlü testte yön, etki büyüklüğünün H0 değerine göre işaretidir (cekirdek ile aynı kural).
  # Hesap üst kuyruk biçiminde yapılır; yön negatifse çizim sonunda aynalanır (kritik bölge sol kuyrukta).
  sol_kuyruk = FALSE
  if(!marj_uygula(p) && !iki_yonlu){
    if(p$type == "mcnemar_test"){
      yon = sign(p$p10 - p$p01)
    }else{
      h0 = es_h0(p)
      if(is.null(h0)) h0 = 0
      yon = sign(p$es - h0)
    }
    sol_kuyruk = (yon < 0)
    if(p$type %in% c("one_sample_t_test", "num_independent_t_test", "MWW_test", "num_paired_t_test",
                     "two_sample_independent_proportion_test")){
      p$es = abs(p$es)
    }
  }
  if(p$type %in% c("contingency_table_2xn", "contingency_table_mxn", "cochranq", "multiple_independent_proportions",
                   "independent_one_way_anova", "repeated_anova", "ancova", "factorial_anova", "manova_one_way", "lin_reg", "lin_reg_artis")){
    iki_yonlu = FALSE
  }

  par = dagilim_parametreleri(p, n)
  # ANCOVA (iki grup) üstünlük / aşağı kalmama: kovaryatla düzeltilmiş t testi
  if(marj_uygula(p) && p$type == "ancova"){
    sisme = 1 + p$cov_sayisi / (2 * n - p$cov_sayisi - 3)
    par = list(aile="t", df1=2 * n - 2 - p$cov_sayisi, df2=NA, ncp=p$es * sqrt(n / 2) / sqrt(sisme), yaklasik=FALSE)
  }
  aile = par$aile
  df1 = par$df1
  df2 = par$df2
  ncp = par$ncp
  kaynak = "kuramsal"
  if(aile == "z"){
    ncp = dagilim_kayma_coz(guc_rapor, alfa, iki_yonlu)
    kaynak = "gucten"
  }
  gecerli = is.finite(ncp)
  if(aile != "z") gecerli = gecerli && is.finite(df1) && df1 > 0
  if(aile == "F") gecerli = gecerli && is.finite(df2) && df2 > 0
  if(!isTRUE(gecerli)) return(list(hata="dagilim_yok"))

  kritik = dagilim_kritik(aile, alfa, iki_yonlu, df1, df2)
  guc_cizim = dagilim_guc(aile, kritik, iki_yonlu, df1, df2, ncp)
  if(!is.finite(guc_cizim) || abs(guc_cizim - guc_rapor) > 0.005) return(list(hata="dagilim_tutarsiz"))

  # x aralığı: H0 ve H1 kütlesinin büyük bölümü + kritik değerler
  if(aile %in% c("F", "khi2")){
    alt_sinir = 0
    ust_sinir = max(dagilim_kantil(aile, 0.99, df1, df2, ncp), dagilim_kantil(aile, 0.995, df1, df2, 0), kritik * 1.6)
  }else{
    alt_sinir = min(dagilim_kantil(aile, 0.0005, df1, df2, 0), dagilim_kantil(aile, 0.0005, df1, df2, ncp))
    ust_sinir = max(dagilim_kantil(aile, 0.9995, df1, df2, 0), dagilim_kantil(aile, 0.9995, df1, df2, ncp))
  }
  x = seq(alt_sinir, ust_sinir, length.out=400)
  if(aile %in% c("F", "khi2")) x[1] = ust_sinir * 1e-4
  kritik = signif(kritik, 6)  # x ızgarasıyla aynı yuvarlama: alanların sınırı ızgarada tam yer alır
  kritik_noktalar = kritik
  if(iki_yonlu) kritik_noktalar = c(-kritik, kritik)
  x = sort(unique(c(x, kritik_noktalar)))

  f0 = dagilim_yogunluk(aile, x, df1, df2, 0)
  f1 = dagilim_yogunluk(aile, x, df1, df2, ncp)
  f0[!is.finite(f0)] = NA
  f1[!is.finite(f1)] = NA

  # y ekseni üst sınırı H1 tepe değerine göre; H0 bundan yüksekse (F, ki-kare, küçük sd) kırpılır
  tepe1 = max(f1, na.rm=TRUE)
  tepe0 = max(f0, na.rm=TRUE)
  y_ust = max(tepe1, min(tepe0, 1.6 * tepe1)) * 1.12
  kirpildi = tepe0 > y_ust
  f0 = pmin(f0, y_ust * 3)
  f1 = pmin(f1, y_ust * 3)

  # negatif yön: istatistiğin işareti çevrilir (x ekseni aynalanır, kritik değer negatif olur)
  if(sol_kuyruk && aile %in% c("t", "z")){
    x = -rev(x)
    f0 = rev(f0)
    f1 = rev(f1)
    kritik_noktalar = -kritik_noktalar
    ncp = -ncp
  }else{
    sol_kuyruk = FALSE
  }

  list(
    aile=aile, df1=df1, df2=if(is.na(df2)) NULL else df2, ncp=ncp, ncp_kaynak=kaynak,
    iki_yonlu=iki_yonlu, sol_kuyruk=sol_kuyruk, kritik=I(kritik_noktalar), alfa=alfa,  # I(): tek değer de dizi olarak serileşir
    guc=round(guc_rapor, 3), beta=round(1 - guc_rapor, 3),
    yaklasik=isTRUE(par$yaklasik), kirpildi=kirpildi, y_ust=y_ust,
    n=n, x=signif(x, 6), f0=signif(f0, 5), f1=signif(f1, 5)
  )
}
