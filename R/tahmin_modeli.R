# ============================================================================
# Tahmin modeli planlaması: asgari örneklem büyüklüğü (alt sınır)
# Bu testler hipotez testi değildir: güç, anlamlılık düzeyi ve etki büyüklüğü yoktur.
# Her ölçüt için gereken n ayrı hesaplanır; sonuç, ölçütlerin en büyüğüdür.
#
# Kaynaklar:
#   Geliştirme, ikili ve sağkalım: Riley ve ark. (2019) Stat Med 38:1276-1296 (Part II); Riley ve ark. (2020) BMJ 368:m441
#   Geliştirme, sürekli:           Riley ve ark. (2019) Stat Med 38:1262-1275 (Part I)
#   Doğrulama, ikili:              Riley ve ark. (2021) Stat Med; eşik tabanlı ölçüler Whittle ve ark.
#   Doğrulama, sürekli:            Archer ve ark. (2021) Stat Med 40:133-146
# Hesaplama yöntemi (pm_yontem; yoksa "riley"):
#   Geliştirme, ikili/sağkalım: "riley", "peduzzi" (olay sayısı >= 10 x parametre; Peduzzi ve ark. 1995, 1996), "hepsi"
#   Doğrulama, ikili:           "riley", "vergouwe" (>= 100 olay ve >= 100 olay olmayan; Vergouwe ve ark. 2005),
#                               "collins" (en az 100 olay; Collins ve ark. 2016), "hepsi"
#   "hepsi": ilgili tüm ölçütler listelenir, n_toplam en büyüğüdür.
#   Geliştirme sürekli ve doğrulama sürekli testlerinde doğrulanmış ikinci bir yöntem olmadığı için seçim yoktur.
# Düzenlileştirilmiş regresyon temelli modeller için geliştirilmiş yaklaşımlardır; rastgele orman,
# gradyan artırma, derin öğrenme gibi esnek yöntemlerde gereken örneklem daha büyük olabilir.
# ============================================================================

pm_tipleri = c("pm_dev_binary","pm_dev_continuous","pm_dev_survival","pm_val_binary","pm_val_continuous")

# Sabitler (kaynaklardaki öneriler)
pm_hedef_buzulme = 0.9    # evrensel büzülme katsayısı en az 0.9
pm_r2_fark = 0.05         # görünür ve düzeltilmiş R² arasındaki fark en çok 0.05
pm_risk_pay = 0.05        # genel riskin mutlak hata payı
pm_mmoe = 1.1             # sürekli sonuçta ortalama için çarpımsal hata payı
pm_z = 1.96
pm_epv_hedef = 10        # Peduzzi: aday parametre başına en az 10 olay
pm_dogr_olay = 100        # Vergouwe ve Collins: doğrulamada en az 100 olay

# n = P / ((S - 1) ln(1 - R2cs / S))
pm_buzulme_n = function(parametre, r2cs, s){
  parametre / ((s - 1) * log(1 - r2cs / s))
}

# Cox-Snell R2'nin üst sınırı, ikili sonuç: 1 - exp(2 lnL0 / n), olay oranı phi
pm_maks_r2_ikili = function(phi){
  1 - exp(2 * (phi * log(phi) + (1 - phi) * log(1 - phi)))
}

# Cox-Snell R2'nin üst sınırı, sağkalım: olay/kişi oranı e = oran * ortalama izlem
pm_maks_r2_surv = function(oran, takip){
  e = oran * takip
  1 - exp(2 * e * (log(e) - 1))
}

# --- Doğrusal yordayıcı (LP) dağılımı: C istatistiği ve olay oranından -------------
# İki sınıfta eşit varyanslı normal dağılım, LP = lojit(oran) + t, t | olay ~ N(s²/2, s²),
# t | olay yok ~ N(-s²/2, s²). Bu durumda model tam kalibredir ve C = pnorm(s / sqrt(2)).
pm_lp_ayar = function(cstat, phi){
  list(s=sqrt(2) * qnorm(cstat), L=qlogis(phi), phi=phi)
}

# E[f(LP)]
pm_lp_beklenti = function(f, ayar){
  s = ayar$s
  L = ayar$L
  phi = ayar$phi
  yogunluk = function(lp){
    phi * dnorm(lp, L + s^2 / 2, s) + (1 - phi) * dnorm(lp, L - s^2 / 2, s)
  }
  alt = L - s^2 / 2 - 12 * s
  ust = L + s^2 / 2 + 12 * s
  integrate(function(lp) f(lp) * yogunluk(lp), alt, ust, rel.tol=1e-10, subdivisions=2000L)$value
}

# C istatistiğinden Cox-Snell R2 (kalibre model varsayımı)
pm_r2cs_cstat_ikili = function(cstat, phi){
  ayar = pm_lp_ayar(cstat, phi)
  ll_model = pm_lp_beklenti(function(lp){
    p = plogis(lp)
    p * plogis(lp, log.p=TRUE) + (1 - p) * plogis(lp, lower.tail=FALSE, log.p=TRUE)
  }, ayar)
  ll_bos = phi * log(phi) + (1 - phi) * log(1 - phi)
  1 - exp(-2 * (ll_model - ll_bos))
}

# --- Sağkalım: C istatistiğinden Cox-Snell R2 (Riley ve ark. 2019, Part II, Eş. 18-22) -------
pm_r2cs_cstat_surv = function(cstat, oran, takip){
  d = 5.50 * (cstat - 0.5) + 10.26 * (cstat - 0.5)^3
  r2d = (pi^2 / 8) * d^2 / ((pi^2 / 6) + (pi^2 / 8) * d^2)
  r2oq = -(pi^2 / 6) * r2d / ((1 - pi^2 / 6) * r2d - 1)
  lr_n = -(oran * takip) * log(1 - r2oq)
  1 - exp(-lr_n)
}

# Ölçüt listesine bir satır ekler; n yukarı yuvarlanır
pm_olcut = function(kod, n, yontem="riley"){
  list(kod=kod, n=ceiling(n), yontem=yontem)
}

# Seçilen yöntem; alan yoksa "riley" (eski istekler aynı sonucu verir)
pm_yontem_al = function(p){
  if(is.null(p$pm_yontem)) return("riley")
  p$pm_yontem
}

# Sonuç listesi: en büyük n, bağlayıcı ölçüt
pm_cikti = function(p, olcutler, olay_orani=NULL){
  ns = sapply(olcutler, function(o) o$n)
  sira = which.max(ns)
  n_toplam = ns[sira]
  cikti = list(tip=p$type, goal="n", asgari=TRUE, n_toplam=n_toplam,
               bagliyici=olcutler[[sira]]$kod, olcutler=olcutler)
  if(!is.null(olay_orani)) cikti$olay_sayisi = ceiling(n_toplam * olay_orani)
  cikti
}

# --- Girdi denetimi: sorun yoksa NULL, varsa hata kodu ---------------------------
pm_gecerli_sayi = function(x, alt, ust, alt_dahil=FALSE, ust_dahil=FALSE){
  if(is.null(x) || length(x) != 1 || !is.numeric(x) || !is.finite(x)) return(FALSE)
  alt_ok = if(alt_dahil) x >= alt else x > alt
  ust_ok = if(ust_dahil) x <= ust else x < ust
  alt_ok && ust_ok
}

pm_hata = function(p){
  tip = p$type
  g = pm_gecerli_sayi
  yontem = pm_yontem_al(p)
  gecerli_yontem = list(pm_dev_binary=c("riley","peduzzi","hepsi"), pm_dev_survival=c("riley","peduzzi","hepsi"),
                        pm_val_binary=c("riley","vergouwe","collins","hepsi"),
                        pm_dev_continuous="riley", pm_val_continuous="riley")
  if(!(yontem %in% gecerli_yontem[[tip]])) return("gecersiz_girdi")
  riley = yontem %in% c("riley","hepsi")
  if(tip %in% c("pm_dev_binary","pm_dev_continuous","pm_dev_survival")){
    if(!g(p$pm_param, 1, 1e5, TRUE) || p$pm_param != round(p$pm_param)) return("gecersiz_girdi")
  }
  if(tip %in% c("pm_dev_binary","pm_dev_survival") && riley){
    if(is.null(p$pm_r2_turu) || !(p$pm_r2_turu %in% c("cs","nag","cstat"))) return("gecersiz_girdi")
    if(p$pm_r2_turu == "cstat"){
      if(!g(p$pm_r2, 0.5, 1)) return("gecersiz_girdi")
    }else{
      if(!g(p$pm_r2, 0, 1)) return("gecersiz_girdi")
    }
  }
  if(tip == "pm_dev_binary"){
    if(!g(p$pm_prev, 0, 1)) return("gecersiz_girdi")
    if(riley && p$pm_r2_turu == "cs" && p$pm_r2 >= pm_maks_r2_ikili(p$pm_prev)) return("pm_r2_ust")
    if(riley && p$pm_r2_turu == "cs" && p$pm_r2 / pm_hedef_buzulme >= 1) return("pm_r2_buzulme")
  }
  if(tip == "pm_dev_survival"){
    if(!g(p$pm_oran, 0, 1e6) || !g(p$pm_takip, 0, 1e6)) return("gecersiz_girdi")
    if(riley && !g(p$pm_zaman, 0, 1e6)) return("gecersiz_girdi")
    if(riley && p$pm_r2_turu == "cs" && p$pm_r2 / pm_hedef_buzulme >= 1) return("pm_r2_buzulme")
  }
  if(tip == "pm_dev_continuous"){
    if(!g(p$pm_r2, 0, 1) || !g(p$pm_ort, 0, 1e9) || !g(p$pm_sd, 0, 1e9)) return("gecersiz_girdi")
    if(p$pm_r2 / pm_hedef_buzulme >= 1) return("pm_r2_buzulme")
  }
  if(tip == "pm_val_binary"){
    if(!g(p$pm_prev, 0, 1)) return("gecersiz_girdi")
    if(riley && !g(p$pm_cstat, 0.5, 1)) return("gecersiz_girdi")
    if(riley && (!g(p$pm_oe_g, 0, 2) || !g(p$pm_egim_g, 0, 10) || !g(p$pm_c_g, 0, 1))) return("gecersiz_girdi")
    if(riley && !is.null(p$pm_esik)){
      if(!g(p$pm_esik, 0, 1)) return("gecersiz_girdi")
      if(!g(p$pm_esik_g, 0, 1) || !g(p$pm_nb_g, 0, 10)) return("gecersiz_girdi")
    }
  }
  if(tip == "pm_val_continuous"){
    if(!g(p$pm_r2, 0, 1) || !g(p$pm_sd, 0, 1e9)) return("gecersiz_girdi")
    if(!g(p$pm_r2_g, 0, 1) || !g(p$pm_citl_g, 0, 1e9) || !g(p$pm_egim_g, 0, 10)) return("gecersiz_girdi")
  }
  NULL
}

# --- Geliştirme, ikili sonuç ---------------------------------------------------
pm_gelistirme_ikili = function(p){
  phi = p$pm_prev
  yontem = pm_yontem_al(p)
  olcutler = list()

  if(yontem %in% c("riley","hepsi")){
    maks = pm_maks_r2_ikili(phi)
    if(p$pm_r2_turu == "cs") r2cs = p$pm_r2
    if(p$pm_r2_turu == "nag") r2cs = p$pm_r2 * maks
    if(p$pm_r2_turu == "cstat") r2cs = pm_r2cs_cstat_ikili(p$pm_r2, phi)

    n1 = pm_buzulme_n(p$pm_param, r2cs, pm_hedef_buzulme)
    s2 = r2cs / (r2cs + pm_r2_fark * maks)
    n2 = pm_buzulme_n(p$pm_param, r2cs, s2)
    n3 = (pm_z / pm_risk_pay)^2 * phi * (1 - phi)
    olcutler = c(olcutler, list(pm_olcut("pm_buzulme", n1), pm_olcut("pm_iyimserlik", n2), pm_olcut("pm_genel_risk", n3)))
  }
  if(yontem %in% c("peduzzi","hepsi")){
    # olay sayısı en az 10 x aday parametre sayısı
    olcutler = c(olcutler, list(pm_olcut("pm_epv", pm_epv_hedef * p$pm_param / phi, "peduzzi")))
  }

  cikti = pm_cikti(p, olcutler, olay_orani=phi)
  if(yontem %in% c("riley","hepsi")) cikti$r2cs = r2cs
  cikti$olay_basina_parametre = cikti$olay_sayisi / p$pm_param
  cikti
}

# --- Geliştirme, sağkalım -----------------------------------------------------
pm_gelistirme_surv = function(p){
  oran = p$pm_oran
  takip = p$pm_takip
  yontem = pm_yontem_al(p)
  olcutler = list()

  if(yontem %in% c("riley","hepsi")){
    maks = pm_maks_r2_surv(oran, takip)
    if(p$pm_r2_turu == "cs") r2cs = p$pm_r2
    if(p$pm_r2_turu == "nag") r2cs = p$pm_r2 * maks
    if(p$pm_r2_turu == "cstat") r2cs = pm_r2cs_cstat_surv(p$pm_r2, oran, takip)

    n1 = pm_buzulme_n(p$pm_param, r2cs, pm_hedef_buzulme)
    s2 = r2cs / (r2cs + pm_r2_fark * maks)
    n2 = pm_buzulme_n(p$pm_param, r2cs, s2)

    # Genel risk: üstel model, T toplam kişi-zaman; F = 1 - exp(-oran * t)
    # üst güven sınırı ile tahmin arasındaki fark en çok 0.05 olmalı
    risk_farki = function(kisi_zaman){
      ust = 1 - exp(-(oran + pm_z * sqrt(oran / kisi_zaman)) * p$pm_zaman)
      ust - (1 - exp(-oran * p$pm_zaman))
    }
    kz = uniroot(function(kisi_zaman) risk_farki(kisi_zaman) - pm_risk_pay, c(1e-6, 1e12), tol=1e-10)$root
    n3 = kz / takip
    olcutler = c(olcutler, list(pm_olcut("pm_buzulme", n1), pm_olcut("pm_iyimserlik", n2), pm_olcut("pm_genel_risk", n3)))
  }
  if(yontem %in% c("peduzzi","hepsi")){
    # olay sayısı (olay hızı x ortalama izlem x n) en az 10 x aday parametre sayısı
    olcutler = c(olcutler, list(pm_olcut("pm_epv", pm_epv_hedef * p$pm_param / (oran * takip), "peduzzi")))
  }

  cikti = pm_cikti(p, olcutler, olay_orani=oran * takip)
  if(yontem %in% c("riley","hepsi")) cikti$r2cs = r2cs
  cikti$olay_basina_parametre = cikti$olay_sayisi / p$pm_param
  cikti
}

# --- Geliştirme, sürekli sonuç -----------------------------------------------
# r2: beklenen düzeltilmiş R²
pm_gelistirme_surekli = function(p){
  P = p$pm_param
  r2 = p$pm_r2

  buzulme = function(n){
    1 + ((P - 2) / (n * log(1 - ((r2 * (n - P - 1)) + P) / (n - 1))))
  }
  n1 = P + 2
  while(TRUE){
    es = buzulme(n1)
    if(!is.na(es) && es >= pm_hedef_buzulme) break
    n1 = n1 + 1
  }
  n2 = 1 + (P * (1 - r2)) / pm_r2_fark
  n3 = 234 + P

  # Ortalama sonucun duyarlılığı: üst sınır / ortalama <= 1.1
  n4 = ceiling(max(n1, ceiling(n2), n3))
  while(TRUE){
    df = n4 - P - 1
    ust = p$pm_ort + sqrt(p$pm_sd^2 * (1 - r2) / n4) * qt(0.975, df)
    if(ust / p$pm_ort <= pm_mmoe) break
    n4 = n4 + 1
  }

  olcutler = list(pm_olcut("pm_buzulme", n1), pm_olcut("pm_r2_fark", n2),
                  pm_olcut("pm_kalan_sd", n3), pm_olcut("pm_ortalama", n4))
  cikti = pm_cikti(p, olcutler)
  cikti$olay_basina_parametre = cikti$n_toplam / P
  cikti
}

# --- Doğrulama, ikili sonuç ------------------------------------------------------
# Newcombe'un AUC standart hatası (Riley ve ark. 2021; Whittle ve ark.): N toplam örneklem, phi olay oranı.
# Dağılım varsayımı gerektirmez; köşeli parantezde iki grup eşit büyüklükte alınır.
pm_se_c = function(cstat, n, phi){
  sqrt(cstat * (1 - cstat) * (1 + (n / 2 - 1) * (1 - cstat) / (2 - cstat) + (n / 2 - 1) * cstat / (1 + cstat)) / (n^2 * phi * (1 - phi)))
}

# Riley ve ark. (2021) ve Whittle ve ark. ölçütleri; ölçüt listesi döner
pm_dogrulama_ikili_riley = function(p){
  phi = p$pm_prev
  cstat = p$pm_cstat
  ayar = pm_lp_ayar(cstat, phi)

  # O/E (O/E = 1 varsayılır): güven aralığı exp(ln(O/E) +- 1.96 SE), genişliği 2 sinh(1.96 SE)
  se_oe = asinh(p$pm_oe_g / 2) / pm_z
  n_oe = (1 - phi) / (phi * se_oe^2)

  # Kalibrasyon eğimi: lojistik kalibrasyon modeli, bilgi matrisi LP dağılımı üzerinden
  se_egim = p$pm_egim_g / (2 * pm_z)
  w = function(lp) plogis(lp) * (1 - plogis(lp))
  bilgi_a = pm_lp_beklenti(function(lp) w(lp), ayar)
  bilgi_b = pm_lp_beklenti(function(lp) w(lp) * lp^2, ayar)
  bilgi_c = pm_lp_beklenti(function(lp) w(lp) * lp, ayar)
  n_egim = bilgi_a / (se_egim^2 * (bilgi_a * bilgi_b - bilgi_c^2))

  # C istatistiği: Newcombe standart hatası, n için sayısal çözüm
  se_c = p$pm_c_g / (2 * pm_z)
  fark = function(n) pm_se_c(cstat, n, phi) - se_c
  n_c = uniroot(fark, c(4, 1e9), tol=1e-8)$root

  olcutler = list(pm_olcut("pm_oe", n_oe), pm_olcut("pm_egim", n_egim), pm_olcut("pm_cstat", n_c))

  # Eşik tabanlı ölçüler (isteğe bağlı): net yarar, doğruluk, duyarlılık, seçicilik, PPV, NPV
  if(!is.null(p$pm_esik)){
    esik = p$pm_esik
    lt = qlogis(esik)
    s = ayar$s
    L = ayar$L
    duyarlilik = 1 - pnorm((lt - (L + s^2 / 2)) / s)
    secicilik = pnorm((lt - (L - s^2 / 2)) / s)
    ppv = phi * duyarlilik / (phi * duyarlilik + (1 - phi) * (1 - secicilik))
    npv = (1 - phi) * secicilik / ((1 - phi) * secicilik + phi * (1 - duyarlilik))
    dogruluk = phi * duyarlilik + (1 - phi) * secicilik

    se_e = p$pm_esik_g / (2 * pm_z)
    n_dogruluk = dogruluk * (1 - dogruluk) / se_e^2
    n_duy = duyarlilik * (1 - duyarlilik) / (phi * se_e^2)
    n_sec = secicilik * (1 - secicilik) / ((1 - phi) * se_e^2)
    n_ppv = ppv^2 * (1 - ppv) / (se_e^2 * phi * duyarlilik)
    n_npv = npv * (1 - npv) / (se_e^2 * (secicilik * (1 - phi) + phi * (1 - duyarlilik)))

    # Standartlaştırılmış net yarar
    se_nb = p$pm_nb_g / (2 * pm_z)
    wn = ((1 - phi) / phi) * (esik / (1 - esik))
    n_nb = (1 / se_nb^2) * (duyarlilik * (1 - duyarlilik) / phi + wn^2 * secicilik * (1 - secicilik) / (1 - phi) +
                             wn^2 * (1 - secicilik)^2 / (phi * (1 - phi)))

    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_net_yarar", n_nb)
    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_dogruluk", n_dogruluk)
    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_duyarlilik", n_duy)
    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_secicilik", n_sec)
    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_ppv", n_ppv)
    olcutler[[length(olcutler) + 1]] = pm_olcut("pm_npv", n_npv)
  }
  olcutler
}

pm_dogrulama_ikili = function(p){
  phi = p$pm_prev
  yontem = pm_yontem_al(p)
  olcutler = list()
  if(yontem %in% c("riley","hepsi")) olcutler = pm_dogrulama_ikili_riley(p)
  if(yontem %in% c("vergouwe","hepsi")){
    # en az 100 olay ve en az 100 olay olmayan
    n_v = max(pm_dogr_olay / phi, pm_dogr_olay / (1 - phi))
    olcutler = c(olcutler, list(pm_olcut("pm_vergouwe", n_v, "vergouwe")))
  }
  if(yontem %in% c("collins","hepsi")){
    # en az 100 olay
    olcutler = c(olcutler, list(pm_olcut("pm_collins", pm_dogr_olay / phi, "collins")))
  }
  pm_cikti(p, olcutler, olay_orani=phi)
}

# --- Doğrulama, sürekli sonuç (Archer ve ark. 2021) --------------------------------
pm_dogrulama_surekli = function(p){
  r2 = p$pm_r2
  varyans = p$pm_sd^2

  # (i) R2: Wishart yaklaşımı, SE = güven aralığı genişliği / (2 * 1.96)
  se_r2 = p$pm_r2_g / (2 * pm_z)
  n_r2 = 4 * r2 * (1 - r2)^2 / se_r2^2

  # (ii) Büyük ölçekte ortalama farkı (CITL): SE^2 = var(Y) (1 - R2) / n
  se_citl = p$pm_citl_g / (2 * pm_z)
  n_citl = varyans * (1 - r2) / se_citl^2

  # (iii) Kalibrasyon eğimi (eğim = 1): SE^2 = (1 - R2) / ((n - 1) R2)
  se_egim = p$pm_egim_g / (2 * pm_z)
  n_egim = (1 - r2) / (se_egim^2 * r2) + 1

  # (iv) Artık varyans (kalibrasyon modeli, 2 parametre): çarpımsal hata payı <= 1.1 olan en küçük n
  n_varyans = 5
  while(TRUE){
    df = n_varyans - 2
    mmoe = sqrt(max(qchisq(0.975, df) / df, df / qchisq(0.025, df)))
    if(mmoe <= pm_mmoe) break
    n_varyans = n_varyans + 1
  }

  olcutler = list(pm_olcut("pm_r2_dogr", n_r2), pm_olcut("pm_citl", n_citl),
                  pm_olcut("pm_egim", n_egim), pm_olcut("pm_artik_varyans", n_varyans))
  pm_cikti(p, olcutler)
}

# --- Dağıtıcı -------------------------------------------------------------------
pm_hesapla = function(p){
  hata = pm_hata(p)
  if(!is.null(hata)) return(list(hata=hata))
  tip = p$type
  if(tip == "pm_dev_binary") return(pm_gelistirme_ikili(p))
  if(tip == "pm_dev_survival") return(pm_gelistirme_surv(p))
  if(tip == "pm_dev_continuous") return(pm_gelistirme_surekli(p))
  if(tip == "pm_val_binary") return(pm_dogrulama_ikili(p))
  pm_dogrulama_surekli(p)
}
