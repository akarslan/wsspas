# ============================================================================
# Ölçek geliştirme (psikometri): Cronbach alfa ve doğrulayıcı faktör analizi (DFA)
# Hipotez testi gücü ve örneklem büyüklüğü. n kişi (yanıtlayıcı) sayısıdır.
# Denetim: paket/tests/psikometri.R
# ============================================================================

# ----------------------------------------------------------------------------
# Cronbach alfa: kesin F testi (Feldt 1965; Feldt, Woodruff ve Salih 1987)
#   (1 - alfa) / (1 - alfa_kestirim) ~ F(n - 1, (n - 1)(k - 1))
# Bu, iki yönlü tutarlılık modelindeki ICC(C,1) testiyle aynıdır: alfa = k rho / (1 + (k - 1) rho)
# eşitliğinden rho bulunur ve power.icc kullanılır.
# ----------------------------------------------------------------------------
power.cronbach = function(alfa1, alfa0, k, n=NULL, power=NULL, sig.level=0.05, alternative="two.sided"){
  rho1 = alfa1 / (k - (k - 1) * alfa1)
  rho0 = alfa0 / (k - (k - 1) * alfa0)
  power.icc(icc1=rho1, icc0=rho0, k=k, model="tutarlilik", n=n, power=power, sig.level=sig.level, alternative=alternative)
}

# ----------------------------------------------------------------------------
# DFA: RMSEA'ya dayalı genel uyum testi (MacCallum, Browne ve Sugawara 1996)
#   T = (n - 1) F ~ merkezi olmayan ki-kare(sd, (n - 1) sd RMSEA^2)
#   RMSEA1 > RMSEA0: H0 RMSEA <= RMSEA0, üst kuyruk (yakın uyum testi, RMSEA0 = 0 iken tam uyum testi)
#   RMSEA1 < RMSEA0: H0 RMSEA >= RMSEA0, alt kuyruk (yakın olmayan uyum testi)
# ----------------------------------------------------------------------------
# Serbestlik derecesi. Model: her madde tek faktöre yüklenir, faktörler ilişkilidir, faktör varyansları 1'dir.
# Kestirilen parametreler: k yük, k hata varyansı, m (m - 1) / 2 faktör korelasyonu.
dfa_sd_bul = function(p){
  if(p$sd_yontemi == "elle") return(p$dfa_sd)
  k = p$madde_sayisi
  m = p$dfa_faktor
  k * (k + 1) / 2 - (2 * k + m * (m - 1) / 2)
}

# Merkezi olmayan ki-kare dağılımı, Poisson karışımı olarak: X | j ~ ki-kare(sd + 2j), j ~ Poisson(ncp / 2).
# R'ın pchisq(ncp=) toplamı büyük ncp değerinde (yaklaşık 20000 üstü) yakınsamaz, bu toplam her ncp için kesindir.
mo_kikare_p = function(x, sd, ncp, ust){
  # Büyük ncp'de terimler j ile yavaş değişir: standart sapmanın onda biri kadar adım atlanır, adımla çarpılır
  adim = max(1, floor(sqrt(ncp / 2) / 10))
  j = seq(qpois(1e-17, ncp / 2), qpois(1e-17, ncp / 2, lower.tail=FALSE), by=adim)
  adim * sum(dpois(j, ncp / 2) * pchisq(x, sd + 2 * j, lower.tail=!ust))
}

# Kritik değer: ilgili kuyruk olasılığı sig.level olan nokta
mo_kikare_q = function(sig.level, sd, ncp, ust){
  if(ncp == 0) return(qchisq(sig.level, sd, lower.tail=!ust))
  # Başlangıç: ilk iki momenti eşit olan ölçekli ki-kare (Patnaik yaklaşımı), kök bunun çevresinde aranır
  oran = (sd + 2 * ncp) / (sd + ncp)
  bas = oran * qchisq(sig.level, (sd + ncp) / oran, lower.tail=!ust)
  uniroot(function(x) mo_kikare_p(x, sd, ncp, ust) - sig.level, bas * c(0.98, 1.02), extendInt=if(ust) "downX" else "upX",
          tol=1e-10 * bas)$root
}

power.dfa = function(rmsea1, rmsea0, sd, en_az, n=NULL, power=NULL, sig.level=0.05){
  if(rmsea1 == rmsea0) stop("gecersiz_girdi")
  guc = function(n){
    ncp0 = (n - 1) * sd * rmsea0^2
    ncp1 = (n - 1) * sd * rmsea1^2
    ust = rmsea1 > rmsea0
    mo_kikare_p(mo_kikare_q(sig.level, sd, ncp0, ust), sd, ncp1, ust)
  }
  if(is.null(n)) n = uyum_n_ara(guc, power, en_az) else power = guc(n)
  list(n=n, power=power)
}

# Sonuçla birlikte gösterilen not. Serbestlik derecesi büyüdükçe bulunan n küçülür, bu n yük kestirimleri için
# yeterli olmayabilir.
#   dfa_uzun: 30 ve daha çok maddede n 500'ün altındaysa bu testler güvenilir değildir (Maydeu-Olivares vd. 2018)
#   dfa_genel: diğer durumlar, hesap yalnız genel uyum testine aittir
dfa_uyari = function(madde, n){
  if(madde >= 30 && n < 500) return("dfa_uzun")
  "dfa_genel"
}
