# power.R: saf istatistik fonksiyonlari (init.R'dan oldugu gibi alindi; Shiny bagimliligi yok)

power.anova.test2=function (groups = NULL, n = NULL, f, sig.level = 0.05, power = NULL) {
  p.body = quote({
    lambda = groups * n * f^2
    pf(qf(sig.level, groups - 1, (n - 1) * groups, lower.tail = FALSE), 
       groups - 1, (n - 1) * groups, lambda, lower.tail = FALSE)
  })
  if (is.null(power)) 
    power = eval(p.body)
  else if (is.null(n)) 
    n = uniroot(function(n) eval(p.body) - power, c(2, 1e+05),extendInt = "yes")$root
  else stop("internal error", domain = NA)
  structure(list(groups = groups, n = n, sig.level = sig.level, power = power),
            class = "power.htest")
}

power.p.test2=function (h = NULL, n = NULL, sig.level = 0.05, power = NULL, 
                        alternative = c("two.sided", "one.sided")){
  
  h=abs(h)
  if (alternative == "two.sided") {
    p.body = quote({
      pnorm(qnorm(sig.level/2, lower = FALSE) - h * sqrt(n), 
            lower = FALSE) + pnorm(qnorm(sig.level/2, lower = TRUE) - 
                                     h * sqrt(n), lower = TRUE)
    })
  }
  if (alternative == "one.sided") {
    p.body = quote({
      pnorm(qnorm(sig.level, lower = FALSE) - h * sqrt(n), 
            lower = FALSE)
    })
  }
  
  if (is.null(power)) 
    power = eval(p.body)
  else if (is.null(n)) 
    n = uniroot(function(n) eval(p.body) - power, c(2 + 1e-10, 1e+09),extendInt = "yes")$root
  structure(list(h = h, n = n, sig.level = sig.level, power = power, 
                 alternative = alternative), class = "power.htest")
}

power.2p.test2=function (h = NULL, n = NULL, sig.level = 0.05, power = NULL, 
                         alternative = c("two.sided", "one.sided")){
  
  # yön seçimi yoktur: tek yönlü testte yön h'nin işaretidir
  if (!is.null(h)) 
    h = abs(h)
  if (alternative == "one.sided") {
    p.body = quote({
      pnorm(qnorm(sig.level, lower = FALSE) - h * sqrt(n/2), 
            lower = FALSE)
    })
  }
  if (alternative == "two.sided") {
    p.body = quote({
      pnorm(qnorm(sig.level/2, lower = FALSE) - h * sqrt(n/2), 
            lower = FALSE) + pnorm(qnorm(sig.level/2, lower = TRUE) - 
                                     h * sqrt(n/2), lower = TRUE)
    })
  }
  if (is.null(power)) 
    power = eval(p.body)
  else if (is.null(n)) 
    n = uniroot(function(n) eval(p.body) - power, c(2 + 1e-10, 1e+09),extendInt = "yes")$root
  else stop("internal error")
  structure(list(h = h, n = n, sig.level = sig.level, power = power, 
                 alternative = alternative), 
            class = "power.htest")
}

# Tekrarlı ölçümlerde ANOVA (G*Power "ANOVA: Repeated measures" ile aynı formüller)
#   f         Cohen f (ölçümlerin ortak standart sapmasına göre)
#   g         grup sayısı, m ölçüm sayısı, rho ölçümler arası korelasyon, eps küresellik düzeltmesi
#   etki      "wthn_effect" grup içi, "btwn_effect" gruplar arası, "interaction_effect" etkileşim
#   n         GRUP BAŞINA örneklem; toplam N = g * n
# Grup içi ve etkileşim: lambda = f^2 N m eps / (1 - rho), df1 = (g-1)(m-1)eps ya da (m-1)eps, df2 = (N-g)(m-1)eps
# Gruplar arası:        lambda = f^2 N m / (1 + (m-1) rho), df1 = g-1, df2 = N-g
power.rm.anova = function(f, g, m, rho, eps, etki, sig.level=0.05, n=NULL, power=NULL){
  p.body = quote({
    N = g * n
    if(etki == "btwn_effect"){
      df1 = g - 1
      df2 = N - g
      lambda = f^2 * N * m / (1 + (m - 1) * rho)
    }else{
      if(etki == "wthn_effect") df1 = (m - 1) * eps else df1 = (g - 1) * (m - 1) * eps
      df2 = (N - g) * (m - 1) * eps
      lambda = f^2 * N * m * eps / (1 - rho)
    }
    pf(qf(sig.level, df1, df2, lower.tail=FALSE), df1, df2, ncp=lambda, lower.tail=FALSE)
  })
  if(is.null(power)){
    power = eval(p.body)
  }else if(is.null(n)){
    n = uniroot(function(n) eval(p.body) - power, c(1 + 1e-6, 1e+06), extendInt="yes")$root
  }
  structure(list(n=n, sig.level=sig.level, power=power), class="power.htest")
}

# Kovaryans analizi (ANCOVA), G*Power "ANOVA: Fixed effects, main effects and interactions" + kovaryat düzeltmesi
#   f   kovaryatsız (düzeltilmemiş) Cohen f: grup ortalamalarının SD'si / grup içi SD (kovaryatlar dahil toplam SD)
#   g   grup sayısı, cov kovaryat sayısı, R2 kovaryatların açıkladığı varyans oranı (gruplar içinde)
#   n   GRUP BAŞINA örneklem, N = g * n
# Düzeltilmiş f = f / sqrt(1 - R2); lambda = f_duz^2 * N; sd1 = g - 1; sd2 = N - g - cov
# Varsayımlar: eğim homojenliği (grup x kovaryat etkileşimi yok), kovaryatlar gruplar arasında benzer dağılımlı.
power.ancova = function(f, g, cov, R2, sig.level=0.05, n=NULL, power=NULL){
  p.body = quote({
    N = g * n
    f_duz = f / sqrt(1 - R2)
    df1 = g - 1
    df2 = N - g - cov
    pf(qf(sig.level, df1, df2, lower.tail=FALSE), df1, df2, ncp=f_duz^2 * N, lower.tail=FALSE)
  })
  if(is.null(power)){
    power = eval(p.body)
  }else if(is.null(n)){
    # df2 > 0 olması için n > (g + cov) / g
    alt = (g + cov) / g + 1e-6
    n = uniroot(function(n) eval(p.body) - power, c(alt, 1e+06), extendInt="no")$root
  }
  structure(list(n=n, sig.level=sig.level, power=power), class="power.htest")
}

power.chisq=function(es,df=NULL,sig.level=0.05,n=NULL,power=NULL){
  
  p.body=quote({
    k=qchisq(sig.level, df = df, lower = FALSE)
    pchisq(k, df = df, ncp = n * es^2, lower = FALSE)
  })
  
  if(is.null(power)){
    power=eval(p.body)
  }
  
  if(is.null(n)){
    n=uniroot(function(n) eval(p.body) - power, c(1 + 1e-10, 1e+09),extendInt = "yes")$root
  }
  
  structure(list(n = n, sig.level = sig.level, power = power),
            class = "power.htest")
  
}

power.mcnemar=function(p10 = NULL,p01 = NULL,n = NULL,sig.level = 0.05,
                       power = NULL,alternative=c("two.sided","one.sided")){
  # Connor (1987): PD = p10 + p01 (uyumsuz oran), PDIFF = p10 - p01.
  # Örneklem formülü OR = p10 / p01 ile yazılan eski biçimle cebirsel olarak aynıdır;
  # bu biçim p01 = 0 iken de tanımlıdır. Tek yönlü testte yön PDIFF'in işaretidir.
  PD=p10+p01
  PDIFF=abs(p10-p01)
  tside=switch(alternative,two.sided=2,one.sided=1)
  z_alfa=qnorm(1-sig.level/tside)
  
  if(!is.null(power)){
    n=((z_alfa*sqrt(PD)+qnorm(power)*sqrt(PD-PDIFF^2))^2)/(PDIFF^2)
  }
  
  if(!is.null(n)){
    x1=(PDIFF*sqrt(n)-z_alfa*sqrt(PD))/sqrt(PD-PDIFF^2)
    power=pnorm(x1)
    if(tside==2){
      x2=(-PDIFF*sqrt(n)-z_alfa*sqrt(PD))/sqrt(PD-PDIFF^2)
      power=power+pnorm(x2)
    }
  }
  
  structure(list(n = n, sig.level = sig.level, power = power,alternative = alternative),
            class = "power.htest")
  
}

power_mult_props=function(props,g,n=NULL,power=NULL,sig.level,es){
  p.body=quote({
    k=qchisq(sig.level, df = g-1, lower = FALSE)
    pchisq(k, df = g-1, ncp = n*g*(g-1)*es^2, lower = FALSE)
  })
  if(is.null(n)){
    n=uniroot(function(n) eval(p.body) - power, c(1, 1e+07), extendInt = "yes")$root
  }else if(is.null(power)){
    power=eval(p.body)
  }
  structure(list(es = sqrt(es), n = n, sig.level = sig.level, power = power), 
            class = "power.htest")
}

power.logrank=function(HR, pE, pC, k=1, n=NULL, power=NULL, sig.level=0.05,
                       alternative=c("two.sided","one.sided")){
  
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(is.null(HR) || length(HR)==0 || is.na(HR)) stop("HR degeri giriniz.")
  if(HR <= 0 || HR == 1) stop("HR must be positive and not equal to 1.")
  
  # n: toplam örneklem büyüklüğü (nE + nC)
  # k: nE/nC dağılım oranı
  # d: beklenen toplam olay sayısı
  p.body=quote({
    d = n * (k * pE + pC) / (k + 1)
    iz = abs(log(HR)) * sqrt(d * k) / (k + 1)
    za = qnorm(sig.level / tside, lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside == 2) * pnorm(-iz - za)
  })
  
  if(is.null(power))
    power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body) - power, c(4, 1e7), extendInt="yes")$root
  else
    stop("internal error")
  
  structure(list(HR=HR, n=n, sig.level=sig.level, power=power, alternative=alternative),
            class="power.htest")
}

power.linreg=function(f2, k=1, n=NULL, power=NULL, sig.level=0.05){
  # f2: Cohen f2 etki buyuklugu (R2/(1-R2))
  # k : tahmin degiskeni sayisi (basit=1, coklu>1)
  # n : toplam orneklem buyuklugu; v = n-k-1 (payda sd)
  if(f2<=0) stop("f2 pozitif olmalidir.")
  if(k<1||k!=round(k)) stop("k pozitif tamsayi olmalidir.")
  
  p.body=quote({
    v=n-k-1
    if(v<=0) return(0)
    Ft=qf(sig.level, k, v, lower.tail=FALSE)
    pf(Ft, k, v, ncp=f2*n, lower.tail=FALSE)
  })
  
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body)-power, c(k+2,1e6), extendInt="yes")$root
  else stop("internal error")
  
  n_req=ceiling(n)
  structure(list(f2=f2,k=k,n=n_req,v=n_req-k-1,
                 sig.level=sig.level,power=power),class="power.htest")
}

# Doğrusal regresyon, R2 artışı (sabit model, G*Power): test edilen kt yordayıcı, toplam k yordayıcı
# f2 = (R2_tam - R2_küçük) / (1 - R2_tam); lambda = f2 * n; sd1 = kt; sd2 = n - k - 1
power.linreg.artis=function(f2, k, kt, n=NULL, power=NULL, sig.level=0.05){
  if(f2<=0) stop("f2 pozitif olmalidir.")
  if(k<1||k!=round(k)||kt<1||kt!=round(kt)||kt>k) stop("yordayici sayilari gecersiz.")

  p.body=quote({
    v=n-k-1
    if(v<=0) return(0)
    Ft=qf(sig.level, kt, v, lower.tail=FALSE)
    pf(Ft, kt, v, ncp=f2*n, lower.tail=FALSE)
  })

  if(is.null(power)) power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body)-power, c(k+2,1e6), extendInt="yes")$root
  else stop("internal error")

  structure(list(f2=f2,k=k,kt=kt,n=ceiling(n),sig.level=sig.level,power=power),class="power.htest")
}

# Lojistik regresyon, X dağılımı (Demidenko 2007; G*Power): logit(p) = b0 + b1 X, b0 = logit(P0)
# Bilgi ağırlığı w(x) = p(1 - p); d = E[w], e = E[X w], f = E[X^2 w]; v = d / (d f - e^2)
logit_varyans=function(beta1, beta0, aile, par){
  w=function(x) plogis(beta0 + beta1*x)*(1 - plogis(beta0 + beta1*x))
  if(aile == "binom"){
    pr = par[1]
    d = (1-pr)*w(0) + pr*w(1)
    e = pr*w(1)
    f = e
  }else if(aile == "poisson"){
    xs = 0:(qpois(1-1e-15, par[1]) + 10)
    agirlik = w(xs)*dpois(xs, par[1])
    d = sum(agirlik)
    e = sum(xs*agirlik)
    f = sum(xs^2*agirlik)
  }else{
    # sürekli dağılımlar: x = merkez + olcek * u. İntegral standart u üzerinden alınır, varyans sonda
    # x ölçeğine çevrilir. X çok dar ya da çok küçük ölçekliyken integral böylece hassas kalır.
    donusum = function(y) y
    if(aile == "ustel"){
      merkez = 0; olcek = 1/par[1]
      yogunluk = function(y) dexp(y)
      alt = 0; ust = 60
    }else if(aile == "lognormal"){
      # x = exp(ort + sd * y), y ~ N(0, 1)
      merkez = exp(par[1]); olcek = exp(par[1])*par[2]
      yogunluk = function(y) dnorm(y)
      donusum = function(y) expm1(par[2]*y)/par[2]
      alt = -14; ust = 14
    }else if(aile == "normal"){
      merkez = par[1]; olcek = par[2]
      yogunluk = function(y) dnorm(y)
      alt = -14; ust = 14
    }else if(aile == "duzgun"){
      merkez = par[1]; olcek = par[2] - par[1]
      yogunluk = function(y) rep(1, length(y))
      alt = 0; ust = 1
    }else{
      stop("poisson_param")
    }
    g0 = function(y) w(merkez + olcek*donusum(y))*yogunluk(y)
    g1 = function(y) donusum(y)*g0(y)
    g2 = function(y) donusum(y)^2*g0(y)
    d = integrate(g0, alt, ust, rel.tol=1e-10, subdivisions=1000L)$value
    e = integrate(g1, alt, ust, rel.tol=1e-10, subdivisions=1000L)$value
    f = integrate(g2, alt, ust, rel.tol=1e-10, subdivisions=1000L)$value
    return(d/(d*f - e^2)/olcek^2)
  }
  d/(d*f - e^2)
}

power.logreg.x=function(OR, P0, R2=0, aile="normal", par=c(0,1), yontem="demidenko",
                        n=NULL, power=NULL, sig.level=0.05, alternative=c("two.sided","one.sided")){
  # OR     : odds orani exp(beta1); P0: H0 altinda olay olasiligi (beta0 = logit(P0))
  # R2     : diger kovaryatlarla R2 (Hsieh vd. 1998: n / (1 - R2))
  # yontem : "demidenko" (H1 varyansi), "h0h1" (H0 ve H1 varyansi) ya da
  #          "hsieh" (Hsieh vd. 1998; yalniz binom ve normal X)
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(OR <= 0 || OR == 1) stop("poisson_rr_bir")
  if(P0 <= 0 || P0 >= 1) stop("gecersiz_girdi")
  if(R2 < 0 || R2 >= 1) stop("poisson_r2")

  beta0 = qlogis(P0)
  beta1 = log(OR)

  if(yontem == "hsieh"){
    if(aile == "binom"){
      # Hsieh vd. (1998) ikili yordayici: P0 = X = 0 grubunda, P1 = X = 1 grubunda olay olasiligi
      P1 = OR*P0 / (1 - P0 + OR*P0)
      r = power.logreg(P1=P1, P0=P0, p_exp=par[1], R2=R2, n=n, power=power,
                       sig.level=sig.level, alternative=alternative)
      return(structure(list(OR=OR, n=r$n, sig.level=sig.level, power=r$power,
                            alternative=alternative),class="power.htest"))
    }
    if(aile != "normal") stop("hsieh_dagilim")
    # Hsieh vd. (1998) esitlik 1: normal yordayici; P = X ortalamasinda olay olasiligi,
    # beta* = bir standart sapmalik artisin log odds degisimi
    P = plogis(beta0 + beta1*par[1])
    iz2 = P*(1 - P)*(beta1*par[2])^2
    z = qnorm(sig.level/tside, lower.tail=FALSE)
    if(is.null(power)){
      if(is.null(n) || n*(1 - R2) <= 0) stop("poisson_n")
      iz = sqrt(n*(1 - R2)*iz2)
      power = pnorm(iz - z)
      # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
      if(tside == 2) power = power + pnorm(-iz - z)
    }else if(is.null(n)){
      n = (z + qnorm(power))^2 / iz2 / (1 - R2)
    }else stop("internal error")
    return(structure(list(OR=OR, n=ceiling(n), sig.level=sig.level, power=power,
                          alternative=alternative),class="power.htest"))
  }

  v0 = logit_varyans(0, beta0, aile, par)
  v1 = logit_varyans(beta1, beta0, aile, par)
  z = qnorm(sig.level/tside, lower.tail=FALSE)
  carpan = 1 - R2

  guc_hesapla = function(n_etkin){
    iz = sqrt(n_etkin) * abs(beta1)
    if(yontem == "h0h1"){
      g = pnorm((iz - z*sqrt(v0))/sqrt(v1))
      # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
      if(tside == 2) g = g + pnorm((-iz - z*sqrt(v0))/sqrt(v1))
      return(g)
    }
    ust = pnorm(iz/sqrt(v1) - z)
    if(tside == 1) return(ust)
    ust + pnorm(-iz/sqrt(v1) - z)
  }

  if(is.null(power)){
    if(is.null(n) || n*carpan <= 0) stop("poisson_n")
    power = guc_hesapla(n*carpan)
  }else if(is.null(n)){
    if(yontem == "h0h1"){
      n_etkin = (z*sqrt(v0) + qnorm(power)*sqrt(v1))^2 / beta1^2
    }else{
      f = function(n_etkin) guc_hesapla(n_etkin) - power
      alt = 1e-6
      ust = 1e9
      if(f(alt) >= 0) n_etkin = alt
      else if(f(ust) < 0) stop("poisson_n_buyuk")
      else n_etkin = uniroot(f, c(alt, ust), tol=1e-10)$root
    }
    n = n_etkin / carpan
  }else stop("internal error")

  structure(list(OR=OR, n=ceiling(n), sig.level=sig.level, power=power,
                 alternative=alternative),class="power.htest")
}

# Sıralı (ordinal) lojistik regresyon, iki grup: Whitehead (1993)
# p     : iki grup birleşik (marjinal) kategori olasılıkları, toplamı 1
# OR    : orantılı odds oranı
# tahsis: A = n_tedavi / n_kontrol
# n     : toplam örneklem; N = 3 (A+1)^2 (z_a + z_b)^2 / (A ln(OR)^2 (1 - sum(p^3)))
power.ord.whitehead=function(OR, p, tahsis=1, n=NULL, power=NULL, sig.level=0.05,
                             alternative=c("two.sided","one.sided")){
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(OR <= 0 || OR == 1) stop("or_bir")
  if(tahsis <= 0) stop("gecersiz_girdi")
  if(any(p <= 0) || abs(sum(p) - 1) > 1e-9) stop("ord_olasilik")

  za = qnorm(sig.level/tside, lower.tail=FALSE)
  verim = 1 - sum(p^3)
  # N = sabit * (za + zb)^2  =>  guc = pnorm(sqrt(N / sabit) - za)
  sabit = 3 * (tahsis + 1)^2 / (tahsis * log(OR)^2 * verim)

  if(is.null(power)){
    if(is.null(n) || n <= 0) stop("gecersiz_girdi")
    power = pnorm(sqrt(n / sabit) - za)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    if(tside == 2) power = power + pnorm(-sqrt(n / sabit) - za)
  }else if(is.null(n)){
    n = sabit * (za + qnorm(power))^2
  }else stop("internal error")

  structure(list(OR=OR, n=ceiling(n), sig.level=sig.level, power=power,
                 alternative=alternative),class="power.htest")
}

# Negatif binom regresyon, iki grup hız karşılaştırması (Wald / skor)
# Var(Y) = m + k m^2, m = hiz * maruziyet; tahsis r = n_tedavi / n_kontrol; n toplam
# Wald : N = (za + zb)^2 a / ln(RR)^2,  a = (1 + r) [ (1/m1 + k) + (1/r) (1/m2 + k) ]
# Skor : N = (za sqrt(b) + zb sqrt(a))^2 / ln(RR)^2,  b = (1 + r) (1 + 1/r) (1/m0 + k), m0 = (m1 + r m2) / (1 + r)
power.nb.iki=function(RR, hiz0, maruziyet=1, k=0.5, tahsis=1, yontem="wald",
                      n=NULL, power=NULL, sig.level=0.05, alternative=c("two.sided","one.sided")){
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(RR <= 0 || RR == 1) stop("rr_bir")
  if(hiz0 <= 0 || maruziyet <= 0 || k < 0 || tahsis <= 0) stop("gecersiz_girdi")

  m1 = hiz0 * maruziyet
  m2 = RR * hiz0 * maruziyet
  r = tahsis
  a = (1 + r) * ((1/m1 + k) + (1/r) * (1/m2 + k))
  m0 = (m1 + r*m2) / (1 + r)
  b = (1 + r) * (1 + 1/r) * (1/m0 + k)
  za = qnorm(sig.level/tside, lower.tail=FALSE)
  lrr = abs(log(RR))

  if(is.null(power)){
    if(is.null(n) || n <= 0) stop("gecersiz_girdi")
    if(yontem == "skor") power = pnorm((lrr*sqrt(n) - za*sqrt(b))/sqrt(a))
    else power = pnorm(lrr*sqrt(n)/sqrt(a) - za)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    if(tside == 2 && yontem == "skor") power = power + pnorm((-lrr*sqrt(n) - za*sqrt(b))/sqrt(a))
    if(tside == 2 && yontem != "skor") power = power + pnorm(-lrr*sqrt(n)/sqrt(a) - za)
  }else if(is.null(n)){
    zb = qnorm(power)
    if(yontem == "skor") n = (za*sqrt(b) + zb*sqrt(a))^2 / lrr^2
    else n = (za + zb)^2 * a / lrr^2
  }else stop("internal error")

  structure(list(RR=RR, n=ceiling(n), sig.level=sig.level, power=power,
                 alternative=alternative),class="power.htest")
}

power.logreg=function(P1, P0, p_exp=0.5, R2=0, n=NULL, power=NULL, sig.level=0.05,
                      alternative=c("two.sided","one.sided")){
  # P1    : maruz kalan grupta olay olasiligi
  # P0    : referans grupta olay olasiligi
  # p_exp : maruz kalan grup orani (varsayilan 0.5)
  # R2    : diger kovaryatlarla R2 (basit=0, coklu>0)
  # Hsieh et al. (1998)
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(P1==P0) stop("P1 ve P0 farkli olmalidir.")
  if(any(c(P1,P0)<=0)||any(c(P1,P0)>=1)) stop("P0 ve P1 0-1 arasinda olmalidir.")
  if(R2<0||R2>=1) stop("R2 0-1 arasinda olmalidir.")
  if(p_exp<=0||p_exp>=1) stop("p_exp 0-1 arasinda olmalidir.")
  
  P_bar=p_exp*P1+(1-p_exp)*P0
  za=qnorm(sig.level/tside,lower.tail=FALSE)
  sigma2=P1*(1-P1)*p_exp+P0*(1-P0)*(1-p_exp)
  
  p.body=quote({
    iz=abs(P1-P0)*sqrt(n*p_exp*(1-p_exp)*(1-R2))
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm((iz-za*sqrt(P_bar*(1-P_bar)))/sqrt(sigma2)) + (tside==2)*pnorm((-iz-za*sqrt(P_bar*(1-P_bar)))/sqrt(sigma2))
  })
  
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n)){
    zb=qnorm(power)
    n=(za*sqrt(P_bar*(1-P_bar))+zb*sqrt(sigma2))^2/((P1-P0)^2*p_exp*(1-p_exp)*(1-R2))
  }else stop("internal error")
  
  OR=round((P1/(1-P1))/(P0/(1-P0)),4)
  structure(list(P1=P1,P0=P0,p_exp=p_exp,R2=R2,OR=OR,n=ceiling(n),
                 sig.level=sig.level,power=power,alternative=alternative),class="power.htest")
}

# Poisson regresyon: Wald testi, tek X (G*Power Poisson regresyonu)
# mu(x) = taban * exp(beta1 * x); d = E[mu], e = E[X mu], f = E[X^2 mu]
# Birim gozlem basina varyans: v = d / (d f - e^2)  (Demidenko 2007)
# beta1 = 0 icin ayni fonksiyon H0 momentlerini verir.
poisson_momentler=function(beta1, taban, aile, par){
  if(aile == "binom"){
    pr = par[1]
    d = (1-pr)*taban + pr*taban*exp(beta1)
    e = pr*taban*exp(beta1)
    f = e
  }else if(aile == "ustel"){
    lam = par[1]
    if(beta1 >= lam) stop("poisson_ustel")
    d = taban*lam/(lam-beta1)
    e = taban*lam/(lam-beta1)^2
    f = 2*taban*lam/(lam-beta1)^3
  }else if(aile == "lognormal"){
    m = par[1]; s = par[2]
    if(beta1 > 0) stop("poisson_lognormal")
    if(beta1 == 0){
      d = taban
      e = taban*exp(m + s^2/2)
      f = taban*exp(2*m + 2*s^2)
    }else{
      # x = exp(m + s y), y ~ N(0, 1). İntegral u = (x - exp(m)) / (s exp(m)) momentleri üzerinden alınır,
      # x ölçeğinde dar dağılımlarda tepe atlanabilir.
      olcek = exp(m)*s
      u = function(y) expm1(s*y)/s
      g0 = function(y) taban*exp(beta1*exp(m + s*y))*dnorm(y)
      g1 = function(y) u(y)*g0(y)
      g2 = function(y) u(y)^2*g0(y)
      d = integrate(g0, -14, 14, rel.tol=1e-10, subdivisions=1000L)$value
      e = integrate(g1, -14, 14, rel.tol=1e-10, subdivisions=1000L)$value
      f = integrate(g2, -14, 14, rel.tol=1e-10, subdivisions=1000L)$value
      return(d/(d*f - e^2)/olcek^2)
    }
  }else if(aile == "normal"){
    m = par[1]; s = par[2]
    d = taban*exp(beta1^2*s^2/2 + beta1*m)
    e = d*(m + beta1*s^2)
    f = d*((m + beta1*s^2)^2 + s^2)
  }else if(aile == "poisson"){
    lam = par[1]
    xs = 0:(qpois(1-1e-15, lam) + 10)
    agirlik = taban*exp(beta1*xs)*dpois(xs, lam)
    d = sum(agirlik)
    e = sum(xs*agirlik)
    f = sum(xs^2*agirlik)
  }else if(aile == "duzgun"){
    a = par[1]; b = par[2]
    # x = a + (b - a) u, u ~ U(0, 1)
    g0 = function(u) taban*exp(beta1*(a + (b-a)*u))
    g1 = function(u) u*g0(u)
    g2 = function(u) u^2*g0(u)
    d = integrate(g0, 0, 1, rel.tol=1e-10)$value
    e = integrate(g1, 0, 1, rel.tol=1e-10)$value
    f = integrate(g2, 0, 1, rel.tol=1e-10)$value
    return(d/(d*f - e^2)/(b-a)^2)
  }else{
    stop("poisson_param")
  }
  d/(d*f - e^2)
}

power.poisson.reg=function(rr, taban=1, maruziyet=1, R2=0, aile="binom", par=0.5,
                           yontem="demidenko", n=NULL, power=NULL, sig.level=0.05,
                           alternative=c("two.sided","one.sided")){
  # rr        : hiz orani exp(beta1)
  # taban     : H0 altinda taban hiz exp(beta0)
  # maruziyet : ortalama maruziyet suresi (etkin taban hiz = taban * maruziyet)
  # R2        : diger kovaryatlarla R2 (Hsieh vd. 1998: n / (1 - R2))
  # yontem    : "demidenko" (H1 varyansi) ya da "signorini" (H0 ve H1 varyansi)
  # aile/par  : X dagilimi ve parametreleri
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(rr <= 0 || rr == 1) stop("poisson_rr_bir")
  if(R2 < 0 || R2 >= 1) stop("poisson_r2")

  beta1 = log(rr)
  etkin_taban = taban * maruziyet
  v0 = poisson_momentler(0, etkin_taban, aile, par)
  v1 = poisson_momentler(beta1, etkin_taban, aile, par)
  z = qnorm(sig.level/tside, lower.tail=FALSE)
  carpan = 1 - R2

  guc_hesapla = function(n_etkin){
    iz = sqrt(n_etkin) * abs(beta1)
    if(yontem == "signorini"){
      # Signorini (1991): kritik deger H0 varyansi, guc H1 varyansi ile
      g = pnorm((iz - z*sqrt(v0))/sqrt(v1))
      # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
      if(tside == 2) g = g + pnorm((-iz - z*sqrt(v0))/sqrt(v1))
      return(g)
    }
    # Demidenko (2007): H1 varyansi; iki yonlu testte iki kuyruk toplanir
    ust = pnorm(iz/sqrt(v1) - z)
    if(tside == 1) return(ust)
    ust + pnorm(-iz/sqrt(v1) - z)
  }

  if(is.null(power)){
    if(is.null(n) || n*carpan <= 0) stop("poisson_n")
    power = guc_hesapla(n*carpan)
  }else if(is.null(n)){
    if(yontem == "signorini"){
      zb = qnorm(power)
      n_etkin = (z*sqrt(v0) + zb*sqrt(v1))^2 / beta1^2
    }else{
      f = function(n_etkin) guc_hesapla(n_etkin) - power
      alt = 1e-6
      ust = 1e9
      if(f(alt) >= 0) n_etkin = alt
      else if(f(ust) < 0) stop("poisson_n_buyuk")
      else n_etkin = uniroot(f, c(alt, ust), tol=1e-10)$root
    }
    n = n_etkin / carpan
  }else stop("internal error")

  structure(list(rr=rr, n=ceiling(n), sig.level=sig.level, power=power,
                 alternative=alternative),class="power.htest")
}

power.manova=function(f2, k, p, n=NULL, power=NULL, sig.level=0.05){
  # f2   : Cohen f2 etki buyuklugu = eta/(1 - eta), eta = PB_A/s (kismi eta kare; Pillai izinin s'ye bolumu)
  # k    : grup sayisi
  # p    : bagimli degisken sayisi
  # n    : toplam orneklem buyuklugu
  # Pillai-Bartlett izi icin tek merkezi olmayan F yaklasimi (Muller ve Peterson 1984, denk. 25 ve 36-37;
  # Muller, LaVange, Ramey ve Ramey 1992, bolum 2.2 ve denk. 2.5.4):
  #   s = min(p, k-1),  sd1 = p(k-1),  sd2 = s(n - k - p + s),  lambda = f2 * sd2
  # s = 1 (k = 2 ya da p = 1) icin sd2 = n - p - 1 (Hotelling T2 ile ayni).
  if(f2<=0) stop("f2 pozitif olmalidir.")
  if(k<2||k!=round(k)) stop("k en az 2 olmalidir.")
  if(p<1||p!=round(p)) stop("p en az 1 olmalidir.")

  s=min(p,k-1)
  df1=p*(k-1)

  df2_hesapla=function(n) s*(n-k-p+s)

  p.body=quote({
    df2=df2_hesapla(n)
    if(df2<=0) return(0)
    Ft=qf(sig.level,df1,df2,lower.tail=FALSE)
    pf(Ft,df1,df2,ncp=f2*df2,lower.tail=FALSE)
  })

  if(is.null(power)) power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body)-power, c(k+p,1e6), extendInt="yes")$root
  else stop("internal error")

  n_total=ceiling(n)
  n_each=ceiling(n_total/k)
  structure(list(f2=f2,k=k,p=p,s=s,n=n_total,n_each=n_each,
                 df1=df1,df2=df2_hesapla(n_total),
                 sig.level=sig.level,power=power),class="power.htest")
}

power.cor.indep=function(r1, r2, n=NULL, power=NULL, sig.level=0.05,
                         alternative=c("two.sided","one.sided")){
  # Iki bagimsiz korelasyon karsilastirmasi (Fisher z)
  # H0: rho1 = rho2, iki ayri orneklem (esit n varsayimi)
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(any(abs(c(r1,r2))>=1)) stop("r degerleri -1 ile 1 arasinda olmalidir.")
  if(r1==r2) stop("r1 ve r2 farkli olmalidir.")
  q=atanh(r1)-atanh(r2)
  p.body=quote({
    iz=abs(q)/sqrt(2/(n-3)); za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n)) n=uniroot(function(n) eval(p.body)-power, c(4,1e6), extendInt="yes")$root
  else stop("internal error")
  n_each=ceiling(n)
  structure(list(r1=r1,r2=r2,q=round(q,5),n_each=n_each,n_total=2*n_each,
                 sig.level=sig.level,power=power,alternative=alternative),class="power.htest")
}

power.cor.q=function(q, n=NULL, power=NULL, sig.level=0.05,
                     alternative=c("two.sided","one.sided")){
  # Cohen q etki buyuklugu ile iki bagimsiz korelasyon gucu analizi
  # q = atanh(r1) - atanh(r2)
  # Kucuk:|q|=0.10, Orta:|q|=0.30, Buyuk:|q|=0.50 (Cohen 1988)
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(is.null(q)||is.na(q)||q==0) stop("q sifirdan farkli olmalidir.")
  p.body=quote({
    iz=abs(q)/sqrt(2/(n-3)); za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n)) n=uniroot(function(n) eval(p.body)-power, c(4,1e6), extendInt="yes")$root
  else stop("internal error")
  n_each=ceiling(n)
  structure(list(q=q,n_each=n_each,n_total=2*n_each,
                 sig.level=sig.level,power=power,alternative=alternative),class="power.htest")
}

power.cor.dep=function(r12, r13, r23, n=NULL, power=NULL, sig.level=0.05,
                       alternative=c("two.sided","one.sided")){
  # Iki bagimli korelasyon karsilastirmasi (Meng, Rosenthal & Rubin 1992)
  # H0: rho12 = rho13, ayni orneklem, paylasilan degisken var
  # r23: iki bagimsiz degisken arasindaki korelasyon
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(any(abs(c(r12,r13,r23))>=1)) stop("r degerleri -1 ile 1 arasinda olmalidir.")
  if(r12==r13) stop("r12 ve r13 farkli olmalidir.")
  z12=atanh(r12); z13=atanh(r13)
  # Meng et al. (1992): rm2 = (r12^2 + r13^2)/2, f = (1 - r23) / (2 (1 - rm2)) (en çok 1),
  # h = (1 - f rm2) / (1 - rm2), Vh = 2 (1 - r23) h
  rm2=(r12^2 + r13^2)/2
  f_meng=min((1-r23)/(2*(1-rm2)), 1)
  h=(1 - f_meng*rm2)/(1 - rm2)
  Vh=2*(1-r23)*h
  p.body=quote({
    se=sqrt(Vh/(n-3))
    iz=abs(z12-z13)/se; za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n)) n=uniroot(function(n) eval(p.body)-power, c(4,1e6), extendInt="yes")$root
  else stop("internal error")
  structure(list(r12=r12,r13=r13,r23=r23,n=ceiling(n),
                 sig.level=sig.level,power=power,alternative=alternative),class="power.htest")
}

power.cor.pb=function(r_pb, n=NULL, power=NULL, sig.level=0.05,
                      alternative=c("two.sided","one.sided")){
  # Nokta cift serili korelasyon (Fisher z)
  # H0: rho_pb = 0
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(abs(r_pb)>=1||r_pb==0) stop("r_pb -1 ile 1 arasinda ve sifirdan farkli olmalidir.")
  z_r=atanh(r_pb)
  p.body=quote({
    iz=abs(z_r)*sqrt(n-3); za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  if(is.null(power)) power=eval(p.body)
  else if(is.null(n)) n=uniroot(function(n) eval(p.body)-power, c(4,1e6), extendInt="yes")$root
  else stop("internal error")
  structure(list(r_pb=r_pb,n=ceiling(n),sig.level=sig.level,
                 power=power,alternative=alternative),class="power.htest")
}

# İki bağımsız grup, eşit olmayan tahsis (k = n2 / n1): bağımsız t, Mann-Whitney ve iki oran testi
#   tur  : "t" (merkezi olmayan t; iki yönlü testte iki kuyruk, power.t.test(strict = TRUE) ile aynı) ya da "z" (Cohen h, normal)
#   w    : Mann-Whitney göreli etkinliği (t için 1); t eşdeğeri örneklem n / w
#   n1   : grup 1 örneklemi; n2 = k * n1 (güç hesabında çağıran yukarı yuvarlanmış n2'yi verir)
# k = 1 iken power.t.test(strict = TRUE) ve power.2p.test2 ile aynı formüldür.
guc.iki.tahsis = function(tur, es, n1, n2, w=1, sig.level=0.05, alternative="two.sided"){
  tside = switch(alternative, two.sided=2, one.sided=1)
  if(tside == 2) es = abs(es)
  n1e = n1 / w
  n2e = n2 / w
  olcek = sqrt(n1e * n2e / (n1e + n2e))
  if(tur == "t"){
    df = n1e + n2e - 2
    qu = qt(sig.level / tside, df, lower.tail=FALSE)
    g = pt(qu, df, ncp=es * olcek, lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    if(tside == 2) g = g + pt(-qu, df, ncp=es * olcek, lower.tail=TRUE)
    return(g)
  }
  z = qnorm(sig.level / tside, lower.tail=FALSE)
  g = pnorm(z - es * olcek, lower.tail=FALSE)
  if(tside == 2) g = g + pnorm(-z - es * olcek, lower.tail=TRUE)
  g
}

n1.iki.tahsis = function(tur, es, k, power, w=1, sig.level=0.05, alternative="two.sided"){
  f = function(n1) guc.iki.tahsis(tur, es, n1, k * n1, w, sig.level, alternative) - power
  alt = 2 * w / (1 + k) + 1e-6
  uniroot(f, c(alt, 1e7), tol=.Machine$double.eps^0.25, extendInt="upX")$root
}

# ----------------------------------------------------------------------------
# Üstünlük, aşağı kalmama ve eşdeğerlik (ortalamalar, t testi)
# Julious (2004); eşdeğerlikte iki tek yönlü test (TOST, Schuirmann 1987), kesin güç
# (Phillips 1990 ile aynı: x ortalaması ve s birlikte integralle).
# Tüm büyüklükler standart sapma birimindedir:
#   d  gerçek fark / SD (yüksek değer iyi olacak biçimde işaretli)
#   m  marj / SD (m > 0)
#   tasarim: "tek" (tek örneklem ya da eşleştirilmiş: n gözlem/çift, sd = n - 1)
#            "iki" (bağımsız iki grup: n1, n2 = k * n1, sd = n1 + n2 - 2)
# alfa her zaman tek yönlüdür (eşdeğerlikte her iki tek yönlü test için ayrı ayrı).
# ----------------------------------------------------------------------------
marj_olcek = function(tasarim, n1, k, df_eksi=0){
  # se = 1 / olcek (SD birimlerinde ortalama farkının standart hatası), sd = serbestlik derecesi
  # df_eksi: ANCOVA'da kovaryat sayısı (q) kadar serbestlik derecesi düşer; ayrıca kovaryat ortalamalarının
  # gruplar arasındaki rastgele farkı düzeltilmiş farkın varyansını 1 + q / (N - q - 3) kat büyütür
  # (normal dağılımlı kovaryatlar için beklenen değer)
  if(tasarim == "tek") return(list(olcek=sqrt(n1), sd=n1 - 1 - df_eksi))
  n2 = k * n1
  olcek = sqrt(n1 * n2 / (n1 + n2))
  if(df_eksi > 0) olcek = olcek / sqrt(1 + df_eksi / (n1 + n2 - df_eksi - 3))
  list(olcek=olcek, sd=n1 + n2 - 2 - df_eksi)
}

# Üstünlük (marjlı) ve aşağı kalmama: H0: d <= d0 (d0 = m ya da -m), tek yönlü t testi
guc.marj.t = function(hipotez, d, m, n1, tasarim="tek", k=1, sig.level=0.025, df_eksi=0){
  d0 = if(hipotez == "ustunluk") m else -m
  o = marj_olcek(tasarim, n1, k, df_eksi)
  kritik = qt(sig.level, o$sd, lower.tail=FALSE)
  pt(kritik, o$sd, ncp=(d - d0) * o$olcek, lower.tail=FALSE)
}

# Eşdeğerlik (TOST): H0: |d| >= m. İki test birlikte reddedilir:
#   -m + t_k * se * u < x < m - t_k * se * u,   u = s / sigma,  sd * u^2 ~ ki-kare(sd)
# Güç = u üzerinden integral; u < m / (t_k * se) dışında güç katkısı sıfırdır.
guc.esdeger.t = function(d, m, n1, tasarim="tek", k=1, sig.level=0.05, df_eksi=0){
  o = marj_olcek(tasarim, n1, k, df_eksi)
  se = 1 / o$olcek
  kritik = qt(sig.level, o$sd, lower.tail=FALSE)
  u_ust = m / (kritik * se)
  icerik = function(u){
    ust = (m - kritik * se * u - d) / se
    alt = (-m + kritik * se * u - d) / se
    # u'nun yoğunluğu, log ölçekte (küçük serbestlik derecesinde u -> 0 iken taşmayı önler)
    yogunluk = exp(dchisq(o$sd * u^2, o$sd, log=TRUE) + log(2 * o$sd * u))
    yogunluk[!is.finite(yogunluk)] = 0
    (pnorm(ust) - pnorm(alt)) * yogunluk
  }
  # u yalnız dağılımının 1e-18 kuyrukları arasında taranır. Büyük örneklemde yoğunluk 1'in çok dar bir
  # çevresindedir, 0'dan başlayan integral tepeyi atlayabilir.
  bas = sqrt(qchisq(1e-18, o$sd) / o$sd)
  son = min(u_ust, sqrt(qchisq(1e-18, o$sd, lower.tail=FALSE) / o$sd))
  if(bas >= son) return(0)
  deger = integrate(icerik, bas, son, rel.tol=1e-10, subdivisions=1000L)$value
  max(0, min(1, deger))
}

# ----------------------------------------------------------------------------
# Üstünlük, aşağı kalmama ve eşdeğerlik (oranlar, oran farkı ölçeği)
# Büyüklükler ham orandır ve yüksek değer iyi olacak biçimde yönlendirilmiştir
# (düşük değer iyiyse çağıran tarafta p yerine 1 - p kullanılır):
#   q2 referans oran, d gerçek fark (q1 = q2 + d), m marj
# Tek örneklem: H0 sınırındaki oran tam bellidir, H0 varyansı onunla hesaplanır.
# İki grup: H0 varyansı Farrington ve Manning (1990) kısıtlı en çok olabilirlik
# kestirimiyle (p1 - p2 = d0 koşulunda), H1 varyansı gerçek oranlarla.
# ----------------------------------------------------------------------------

# Farrington-Manning: p1 - p2 = d0 koşulunda kısıtlı en çok olabilirlik kestirimi.
# p1, p2 gözlenen (planlamada beklenen) oranlar, teta = n2 / n1. Dönüş c(p1_kisitli, p2_kisitli).
fm_kisitli = function(p1, p2, d0, teta){
  a = 1 + teta
  b = -(1 + teta + p1 + teta * p2 + d0 * (teta + 2))
  c = d0^2 + d0 * (2 * p1 + teta + 1) + p1 + teta * p2
  d = -p1 * d0 * (1 + d0)
  v = b^3 / (27 * a^3) - b * c / (6 * a^2) + d / (2 * a)
  u_kare = b^2 / (9 * a^2) - c / (3 * a)
  u = sign(v) * sqrt(max(u_kare, 0))
  if(u == 0) u = sqrt(max(u_kare, 0))
  oran = if(u == 0) 0 else v / u^3
  oran = max(-1, min(1, oran))
  w = (pi + acos(oran)) / 3
  k1 = 2 * u * cos(w) - b / (3 * a)
  k1 = max(min(k1, 1), 0)
  k2 = max(min(k1 - d0, 1), 0)
  c(k1, k2)
}

# Göreli risk (RR = p1 / p2) ve odds oranı (OR) ölçekleri
# Kısıtlı en çok olabilirlik kestirimleri (teta = n2 / n1):
#   RR: Farrington ve Manning (1990), p1 / p2 = R0 koşulunda
#   OR: odds(p1) / odds(p2) = R0 koşulunda (Miettinen ve Nurminen 1985)
fm_kisitli_rr = function(p1, p2, R0, teta){
  a = 1 + teta
  b = -(R0 * (1 + teta * p2) + teta + p1)
  c = R0 * (p1 + teta * p2)
  k1 = (-b - sqrt(max(b^2 - 4 * a * c, 0))) / (2 * a)
  c(k1, k1 / R0)
}
mn_kisitli_or = function(p1, p2, R0, teta){
  if(abs(R0 - 1) < 1e-12){
    ort = (p1 + teta * p2) / (1 + teta)
    return(c(ort, ort))
  }
  ters = 1 / R0
  a = ters - 1
  b = 1 + teta * ters + (1 - ters) * (teta * p2 + p1)
  c = -(teta * p2 + p1)
  k1 = (-b + sqrt(max(b^2 - 4 * a * c, 0))) / (2 * a)
  k2 = ters * k1 / (1 + k1 * (ters - 1))
  c(k1, k2)
}

# Tek yönlü test gücü, oran ölçeğinde: yon "ust" H1: oran > R0, "alt" H1: oran < R0
# RR: istatistik p1 - R0 p2 (Farrington-Manning); OR: log OR - log R0, H0 varyansı kısıtlı kestirimle
oranli_tek_guc = function(olcek, p1, p2, R0, n1, k, sig.level, yon){
  n2 = k * n1
  z = qnorm(sig.level, lower.tail=FALSE)
  if(olcek == "rr"){
    r = fm_kisitli_rr(p1, p2, R0, k)
    D = p1 - R0 * p2
    se0 = sqrt(r[1] * (1 - r[1]) / n1 + R0^2 * r[2] * (1 - r[2]) / n2)
    se1 = sqrt(p1 * (1 - p1) / n1 + R0^2 * p2 * (1 - p2) / n2)
  }else{
    r = mn_kisitli_or(p1, p2, R0, k)
    D = log(p1 / (1 - p1) * (1 - p2) / p2) - log(R0)
    se0 = sqrt(1 / (n1 * r[1] * (1 - r[1])) + 1 / (n2 * r[2] * (1 - r[2])))
    se1 = sqrt(1 / (n1 * p1 * (1 - p1)) + 1 / (n2 * p2 * (1 - p2)))
  }
  if(yon == "ust") return(pnorm((D - z * se0) / se1))
  pnorm((-D - z * se0) / se1)
}

# d: lehte yönde log oran (düşük değer iyiyse gerçek oran exp(-d)), m = log(M), q2 referans oran
guc.marj.oranli = function(hipotez, d, m, n1, q2, olcek, k=1, sig.level=0.025, dusuk=FALSE){
  oran = if(dusuk) exp(-d) else exp(d)
  if(olcek == "rr"){
    q1 = q2 * oran
  }else{
    odds = oran * q2 / (1 - q2)
    q1 = odds / (1 + odds)
  }
  if(!(q1 > 0 && q1 < 1)) return(NA_real_)
  M = exp(m)
  if(hipotez == "esdegerlik"){
    z = qnorm(sig.level, lower.tail=FALSE)
    n2 = k * n1
    if(olcek == "or"){
      # aynı kestirim (log OR), iki sınır: alt + z se0_alt < log OR < ust - z se0_ust
      r_alt = mn_kisitli_or(q1, q2, 1 / M, k)
      r_ust = mn_kisitli_or(q1, q2, M, k)
      se0_alt = sqrt(1 / (n1 * r_alt[1] * (1 - r_alt[1])) + 1 / (n2 * r_alt[2] * (1 - r_alt[2])))
      se0_ust = sqrt(1 / (n1 * r_ust[1] * (1 - r_ust[1])) + 1 / (n2 * r_ust[2] * (1 - r_ust[2])))
      se1 = sqrt(1 / (n1 * q1 * (1 - q1)) + 1 / (n2 * q2 * (1 - q2)))
      alt = -m + z * se0_alt
      ust = m - z * se0_ust
      if(ust <= alt) return(0)
      th = log(q1 / (1 - q1) * (1 - q2) / q2)
      return(max(0, pnorm((ust - th) / se1) - pnorm((alt - th) / se1)))
    }
    # RR: iki farklı doğrusal istatistik (p1 - p2/M ve p1 - M p2), iki değişkenli normal
    r_alt = fm_kisitli_rr(q1, q2, 1 / M, k)
    r_ust = fm_kisitli_rr(q1, q2, M, k)
    se0_alt = sqrt(r_alt[1] * (1 - r_alt[1]) / n1 + r_alt[2] * (1 - r_alt[2]) / (M^2 * n2))
    se0_ust = sqrt(r_ust[1] * (1 - r_ust[1]) / n1 + M^2 * r_ust[2] * (1 - r_ust[2]) / n2)
    v1 = q1 * (1 - q1) / n1
    v2 = q2 * (1 - q2) / n2
    ortalama = c(q1 - q2 / M, q1 - M * q2)
    kovaryans = matrix(c(v1 + v2 / M^2, v1 + v2, v1 + v2, v1 + M^2 * v2), 2, 2)
    # P(A > a, B < b): A üzerinden tek boyutlu integral, B | A koşullu normal (ek paket gerekmez)
    sa = sqrt(kovaryans[1, 1])
    sb = sqrt(kovaryans[2, 2])
    rho = kovaryans[1, 2] / (sa * sb)
    a_sinir = (z * se0_alt - ortalama[1]) / sa
    b_sinir = (-z * se0_ust - ortalama[2]) / sb
    icerik = function(u) dnorm(u) * pnorm((b_sinir - rho * u) / sqrt(1 - rho^2))
    # sınır çok küçükken integral tepeyi atlamasın diye standart normalin [-40, 40] aralığı taranır
    if(a_sinir >= 40) return(0)
    g = integrate(icerik, max(a_sinir, -40), 40, rel.tol=1e-10, subdivisions=1000L)$value
    return(max(0, min(1, g)))
  }
  # lehte yön: yüksek değer iyiyse oran büyür (ust), düşükse küçülür (alt)
  yon = if(dusuk) "alt" else "ust"
  if(hipotez == "esit_olmayan_ustunluk"){
    R0 = if(dusuk) M else 1 / M
  }else{
    R0 = if(dusuk) 1 / M else M
  }
  oranli_tek_guc(olcek, q1, q2, R0, n1, k, sig.level, yon)
}

# ----------------------------------------------------------------------------
# Eşleştirilmiş oranlar (McNemar düzeni): fark = p10 - p01 (yeni olumlu / referans olumsuz eksi tersi)
# Toplam uyumsuz oran psi = p10 + p01 sabit tutulur: p10 = (psi + d) / 2, p01 = (psi - d) / 2
# H0 varyansı (Nam 1997; Tango 1998): n Var0 = 2 p01_kisitli + d0 - d0^2,
#   p01_kisitli: p10 - p01 = d0 koşulunda kısıtlı en çok olabilirlik kestirimi (ikinci derece denklemin kökü)
# H1 varyansı: n Var1 = psi - d^2
# ----------------------------------------------------------------------------
nam_kisitli_p01 = function(p10, p01, d0){
  b = (p10 + p01) - d0 * (2 - p10 + p01)
  c = p01 * d0 * (1 - d0)
  (b + sqrt(max(b^2 + 8 * c, 0))) / 4
}

guc.marj.mcnemar = function(hipotez, d, m, n, psi, sig.level=0.025){
  if(!(abs(d) < psi && psi <= 1)) return(NA_real_)
  q10 = (psi + d) / 2
  q01 = (psi - d) / 2
  z = qnorm(sig.level, lower.tail=FALSE)
  se1 = sqrt((psi - d^2) / n)
  se0 = function(d0){
    r = nam_kisitli_p01(q10, q01, d0)
    sqrt(max(2 * r + d0 - d0^2, 1e-12) / n)
  }
  if(hipotez == "esdegerlik"){
    alt = -m + z * se0(-m)
    ust = m - z * se0(m)
    if(ust <= alt) return(0)
    return(max(0, pnorm((ust - d) / se1) - pnorm((alt - d) / se1)))
  }
  d0 = if(hipotez == "ustunluk") m else -m
  pnorm((d - d0 - z * se0(d0)) / se1)
}

# H0 sınırında (fark = d0) farkın standart hatası
oran_se0 = function(q1, q2, d0, n1, tasarim, k){
  if(tasarim == "tek"){
    sinir = q2 + d0
    return(sqrt(sinir * (1 - sinir) / n1))
  }
  n2 = k * n1
  r = fm_kisitli(q1, q2, d0, k)
  sqrt(r[1] * (1 - r[1]) / n1 + r[2] * (1 - r[2]) / n2)
}

# H1 altında (gerçek oranlarla) farkın standart hatası
oran_se1 = function(q1, q2, n1, tasarim, k){
  if(tasarim == "tek") return(sqrt(q1 * (1 - q1) / n1))
  n2 = k * n1
  sqrt(q1 * (1 - q1) / n1 + q2 * (1 - q2) / n2)
}

guc.marj.oran = function(hipotez, d, m, n1, q2, tasarim="tek", k=1, sig.level=0.025){
  q1 = q2 + d
  if(!(q1 > 0 && q1 < 1)) return(NA_real_)
  z = qnorm(sig.level, lower.tail=FALSE)
  se1 = oran_se1(q1, q2, n1, tasarim, k)
  if(hipotez == "esdegerlik"){
    # iki tek yönlü test: -m + z se0_alt < fark < m - z se0_ust
    alt = -m + z * oran_se0(q1, q2, -m, n1, tasarim, k)
    ust = m - z * oran_se0(q1, q2, m, n1, tasarim, k)
    if(ust <= alt) return(0)
    return(max(0, pnorm((ust - d) / se1) - pnorm((alt - d) / se1)))
  }
  d0 = if(hipotez == "ustunluk") m else -m
  se0 = oran_se0(q1, q2, d0, n1, tasarim, k)
  pnorm((d - d0 - z * se0) / se1)
}

# ----------------------------------------------------------------------------
# Üstünlük, aşağı kalmama ve eşdeğerlik (sağkalım, tehlike oranı)
# Ölçek log(HR), lehte yön pozitif olacak biçimde işaretli:
#   d = ±log(HR) (olay istenmiyorsa -log(HR)), m = log(M), M > 1 marj
# Schoenfeld (1983): log(HR) kestiriminin standart hatası (k + 1) / sqrt(k * olay),
#   olay = n * olay_orani (beklenen toplam olay sayısı), k tahsis oranı
# ----------------------------------------------------------------------------
guc.marj.hr = function(hipotez, d, m, n, olay_orani, k=1, sig.level=0.025){
  olay = n * olay_orani
  se = (k + 1) / sqrt(k * olay)
  z = qnorm(sig.level, lower.tail=FALSE)
  if(hipotez == "esdegerlik"){
    # iki tek yönlü test: -m + z se < kestirim < m - z se
    alt = -m + z * se
    ust = m - z * se
    if(ust <= alt) return(0)
    return(max(0, pnorm((ust - d) / se) - pnorm((alt - d) / se)))
  }
  d0 = if(hipotez == "ustunluk") m else -m
  pnorm((d - d0) / se - z)
}

# ----------------------------------------------------------------------------
# Negatif binom (iki grup): hız oranı RR = tedavi / kontrol, log ölçek, marj M > 1
# d: lehte yönde log RR (olay istenmiyorsa gerçek RR = exp(-d)), m = log(M)
# Wald testi, varyans gerçek hızlarla (Zhu ve Lakkis 2014):
#   N Var(log RR) = a = (1 + r) [ (1/m_k + k) + (1/r) (1/m_t + k) ],  m = hız x maruziyet, r = n_t / n_k
# nb: list(hiz0, maruziyet, k, r, dusuk)
# ----------------------------------------------------------------------------
guc.marj.nb = function(hipotez, d, m, N, nb, sig.level=0.025){
  rr = if(nb$dusuk) exp(-d) else exp(d)
  m_k = nb$hiz0 * nb$maruziyet
  m_t = rr * m_k
  r = nb$r
  a = (1 + r) * ((1 / m_k + nb$k) + (1 / r) * (1 / m_t + nb$k))
  se = sqrt(a / N)
  z = qnorm(sig.level, lower.tail=FALSE)
  if(hipotez == "esdegerlik"){
    alt = -m + z * se
    ust = m - z * se
    if(ust <= alt) return(0)
    return(max(0, pnorm((ust - d) / se) - pnorm((alt - d) / se)))
  }
  d0 = if(hipotez == "ustunluk") m else -m
  pnorm((d - d0) / se - z)
}

# ----------------------------------------------------------------------------
# İki ROC eğrisi (AUC farkı): üstünlük / aşağı kalmama / eşdeğerlik
# Model: eşit varyanslı ikili normal (binormal) skorlar; hasta grubunda iki testin skor korelasyonu r_pos,
# sağlıklı grupta r_neg. AUC = Phi(mu / sqrt(2)).
# Fark kestiriminin (DeLong) büyük örneklem varyansı kesin olarak:
#   Var = [V10_1 + V10_2 - 2 C10] / n_pos + [V01_1 + V01_2 - 2 C01] / n_neg
#   V10_i = V01_i = Phi2(mu_i/sqrt2, mu_i/sqrt2; 1/2) - A_i^2
#   C10 = Phi2(mu_1/sqrt2, mu_2/sqrt2; r_pos/2) - A_1 A_2,  C01 = aynısı r_neg ile
# Phi2: iki değişkenli standart normal birikimli dağılım (tek boyutlu integral)
# d = AUC_yeni - AUC_ref (yüksek AUC lehte), m marj (AUC farkı)
# ----------------------------------------------------------------------------
iki_normal_bd = function(a, b, rho){
  if(abs(rho) < 1e-12) return(pnorm(a) * pnorm(b))
  icerik = function(x) dnorm(x) * pnorm((b - rho * x) / sqrt(1 - rho^2))
  integrate(icerik, -Inf, a, rel.tol=1e-10)$value
}

auc_fark_varyans = function(auc1, auc2, r_pos, r_neg, n_pos, n_neg){
  a1 = qnorm(auc1)      # mu / sqrt(2)
  a2 = qnorm(auc2)
  v1 = iki_normal_bd(a1, a1, 0.5) - auc1^2
  v2 = iki_normal_bd(a2, a2, 0.5) - auc2^2
  c_pos = iki_normal_bd(a1, a2, r_pos / 2) - auc1 * auc2
  c_neg = iki_normal_bd(a1, a2, r_neg / 2) - auc1 * auc2
  (v1 + v2 - 2 * c_pos) / n_pos + (v1 + v2 - 2 * c_neg) / n_neg
}

guc.marj.auc = function(hipotez, d, m, n_pos, auc, sig.level=0.025){
  auc1 = auc$ref + d
  if(!(auc1 > 0 && auc1 < 1)) return(NA_real_)
  se = sqrt(auc_fark_varyans(auc1, auc$ref, auc$r_pos, auc$r_neg, n_pos, auc$oran * n_pos))
  z = qnorm(sig.level, lower.tail=FALSE)
  if(hipotez == "esdegerlik"){
    alt = -m + z * se
    ust = m - z * se
    if(ust <= alt) return(0)
    return(max(0, pnorm((ust - d) / se) - pnorm((alt - d) / se)))
  }
  d0 = if(hipotez == "ustunluk") m else -m
  pnorm((d - d0) / se - z)
}

# q2 verilirse oran farkı ölçeği, olay_orani verilirse tehlike oranı (log HR) ölçeği,
# ikisi de yoksa t testi (SD birimi). Sağkalımda n1 toplam örneklemdir.
guc.marj.genel = function(hipotez, d, m, n1, tasarim="tek", k=1, sig.level=0.025, q2=NULL, olay_orani=NULL, oranli=NULL, dusuk=FALSE, uyumsuz=NULL, nb=NULL, df_eksi=0, auc=NULL){
  if(!is.null(auc)) return(guc.marj.auc(hipotez, d, m, n1, auc, sig.level))
  if(!is.null(nb)) return(guc.marj.nb(hipotez, d, m, n1, nb, sig.level))
  if(!is.null(uyumsuz)) return(guc.marj.mcnemar(hipotez, d, m, n1, uyumsuz, sig.level))
  if(!is.null(olay_orani)) return(guc.marj.hr(hipotez, d, m, n1, olay_orani, k, sig.level))
  if(!is.null(oranli)) return(guc.marj.oranli(hipotez, d, m, n1, q2, oranli, k, sig.level, dusuk))
  if(!is.null(q2)) return(guc.marj.oran(hipotez, d, m, n1, q2, tasarim, k, sig.level))
  if(hipotez == "esdegerlik") return(guc.esdeger.t(d, m, n1, tasarim, k, sig.level, df_eksi))
  guc.marj.t(hipotez, d, m, n1, tasarim, k, sig.level, df_eksi)
}

# Hedef güce ulaşan (sürekli) n1; hesapla() yukarı yuvarlar
n.marj.genel = function(hipotez, d, m, power, tasarim="tek", k=1, sig.level=0.025, q2=NULL, olay_orani=NULL, oranli=NULL, dusuk=FALSE, uyumsuz=NULL, nb=NULL, df_eksi=0, auc=NULL){
  # t testinde en az 1 serbestlik derecesi: tek tasarımda n >= 2, iki grupta n1 + k n1 - 2 >= 1
  # oranlarda: tek tasarımda n >= 1, iki grupta n1 ve n2 en az 1
  # sağkalımda toplam n en az 2
  if(!is.null(olay_orani) || !is.null(nb) || !is.null(auc)){
    alt_sinir = 2
  }else if(!is.null(uyumsuz)){
    alt_sinir = 1
  }else if(is.null(q2)){
    alt_sinir = if(tasarim == "tek") 2 + df_eksi else (3 + df_eksi) / (1 + k)
    if(df_eksi > 0) alt_sinir = (4 + df_eksi) / (1 + k)
  }else{
    alt_sinir = if(tasarim == "tek") 1 else max(1, 1 / k)
  }
  f = function(n1) guc.marj.genel(hipotez, d, m, n1, tasarim, k, sig.level, q2, olay_orani, oranli, dusuk, uyumsuz, nb, df_eksi, auc) - power
  ust = max(alt_sinir * 2, 10)
  while(f(ust) < 0){
    ust = ust * 2
    if(ust > 1e8) stop("marj: \u00f6rneklem bulunamad\u0131")
  }
  if(f(alt_sinir + 1e-6) >= 0) return(alt_sinir)
  uniroot(f, c(alt_sinir + 1e-6, ust), tol=1e-8)$root
}

# Wilcoxon işaretli sıralar testi (tek örneklem ya da eşleştirilmiş çiftlerin farkları)
# Lehmann (1975) moment yöntemi; Shieh, Jan ve Randles (2007). Farklar d kadar kaymış,
# standart sapması 1 olan simetrik bir ana dağılımdan gelir (d = Cohen dz).
#   W+ = toplam I(Xi + Xj > 0), i <= j
#   p1 = P(X > 0), p2 = P(X1 + X2 > 0), p3 = P(X1 > 0, X1 + X2 > 0), p4 = P(X1 + X2 > 0, X1 + X3 > 0)
#   H1: E = N p1 + N(N-1)/2 p2
#       V = N p1(1-p1) + N(N-1)/2 p2(1-p2) + 2N(N-1)(p3 - p1 p2) + N(N-1)(N-2)(p4 - p2^2)
#   H0: E = N(N+1)/4, V = N(N+1)(2N+1)/24; güç normal yaklaşımla bulunur.
# N tamsayıdır; örneklem hesabında hedef güce ulaşan en küçük N aranır.
wsr_yogunluk = function(x, dagilim){
  if(dagilim == "Laplace") return(exp(-sqrt(2) * abs(x)) / sqrt(2))
  if(dagilim == "Logistic") return(dlogis(x, 0, sqrt(3) / pi))
  dnorm(x)
}

wsr_dagilim = function(x, dagilim){
  if(dagilim == "Laplace") return(ifelse(x < 0, 0.5 * exp(sqrt(2) * x), 1 - 0.5 * exp(-sqrt(2) * x)))
  if(dagilim == "Logistic") return(plogis(x, 0, sqrt(3) / pi))
  pnorm(x)
}

wsr_olasiliklar = function(d, dagilim){
  # e: ana dağılımdan sapma; X = d + e. G(e) = P(X1 + X2 > 0 | e1 = e)
  G = function(e) 1 - wsr_dagilim(-2 * d - e, dagilim)
  p1 = 1 - wsr_dagilim(-d, dagilim)
  p2 = integrate(function(e) wsr_yogunluk(e, dagilim) * G(e), -Inf, Inf, rel.tol=1e-10)$value
  p3 = integrate(function(e) wsr_yogunluk(e, dagilim) * G(e), -d, Inf, rel.tol=1e-10)$value
  p4 = integrate(function(e) wsr_yogunluk(e, dagilim) * G(e)^2, -Inf, Inf, rel.tol=1e-10)$value
  c(p1, p2, p3, p4)
}

# Kesin testin seçilen alfaya ulaşabildiği en küçük N (tüm işaretler aynı yöndeyken p = kuyruk / 2^N)
wsr_en_az = function(sig.level, alternative){
  kuyruk = if(alternative == "two.sided") 2 else 1
  max(2, ceiling(log2(kuyruk / sig.level) - 1e-9))
}

wsr_guc = function(N, olas, sig.level, alternative){
  p1 = olas[1]
  p2 = olas[2]
  p3 = olas[3]
  p4 = olas[4]
  E1 = N * p1 + N * (N - 1) / 2 * p2
  V1 = N * p1 * (1 - p1) + N * (N - 1) / 2 * p2 * (1 - p2) + 2 * N * (N - 1) * (p3 - p1 * p2) +
    N * (N - 1) * (N - 2) * (p4 - p2^2)
  V1 = max(V1, 1e-12)
  E0 = N * (N + 1) / 4
  V0 = N * (N + 1) * (2 * N + 1) / 24
  if(alternative == "two.sided"){
    z = qnorm(sig.level / 2, lower.tail=FALSE)
    ust = E0 + z * sqrt(V0)
    alt = E0 - z * sqrt(V0)
    return(pnorm((E1 - ust) / sqrt(V1)) + pnorm((alt - E1) / sqrt(V1)))
  }
  z = qnorm(sig.level, lower.tail=FALSE)
  pnorm((E1 - (E0 + z * sqrt(V0))) / sqrt(V1))
}

power.wsr = function(d, dagilim="Normal", n=NULL, power=NULL, sig.level=0.05, alternative="two.sided"){
  olas = wsr_olasiliklar(abs(d), dagilim)
  if(is.null(power)){
    power = wsr_guc(n, olas, sig.level, alternative)
  }else if(is.null(n)){
    en_az = wsr_en_az(sig.level, alternative)
    # başlangıç: göreli etkinlik (ARE) yaklaşımı; sonra tamsayılarda aşağı/yukarı taranır
    are = switch(dagilim, Normal=3 / pi, Laplace=1.5, Logistic=pi^2 / 9)
    n_t = power.t.test(delta=abs(d), power=power, sig.level=sig.level, type="one.sample",
                       alternative=alternative)$n
    N = max(en_az, ceiling(n_t / are))
    while(N > en_az && wsr_guc(N - 1, olas, sig.level, alternative) >= power) N = N - 1
    while(wsr_guc(N, olas, sig.level, alternative) < power){
      N = N + 1
      if(N > 1e7) stop("wsr: \u00f6rneklem bulunamad\u0131")
    }
    n = N
  }
  structure(list(d=d, n=n, sig.level=sig.level, power=power, alternative=alternative),
            class="power.htest")
}

# Çok faktörlü ANOVA: ana etkiler ve etkileşimler
# G*Power "ANOVA: Fixed effects, special, main effects and interactions" ile aynı formül:
#   lambda = f^2 N, sd1 = ilgili etkinin serbestlik derecesi, sd2 = N - hücre sayısı
#   n HÜCRE BAŞINA örneklem; N = hücre sayısı x n
power.anova.faktoriyel = function(f, df1, hucre, sig.level=0.05, n=NULL, power=NULL){
  p.body = quote({
    N = hucre * n
    df2 = N - hucre
    pf(qf(sig.level, df1, df2, lower.tail=FALSE), df1, df2, ncp=f^2 * N, lower.tail=FALSE)
  })
  if(is.null(power)){
    power = eval(p.body)
  }else if(is.null(n)){
    n = uniroot(function(n) eval(p.body) - power, c(1 + 1e-6, 1e+07), extendInt="no")$root
  }
  structure(list(n=n, sig.level=sig.level, power=power), class="power.htest")
}

# Tek korelasyon testi, iki değişkenli normal model: H0: rho = rho0, H1: rho = rho1
# Kesin yöntem (G*Power "Correlation: Bivariate normal model"): örneklem korelasyonunun kesin
# dağılımı (Hotelling 1953):
#   f(r) = (n-2) G(n-1) (1-rho^2)^((n-1)/2) (1-r^2)^((n-4)/2) /
#          (sqrt(2 pi) G(n-1/2) (1-rho r)^(n-3/2)) * 2F1(1/2, 1/2; n-1/2; (1+rho r)/2)
# Kritik değerler H0 dağılımından (rho0 = 0 iken t dağılımıyla aynı), güç H1 dağılımından.
# Fisher z yöntemi: z = atanh(r), SE = 1/sqrt(n-3).

# Gauss hipergeometrik 2F1(1/2, 1/2; c; z), 0 <= z < 1, seri toplamı (vektör)
hiperg_yarim = function(cc, z){
  toplam = rep(1, length(z))
  terim = rep(1, length(z))
  k = 0
  repeat{
    terim = terim * (0.5 + k)^2 / ((cc + k) * (k + 1)) * z
    toplam = toplam + terim
    k = k + 1
    if(max(abs(terim)) < 1e-15 * max(toplam) || k > 5000) break
  }
  toplam
}

# P(R <= x) ve P(R > x), sayısal integral.
# Fisher ölçeğinde alınır: r = tanh(z), m = atanh(rho). Yoğunluk bu ölçekte
#   sabit x sqrt(cosh(z) / cosh(m)) x cosh(z - m)^-(n - 1.5) x 2F1
# biçimindedir. r ölçeğinde rho 1'e yakınken ya da n büyükken yoğunluk çok daralır ve integral tepeyi
# atlayabilir. Bu yüzden yalnız m'nin çevresindeki, dışında yoğunluğun e^-46'nın altında kaldığı aralık
# m'den ikiye bölünerek taranır.
kor_dagilim = function(x, rho, n, alt_kuyruk=TRUE){
  if(x <= -1) return(if(alt_kuyruk) 0 else 1)
  if(x >= 1) return(if(alt_kuyruk) 1 else 0)
  m = atanh(rho)
  log_sabit = log(n - 2) + lgamma(n - 1) - 0.5 * log(2 * pi) - lgamma(n - 0.5)
  f = function(z){
    exp(log_sabit + 0.5 * (log(cosh(z)) - log(cosh(m))) - (n - 1.5) * log(cosh(z - m))) *
      hiperg_yarim(n - 0.5, (1 + rho * tanh(z)) / 2)
  }
  genislik = acosh(exp(46 / (n - 2)))
  if(alt_kuyruk){
    bas = m - genislik
    son = min(atanh(x), m + genislik)
  }else{
    bas = max(atanh(x), m - genislik)
    son = m + genislik
  }
  if(bas >= son) return(0)
  sinirlar = c(bas, if(bas < m && m < son) m, son)
  toplam = 0
  for(i in 1:(length(sinirlar) - 1)){
    toplam = toplam + integrate(f, sinirlar[i], sinirlar[i + 1], rel.tol=1e-10, subdivisions=500L)$value
  }
  min(1, toplam)
}

# H0 altındaki kritik r değeri: P(R > r_c) = olasilik (üst kuyruk)
kor_kritik_ust = function(olasilik, rho0, n){
  if(rho0 == 0){
    tk = qt(olasilik, df=n - 2, lower.tail=FALSE)
    return(tk / sqrt(tk^2 + n - 2))
  }
  uniroot(function(x) kor_dagilim(x, rho0, n, alt_kuyruk=FALSE) - olasilik,
          c(-1 + 1e-12, 1 - 1e-12), tol=1e-12)$root
}

kor_kritik_alt = function(olasilik, rho0, n){
  if(rho0 == 0) return(-kor_kritik_ust(olasilik, 0, n))
  uniroot(function(x) kor_dagilim(x, rho0, n, alt_kuyruk=TRUE) - olasilik,
          c(-1 + 1e-12, 1 - 1e-12), tol=1e-12)$root
}

power.cor.tek=function(rho1, rho0=0, n=NULL, power=NULL, sig.level=0.05, yontem="kesin",
                       alternative=c("two.sided","one.sided")){
  # rho1: H1 altındaki (beklenen) korelasyon, rho0: H0 altındaki korelasyon, n: toplam gözlem
  # Tek yönlü testte yön rho1 - rho0 işaretinden alınır.
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  if(abs(rho1) >= 1 || abs(rho0) >= 1 || rho1 == rho0) stop("gecersiz_girdi")
  yukari = rho1 > rho0

  guc_hesapla = function(n){
    if(yontem == "fisher"){
      fark = abs(atanh(rho1) - atanh(rho0)) * sqrt(n - 3)
      z = qnorm(sig.level / tside, lower.tail=FALSE)
      g = pnorm(fark - z)
      if(tside == 2) g = g + pnorm(-fark - z)
      return(g)
    }
    if(tside == 2){
      ust = kor_kritik_ust(sig.level / 2, rho0, n)
      alt = kor_kritik_alt(sig.level / 2, rho0, n)
      return(kor_dagilim(ust, rho1, n, alt_kuyruk=FALSE) + kor_dagilim(alt, rho1, n, alt_kuyruk=TRUE))
    }
    if(yukari) return(kor_dagilim(kor_kritik_ust(sig.level, rho0, n), rho1, n, alt_kuyruk=FALSE))
    kor_dagilim(kor_kritik_alt(sig.level, rho0, n), rho1, n, alt_kuyruk=TRUE)
  }

  if(is.null(power)){
    if(is.null(n) || n < 4) stop("gecersiz_girdi")
    power = guc_hesapla(n)
  }else if(is.null(n)){
    # Kesin yöntemde n tam sayıdır: Fisher z yaklaşık değerinin çevresinde en küçük yeterli n aranır
    z = qnorm(sig.level / tside, lower.tail=FALSE)
    n_yaklasik = ((z + qnorm(power)) / abs(atanh(rho1) - atanh(rho0)))^2 + 3
    if(yontem == "fisher"){
      n = n_yaklasik
    }else{
      n = max(4, floor(n_yaklasik) - 5)
      # önce aşağı, sonra yukarı tarama (kesin güç n ile artar)
      while(n > 4 && guc_hesapla(n) >= power) n = max(4, n - 10)
      while(guc_hesapla(n) < power){
        n = n + 1
        if(n > 1e6) stop("poisson_n_buyuk")
      }
    }
  }else stop("internal error")
  structure(list(rho1=rho1, rho0=rho0, n=ceiling(n), sig.level=sig.level, power=power,
                 alternative=alternative), class="power.htest")
}

power.diag=function(p1, p0, n=NULL, power=NULL, sig.level=0.05,
                    alternative=c("two.sided","one.sided")){
  # Duyarlilik veya seçicilik testi: H0: p=p0, H1: p=p1
  # n: ilgili vaka sayisi (duyarlilik icin n_pos, seçicilik icin n_neg)
  # Standart iki varyans formulu
  
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(any(c(p0,p1)<=0)||any(c(p0,p1)>=1)) stop("Oran degerleri 0-1 arasinda olmalidir.")
  if(p0==p1) stop("p0 ve p1 farkl\u0131 olmalidir.")
  
  za=qnorm(sig.level/tside, lower.tail=FALSE)
  
  p.body=quote({
    zb_term=sqrt(p1*(1-p1)/n)
    za_term=sqrt(p0*(1-p0)/n)
    pnorm(abs(p1-p0)/sqrt(p0*(1-p0)/n) - za)
  })
  
  # Daha dogru formul
  p.body2=quote({
    iz=abs(p1-p0)*sqrt(n)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm((iz - za*sqrt(p0*(1-p0))) / sqrt(p1*(1-p1))) + (tside==2)*pnorm((-iz - za*sqrt(p0*(1-p0))) / sqrt(p1*(1-p1)))
  })
  
  if(is.null(power))
    power=eval(p.body2)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body2)-power, c(2,1e6), extendInt="yes")$root
  else
    stop("internal error")
  
  structure(list(p0=p0, p1=p1, n=ceiling(n), sig.level=sig.level,
                 power=power, alternative=alternative),
            class="power.htest")
}

wan_mean = function(q1, med, q3) (q1 + med + q3) / 3

wan_sd = function(q1, q3, n) {
  # Wan et al. (2014) S2 formulü: sadece Q1, medyan, Q3 bilindginde
  if(n < 1 || (q3 - q1) <= 0) return(NA)
  (q3 - q1) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25)))
}

wan_pooled_d = function(m1, m2, sd1, sd2, n1, n2) {
  # Birlestirilen (pooled) standart sapma ve Cohen d
  pooled_sd = sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
  d = abs(m1 - m2) / pooled_sd
  list(d = round(d, 5), pooled_sd = round(pooled_sd, 5))
}

power.aucroc=function(auc, auc0=0.5, r=1, n=NULL, power=NULL, sig.level=0.05,
                      alternative=c("two.sided","one.sided")){
  # auc : H1 AUC degeri
  # auc0: H0 AUC degeri (varsayilan 0.5)
  # r   : n_neg / n_pos orani (varsayilan 1)
  # n   : pozitif vakalar (hasta sayisi)
  # Hanley & McNeil (1982) varyans formulü
  
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(is.null(auc)||is.na(auc)||auc<=0||auc>=1) stop("AUC 0 ile 1 arasinda olmalidir.")
  if(auc0<=0||auc0>=1) stop("AUC0 0 ile 1 arasinda olmalidir.")
  if(r<=0) stop("r pozitif olmalidir.")
  
  var_auc=function(theta, np, nn){
    Q1=theta/(2-theta)
    Q2=2*theta^2/(1+theta)
    (theta*(1-theta)+(np-1)*(Q1-theta^2)+(nn-1)*(Q2-theta^2))/(np*nn)
  }
  
  # güç hesabında negatif vaka sayısı raporlanan tam sayıdır: ceiling(r n)
  guc_modu=!is.null(n)
  p.body=quote({
    nn=if(guc_modu) ceiling(r*n-1e-9) else r*n
    v=var_auc(auc, n, nn)
    iz=abs(auc-auc0)/sqrt(v); za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  
  if(is.null(power))
    power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body)-power, c(2,1e6), extendInt="yes")$root
  else
    stop("internal error")
  
  n_pos=ceiling(n)
  n_neg=ceiling(r*n_pos-1e-9)
  structure(list(auc=auc, auc0=auc0, r=r, n_pos=n_pos, n_neg=n_neg,
                 n=n_pos+n_neg, sig.level=sig.level, power=power, alternative=alternative),
            class="power.htest")
}

power.cox=function(HR, psi, k=1, n=NULL, power=NULL, sig.level=0.05,
                   alternative=c("two.sided","one.sided")){
  
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(is.null(HR) || length(HR)==0 || is.na(HR)) stop("HR degeri giriniz.")
  if(HR <= 0 || HR == 1) stop("HR must be positive and not equal to 1.")
  if(is.null(psi) || is.na(psi) || psi <= 0 || psi >= 1) stop("psi must be between 0 and 1.")
  
  # Schoenfeld (1983): gerekli olay sayisi d, toplam n = d / psi
  # d = (z_a + z_b)^2 * (k+1)^2 / (k * log(HR)^2)
  p.body=quote({
    d = n * psi
    iz = abs(log(HR)) * sqrt(d * k) / (k + 1)
    za = qnorm(sig.level / tside, lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside == 2) * pnorm(-iz - za)
  })
  
  if(is.null(power))
    power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body) - power, c(4, 1e7), extendInt="yes")$root
  else
    stop("internal error")
  
  d=ceiling(n * psi)
  structure(list(HR=HR, psi=psi, k=k, n=n, d=d, sig.level=sig.level, power=power, alternative=alternative),
            class="power.htest")
}

power.aucroc2=function(auc1, auc2, r_pos=0, r_neg=0, ratio=1, n=NULL, power=NULL,
                       sig.level=0.05, alternative=c("two.sided","one.sided")){
  # auc1, auc2 : karsilastirilacak iki AUC degeri
  # r_pos      : pozitif vakalar icin iki test skoru korelasyonu
  # r_neg      : negatif vakalar icin iki test skoru korelasyonu
  # ratio      : n_neg / n_pos
  # n          : pozitif vaka sayisi (n_pos)
  # Hanley & McNeil (1983) formulü
  
  alternative=match.arg(alternative)
  tside=switch(alternative, two.sided=2, one.sided=1)
  
  if(any(c(auc1,auc2)<=0)||any(c(auc1,auc2)>=1)) stop("AUC degerleri 0-1 arasinda olmalidir.")
  if(auc1==auc2) stop("AUC1 ve AUC2 farkl\u0131 olmalidir.")
  if(ratio<=0) stop("ratio pozitif olmalidir.")
  
  var_comp=function(theta, np, nn){
    Q1=theta/(2-theta)
    Q2=2*theta^2/(1+theta)
    vp=Q1-theta^2
    vn=Q2-theta^2
    var_total=(theta*(1-theta)+(np-1)*vp+(nn-1)*vn)/(np*nn)
    list(var=var_total, vp=vp, vn=vn)
  }
  
  # güç hesabında negatif vaka sayısı raporlanan tam sayıdır: ceiling(ratio n)
  guc_modu=!is.null(n)
  p.body=quote({
    nn=if(guc_modu) ceiling(ratio*n-1e-9) else ratio*n
    c1=var_comp(auc1,n,nn)
    c2=var_comp(auc2,n,nn)
    cov12=(r_pos*sqrt(c1$vp)*sqrt(c2$vp)*(n-1) +
           r_neg*sqrt(c1$vn)*sqrt(c2$vn)*(nn-1)) / (n*nn)
    var_diff=c1$var+c2$var-2*cov12
    iz=abs(auc1-auc2)/sqrt(max(var_diff,1e-12)); za=qnorm(sig.level/tside,lower.tail=FALSE)
    # iki yönlü testte karşı kuyruktaki ret olasılığı da güce eklenir (4.1.0)
    pnorm(iz - za) + (tside==2)*pnorm(-iz - za)
  })
  
  if(is.null(power))
    power=eval(p.body)
  else if(is.null(n))
    n=uniroot(function(n) eval(p.body)-power, c(2,1e6), extendInt="yes")$root
  else
    stop("internal error")
  
  n_pos=ceiling(n); n_neg=ceiling(ratio*n_pos-1e-9)
  structure(list(auc1=auc1, auc2=auc2, r_pos=r_pos, r_neg=r_neg,
                 n_pos=n_pos, n_neg=n_neg, n=n_pos+n_neg,
                 sig.level=sig.level, power=power, alternative=alternative),
            class="power.htest")
}

theoretical_effect_sizes=function(type=NULL){
  
  switch(type,
         one_sample_t_test=c(0.2,0.5,0.8),
         num_independent_t_test=c(0.2,0.5,0.8),
         independent_one_way_anova=c(0.1,0.25,0.4),
         contingency_table_2xn=c(0.1,0.3,0.5),
         contingency_table_mxn=c(0.1,0.3,0.5),
         mcnemar_test=c(0.05,0.15,0.25),
         NULL
  )
  
}

real_if_else=function(test,yes,no){
  if(test){
    yes
  }else{
    no
  }
}

# DEĞİŞİKLİK (4.1.0): t-testlerinde strict = TRUE. İki yönlü testte güç iki kuyruğun toplamıdır.
# R'ın varsayılanı (strict = FALSE) karşı kuyruğu saymaz. Fark α = 0.05'te çok küçüktür, büyük α'da
# (uzlaşmacı güç analizi) ve düşük güçte belirginleşir.
# DEĞİŞİKLİK (taban çizgisine göre): oran testlerine alternative iletilir.
# Eski kodda iletilmediği için varsayılan vektör kullanılıyor, yeni R sürümlerinde hata veriyordu.
funcCaller=function(type,sig.level,alternative,es,n,power,nog=NULL,df=NULL,p10=NULL,p01=NULL,pE=NULL,pC=NULL,psi=NULL,k_alloc=1,rm=NULL){
  
  key = ifelse(is.null(n), "n", "power")
  
  result = switch(type,
                  one_sample_t_test=power.t.test(delta = es,sig.level = sig.level,
                                                 power = power,n = n,alternative = alternative,
                                                 type = "one.sample", strict = TRUE),
                  num_independent_t_test=power.t.test(delta = es,sig.level = sig.level,
                                                      power = power,n = n,alternative = alternative,
                                                      type = "two.sample", strict = TRUE),
                  MWW_test=power.t.test(delta = es,sig.level = sig.level,
                                        power = power,n = n,alternative = alternative,
                                        type = "two.sample", strict = TRUE),
                  num_paired_t_test=power.t.test(delta = es,sig.level = sig.level,
                                                 power = power,n = n,alternative = alternative,
                                                 type = "paired", strict = TRUE),
                  independent_one_way_anova=power.anova.test2(groups = nog,f=es, sig.level = sig.level,
                                                              power = power,n=n),
                  repeated_anova=power.rm.anova(f=es,g=rm$groups,m=rm$olcum_sayisi,rho=rm$cor_meas,eps=rm$epsilon,
                                                etki=rm$effect_type,sig.level=sig.level,n=n,power=power),
                  ancova=power.ancova(f=es,g=rm$groups,cov=rm$cov_sayisi,R2=rm$cov_r2,sig.level=sig.level,n=n,power=power),
                  one_sample_proportion_test=power.p.test2(h=es,sig.level = sig.level,
                                                           n=n,power = power,alternative = alternative),
                  two_sample_independent_proportion_test=power.2p.test2(h=es,sig.level = sig.level,
                                                                        power = power,n=n,alternative = alternative),
                  contingency_table_2xn=power.chisq(es=es,df=df,sig.level=sig.level,n=n,power=power),
                  mcnemar_test=power.mcnemar(p10,p01,sig.level = sig.level,power = power,
                                             n = n,alternative = alternative),
                  multiple_independent_proportions=power_mult_props(props = props,g = nog,n = n,
                                                                    power = power,sig.level = sig.level,es = es),
                  logrank_test=power.logrank(HR=es, pE=pE, pC=pC, k=k_alloc, n=n, power=power,
                                             sig.level=sig.level, alternative=alternative),
                  cox_regression=power.cox(HR=es, psi=psi, k=k_alloc, n=n, power=power,
                                           sig.level=sig.level, alternative=alternative)
  )
  result[[key]]
  
}

effect_size_range=function(type){
  switch(type,
         one_sample_t_test=c(-20,20),
         num_independent_t_test=c(-20,20),
         MWW_test=c(-20,20),
         num_paired_t_test=c(-20,20),
         independent_one_way_anova=c(1/1000000,50),
         repeated_anova=c(1/1000000,50),
         ancova=c(1/1000000,50),
         factorial_anova=c(1/1000000,50),
         wilcoxon_sr=c(-20,20),
         one_sample_proportion_test=c(-Inf,Inf),
         two_sample_independent_proportion_test=c(-Inf,Inf),
         contingency_table_2xn=c(-Inf,Inf),
         mcnemar_test=c(-0.499999,0.499999),
         multiple_independent_proportions=c(-Inf,Inf),
         contingency_table_mxn=c(-Inf,Inf),
         cochranq=c(-Inf,Inf),
         logrank_test=c(1e-6,Inf),
         cox_regression=c(1e-6,Inf),
         aucroc=c(0,1),
         sens=c(0,1),
         spec=c(0,1),
         manova_one_way=c(0,Inf),
         lin_reg=c(0,Inf),
         log_reg=c(0,Inf),
         poisson_reg=c(0,Inf),
         ord_logit=c(0,Inf),
         nb_reg=c(0,Inf),
         lin_reg_artis=c(0,Inf),
         ind_two_pearson=c(-Inf,Inf),  # Cohen q: sinir yok
         dep_two_pearson=c(-1,1),
         point_biserial=c(-1,1),
         one_pearson=c(-1,1),
         kappa_uyum=c(0,1),
         agirlikli_kappa=c(0,0.999),  # girdi_hatasi ile aynı üst sınır
         icc_uyum=c(0,1),
         bland_altman=c(0,Inf),
         cronbach_alfa=c(0,1),
         dfa_rmsea=c(0,0.5),
         NULL
  )
}

power_tests=function(test,ncp,sig.level=0.05,alternative="two.sided",df=NULL,df1=NULL,df2=NULL){
  
  if(test=="t_tests"){
    
    if(alternative=="two.sided"){
      
      critical=qt(sig.level/2, df = df, ncp = 0, lower.tail = FALSE)
      power = 1 - pt(critical, df = df, ncp = abs(ncp)) + pt(-critical,df = df, ncp = abs(ncp))
      
    }else{
      
      critical=qt(sig.level, df = df, ncp = 0, lower.tail = FALSE)
      power = 1 - pt(critical, df = df, ncp = abs(ncp))
      
    }
    
  }else if(test=="z_tests"){
    
    if(alternative=="two.sided"){
      
      critical=qnorm(sig.level/2, mean = 0, sd = 1, lower.tail = FALSE)
      power = 1 - pnorm(critical, sd = 1, mean = abs(ncp)) + pnorm(-critical, sd = 1, mean = abs(ncp))
      
    }else{
      
      critical=qnorm(sig.level, mean = 0, sd = 1, lower.tail = FALSE)
      power = 1 - pnorm(critical, sd = 1, mean = abs(ncp))
      
    }
    
    
  }else if(test=="f_tests"){
    
    critical=qf(sig.level, df1 = df1, df2 = df2, lower.tail = FALSE)
    power = pf(critical, df1 = df1, df2 = df2, ncp = ncp, lower.tail = FALSE)
    
  }else if(test=="chi2_tests"){
    
    critical=qchisq(sig.level, df = df, ncp = 0, lower.tail = FALSE)
    power = pchisq(critical, df = df, ncp = ncp, lower.tail = FALSE)
    
  }
  
  list("power"=round(power,5),"beta"=1-round(power,5),"critical"=round(critical,5))
  
}

# OR ve P0'dan P1 (maruz kalan grupta olay olasiligi)
or_to_p1=function(OR, P0){
  odds1=OR*P0/(1-P0)
  odds1/(1+odds1)
}
