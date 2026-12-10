# Hata iletileri denetimi: İngilizce arayüzün verdiği iletiler ve çekirdeğin hata kodları.
# paket/tests klasöründen (R CMD check kendiliğinden çalıştırır):
#   Rscript hata_iletileri.R      Beklenen: "Hata sayısı: 0"
library(wsspas)
attach(mget(ls(asNamespace("wsspas")), envir=asNamespace("wsspas")), name="wsspas_ic", warn.conflicts=FALSE)
hatalar = 0
dogrula = function(ad, kosul){
  if(!isTRUE(kosul)){
    hatalar <<- hatalar + 1
    cat("HATA:", ad, "\n")
  }
}

# Çağrının hata iletisi (hata vermezse "")
ileti = function(ifade){
  tryCatch({ ifade; "" }, error=function(e) conditionMessage(e))
}

# 1. Her iletide yer tutucu yalnız {effect} ve {h0}; iletiler ASCII
for(kod in names(hata_iletileri)){
  m = hata_iletileri[[kod]]
  yer = regmatches(m, gregexpr("\\{[a-z0-9]+\\}", m))[[1]]
  dogrula(paste("yer tutucu", kod), all(yer %in% c("{effect}", "{h0}")))
  dogrula(paste("ASCII", kod), !grepl("[^ -~]", m))
}

# 2. Çağrı -> beklenen ileti (yeni kodlar ve {effect} doldurma)
beklenen = list(
  list(ileti(ss_two_means(n=50)), "Give the effect size 'd'."),
  list(ileti(ss_logrank(p_event_trt=0.3, p_event_ctrl=0.4, power=0.8)), "Give the effect size 'hr'."),
  list(ileti(ss_chisq(w=0, df=1, power=0.8)), "The effect size 'w' must not be zero."),
  list(ileti(ss_anova_oneway(f=100, power=0.8)), "The effect size 'f' is outside the allowed range for this test."),
  list(ileti(ss_linreg(f2=-0.1, power=0.8)), "The effect size 'f2' is outside the allowed range for this test."),
  list(ileti(ss_manova(f2=-0.1, power=0.8)), "The effect size 'f2' is outside the allowed range for this test."),
  list(ileti(ss_logistic(or=-2, p0=0.3, power=0.8)), "The effect size 'or' is outside the allowed range for this test."),
  list(ileti(ss_logrank(hr=-1, p_event_trt=0.3, p_event_ctrl=0.4, power=0.8)), "The effect size 'hr' is outside the allowed range for this test."),
  list(ileti(ss_logrank(hr=1, p_event_trt=0.3, p_event_ctrl=0.4, power=0.8)), "'hr' must not be 1 (its value under H0)."),
  list(ileti(ss_cox(hr=1, p_event=0.3, power=0.8)), "'hr' must not be 1 (its value under H0)."),
  list(ileti(ss_two_aucs(auc1=0.7, auc2=0.7, power=0.8)), "'auc1' must differ from 'auc2', its value under H0."),
  list(ileti(ss_two_dep_cors(r12=0.3, r13=0.3, power=0.8)), "'r12' must differ from 'r13', its value under H0."),
  list(ileti(ss_sensitivity(se=0.8, se0=0.8, power=0.8)), "'se' must differ from 'se0', its value under H0."),
  list(ileti(ss_specificity(sp=0.8, sp0=0.8, power=0.8)), "'sp' must differ from 'sp0', its value under H0."),
  list(ileti(ss_linreg(f2=0.1, predictors=1, n=2)), "'n' must be greater than 'predictors' + 1."),
  list(ileti(ss_linreg_r2change(f2=0.1, predictors=3, n=4)), "'n' must be greater than 'predictors' + 1."),
  list(ileti(ss_manova(f2=0.1, groups=3, responses=3, n=5)), "'n' must be at least 'groups' + 'responses'."),
  list(ileti(ss_pred_dev_continuous(parameters=10, rsquared=0.95, intercept=1, sd=1)),
       "The anticipated R-squared ('csrsquared' or 'rsquared') must be less than 0.9, the target shrinkage factor."),
  list(ileti(ss_mcnemar(p10=0.1, power=0.8)), "Give 'p10' and 'p01'."),
  list(ileti(ss_mcnemar(p10=0.6, p01=0.5, power=0.8)), "'p10' and 'p01' must be 0 or greater, and their sum must be greater than 0 and less than 1."),
  list(ileti(ss_mcnemar(p10=0.6, p01=0.4, power=0.8)), "'p10' and 'p01' must be 0 or greater, and their sum must be greater than 0 and less than 1."),
  list(ileti(ss_mcnemar(p10=-0.1, p01=0.4, power=0.8)), "'p10' and 'p01' must be 0 or greater, and their sum must be greater than 0 and less than 1."),
  list(ileti(ss_mcnemar(p10=0, p01=0, power=0.8)), "'p10' and 'p01' must be 0 or greater, and their sum must be greater than 0 and less than 1."),
  list(ileti(ss_mcnemar(p10=0.2, p01=0.2, power=0.8)), "'p10' and 'p01' must differ. Equal discordant proportions mean no effect."),
  list(ileti(ss_anova_rm(f=0.25, corr=1, power=0.8)),
       "'corr' must be strictly between -1 and 1 (and for the between-subjects effect, 1 + (measurements - 1) * corr must be greater than 0)."),
  list(ileti(ss_one_cor(rho=0.3, rho0=0.3, power=0.8)), "'rho' must differ from 'rho0'."),
  list(ileti(ss_two_means(n=50, hypothesis="superiority", sd=10, margin=2)),
       "Superiority, non-inferiority and equivalence designs need 'mean_diff', 'sd' and 'margin'."),
  list(ileti(ss_two_means(power=0.8, hypothesis="equivalence", mean_diff=0, sd=1, margin=25)),
       "The expected effect or 'margin' is too extreme on the standardized or log scale (its absolute value must not exceed 20).")
)
for(b in beklenen){
  dogrula(paste0("ileti: '", b[[1]], "' yerine '", b[[2]], "'"), identical(b[[1]], b[[2]]))
}

# 3. Yardımcı fonksiyonların iletileri (fonksiyon adı sonuç nesnesinden)
r_guc = ss_two_means(d=0.5, n=64)
dogrula("mcc yalnız n hesabında", identical(ileti(mcc_adjust(r_guc, m=3)),
        "This adjustment is only available when n was computed (call the ss_ function with power, not n)."))
r_esd = ss_two_means(power=0.8, hypothesis="equivalence", mean_diff=0, sd=10, margin=5)
dogrula("eşdeğerlikte dağılım yok", identical(ileti(dist_data(r_esd)),
        "The distribution plot is not available for equivalence designs, because the two one-sided tests are evaluated together."))

# 4. Çekirdekte genel koddan ayrılan durumlar (web arayüzü de bu kodları alır)
kod = function(p) hesapla(p)$hata
dogrula("çekirdek hr_bir", identical(kod(list(type="logrank_test", goal="n", es=1, pE=0.3, pC=0.4, k=1, alpha=0.05, power=0.8, alt="two.sided")), "hr_bir"))
dogrula("çekirdek h0_esit", identical(kod(list(type="sens", goal="n", es=0.8, p0=0.8, alpha=0.05, power=0.8, alt="two.sided")), "h0_esit"))
dogrula("çekirdek mcnemar_eksik", identical(kod(list(type="mcnemar_test", goal="n", p10=0.1, alpha=0.05, power=0.8, alt="two.sided")), "mcnemar_eksik"))
dogrula("çekirdek mcnemar_esit", identical(kod(list(type="mcnemar_test", goal="n", es=0, p10=0.2, p01=0.2, alpha=0.05, power=0.8, alt="two.sided")), "mcnemar_esit"))
dogrula("çekirdek lin_n_az", identical(kod(list(type="lin_reg", goal="power", es=0.1, lin_k=2, n=3, alpha=0.05, alt="two.sided")), "lin_n_az"))
dogrula("çekirdek manova_n_az", identical(kod(list(type="manova_one_way", goal="power", es=0.1, groups=2, manova_p=3, n=4, alpha=0.05, alt="two.sided")), "manova_n_az"))

cat("Hata sayısı:", hatalar, "\n")
if(hatalar > 0) stop(hatalar, " denetim başarısız")
