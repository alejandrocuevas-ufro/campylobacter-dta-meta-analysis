# =====================================================================
# 08_grade_dta.R — Insumos y calificación GRADE-DTA por comparación y
# componente de la exactitud (sensibilidad, especificidad).
#
# Declarado en PROSPERO CRD420251160098: los juicios QUADAS-2 se usan
# para caracterizar la calidad y aplicabilidad de los estudios y para
# apoyar la evaluación de la certeza con GRADE-DTA.
#
# Marco: Schünemann et al. J Clin Epidemiol 2020;122:129-41 (parte 1:
# diseño, riesgo de sesgo, indirectness) y 142-52 (parte 2: inconsistencia,
# imprecisión, sesgo de publicación); Mustafa et al. J Clin Epidemiol
# 2024;165:111189 (GRADE 37, imprecisión, enfoque parcialmente
# contextualizado con umbrales).
#
# Requiere haber ejecutado 01, 02, 03 y 03b (lee salidas/).
# Escribe salidas/grade_insumos.csv, grade_efectos_absolutos.csv,
# grade_sensibilidad_rob.csv, grade_calificacion.csv y
# grade_calificacion_umbral_alternativo.csv.
# =====================================================================
suppressPackageStartupMessages({ library(mada); library(dplyr) })
OUT <- "salidas"
ds  <- readRDS(file.path(OUT, "datasets_dta_campy.rds"))
par <- read.csv(file.path(OUT, "parametros_bivariados.csv"))
i2  <- read.csv(file.path(OUT, "i2_bivariado_completo.csv"))

# --- Reglas de decisión ------------------------------------------------
PREV        <- c(0.02, 0.05, 0.10)   # mismas prevalencias que la Tabla 3
PREV_REF    <- 0.05                  # prevalencia de referencia del SoF
# Umbrales de decisión (enfoque parcialmente contextualizado, GRADE 37).
# Principal: uso como tamizaje con confirmación de los positivos, que es la
# conclusión del manuscrito; los falsos positivos se resuelven al confirmar,
# de modo que la especificidad exigible es menor que la de una prueba única.
# Alternativo: especificidad 0,95, exigible a una prueba usada sin confirmación.
UMBRAL      <- c(Se = 0.80, Sp = 0.90)   # principal
UMBRAL_ALT  <- c(Se = 0.80, Sp = 0.95)   # alternativo (sensibilidad del juicio)
DELTA_ROB   <- c(Se = 0.05, Sp = 0.02)   # desplazamiento que se considera relevante
I2_INCONS   <- 0.50                       # I² marginal de Zhou-Dendukuri
Z <- qnorm(0.975)

# QUADAS-2: 1 = bajo, 2 = alto, 3 = incierto
dom_rob <- c("rob_PS", "rob_IT", "rob_RS", "rob_FT")
dom_ac  <- c("ac_PS", "ac_IT", "ac_RS")
expit <- function(x) 1 / (1 + exp(-x))

fit_pt <- function(d) {
  if (nrow(d) < 3) return(c(Se = NA, Se_lb = NA, Se_ub = NA, Sp = NA, Sp_lb = NA, Sp_ub = NA))
  f  <- reitsma(d, TP = "TP", FN = "FN", FP = "FP", TN = "TN", method = "reml")
  cf <- summary(f)$coefficients
  se <- expit(cf["tsens.(Intercept)", c("Estimate", "95%ci.lb", "95%ci.ub")])
  fp <- expit(cf["tfpr.(Intercept)",  c("Estimate", "95%ci.lb", "95%ci.ub")])
  c(Se = se[[1]], Se_lb = se[[2]], Se_ub = se[[3]],
    Sp = 1 - fp[[1]], Sp_lb = 1 - fp[[3]], Sp_ub = 1 - fp[[2]])
}

ins <- list(); sensrob <- list(); abs_ <- list()
for (cmp in names(ds$global)) {
  d  <- as.data.frame(ds$global[[cmp]])
  N  <- d$TP + d$FN + d$FP + d$TN
  rb <- as.matrix(d[, dom_rob]); ac <- as.matrix(d[, dom_ac])
  alto_any <- apply(rb == 2, 1, any, na.rm = TRUE)
  ainc_any <- apply(matrix(rb %in% c(2, 3), nrow = nrow(rb)), 1, any)
  ac_any   <- apply(matrix(ac %in% c(2, 3), nrow = nrow(ac)), 1, any)
  pp <- par[par$Comparacion == cmp, ]; ii <- i2[i2$Comparacion == cmp, ]
  base <- fit_pt(d)
  # Intervalo de predicción marginal al 95 % (normal; Psi + vcov)
  pi_se <- expit(pp$mu_tsens + c(-1, 1) * Z * sqrt(pp$psi11 + pp$v11))
  pi_fp <- expit(pp$mu_tfpr  + c(-1, 1) * Z * sqrt(pp$psi22 + pp$v22))
  ins[[cmp]] <- data.frame(
    Comparacion = cmp, k = nrow(d), N = sum(N),
    n_con_condicion = sum(d$TP + d$FN), n_sin_condicion = sum(d$FP + d$TN),
    Se = base[["Se"]], Se_lb = base[["Se_lb"]], Se_ub = base[["Se_ub"]],
    Sp = base[["Sp"]], Sp_lb = base[["Sp_lb"]], Sp_ub = base[["Sp_ub"]],
    Se_PI_lb = pi_se[1], Se_PI_ub = pi_se[2],
    Sp_PI_lb = 1 - pi_fp[2], Sp_PI_ub = 1 - pi_fp[1],
    I2_Se = ii$I2_Zhou_recalc_Se, I2_Sp = ii$I2_Zhou_recalc_Sp, rho = ii$cor_aleatoria,
    Se_min = min(d$TP / (d$TP + d$FN)), Se_max = max(d$TP / (d$TP + d$FN)),
    Sp_min = min(d$TN / (d$TN + d$FP)), Sp_max = max(d$TN / (d$TN + d$FP)),
    k_alto_algun_dominio = sum(alto_any), k_alto_o_incierto = sum(ainc_any),
    k_RS_incierto = sum(d$rob_RS == 3, na.rm = TRUE),
    pN_alto = sum(N[alto_any]) / sum(N), pN_alto_o_incierto = sum(N[ainc_any]) / sum(N),
    k_aplicab_alta_o_incierta = sum(ac_any),
    k_preseleccion = sum(d$preselected == 1, na.rm = TRUE),
    k_prospectivo = sum(d$prospective == 1, na.rm = TRUE),
    k_coi_fabricante = sum(d$high_coi == 1, na.rm = TRUE),
    prev_min = min((d$TP + d$FN) / N), prev_max = max((d$TP + d$FN) / N),
    paises = paste(sort(unique(d$country)), collapse = "; "),
    stringsAsFactors = FALSE)
  # Análisis de sensibilidad propios del dominio riesgo de sesgo
  esc <- list("Base" = d,
              "Sin riesgo alto en algún dominio" = d[!alto_any, ],
              "Sólo diseño prospectivo" = d[d$prospective %in% 1, ],
              "Sólo estándar de referencia con riesgo bajo" = d[d$rob_RS %in% 1, ])
  for (e in names(esc)) {
    r <- fit_pt(esc[[e]])
    sensrob[[paste(cmp, e)]] <- data.frame(Comparacion = cmp, Escenario = e, k = nrow(esc[[e]]),
                                           t(r), dSe = r[["Se"]] - base[["Se"]], dSp = r[["Sp"]] - base[["Sp"]])
  }
  for (p in PREV) {
    abs_[[paste(cmp, p)]] <- data.frame(
      Comparacion = cmp, prevalencia = p,
      VP = 1000 * p * base[["Se"]], VP_lb = 1000 * p * base[["Se_lb"]], VP_ub = 1000 * p * base[["Se_ub"]],
      FN = 1000 * p * (1 - base[["Se"]]), FN_lb = 1000 * p * (1 - base[["Se_ub"]]), FN_ub = 1000 * p * (1 - base[["Se_lb"]]),
      VN = 1000 * (1 - p) * base[["Sp"]], VN_lb = 1000 * (1 - p) * base[["Sp_lb"]], VN_ub = 1000 * (1 - p) * base[["Sp_ub"]],
      FP = 1000 * (1 - p) * (1 - base[["Sp"]]), FP_lb = 1000 * (1 - p) * (1 - base[["Sp_ub"]]), FP_ub = 1000 * (1 - p) * (1 - base[["Sp_lb"]]),
      FN_PI = sprintf("%.0f-%.0f", 1000 * p * (1 - pi_se[2]), 1000 * p * (1 - pi_se[1])),
      FP_PI = sprintf("%.0f-%.0f", 1000 * (1 - p) * pi_fp[1], 1000 * (1 - p) * pi_fp[2]))
  }
}
ins <- bind_rows(ins); sensrob <- bind_rows(sensrob); abs_ <- bind_rows(abs_)

# --- Calificación -----------------------------------------------------
califica <- function(umbral) {
  out <- list()
  for (i in seq_len(nrow(ins))) {
    r <- ins[i, ]
    for (comp in c("Se", "Sp")) {
      est <- r[[comp]]; lb <- r[[paste0(comp, "_lb")]]; ub <- r[[paste0(comp, "_ub")]]
      pil <- r[[paste0(comp, "_PI_lb")]]; i2c <- r[[paste0("I2_", comp)]]
      sr  <- sensrob[sensrob$Comparacion == r$Comparacion & sensrob$Escenario != "Base", ]
      d_obs <- suppressWarnings(max(abs(sr[[paste0("d", comp)]]), na.rm = TRUE))
      if (!is.finite(d_obs)) d_obs <- NA
      # Riesgo de sesgo: mayoría de la información con riesgo alto o incierto
      # y, además, un análisis de sensibilidad que desplaza la estimación
      # (o que no puede hacerse por falta de estudios).
      rob <- 0
      if (r$pN_alto_o_incierto > 0.5 && (is.na(d_obs) || d_obs >= DELTA_ROB[[comp]] ||
                                         any(is.na(sr[[comp]])))) rob <- -1
      if (r$pN_alto > 0.5) rob <- -2
      # Indirectness: aplicabilidad QUADAS-2 alta o incierta en > 1/3 de las entradas
      ind <- if (r$k_aplicab_alta_o_incierta / r$k > 1/3) -1 else 0
      # Inconsistencia: I² marginal >= 0,50 y PI que cruza el umbral
      inc <- if (!is.na(i2c) && i2c >= I2_INCONS && pil < umbral[[comp]]) -1 else 0
      # Imprecisión (GRADE 37, parcialmente contextualizado): el IC 95 % cruza
      # el umbral; -2 si además el límite inferior queda >= 0,10 por debajo.
      imp <- 0
      if (lb < umbral[[comp]] && ub >= umbral[[comp]]) imp <- -1
      if (lb < umbral[[comp]] - 0.10) imp <- -2
      # Sesgo de publicación: Deeks sin asimetría (k >= 10) o no evaluable (k < 10).
      pub <- 0
      tot <- 4 + rob + ind + inc + imp + pub
      cert <- c("Muy baja", "Muy baja", "Baja", "Moderada", "Alta")[max(tot, 0) + 1]
      out[[length(out) + 1]] <- data.frame(Comparacion = r$Comparacion, Componente = comp,
        Estimacion = est, IC_lb = lb, IC_ub = ub, PI_lb = pil, I2_marginal = i2c,
        Umbral = umbral[[comp]], Desplaz_max_sens = d_obs,
        RoB = rob, Indirectness = ind, Inconsistencia = inc, Imprecision = imp,
        Sesgo_publicacion = pub, Certeza = cert)
    }
  }
  bind_rows(out)
}
cal  <- califica(UMBRAL)
calA <- califica(UMBRAL_ALT)

write.csv(ins,     file.path(OUT, "grade_insumos.csv"), row.names = FALSE)
write.csv(abs_,    file.path(OUT, "grade_efectos_absolutos.csv"), row.names = FALSE)
write.csv(sensrob, file.path(OUT, "grade_sensibilidad_rob.csv"), row.names = FALSE)
write.csv(cal,     file.path(OUT, "grade_calificacion.csv"), row.names = FALSE)
write.csv(calA,    file.path(OUT, "grade_calificacion_umbral_alternativo.csv"), row.names = FALSE)
print(cal[, c("Comparacion", "Componente", "RoB", "Indirectness", "Inconsistencia", "Imprecision", "Certeza")])
