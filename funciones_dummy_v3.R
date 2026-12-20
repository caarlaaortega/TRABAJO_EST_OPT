library(NlcOptim)

#' Predice la media y la covarianza del retorno de los activos a un día.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba (ya reveladas).
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).
getPred <- function(X_train, X_test_past = NULL){
  # Objetivo:
  # Obtener la predicción de la media y varianza del retorno de los
  # activos del día siguiente
  
  # Entradas:
  # X_train - retorno de los activos del pasado
  # X_test_past - retorno de los activos del conjunto de test que ya forman
  # parte del pasado
  
  # Salidas:
  # Lista de mu_hat media predicha para el día siguiente y Sigma_hat, matriz
  # de covarianza predicha para el día siguiente
  
  # AR(1) por máxima verosimilitud (X1, X2, X4 y X5), con respaldo por
  # mínimos cuadrados si no converge:
  ar1 <- function(x) {
    # Primer intento de ajuste: AR(1) mediante Máxima Verosimilitud (ML)
    fit <- tryCatch(suppressWarnings(arima(x, order = c(1, 0, 0), method = "ML")),
                    error = function(e) NULL)
    # Tras el ajuste, se predice el siguiente rendimiento (media) y se calculan
    # los residuos
    if (!is.null(fit))
      return(list(mu  = as.numeric(predict(fit, n.ahead = 1)$pred[1]),
                  res = as.numeric(residuals(fit))))
    # Si ARIMA produce un error, ejecutamos el AR(1) medante mínimos cuadrados
    # ordinarios (OLS), calculamos el rendimiento el dia siguiente y los residuos
    f <- lm.fit(cbind(1, x[-length(x)]), x[-1])
    list(mu = sum(f$coefficients * c(1, x[length(x)])), res = c(0, f$residuals))
  }
  
  # AR(1) con cambio de régimen de dos estados (X3), estimado por el algoritmo EM
  ms_ar1 <- function(x, iter = 100, tol = 1e-7) {
    # --- PREPARACIÓN DE LOS DATOS DEL MODELO MS-AR ---
    m <- length(x); y <- x[-1]; Z <- cbind(1, x[-m]); N <- length(y)
    
    # --- INICIALIZACIÓN DE LOS RÉGIMENES ---
    e <- lm.fit(Z, y)$residuals # Ajustamos un AR(1) ordinario y se obtienen los 
                                # residuos
    # Calculamos la media móvil de los residuos al cuadrado usando una ventana de 
    # diez observaciones para aproximar la volatilidad local
    vol <- as.numeric(stats::filter(e^2, rep(1/10, 10), sides = 2))
    vol[is.na(vol)] <- mean(e^2) # sustitución de los valores faltantes por la media
                                  # de los residuos al cuadrado
    # asigmación de probabilidades iniciales de pertenencia a los dos régimenes
    g <- cbind(vol <= median(vol), vol > median(vol)) * 0.8 + 0.1  # inicio fijo
    P <- matrix(c(.95, .05, .05, .95), 2, byrow = TRUE) # MATRIZ DE TRANSICIÓN
                                                        # DE MARKOV con las probabilidades
                                                        # de pertenecer a cada régimen
                                                        # y de transitar entre ellos
    ll_ant <- -Inf
    
    # --- ALGORITMO EM ---
    for (it in seq_len(iter)) {
      # Estimación de los coeficientes autorregresivos  mediante mínimos
      # cuadrados pondervados
      B <- sapply(1:2, function(k)
        solve(crossprod(Z * g[, k], Z) + diag(1e-10, 2), crossprod(Z * g[, k], y)))
      
      # Estimación de las varianzas por régimen
      v <- sapply(1:2, function(k)
        max(sum(g[, k] * (y - Z %*% B[, k])^2) / sum(g[, k]), 0.05 * var(y)))
      
      # Cálculo de las densidades gaussianas bajo cada régimen
      D <- sapply(1:2, function(k) dnorm(y, Z %*% B[, k], sqrt(v[k]))) + 1e-300
      
      # Filtro de Hamilton para la estimación de probabilidades de régimen
      f <- pr <- matrix(0, N, 2); a <- c(.5, .5)
      for (t in 1:N) {                       # filtro de Hamilton
        pr[t, ] <- a; u <- a * D[t, ]; f[t, ] <- u / sum(u)
        a <- as.numeric(f[t, ] %*% P) # predicción del sigiente régimen con las 
                                      # probabilidades calculadas
      }
      
      # Cálculo de la log-verosimilitud
      ll <- sum(log(rowSums(pr * D)))
      if (abs(ll - ll_ant) < tol) break
      ll_ant <- ll
      
      sm <- f; xi <- matrix(0, 2, 2)         # suavizado de Kim
      for (t in (N - 1):1) {
        J <- f[t, ] * P / matrix(pr[t + 1, ], 2, 2, byrow = TRUE)
        J <- J * matrix(sm[t + 1, ], 2, 2, byrow = TRUE)
        sm[t, ] <- rowSums(J); xi <- xi + J
      }
      
      # --- ACTUAIZACIÓN DE LAS PROBABILIDADES Y MATRIZ DE TRANSICIÓN ---
      g <- sm
      P <- pmin(pmax(xi / rowSums(xi), .01), .99); P <- P / rowSums(P)
    }
    
    # Predicción del rendimiento de X3 tras estimar el modelo
    prox <- as.numeric(f[N, ] %*% P)  # probabilidad de cada régimen mañana
    list(mu  = sum(prox * as.numeric(c(1, x[m]) %*% B)),
         res = c(0, y - rowSums(pr * (Z %*% B))))
  }
  
  # Se unen los datos de entrenamiento con los datos de test ya pasados
  # (se eligen las columnas por nombre para ignorar periodo y fecha):
  activos <- paste0("X", 1:5)
  datos_disponibles <- as.matrix(X_train[, activos])
  if (!is.null(X_test_past) && NROW(X_test_past) > 0)
    datos_disponibles <- rbind(datos_disponibles,
                               as.matrix(X_test_past[, activos, drop = FALSE]))
  
  modelos <- lapply(1:5, function(j)
    if (j == 3) ms_ar1(datos_disponibles[, j]) else ar1(datos_disponibles[, j]))
  mu_hat <- sapply(modelos, function(m) m$mu)
  residuos <- sapply(modelos, function(m) m$res)[-1, ]
  
  # Covarianza: correlación de toda la muestra de residuos y volatilidad EWMA
  # (lambda = 0.94) para X4:
  sds <- apply(residuos, 2, sd) # Estimación de las desviaciones típicas
  
  # EWMA - estimación de la volatilidad de X4
  pesos <- 0.94^((nrow(residuos) - 1):0)
  sds[4] <- sqrt(sum(pesos * residuos[, 4]^2) / sum(pesos))
  
  # Construcción de la matriz de covarianzas
  Sigma_hat <- diag(sds) %*% cor(residuos) %*% diag(sds)
  Sigma_hat <- (Sigma_hat + t(Sigma_hat)) / 2 # simetrización
  
  # Preparación de las salidas
  names(mu_hat) <- activos
  dimnames(Sigma_hat) <- list(activos, activos)
  
  return (list('mu_hat'=mu_hat, 'Sigma_hat'=Sigma_hat))
}


#' Plantilla del optimizador de MV. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
#' 
getAlphaMV <- function(mu, Sigma) {
  # Función objetivo (maximizar Umv = minimizar -Umv)
  objective <- function(a) -Umv(a, mu, Sigma)
  
  # Restricción de igualdad: a1 + a2 + a3 + a4 + a5 = 1
  Aeq <- matrix(c(1, 1, 1, 1, 1), nrow = 1, byrow = TRUE)
  Beq <- 1
  
  # Restricciones de desigualdad (solnl solo admite "<=")
  A <- matrix(
    c(
      # Restricciones 1-5: -a_i <= 0  (es decir, a_i >= 0)
      -1,  0,  0,  0,  0,
      0, -1,  0,  0,  0,
      0,  0, -1,  0,  0,
      0,  0,  0, -1,  0,
      0,  0,  0,  0, -1,
      # Restricciones 6-10: a_i <= 1
      1,  0,  0,  0,  0,
      0,  1,  0,  0,  0,
      0,  0,  1,  0,  0,
      0,  0,  0,  1,  0,
      0,  0,  0,  0,  1
    ),
    nrow = 10,
    byrow = TRUE
  )
  B <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  
  # Resolver (punto de partida: pesos iguales)
  solution <- solnl(X = rep(0.2, 5), objfun = objective,
                    A = A, B = B, Aeq = Aeq, Beq = Beq)
  
  # Pesos óptimos 
  # solnl devuelve una matriz columna; se limpian errores numéricos
  alpha <- pmax(as.vector(solution$par), 0)
  alpha / sum(alpha)
}


#' Plantilla del optimizador de Log. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaLog <- function(mu, Sigma) {
  # Función objetivo (maximizar Ulog = minimizar -Ulog)
  objective <- function(a) -Ulog(a, mu, Sigma)
  
  # Restricción de igualdad: a1 + a2 + a3 + a4 + a5 = 1
  Aeq <- matrix(c(1, 1, 1, 1, 1), nrow = 1, byrow = TRUE)
  Beq <- 1
  
  # Restricciones de desigualdad (solnl solo admite "<=")
  A <- matrix(
    c(
      # Restricciones 1-5: -a_i <= 0  (es decir, a_i >= 0)
      -1,  0,  0,  0,  0,
      0, -1,  0,  0,  0,
      0,  0, -1,  0,  0,
      0,  0,  0, -1,  0,
      0,  0,  0,  0, -1,
      # Restricciones 6-10: a_i <= 1
      1,  0,  0,  0,  0,
      0,  1,  0,  0,  0,
      0,  0,  1,  0,  0,
      0,  0,  0,  1,  0,
      0,  0,  0,  0,  1
    ),
    nrow = 10,
    byrow = TRUE
  )
  B <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  
  # Puntos de partida
  inicios <- list(rep(0.2, 5))                     # 1) pesos iguales
  for (i in 1:5) {
    x0 <- rep(0.3 / 4, 5); x0[i] <- 0.7            # 2) 70 % en el activo i, resto repartido
    inicios <- c(inicios, list(x0))
  }
  for (i in 1:5) {
    x0 <- rep(0, 5); x0[i] <- 1                    # 3) 100 % en el activo i (vértices)
    inicios <- c(inicios, list(x0))
  }
  
  # Resolver desde cada punto de partida
  candidatos <- lapply(inicios, function(x0) {
    tryCatch({
      sol <- solnl(X = x0, objfun = objective,
                   A = A, B = B, Aeq = Aeq, Beq = Beq)
      a <- pmax(as.vector(sol$par), 0)   # limpiar errores numéricos
      a / sum(a)
    }, error = function(e) x0)           # si falla, se queda con el punto de partida
  })
  
  # Quedarse con la cartera de mayor Ulog
  utilidades <- sapply(candidatos, Ulog, mu_hat = mu, Sigma_hat = Sigma)
  candidatos[[which.max(utilidades)]]
}



# Inciso 3: ejemplo de utilidad elegida por el equipo.

#' Ejemplo de objetivo para el inciso 3: media-varianza con gamma = 10,
#' fijado dentro de la función.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Valor de utilidad.
utilidadU <- function(w, mu, Sigma){
  
  w <- as.numeric(w)
  mu <- as.numeric(mu)
  
  # Rentabilidad esperada
  m <- sum(w*mu)
  
  # Riesgo de la cartera
  v <- drop(crossprod(w,Sigma%*%w))
  
  
  d <- pmax(diag(Sigma),1e-12)
  z <- mean(pmax(mu/sqrt(d),0))
  
  # Aversión al riesgo continua
  gamma <- 6-5*z^2/(z^2+1)
  
  # Penalización adicional sobre X4
  kappa <- 2
  
  1000*(m-
          0.5*gamma*v-
          kappa*w[4]^2*Sigma[4,4])
}

#' Plantilla del optimizador de rentabilidad. Sustituid los pesos iguales por vuestra solución. Debe usar utilidadU.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos óptimos que suman 1, en el orden de mu.
getAlphaU <- function(mu, Sigma) {
  # Función objetivo (maximizar utilidadU = minimizar -utilidadU)
  objective <- function(a) -utilidadU(a, mu, Sigma)
  
  # Restricción de igualdad: a1 + a2 + a3 + a4 + a5 = 1
  Aeq <- matrix(c(1, 1, 1, 1, 1), nrow = 1, byrow = TRUE)
  Beq <- 1
  
  # Restricciones de desigualdad (solnl solo admite "<=")
  A <- matrix(
    c(
      # Restricciones 1-5: -a_i <= 0  (es decir, a_i >= 0)
      -1,  0,  0,  0,  0,
      0, -1,  0,  0,  0,
      0,  0, -1,  0,  0,
      0,  0,  0, -1,  0,
      0,  0,  0,  0, -1,
      # Restricciones 6-10: a_i <= 1
      1,  0,  0,  0,  0,
      0,  1,  0,  0,  0,
      0,  0,  1,  0,  0,
      0,  0,  0,  1,  0,
      0,  0,  0,  0,  1
    ),
    nrow = 10,
    byrow = TRUE
  )
  B <- c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
  
  # Resolver (punto de partida: pesos iguales)
  solution <- solnl(X = rep(0.2, 5), objfun = objective,
                    A = A, B = B, Aeq = Aeq, Beq = Beq)
  
  # Pesos óptimos
  # solnl devuelve una matriz columna; se limpian errores numéricos
  alpha <- pmax(as.vector(solution$par), 0)
  alpha / sum(alpha)
}
