library(NlcOptim)

#' Predice con la media y la covarianza históricas del entrenamiento.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba; esta plantilla no las usa.
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).
# Predicción de la media y covarianza del retorno de los activos a un día:
getPred <- function(X_train, X_test_past = NULL){
  # Objetivo: 
  # Obtener la predicción de la media y varianza del retorno de los 
  # activos del día siguiente
    
  # Entradas: 
  # X_train - retorno de los activos del pasado
  # X_test_past - retorno de los activos del conjunto de test que ya forman 
  # parte del pasado
    
  # Salidas:
  # Lista de mu_hat media predicha para el día siguiente y sigma_hat, matriz 
  # de covarianza predicha para el día siguiente
    
  # Órdenes del modelo elegidos tras el análisis inicial:
  ordenes <- c(1, 1, 3, 1, 1)
    
  # Se unen los datos de entrenamiento con los datos de test ya pasados:
  datos_disponibles <- rbind(X_train, X_test_past)
    
  mu_hat <- numeric(5)
  residuos <- matrix(NA, nrow(datos_disponibles), ncol = 5)
    
  for (j in 1:5) {
    fit <- arima(datos_disponibles[,j], order = c(ordenes[j], 0, 0), method = 'ML')
    # Predicción del día siguiente: 
    pred <- predict(fit, n.ahead = 1)
    mu_hat[j] <- pred$pred[1]
    # Residuos del ajuste: 
    residuos[,j] <- residuals(fit)
  }
    
  # Estimamos la matriz de covarianzas usando una ventana móvil de los residuos
  # más recientes para capturar cambios temporales en la volatilidad:
  ventana <- min(50, nrow(residuos))
  pred_sigma <- cov(residuos[(nrow(residuos)-ventana+1):nrow(residuos), ],
                    use = "complete.obs")
    
  return (list('mu_hat'=mu_hat, 'Sigma_hat'=pred_sigma))
}


#' Plantilla del optimizador de MV. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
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
#' @return Valor escalar de utilidad, mayor para una cartera preferida según el criterio.
utilidadU <- function(w, mu, Sigma) {
  m <- sum(w * mu)
  v <- drop(crossprod(w, Sigma %*% w))
  if (max(mu) > 0) {
    return(1000 * (m - 0.5 * 4.0 * v - 4.0 * (w[4]^2) * Sigma[4, 4]))
  } else {
    return(1000 * (m - 0.5 * 25.0 * v))
  }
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
