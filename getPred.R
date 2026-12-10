## -----------------------------------------------------------------------------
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


