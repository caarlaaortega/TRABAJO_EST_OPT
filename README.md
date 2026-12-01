# Trabajo de Estadística y Optimización
## Predicción de carteras · Curso 2026 - 2027 

### Objetivo 
Diseñar una estrategia que prediga los rendimientos diarios de cinco activos y utilice esas predicciones para decidir cuánto invertir en cada uno. En primer lugar se estimará la media y la covarianza de los rendimientos; y en segundo lugar se elegirá una cartera a partir de las estimaciones. 

### Metodología 
1.  Carga de datos, análisis de las series temporales, ajuste de un modelo (AR, MA, ARMA, ARIMA, SARIMA), justificando la elección.
2.  Predecir con el modelo ajustado a cada serie temporal las **medias** y las **varianzas**. La función ``getPred(X_train, X_test_past)`` devolverá mu_hat (media estimada - vector 5x1) y Sigma_hat (covarianzas - matriz 5x5).
3.  Optimizar la **utilidad media-varianza (MV)** ``getAlphaMV(mu, Sigma)``.
4.  Optimizar la **utilidad logarítmica penalizada** (Log) ``getAlphaLog(mu, Sigma)``.
5.  Optimizar la **rentabilidad** función de utilidad ``utilidadU`` y ``getAlphaU(mu, Sigma)`` que calcule los pesos con ese criterio.
6.  Cada optimizador (3, 4, 5) devolverá cinco pesos en el orden de X1 a X5, que serán los que construirán la cartera de inversión.

### Documentos y código: 


