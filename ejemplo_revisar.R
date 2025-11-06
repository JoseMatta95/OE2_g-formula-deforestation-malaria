#----------------------------------------------
# LIBRERÍAS
#----------------------------------------------
library(lme4)
library(glmmTMB)
set.seed(123)

#----------------------------------------------
# 1. DATOS FICTICIOS: 3 áreas, 2 años
#----------------------------------------------
areas <- c("A", "B", "C")
years <- 1:2
df <- expand.grid(area = areas, year = years)

# Variables base
df$pop <- rpois(nrow(df), 5000) + 500

# Año 1: valores iniciales observados
df$A <- ifelse(df$year == 1, rbinom(nrow(df), 1, 0.4), NA)
df$L <- ifelse(df$year == 1, rnorm(nrow(df), 25, 1.5), NA)
df$Y <- NA

#----------------------------------------------
# 2. Generar el "mundo real" para año 2 (para tener algo que ajustar)
#----------------------------------------------
# Supongamos relaciones verdaderas
for(i in 1:nrow(df)){
  if(df$year[i] == 2){
    prev <- df[df$area == df$area[i] & df$year == 1, ]
    A_prev <- prev$A
    L_prev <- prev$L
    
    # Deforestación depende de L previa (más calor → más deforestación)
    df$A[i] <- rbinom(1, 1, plogis(-2 + 0.1 * L_prev))
    
    # Temperatura año 2 depende de A previa y L previa
    df$L[i] <- rnorm(1, mean = 24 + 0.5*A_prev + 0.3*L_prev, sd = 0.5)
    
    # Casos Y año 2 (binomial negativa)
    mu <- exp(-3 + 0.7*df$A[i] + 0.12*df$L[i]) * df$pop[i]/mean(df$pop)
    df$Y[i] <- rnbinom(1, mu = mu, size = 2)
  }
}

head(df)

#3. AJUSTAR LOS MODELOS

# Crear lags
df <- df[order(df$area, df$year), ]
df$A_prev <- ave(df$A, df$area, FUN = function(x) c(NA, x[-length(x)]))
df$L_prev <- ave(df$L, df$area, FUN = function(x) c(NA, x[-length(x)]))

# Quitar año 1 (sin lags)
df_model <- subset(df, year == 2)

# Modelo de temperatura (L)
m_L <- lmer(L ~ A_prev + L_prev + (1 | area), data = df_model)

# Modelo de casos (Y)
m_Y <- glmmTMB(Y ~ A + L + offset(log(pop)) + (1 | area),
               family = nbinom2(), data = df_model)



#4. SIMULACIÓN G-FORMULA (2 años, A=1 y A=0)

# Tomamos condiciones iniciales (año 1)
base <- subset(df, year == 1)

# Parámetros del modelo de L
sigma_L <- sigma(m_L)

# Simulación bajo dos escenarios
simulate_scenario <- function(A_scenario = 1) {
  newdata <- base
  newdata$A_prev <- A_scenario
  newdata$year <- 2
  
  # Predecir temperatura L_t
  L_pred <- predict(m_L, newdata = transform(newdata, L_prev = L), re.form = NA)
  L_sim <- rnorm(nrow(newdata), mean = L_pred, sd = sigma_L)
  
  # Predecir casos Y_t (esperanza)
  Y_pred <- predict(m_Y,
                    newdata = data.frame(
                      A = A_scenario,
                      L = L_sim,
                      pop = newdata$pop,
                      area = newdata$area
                    ),
                    type = "response",
                    re.form = NA)
  
  # Simular conteos Y_t
  theta <- sigma(m_Y)^-2  # aproximación al parámetro de dispersión
  Y_sim <- rnbinom(nrow(newdata), mu = Y_pred, size = theta)
  
  data.frame(area = newdata$area, A = A_scenario, L_sim, Y_sim)
}

# Ejecutar ambos escenarios
sim_A1 <- simulate_scenario(1)
sim_A0 <- simulate_scenario(0)

# Promedios simulados
mean(sim_A1$Y_sim)
mean(sim_A0$Y_sim)
effect <- mean(sim_A1$Y_sim) - mean(sim_A0$Y_sim)
effect




#  Método práctico: Bootstrap del proceso completo

# Número de replicaciones bootstrap
B <- 500
effects <- numeric(B)

for (b in 1:B) {
  sim_A1 <- simulate_scenario(1)
  sim_A0 <- simulate_scenario(0)
  effects[b] <- mean(sim_A1$Y_sim) - mean(sim_A0$Y_sim)
}

# IC al 95%
ci <- quantile(effects, probs = c(0.025, 0.975))
mean_effect <- mean(effects)

cat("Efecto medio:", mean_effect, "\n")
cat("IC 95%:", ci, "\n")

