pacman::p_load(rlang,readr,readxl,tidyverse,hrbrthemes,openxlsx,ggsci,ggpmisc,data.table,zoo,gtools, rstatix, generics, broom, lm.beta, broom ,
               pipeR,tableone,survival,RNOmni,reshape2,showtext,ppcor,Hmisc,corrplot,psych,ggpubr,openxlsx,
               patchwork,cowplot,DescTools, GGally, ggplot2, interactions, effects)


# Creation of the database ------------------------------------------------
dem <- read_excel("database_definitiva_20250410.xlsx", sheet = "demographics")
bio <- read_excel("database_definitiva_20250410.xlsx", sheet = "biomarkers")
ratio <- read_excel("database_definitiva_20250410.xlsx", sheet = "ptau217_ab42")
gen_cog <- read_excel("database_definitiva_20250410.xlsx", sheet = "gen_cog")
cog_dom <- read_excel("database_definitiva_20250410.xlsx", sheet = "cog_dom")
apoe <- read_excel("database_definitiva_20250410.xlsx", sheet = "apoe")
bburden <- read_excel("database_definitiva_20250410.xlsx", sheet = "bburden")
nfl <- read_excel("database_definitiva_20250410.xlsx", sheet = "nfl")
bdtau <- read_excel("database_definitiva_20250410.xlsx", sheet = "bd_tau")
smds <- read_excel("database_definitiva_20250410.xlsx", sheet = "smds4_score")
smds$screen_smds4_score_cat <- ifelse(smds$screen_smds4_score <= 3, 0, 1)


m1 <- left_join(dem, bio , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, ratio , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, apoe , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, bburden , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, nfl , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, bdtau , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, gen_cog , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, cog_dom , by = c("record_id", "redcap_event_name"))
m1 <- left_join(m1, smds, by = c("record_id", "redcap_event_name"))

write.xlsx(m1, "database_dFC_def_20250410.xlsx")
m1 <- read_excel("database_dFC_def_20250410.xlsx")

# Biomarkers related regions + EF & COG subdom (without covariates) - Este es el definitivo -------------------------------------------------------
Pos = c(32:43)    ### Posiciones de las variables independientes (peak coordinates)
Pos2 = c(48:53)    ### Posiciones de las variables dependientes (cognitive outcomes)

Resultado.m1 <- data.frame(NULL)  # Reinicia el objeto para almacenar resultados

for (j in Pos2) {
  for (i in Pos) {
    # Corre el modelo
    Equation <- lm(unlist(m1[, j]) ~ unlist(m1[, i]), m1)
    
    # Extrae el coeficiente beta estandarizado
    beta_value <- lm.beta(Equation)$standardized.coefficients[2]  # Cambia el índice si no coincide
    
    # Extrae los resultados de tidy() y confint()
    Resultado <- as.data.frame(cbind(
      names(m1)[j],                            # Nombre de la variable dependiente
      tidy(Equation)[2, "term"],               # Nombre de la variable independiente
      beta_value,                              # Coeficiente beta estandarizado
      tidy(Equation)[2, c("estimate", "std.error", "statistic", "p.value")],  # Otros resultados del modelo
      t(as.data.frame(confint(Equation)[2, ])) # Intervalo de confianza
    ))
    
    # Añade el término de la variable independiente y el tamaño de la muestra
    Resultado$term <- names(m1[i])
    Resultado$n <- nrow(Equation[["model"]])
    
    # Redondea los valores numéricos
    Resultado <- Resultado %>% mutate_if(is.numeric, round, digits = 3)
    
    # Agrega el resultado al objeto final
    Resultado.m1 <- rbind(Resultado.m1, Resultado)
  }
}

write.xlsx(Resultado.m1, "table3_cog_20250410.xlsx")

# Graphs : apoe lc no carriers inf front ----------------------------------------------------
#Colores: #FE6000 #800080
# Filtrar los datos para eliminar los NA
m1_filtered <- m1 %>% 
  filter(!is.na(apoe_lc_nocarriers_inf_front), !is.na(gen_apoee4_carrier))

mi_grafico <- ggplot(m1_filtered, aes(x = factor(gen_apoee4_carrier), 
                                      y = apoe_lc_nocarriers_inf_front)) +
  
  # Puntos individuales en gris oscuro
  geom_jitter(width = 0.1, size = 3, alpha = 0.7, color = "gray40", show.legend = FALSE) +
  
  # Barras de error en negro
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2, color = "black", size = 1.2) +
  
  # Punto de la media en negro
  stat_summary(fun = mean, geom = "point", size = 6, color = "black") +
  
  # Etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Non-carriers", "1" = "Carriers")) +
  
  # Etiquetas y estilo general
  labs(x = "APOE4 status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),
    axis.title.y = element_text(margin = margin(r = 20)),
    legend.position = "none"
  )

# Guardar el gráfico con fondo transparente
ggsave("figures/apoe_lc_nocarriers_inf_front.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300, bg = "transparent")

# Graphs : apoe dc carriers insula ----------------------------------------------------
mi_grafico <- ggplot(m1_filtered, aes(x = factor(gen_apoee4_carrier), 
                                      y = apoe_dc_carriers_insula_ant)) +
  
  # Puntos individuales, gris más oscuro y algo de transparencia
  geom_jitter(width = 0.1, size = 3, alpha = 0.7, color = "gray40", show.legend = FALSE) +
  
  # Barras de error en negro
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2, color = "black", size = 1.2) +
  
  # Punto de la media en negro
  stat_summary(fun = mean, geom = "point", size = 6, color = "black") +
  
  # Etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Non-carriers", "1" = "Carriers")) +
  
  # Etiquetas y estilo general
  labs(x = "APOE4 status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),
    axis.title.y = element_text(margin = margin(r = 20)),
    legend.position = "none"
  )

# Guardar el gráfico en alta calidad
ggsave("figures/apoe_dc_carriers_insula_ant.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300)

# Graphs : apoe dc carriers front inf operc ----------------------------------------------------
mi_grafico <- ggplot(m1_filtered, aes(x = factor(gen_apoee4_carrier), 
                                      y = apoe_dc_carriers_front_inf_oper)) +
  
  # Puntos individuales, gris más oscuro y algo de transparencia
  geom_jitter(width = 0.1, size = 3, alpha = 0.7, color = "gray40", show.legend = FALSE) +
  
  # Barras de error en negro
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2, color = "black", size = 1.2) +
  
  # Punto de la media en negro
  stat_summary(fun = mean, geom = "point", size = 6, color = "black") +
  
  # Etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Non-carriers", "1" = "Carriers")) +
  
  # Etiquetas y estilo general
  labs(x = "APOE4 status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),
    axis.title.y = element_text(margin = margin(r = 20)),
    legend.position = "none"
  )

# Guardar el gráfico en alta calidad
ggsave("figures/apoe_dc_carriers_front_inf_oper.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300)

# Crear el gráfico
m1_filtered <- m1 %>% 
  filter(!is.na(apoe_dc_carriers_front_inf_oper), !is.na(gen_apoee4_carrier))
mi_grafico <- ggplot(m1_filtered, aes(x = factor(gen_apoee4_carrier), 
                                      y = apoe_dc_carriers_front_inf_oper , 
                                      fill = factor(gen_apoee4_carrier))) +
  # Puntos principales con mayor tamaño
  stat_summary(fun = mean, geom = "point", size = 6, aes(color = factor(gen_apoee4_carrier))) +
  # Barras de error
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2) +
  # Puntos dispersos (jitter) con mayor tamaño
  geom_jitter(width = 0.1,  aes(color = factor(gen_apoee4_carrier)), size = 6) +
  # Escala de colores para fill y color
  scale_fill_manual(values = c("0" = "black", "1" = "black")) +
  scale_color_manual(values = c("0" = "black", "1" = "black")) +
  # Cambiar las etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Non-carriers", "1" = "Carriers")) +
  # Etiquetas y estilo
  labs(x = "APOE4 status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),  # Más espacio en X
    axis.title.y = element_text(margin = margin(r = 20)),  # Más espacio en Y
    legend.position = "none")

# Guardar el gráfico en formato JPG
ggsave("figures/apoe_dc_carriers_front_inf_oper.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300)



# Graphs : apoe dc carriers sup motor ----------------------------------------------------
m1_filtered <- m1 %>% 
  filter(!is.na(apoe_dc_carriers_sup_motor), !is.na(gen_apoee4_carrier))

mi_grafico <- ggplot(m1_filtered, aes(x = factor(gen_apoee4_carrier), 
                                      y = apoe_dc_carriers_sup_motor)) +
  
  # Puntos individuales en gris oscuro, más pequeños
  geom_jitter(width = 0.1, size = 3, alpha = 0.7, color = "gray40", show.legend = FALSE) +
  
  # Barras de error en negro
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2, color = "black", size = 1.2) +
  
  # Punto de la media en negro
  stat_summary(fun = mean, geom = "point", size = 6, color = "black") +
  
  # Etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Non-carriers", "1" = "Carriers")) +
  
  # Etiquetas y estilo general
  labs(x = "APOE4 status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),
    axis.title.y = element_text(margin = margin(r = 20)),
    legend.position = "none"
  )

# Guardar el gráfico con fondo transparente
ggsave("figures/apoe_dc_carriers_sup_motor.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300, bg = "transparent")

# Graphs : b-amyloid lc neg inf front ------------------------------------------------------
# Crear el gráfico
m1_filtered <- m1 %>% 
  filter(!is.na(bburden_lc_neg_inf_front), !is.na(pet_amyloid_status_mni))

mi_grafico <- ggplot(m1_filtered, aes(x = factor(pet_amyloid_status_mni), 
                                      y = bburden_lc_neg_inf_front)) +
  
  # Puntos individuales en gris oscuro, más pequeños
  geom_jitter(width = 0.1, size = 3, alpha = 0.7, color = "gray40", show.legend = FALSE) +
  
  # Barras de error en negro
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar", width = 0.2, color = "black", size = 1.2) +
  
  # Punto de la media en negro
  stat_summary(fun = mean, geom = "point", size = 6, color = "black") +
  
  # Etiquetas del eje X
  scale_x_discrete(labels = c("0" = "Negative", "1" = "Positive")) +
  
  # Etiquetas y estilo general
  labs(x = "Aβ status", y = "Attractor strength from SFC map") +
  theme_minimal(base_family = "Times New Roman") +
  theme(
    axis.text = element_text(size = 30, face = "bold"),
    axis.title = element_text(size = 30, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 20)),
    axis.title.y = element_text(margin = margin(r = 20)),
    legend.position = "none"
  )

# Guardar el gráfico con fondo transparente
ggsave("figures/bburden_lc_neg_inf_front.jpg", plot = mi_grafico, device = "jpeg", width = 8, height = 8, dpi = 300, bg = "transparent")


nfl_dc_pos_putamen <- lm(nfl_dc_pos_putamen  ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)
nfl_dc_pos_putamen  <- effect_plot(nfl_dc_pos_putamen , pred = nfl_pgml_simoa, 
                                         interval = T, partial.residuals = T,
                                         colors = "#068934", point.size = 4, line.thickness = 1, line.color = "black") + 
  labs( x = "NfL pgml (SIMOA)",
        y = "Dynamic Functional Connectivity" ) + 
  theme(
    # Modify the color of the lines
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.line = element_line(color = "black"),  # Change axis line color to black
    axis.text = element_text(color = "black", size = 25, face = "bold"),  # Change axis text color to black
    axis.title = element_text(color = "black",size = 25, face = "bold"), 
    plot.title = element_text(color = "black", size = 30, face = "bold"),  # Modify title text color, size, and style
    plot.subtitle = element_text(color = "black", size = 30, face = "bold") , # Modify subtitle text color and size
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("nfl_dc_pos_putamen.png", nfl_dc_pos_putamen , dpi = 300)


nfl_dc_pos_precuneus <- lm(nfl_dc_pos_precuneus  ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)
nfl_dc_pos_precuneus  <- effect_plot(nfl_dc_pos_precuneus , pred = nfl_pgml_simoa, 
                                   interval = T, partial.residuals = T,
                                   colors = "#068934", point.size = 4, line.thickness = 1, line.color = "black") + 
  labs( x = "NfL pgml (SIMOA)",
        y = "Dynamic Functional Connectivity" ) + 
  theme(
    # Modify the color of the lines
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.line = element_line(color = "black"),  # Change axis line color to black
    axis.text = element_text(color = "black", size = 25, face = "bold"),  # Change axis text color to black
    axis.title = element_text(color = "black",size = 25, face = "bold"), 
    plot.title = element_text(color = "black", size = 30, face = "bold"),  # Modify title text color, size, and style
    plot.subtitle = element_text(color = "black", size = 30, face = "bold") , # Modify subtitle text color and size
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("nfl_dc_pos_precuneus.png", nfl_dc_pos_precuneus , dpi = 300)

nfl_dc_pos_thalamus <- lm(nfl_dc_pos_thalamus  ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)
nfl_dc_pos_thalamus  <- effect_plot(nfl_dc_pos_thalamus , pred = nfl_pgml_simoa, 
                                     interval = T, partial.residuals = T,
                                     colors = "#068934", point.size = 4, line.thickness = 1, line.color = "black") + 
  labs( x = "NfL pgml (SIMOA)",
        y = "Dynamic Functional Connectivity" ) + 
  theme(
    # Modify the color of the lines
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.line = element_line(color = "black"),  # Change axis line color to black
    axis.text = element_text(color = "black", size = 25, face = "bold"),  # Change axis text color to black
    axis.title = element_text(color = "black",size = 25, face = "bold"), 
    plot.title = element_text(color = "black", size = 30, face = "bold"),  # Modify title text color, size, and style
    plot.subtitle = element_text(color = "black", size = 30, face = "bold") , # Modify subtitle text color and size
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("nfl_dc_pos_thalamus.png", nfl_dc_pos_thalamus , dpi = 300)


nfl_dc_pos_sup_mot_area <- lm(nfl_dc_pos_sup_mot_area  ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)
nfl_dc_pos_sup_mot_area  <- effect_plot(nfl_dc_pos_sup_mot_area , pred = nfl_pgml_simoa, 
                                    interval = T, partial.residuals = T,
                                    colors = "#068934", point.size = 4, line.thickness = 1, line.color = "black") + 
  labs( x = "NfL pgml (SIMOA)",
        y = "Dynamic Functional Connectivity" ) + 
  theme(
    # Modify the color of the lines
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.line = element_line(color = "black"),  # Change axis line color to black
    axis.text = element_text(color = "black", size = 25, face = "bold"),  # Change axis text color to black
    axis.title = element_text(color = "black",size = 25, face = "bold"), 
    plot.title = element_text(color = "black", size = 30, face = "bold"),  # Modify title text color, size, and style
    plot.subtitle = element_text(color = "black", size = 30, face = "bold") , # Modify subtitle text color and size
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("nfl_dc_pos_sup_mot_area.png", nfl_dc_pos_sup_mot_area , dpi = 300)



nfl_dc_pos_supramar <- lm(nfl_dc_pos_supramar  ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)
nfl_dc_pos_supramar  <- effect_plot(nfl_dc_pos_supramar , pred = nfl_pgml_simoa, 
                                        interval = T, partial.residuals = T,
                                        colors = "#068934", point.size = 4, line.thickness = 1, line.color = "black") + 
  labs( x = "NfL pgml (SIMOA)",
        y = "Dynamic Functional Connectivity" ) + 
  theme(
    # Modify the color of the lines
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),  # Remove major grid lines
    panel.grid.minor = element_blank(),  # Remove minor grid lines
    axis.line = element_line(color = "black"),  # Change axis line color to black
    axis.text = element_text(color = "black", size = 25, face = "bold"),  # Change axis text color to black
    axis.title = element_text(color = "black",size = 25, face = "bold"), 
    plot.title = element_text(color = "black", size = 30, face = "bold"),  # Modify title text color, size, and style
    plot.subtitle = element_text(color = "black", size = 30, face = "bold") , # Modify subtitle text color and size
    plot.margin = margin(20, 20, 20, 20)
  )

ggsave("nfl_dc_pos_supramar.png", nfl_dc_pos_supramar , dpi = 300)


# Graphs : NfL lc insula ------------------------------------------------------


# Paso 1: Crear el modelo
nfl_lc_neg_insula <- lm(nfl_lc_neg_insula ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_lc_neg_insula, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#ff07ff") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_lc_neg_insula), color = "#ff07ff", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_lc_neg_insula.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)
ggsave(
  filename = "nfl_lc_neg_insula.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)



# Graphs : NfL lc cingulate ------------------------------------------------------

# Paso 1: Crear el modelo
nfl_lc_neg_cing_midd <- lm(nfl_lc_neg_cing_midd ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_lc_neg_cing_midd, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#ff07ff") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_lc_neg_cing_midd), color = "#ff07ff", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_lc_neg_cing_midd_new.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)
ggsave(
  filename = "nfl_lc_neg_cing_midd.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)





# Graphs : NfL dc pos Superior Motor Area ------------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_sup_mot_area <- lm(nfl_dc_pos_sup_mot_area ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_sup_mot_area, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#FE6000") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_dc_pos_sup_mot_area), color = "#FE6000", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_sup_mot_area.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

ggsave(
  filename = "nfl_dc_pos_sup_mot_area.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)




# Graphs : NfL dc pos Putamen ------------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_putamen <- lm(nfl_dc_pos_putamen ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_putamen, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#FE6000") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_dc_pos_thalamus), color = "#FE6000", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_putamen_new.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

ggsave(
  filename = "nfl_dc_pos_putamen.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)




# Graphs : NfL dc pos Thalamus ------------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_thalamus <- lm(nfl_dc_pos_thalamus ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_thalamus, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#FE6000") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_dc_pos_thalamus), color = "#FE6000", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_thalamus_new.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

ggsave(
  filename = "nfl_dc_pos_thalamus.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)






# Graphs : NfL dc pos Supramarginal ------------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_supramar <- lm(nfl_dc_pos_supramar ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_supramar, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#FE6000") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_dc_pos_supramar), color = "#FE6000", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_supramar_new.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

ggsave(
  filename = "nfl_dc_pos_supramar.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)






# Graphs : NfL dc pos Precuneus ------------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_precuneus <- lm(nfl_dc_pos_precuneus ~ nfl_pgml_simoa + screen_gender + screen_age + screen_years_edu, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_precuneus, terms = "nfl_pgml_simoa")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#FE6000") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_pgml_simoa, y = nfl_dc_pos_precuneus), color = "#FE6000", size = 4) +
  # Etiquetas
  labs(
    x = "NfL",
    y = "Attractor strength from SFC map"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_precuneus_new.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

ggsave(
  filename = "nfl_dc_pos_precuneus.tiff",
  plot = mi_grafico,
  device = "tiff",
  dpi = 300,
  width = 8,
  height = 6,
  compression = "lzw"
)






# Graphs : Nfl Superior Motor Area & Executive Function ----------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_sup_mot_area_ef <- lm(comp_ex_func_mean_z ~ nfl_dc_pos_sup_mot_area, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_sup_mot_area_ef, terms = "nfl_dc_pos_sup_mot_area")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_dc_pos_sup_mot_area, y = comp_ex_func_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Executive Function"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_sup_mot_area_ef.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)
 
# Graphs : Nfl Precuneus & Episodic Memory ----------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_precuneus_em <- lm(episodic_mem_mean_z ~ nfl_dc_pos_precuneus, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_precuneus_em, terms = "nfl_dc_pos_precuneus")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_dc_pos_precuneus, y = episodic_mem_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Episodic Memory"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_precuneus_em.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)


# Graphs : Nfl Superior Motor Area & Processing Speed ----------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_sup_mot_area_ps <- lm(processing_speed_mean_z ~ nfl_dc_pos_sup_mot_area, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_sup_mot_area_ps, terms = "nfl_dc_pos_sup_mot_area")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_dc_pos_sup_mot_area, y = processing_speed_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Processing Speed"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_sup_mot_area_ps.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

# Graphs : Nfl Putamen & Processing Speed ----------------------------------------------------
# Paso 1: Crear el modelo
nfl_dc_pos_putamen_ps <- lm(processing_speed_mean_z ~ nfl_dc_pos_putamen, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(nfl_dc_pos_putamen_ps, terms = "nfl_dc_pos_putamen")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = nfl_dc_pos_putamen, y = processing_speed_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Processing Speed"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "nfl_dc_pos_putamen_ps.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

# Graphs : APOE dc carriers insula anterior & Working Memory ----------------------------------------------------
# Paso 1: Crear el modelo
apoe_dc_carriers_insula_ant_wm <- lm(working_mem_mean_z ~ apoe_dc_carriers_insula_ant, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(apoe_dc_carriers_insula_ant_wm, terms = "apoe_dc_carriers_insula_ant")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = apoe_dc_carriers_insula_ant, y = working_mem_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Working Memory"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "apoe_dc_carriers_insula_ant_wm.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

# Graphs : APOE dc carriers insula anterior & Processing Speed ----------------------------------------------------
# Paso 1: Crear el modelo
apoe_dc_carriers_insula_ant_ps <- lm(processing_speed_mean_z ~ apoe_dc_carriers_insula_ant, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(apoe_dc_carriers_insula_ant_ps, terms = "apoe_dc_carriers_insula_ant")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = apoe_dc_carriers_insula_ant, y = processing_speed_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Processing Speed"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "apoe_dc_carriers_insula_ant_ps.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

# Graphs : APOE dc carriers insula anterior & Episodic Memory ----------------------------------------------------
# Paso 1: Crear el modelo
apoe_dc_carriers_insula_ant_em <- lm(episodic_mem_mean_z ~ apoe_dc_carriers_insula_ant, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(apoe_dc_carriers_insula_ant_em, terms = "apoe_dc_carriers_insula_ant")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = apoe_dc_carriers_insula_ant, y = episodic_mem_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Episodic Memory"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "apoe_dc_carriers_insula_ant_em.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

# Graphs : APOE dc carriers insula anterior & Executive Function ----------------------------------------------------
# Paso 1: Crear el modelo
apoe_dc_carriers_insula_ant_ef <- lm(comp_ex_func_mean_z ~ apoe_dc_carriers_insula_ant, data = m1)

# Paso 2: Generar predicciones con ggeffects
library(ggeffects)
pred <- ggpredict(apoe_dc_carriers_insula_ant_ef, terms = "apoe_dc_carriers_insula_ant")

# Paso 3: Crear el gráfico y asignarlo a un objeto
mi_grafico <- ggplot(pred, aes(x = x, y = predicted)) +
  # Línea de predicción
  geom_line(color = "black", size = 1) +
  # Banda de intervalos
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, fill = "#343cd4") +
  # Puntos de datos originales
  geom_point(data = m1, aes(x = apoe_dc_carriers_insula_ant, y = comp_ex_func_mean_z), color = "#343cd4", size = 4) +
  # Etiquetas
  labs(
    x = "Attractor strength from SFC map",
    y = "Executive Function"
  ) +
  # Estilo del tema
  theme_classic() +
  theme(
    text = element_text(family = "Times New Roman", face = "bold"),
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "#626262", size = 20, face = "bold"),
    axis.title.x = element_text(color = "black", size = 25, face = "bold", margin = margin(t = 15)),  # Separar título del eje X
    axis.title.y = element_text(color = "black", size = 25, face = "bold", margin = margin(r = 15)),  # Separar título del eje Y
    plot.title = element_text(color = "black", size = 30, face = "bold"),
    plot.subtitle = element_text(color = "black", size = 30, face = "bold"),
    plot.margin = margin(30, 30, 30, 30)
  )

# Guardar el gráfico en formato JPG con alta calidad
ggsave(
  filename = "apoe_dc_carriers_insula_ant_ef.jpg",    # Nombre del archivo
  plot = mi_grafico,             # Objeto del gráfico
  device = "jpeg",               # Formato del archivo
  dpi = 300,                     # Resolución en DPI (alta calidad)
  width = 8,                     # Ancho en pulgadas
  height = 6                     # Alto en pulgadas
)

