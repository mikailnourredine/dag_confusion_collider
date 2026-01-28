library(shiny)
library(ggplot2)
library(dplyr)
library(broom)

# ==============================================================================
# UI : Interface Utilisateur
# ==============================================================================
ui <- fluidPage(
  theme = bslib::bs_theme(version = 4, bootswatch = "flatly"),
  
  # Titre plus petit pour gagner de la place verticale
  h3("Biais de confusion et de sélection", style = "margin-bottom: 20px;"),
  
  sidebarLayout(
    # --- BARRE LATÉRALE PLUS COMPACTE (Largeur = 3/12) ---
    sidebarPanel(width = 3,
                 # Texte en NOIR et plus visible avec HTML() pour les retours à la ligne
                 div(style = "color: black; font-weight: 500; margin-bottom: 10px;",
                     HTML("Une étude évalue l'effet de la dose d'antidépresseur sur la sévérité de la dépression (MADRS).Plus le score MADRS est élevé, plus la dépression est sévère. Le traitement ne fonctionne pas (i.e., il n'existe pas de flèche de la Dose vers la MADRS)")
                 ),
                 
                 strong("DAG de l'étude :"),
                 helpText("La taille des flèches est proportionnelle à l'ampleur du coefficient."),
                 plotOutput("dag_plot", height = "200px"), 
                 
                 hr(style="margin-top: 10px; margin-bottom: 10px;"),
                 
                 h5("1. Population"),
                 sliderInput("N", "Nb patients :", min = 100, max = 3000, value = 800, step=100, ticks=FALSE),
                 
                 hr(style="margin-top: 5px; margin-bottom: 5px;"),
                 
                 h5("2. Confusion (Sexe)"),
                 p(style="font-size:0.85em; margin-bottom:0px;", "Les hommes prennent des doses plus élevées de traitement, et indépendemment ont un niveau de sévérité (MADRS) plus faible que les femmes"),
                 sliderInput("coef_sexe_dose", "Sexe -> Dose (+mg) :", min = 0, max = 40, value = 20, step = 5, ticks=FALSE),
                 sliderInput("coef_sexe_madrs", "Sexe -> MADRS (-pts) :", min = 0, max = 20, value = 15, step = 1, ticks=FALSE),
                 
                 hr(style="margin-top: 5px; margin-bottom: 5px;"),
                 
                 h5("3. Sélection (Maintien)"),
                 p(style="font-size:0.85em; margin-bottom:0px;", "Plus la dose de traitement est élevée plus les chances de l'arrêter sont élevées. Plus la sévérité de la dépression (MADRS) est élevée plus les chances d'arrêter le traitement sont élevées"),
                 sliderInput("beta_A_S", "Forte Dose -> Arrêt traitement :", min = 0, max = 3, value = 1.5, step = 0.1, ticks=FALSE),
                 sliderInput("beta_Y_S", "Forte Dépression -> Arrêt traitement :", min = 0, max = 3, value = 1.5, step = 0.1, ticks=FALSE),
                 
                 hr(style="margin-top: 10px; margin-bottom: 10px;"),
                 actionButton("refresh", "Simuler", class = "btn-primary btn-block btn-sm")
    ),
    
    # --- PANNEAU PRINCIPAL PLUS LARGE (Largeur = 9/12) ---
    mainPanel(width = 9,
              wellPanel(style = "padding: 10px;",
                        h5("Choix du Modèle d'Analyse", style="margin-top:0px;"),
                        radioButtons("model_choice", label = NULL,
                                     inline = FALSE, 
                                     choiceNames = list(
                                       HTML("<b>1. Naïf (Aucun ajustement)</b> &nbsp; <span style='color:#7f8c8d; font-family:serif;'>Y = &beta;<sub>0</sub> + &beta;<sub>1</sub>Dose + &epsilon;</span>"),
                                       HTML("<b>2. Ajusté sur Sexe (Correct)</b> &nbsp; <span style='color:#7f8c8d; font-family:serif;'>Y = &beta;<sub>0</sub> + &beta;<sub>1</sub>Dose + &beta;<sub>2</sub>Sexe + &epsilon;</span>"),
                                       HTML("<b>3. Ajusté sur Maintien (Biaisé)</b> &nbsp; <span style='color:#7f8c8d; font-family:serif;'>Y = &beta;<sub>0</sub> + &beta;<sub>1</sub>Dose + &beta;<sub>2</sub>Sexe + &beta;<sub>3</sub>Maintien + &epsilon;</span>")
                                     ),
                                     choiceValues = c("m1", "m2", "m3"),
                                     width = "100%")
              ),
              
              fluidRow(
                column(8, 
                       plotOutput("plot_main", height = "400px")
                ),
                column(4,
                       div(style = "background-color: #f9f9f9; padding: 15px; border-radius: 5px; border-left: 5px solid #2c3e50; height: 400px; overflow-y: auto;", 
                           h5("Estimation des paramètres"),
                           uiOutput("model_formula_display"),
                           tableOutput("model_table"), 
                           uiOutput("interpretation")
                       )
                )
              )
    )
  )
)

# ==============================================================================
# SERVER : Logique
# ==============================================================================
server <- function(input, output) {
  
  # 1. Génération des données
  dataset <- reactive({
    input$refresh
    N <- input$N
    
    Sexe_bin <- rbinom(N, 1, 0.5)
    A_noise <- rnorm(N, mean=0, sd=10)
    Dose <- 40 + (input$coef_sexe_dose * Sexe_bin) + A_noise
    Y_noise <- rnorm(N, mean=0, sd=5)
    MADRS <- 30 - (input$coef_sexe_madrs * Sexe_bin) + Y_noise
    
    dose_sc <- as.numeric(scale(Dose))
    madrs_sc <- as.numeric(scale(MADRS))
    logit_p <- 2 - (input$beta_A_S * dose_sc) - (input$beta_Y_S * madrs_sc)
    prob_maintien <- 1 / (1 + exp(-logit_p))
    Maintien_bin <- rbinom(N, 1, prob_maintien)
    
    data.frame(
      Sexe = factor(Sexe_bin, levels = c(0,1), labels = c("Femme", "Homme")),
      Dose = Dose,
      MADRS = MADRS,
      Maintien = factor(Maintien_bin, levels = c(0,1), labels = c("Arrêt", "Maintien"))
    )
  })
  
  # 2. Helper pour choisir le modèle
  get_model <- reactive({
    df <- dataset()
    choice <- input$model_choice
    
    if(choice == "m1") {
      list(fit = lm(MADRS ~ Dose, data = df), formula = "MADRS ~ Dose", type="naive")
    } else if(choice == "m2") {
      list(fit = lm(MADRS ~ Dose + Sexe, data = df), formula = "MADRS ~ Dose + Sexe", type="conf")
    } else {
      list(fit = lm(MADRS ~ Dose + Sexe + Maintien, data = df), formula = "MADRS ~ Dose + Sexe + Maintien", type="collid")
    }
  })
  
  # 3. Graphique Principal
  output$plot_main <- renderPlot({
    df <- dataset()
    mod_info <- get_model()
    
    beta_val <- coef(mod_info$fit)["Dose"]
    signif <- summary(mod_info$fit)$coefficients["Dose", 4] < 0.05
    ci_dose <- confint(mod_info$fit, "Dose", level = 0.95)
    ci_text <- paste0("[", round(ci_dose[1], 2), "; ", round(ci_dose[2], 2), "]")
    
    label_text <- paste0("Effet dose = ", round(beta_val, 3), 
                         "\nIC95% : ", ci_text)
    
    p <- ggplot(df, aes(x = Dose, y = MADRS)) +
      geom_point(aes(color = Maintien, shape = Sexe), size = 3, alpha = 0.6) +
      scale_color_manual(values = c("Maintien" = "#27ae60", "Arrêt" = "#c0392b")) +
      scale_shape_manual(values = c(16, 17)) +
      theme_minimal(base_size = 12) + theme(legend.position = "bottom") 
    
    if(mod_info$type == "naive") {
      p <- p + geom_smooth(method = "lm", color = "black", size = 1.2, se = FALSE) +
        labs(subtitle = "Modèle Naïf")
    } else if(mod_info$type == "conf") {
      p <- p + geom_smooth(method = "lm", aes(group = Sexe), color = "blue", size = 1, se = FALSE) +
        labs(subtitle = "Modèle Ajusté Sexe")
    } else {
      p <- p + geom_smooth(data = filter(df, Maintien == "Maintien"), 
                           method = "lm", color = "#e74c3c", size = 1.2, se = FALSE) +
        labs(subtitle = "Modèle Ajusté Sexe + Maintien")
    }
    
    p + annotate("label", x = max(df$Dose), y = max(df$MADRS), label = label_text, 
                 hjust = 1, vjust = 1, size = 5, fontface = "bold", fill = "white")
  })
  
  # 4. DAG (MODIFICATION DES CARRÉS DYNAMIQUES)
  output$dag_plot <- renderPlot({
    nodes <- data.frame(name = c("Sexe", "Dose", "MADRS", "Maintien"),
                        x = c(1, 0, 2, 1), y = c(2, 1, 1, 0), type = c("C", "A", "Y", "S"))
    
    edges_data <- data.frame(
      x1 = c(1, 1, 0, 2), 
      y1 = c(1.8, 1.8, 0.8, 0.8),
      x2 = c(0.2, 1.8, 0.8, 1.2), 
      y2 = c(1.2, 1.2, 0.2, 0.2),
      width_scale = c(input$coef_sexe_dose/15, input$coef_sexe_madrs/10, input$beta_A_S, input$beta_Y_S)
    )
    
    # --- LOGIQUE POUR LES CARRÉS ---
    box_data <- data.frame(xmin=numeric(), xmax=numeric(), ymin=numeric(), ymax=numeric())
    
    if(input$model_choice == "m2") {
      # Carré sur Sexe
      box_data <- rbind(box_data, data.frame(xmin=0.6, xmax=1.4, ymin=1.7, ymax=2.3))
    } else if(input$model_choice == "m3") {
      # Carré sur Sexe ET Maintien
      box_data <- rbind(box_data, data.frame(xmin=0.6, xmax=1.4, ymin=1.7, ymax=2.3))
      box_data <- rbind(box_data, data.frame(xmin=0.6, xmax=1.4, ymin=-0.3, ymax=0.3))
    }
    
    ggplot() +
      geom_segment(data = edges_data, aes(x = x1, y = y1, xend = x2, yend = y2, size = width_scale), 
                   arrow = arrow(length = unit(0.2,"cm")), color="gray40") +
      geom_point(data = nodes, aes(x = x, y = y, color = type), size = 20) +
      
      # Affichage conditionnel des carrés
      geom_rect(data = box_data, aes(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax),
                fill=NA, color="black", size=1, linetype="dashed") +
      
      geom_text(data = nodes, aes(x = x, y = y, label = name), fontface = "bold", color="white", size=4) +
      scale_color_manual(values = c("C"="#f39c12", "A"="#3498db", "Y"="#3498db", "S"="#e74c3c")) +
      scale_size_identity() + 
      xlim(-0.5, 2.5) + ylim(-0.5, 2.5) +
      theme_void() + theme(legend.position = "none", plot.margin = margin(10,10,10,10))
  })
  
  # 5. Résultats
  output$model_formula_display <- renderUI({ 
    tags$p(tags$small(code(paste("lm(", get_model()$formula, ")")))) 
  })
  
  output$model_table <- renderTable({
    mod <- get_model()$fit
    tidy(mod, conf.int = TRUE, conf.level = 0.95) %>% 
      mutate(
        `IC 95%` = paste0("[", round(conf.low, 2), "; ", round(conf.high, 2), "]"),
        Coef = round(estimate, 2),
        `P` = format.pval(p.value, eps = 0.001)
      ) %>%
      select(Variable = term, Coef, `IC 95%`, `P`)
  }, bordered = TRUE, width = "100%", spacing = "xs") 
  
  output$interpretation <- renderUI({
    mod <- get_model()$fit
    pval <- summary(mod)$coefficients["Dose", 4]
    
    tagList(
      hr(),
      if(pval < 0.05) {
        div(style="color:#e74c3c; font-weight:bold;", "Effet Dose : SIGNIFICATIF")
      } else {
        div(style="color:#27ae60; font-weight:bold;", "Effet Dose : NON SIGNIFICATIF")
      }
    )
  })
}

shinyApp(ui, server)
