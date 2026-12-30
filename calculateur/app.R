# =============================================================================
# RisqBar v5 — Calculateur Shiny
# Score preoperatoire de risque de Clavien-Dindo >= 3b a 90 jours
# Chirurgie bariatrique — PMSI national francais
# =============================================================================
# Lancement : shiny::runApp("calculateur/")
# =============================================================================

library(shiny)
library(ggplot2)
library(plotly)

source("global.R")

# =============================================================================
# UI
# =============================================================================
ui <- fluidPage(
  tags$head(
    tags$link(rel = "stylesheet", type = "text/css", href = "style.css"),
    tags$title("RisqBar v5 — Calculateur")
  ),

  # En-tete
  div(class = "header-band",
    div(class = "header-inner",
      h1(class = "app-title", "RisqBar v5"),
      p(class = "app-subtitle",
        "Score preoperatoire de risque de complication grave en chirurgie bariatrique")
    )
  ),

  fluidRow(

    # ── Panneau gauche : saisie ────────────────────────────────────────────
    column(4,
      div(class = "panel-left",

        h4(class = "section-title", "Caracteristiques du patient"),

        # Age
        selectInput("age_cat", "Age a l'intervention",
          choices  = c("<30 ans"=0,"30-40 ans"=1,"40-50 ans"=2,
                       "50-60 ans"=3,">60 ans"=4),
          selected = 2),

        # IMC
        selectInput("bmi_ord", "IMC preoperatoire",
          choices  = c("< 40 kg/m²"=1,"40-50 kg/m²"=2,"> 50 kg/m²"=3),
          selected = 1),

        # Sexe
        selectInput("sexe", "Sexe",
          choices  = c("Femme"=1,"Homme"=0),
          selected = 1),

        hr(),
        h4(class = "section-title", "Type d'intervention"),

        # Type operation
        selectInput("bpg", "Type de chirurgie",
          choices  = c("Sleeve gastrectomie"=0,"Bypass gastrique (BPG)"=1),
          selected = 0),

        # Reprise
        selectInput("reprise", "Type de procedure",
          choices  = c("Intervention primaire"=0,"Reprise chirurgicale"=1),
          selected = 0),

        hr(),
        h4(class = "section-title", "Comorbidites preoperatoires"),

        # Diabete
        selectInput("diab_cat", "Diabete",
          choices  = c("Absent"=0,"Simple (non complique)"=1,"Complique"=2),
          selected = 0),

        # Comorbidites binaires
        selectInput("hta",   "Hypertension arterielle",
                    choices = c("Non"=0,"Oui"=1), selected = 0),
        selectInput("osas",  "Syndrome apnee du sommeil",
                    choices = c("Non"=0,"Oui"=1), selected = 0),
        selectInput("dyslip","Dyslipideamie",
                    choices = c("Non"=0,"Oui"=1), selected = 0),
        selectInput("heart", "Insuffisance cardiaque",
                    choices = c("Non"=0,"Oui"=1), selected = 0),
        selectInput("alcool","Dependance alcool",
                    choices = c("Non"=0,"Oui"=1), selected = 0),
        selectInput("neuro", "Troubles neurologiques",
                    choices = c("Non"=0,"Oui"=1), selected = 0),

        hr(),
        actionButton("calc", "Calculer le risque",
                     class = "btn-calculate", width = "100%")
      )
    ),

    # ── Panneau droit : resultats ──────────────────────────────────────────
    column(8,
      div(class = "panel-right",

        # Resultat principal
        uiOutput("result_box"),

        # Distribution (Plotly = rendu navigateur, rapide)
        plotlyOutput("dist_plot", height = "260px"),

        # Disclaimer
        div(class = "disclaimer",
          tags$b("Note : "),
          "RisqBar est un outil d'aide a la decision clinique developpe a partir ",
          "de donnees nationales PMSI (n = 182 916 patients). Il ne constitue ",
          "pas un diagnostic individuel. La decision clinique reste de la ",
          "responsabilite du chirurgien et du patient."
        ),

        # Reference
        div(class = "reference",
          "Massar I., Debelka A.-E., Katsahian S., Lazzati A. — INRIA HEKA / Hopital Avicenne AP-HP"
        )
      )
    )
  )
)

# =============================================================================
# Server
# =============================================================================
server <- function(input, output, session) {

  risque <- eventReactive(input$calc, {
    p <- predict_risque(
      age_cat  = as.numeric(input$age_cat),
      bmi_ord  = as.numeric(input$bmi_ord),
      diab_cat = as.numeric(input$diab_cat),
      bpg      = as.numeric(input$bpg),
      reprise  = as.numeric(input$reprise),
      sexe     = as.numeric(input$sexe),
      hta      = as.numeric(input$hta),
      osas     = as.numeric(input$osas),
      dyslip   = as.numeric(input$dyslip),
      heart    = as.numeric(input$heart),
      alcool   = as.numeric(input$alcool),
      neuro    = as.numeric(input$neuro)
    )
    list(p = p, grp = groupe_risque(p))
  })

  # ── Boite resultat principal ──────────────────────────────────────────────
  output$result_box <- renderUI({
    req(risque())
    r   <- risque()
    pct <- round(r$p * 100, 1)
    g   <- r$grp
    col <- GRP_COLS[g]
    lbl <- GRP_LABEL[g]
    msg <- GRP_MSG[g]

    # Barre de progression
    bar_pct <- min(pct / 15 * 100, 100)

    div(class = "result-box",
      div(class = "result-pct", style = paste0("color:", col),
          sprintf("%.1f %%", pct)),
      div(class = "result-label",
          "Risque de Clavien-Dindo", tags$b(">= 3b"), "a 90 jours"),

      # Barre
      div(class = "progress-container",
        div(class = "progress-bar-bg",
          div(class = "progress-bar-fill",
              style = sprintf("width: %.0f%%; background-color: %s", bar_pct, col))
        )
      ),

      # Groupe
      div(class = "group-badge",
          style = sprintf("background-color: %s; color: white", col),
          lbl),

      # Message clinique
      p(class = "group-msg", msg)
    )
  })

  # ── Distribution Plotly (courbe KDE pre-calculee, rendu navigateur = rapide) ──
  output$dist_plot <- renderPlotly({
    req(risque())
    r     <- risque()
    p_pct <- r$p * 100
    col   <- GRP_COLS[r$grp]
    x     <- dist_kde$x
    y     <- dist_kde$y

    plot_ly() |>
      # Zones colorees
      add_trace(x = c(0,3,3,0), y = c(0,0,max(y)*1.2,max(y)*1.2),
                type="scatter", mode="none", fill="toself",
                fillcolor="rgba(46,204,113,0.12)", showlegend=FALSE, hoverinfo="none") |>
      add_trace(x = c(3,6,6,3), y = c(0,0,max(y)*1.2,max(y)*1.2),
                type="scatter", mode="none", fill="toself",
                fillcolor="rgba(243,156,18,0.12)", showlegend=FALSE, hoverinfo="none") |>
      add_trace(x = c(6,9,9,6), y = c(0,0,max(y)*1.2,max(y)*1.2),
                type="scatter", mode="none", fill="toself",
                fillcolor="rgba(230,126,34,0.12)", showlegend=FALSE, hoverinfo="none") |>
      add_trace(x = c(9,25,25,9), y = c(0,0,max(y)*1.2,max(y)*1.2),
                type="scatter", mode="none", fill="toself",
                fillcolor="rgba(192,57,43,0.12)", showlegend=FALSE, hoverinfo="none") |>
      # Courbe KDE
      add_trace(x = x, y = y, type="scatter", mode="lines",
                fill="tozeroy", fillcolor="rgba(149,165,166,0.3)",
                line=list(color="rgba(127,140,141,0.8)", width=1.5),
                showlegend=FALSE, hoverinfo="none") |>
      # Lignes seuils
      add_segments(x=3, xend=3, y=0, yend=max(y)*1.1,
                   line=list(dash="dash",color="grey",width=1), showlegend=FALSE) |>
      add_segments(x=6, xend=6, y=0, yend=max(y)*1.1,
                   line=list(dash="dash",color="grey",width=1), showlegend=FALSE) |>
      add_segments(x=9, xend=9, y=0, yend=max(y)*1.1,
                   line=list(dash="dash",color="grey",width=1), showlegend=FALSE) |>
      # Marqueur patient
      add_segments(x=p_pct, xend=p_pct, y=0, yend=max(y)*1.15,
                   line=list(color=col, width=3), showlegend=FALSE) |>
      add_annotations(x=p_pct, y=max(y)*1.15, text=sprintf("<b>%.1f%%</b>", p_pct),
                      showarrow=FALSE, font=list(color=col, size=13),
                      yanchor="bottom") |>
      layout(
        title = list(text="Position dans la cohorte nationale", font=list(size=12)),
        xaxis = list(title="Risque individuel estime (%)", range=c(0,20),
                     ticksuffix="%", showgrid=FALSE),
        yaxis = list(title="", showticklabels=FALSE, showgrid=FALSE),
        margin = list(l=10, r=10, t=35, b=40),
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)"
      ) |>
      config(displayModeBar=FALSE)
  })
}

shinyApp(ui = ui, server = server)
