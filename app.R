# Projet TSP en R Shiny
# Une seule fois : install.packages(c("shiny", "leaflet", "readxl", "jsonlite"))
library(shiny)
library(leaflet)
library(readxl)

villes <- data.frame(
  nom = c("Casablanca","Rabat","Meknes","Fes","Oujda","Tanger","Marrakech","Agadir"),
  lat = c(33.5731, 34.0209, 33.8730, 34.0181, 34.6814, 35.7595, 31.6295, 30.4278),
  lon = c(-7.5898, -6.8416, -5.5407, -5.0078, -1.9086, -5.8340, -7.9811, -9.5981))

# ---- Distances (Haversine, en km) ----
matrice <- function(lat, lon) {
  r <- pi / 180
  sapply(seq_along(lat), function(j) {
    h <- sin((lat - lat[j]) * r / 2)^2 +
      cos(lat * r) * cos(lat[j] * r) * sin((lon - lon[j]) * r / 2)^2
    12742 * asin(sqrt(h))
  })
}
total <- function(t, D) sum(D[t + (c(t[-1L], t[1L]) - 1L) * nrow(D)])

# ---- Les 5 algorithmes (un trajet = les numeros des villes) ----
exact <- function(D) {                       # Held-Karp
  n <- nrow(D) - 1
  cout <- matrix(Inf, 2^n - 1, n); avant <- matrix(0L, 2^n - 1, n)
  bits <- 2^(0:(n - 1))
  for (m in 1:(2^n - 1)) {
    dedans <- which(bitwAnd(m, bits) > 0)
    for (j in dedans) {
      reste <- m - bits[j]
      if (reste == 0) { cout[m, j] <- D[1, j + 1]; next }
      k <- setdiff(dedans, j)
      d <- cout[reste, k] + D[k + 1, j + 1]
      cout[m, j] <- min(d); avant[m, j] <- k[which.min(d)]
    }
  }
  m <- 2^n - 1
  j <- which.min(cout[m, ] + D[-1, 1])
  t <- integer(0)
  while (j > 0) { t <- c(j + 1L, t); p <- avant[m, j]; m <- m - bits[j]; j <- p }
  c(1L, t)
}
glouton <- function(D) {                     # plus proche voisin
  t <- 1L; reste <- 2:nrow(D)
  while (length(reste) > 0) {
    s <- reste[which.min(D[t[length(t)], reste])]
    t <- c(t, s); reste <- reste[reste != s]
  }
  t
}
inverser <- function(t, i, j) { t[i:j] <- t[j:i]; t }
deux_opt <- function(D) {
  t <- glouton(D); mieux <- TRUE
  while (mieux) {
    mieux <- FALSE
    for (i in 2:(length(t) - 1)) for (j in (i + 1):length(t)) {
      n <- inverser(t, i, j)
      if (total(n, D) < total(t, D) - 1e-9) { t <- n; mieux <- TRUE }
    }
  }
  t
}
recuit <- function(D) {
  t <- seq_len(nrow(D)); best <- t; temp <- 500
  l <- lbest <- total(t, D)
  for (k in 1:2000) {
    ij <- sample.int(nrow(D) - 1L, 2L) + 1L
    n <- inverser(t, min(ij), max(ij)); ln <- total(n, D)
    if (runif(1) < exp((l - ln) / temp)) { t <- n; l <- ln }
    if (l < lbest) { best <- t; lbest <- l }
    temp <- temp * 0.995
  }
  best
}
genetique <- function(D) {
  n <- nrow(D)
  pop <- replicate(30, c(1L, sample(2:n)), simplify = FALSE)
  notes <- vapply(pop, total, 0, D = D)
  for (g in 1:100) {
    garde <- order(notes)[1:10]
    parents <- pop[garde]
    enfants <- lapply(1:20, function(k) {
      a <- parents[[sample.int(10, 1)]]; b <- parents[[sample.int(10, 1)]]
      debut <- a[1:(sample.int(n - 2, 1) + 1)]
      e <- c(debut, b[!b %in% debut])
      if (runif(1) < 0.3) { ij <- sample.int(n - 1, 2) + 1L; e[ij] <- e[rev(ij)] }
      e
    })
    pop <- c(parents, enfants)
    notes <- c(notes[garde], vapply(enfants, total, 0, D = D))
  }
  pop[[which.min(notes)]]
}
algos <- list("Held-Karp" = exact, "Glouton" = glouton, "2-opt" = deux_opt,
              "Recuit simulé" = recuit, "Génétique" = genetique)

# ---- Interface ----
ui <- fluidPage(
  p("Projet TSP : un livreur visite chaque ville une seule fois puis revient au départ."),
  h3("Mon trajet sur la carte"),
  wellPanel(
    h4("1. Choisissez au moins 3 villes, dans l'ordre de votre trajet"),
    uiOutput("boutons"),
    tags$br(),
    h4("2. Lancez le calcul"),
    actionButton("calculer", "Calculer", class = "btn-success btn-lg"),
    actionButton("tout", "Toutes les villes"),
    actionButton("vider", "Effacer")
  ),
  h4(textOutput("resume")),
  selectInput("voir", "Trajet à dessiner :", c("Mon trajet", names(algos))),
  leafletOutput("carte", height = 520),
  p("Distances à vol d'oiseau."),
  tableOutput("resultats"),
  h4("Distance entre chaque ville"),
  tableOutput("etapes"),
  h3("Comparaison sur plusieurs voyages"),
  radioButtons("jeu", "Données :", c("350 voyages" = "data_tsp_small_350.xlsx",
                                     "3000 voyages" = "data_tsp_large_3000.xlsx"), inline = TRUE),
  p("Le premier calcul des 3000 voyages prend plusieurs minutes. Le résultat est ensuite gardé."),
  actionButton("lancer", "Lancer la comparaison"),
  fluidRow(column(6, plotOutput("taux")), column(6, plotOutput("temps")))
)

server <- function(input, output, session) {
  choix <- reactiveVal(character(0))
  res <- reactiveVal(NULL)                    # résultat affiché
  changer <- function(x) { choix(x); res(NULL) }
  cliquer <- function(v) {
    x <- choix()
    changer(if (v %in% x) setdiff(x, v) else c(x, v))
  }
  lapply(villes$nom, function(v) observeEvent(input[[paste0("v_", v)]], cliquer(v)))
  observeEvent(input$carte_marker_click, cliquer(input$carte_marker_click$id))
  observeEvent(input$tout, changer(villes$nom))
  observeEvent(input$vider, changer(character(0)))

  output$boutons <- renderUI(lapply(villes$nom, function(v) {
    k <- match(v, choix())                    # position dans le trajet
    actionButton(paste0("v_", v), if (is.na(k)) v else paste0(k, ". ", v),
                 class = if (is.na(k)) "btn-default" else "btn-primary",
                 style = "margin: 0 6px 6px 0;")
  }))

  observeEvent(input$calculer, {
    if (length(choix()) < 3) {
      showNotification("Choisissez au moins 3 villes.", type = "warning")
      return()
    }
    v <- villes[match(choix(), villes$nom), ]
    D <- matrice(v$lat, v$lon)
    set.seed(42)
    liste <- c(list("Mon trajet" = seq_len(nrow(v))), lapply(algos, function(f) f(D)))
    res(list(v = v, D = D, liste = liste))
  })

  trajets <- reactive({
    validate(need(!is.null(res()), "Le résultat s'affiche après « Calculer »."))
    res()
  })

  output$resume <- renderText({
    x <- res()
    req(x)
    t <- x$liste[["Held-Karp"]]
    paste0("Meilleur trajet : ", round(total(t, x$D)), " km (",
           paste(x$v$nom[c(t, t[1])], collapse = " → "), "). Votre trajet : ",
           round(total(x$liste[["Mon trajet"]], x$D)), " km.")
  })

  output$carte <- renderLeaflet({
    carte <- leaflet() |> fitBounds(-10.5, 29.5, -1, 36) |>
      addMapPane("dessin", zIndex = 150)
    if (file.exists("carte_maroc.json")) {   # dessin visible sans image satellite
      geo <- jsonlite::fromJSON("carte_maroc.json", simplifyVector = FALSE)
      geo$features <- Filter(function(f) f$properties$maroc, geo$features)
      carte <- addGeoJSON(carte, jsonlite::toJSON(geo, auto_unbox = TRUE), color = "#9fc59a",
                          weight = 1, fillOpacity = 1,
                          options = pathOptions(pane = "dessin"))
    }
    addProviderTiles(carte, "Esri.WorldImagery")
  })

  observe({
    sel <- choix()
    carte <- leafletProxy("carte") |> clearGroup("trajet") |>
      addCircleMarkers(villes$lon, villes$lat, layerId = villes$nom, label = villes$nom,
                       radius = 8, color = ifelse(villes$nom %in% sel, "#0b6e75", "#777777"),
                       fillOpacity = 1, labelOptions = labelOptions(permanent = TRUE))
    x <- trajets()
    t <- x$liste[[input$voir]]
    p <- x$v[c(t, t[1]), ]
    k <- seq_along(t)
    km <- x$D[cbind(t, c(t[-1], t[1]))]
    carte |> addPolylines(p$lon, p$lat, color = "#e8590c", group = "trajet") |>
      addLabelOnlyMarkers((p$lon[k] + p$lon[k + 1]) / 2, (p$lat[k] + p$lat[k + 1]) / 2,
                          label = paste(round(km), "km"), group = "trajet",
                          labelOptions = labelOptions(permanent = TRUE, direction = "center"))
  })
  outputOptions(output, "carte", suspendWhenHidden = FALSE)

  output$resultats <- renderTable({
    x <- trajets()
    d <- sapply(x$liste, total, D = x$D)
    data.frame(Trajet = names(d), "Distance (km)" = round(d),
               "En plus du meilleur (km)" = round(d - d[["Held-Karp"]]), check.names = FALSE)
  })

  output$etapes <- renderTable({
    x <- trajets()
    t <- x$liste[[input$voir]]
    suite <- c(t[-1], t[1])
    data.frame(De = x$v$nom[t], A = x$v$nom[suite],
               "Distance (km)" = round(x$D[cbind(t, suite)]), check.names = FALSE)
  })

  comparaison <- eventReactive(input$lancer, {
    garde <- paste0(input$jeu, ".rds")          # résultat déjà calculé ?
    if (file.exists(garde)) return(readRDS(garde))
    validate(need(file.exists(input$jeu), paste0("Fichier introuvable : ", input$jeu,
                  ". Mettez-le dans le dossier ", getwd())))
    donnees <- read_excel(input$jeu)
    N <- nrow(donnees)
    opt <- temps <- setNames(numeric(length(algos)), names(algos))
    set.seed(42)
    withProgress(message = "Calcul en cours", {
      for (ligne in seq_len(N)) {
        xy <- jsonlite::fromJSON(donnees$coordonnees[ligne])
        D <- matrice(xy[, 1], xy[, 2])
        for (a in names(algos)) {
          debut <- Sys.time()
          t <- algos[[a]](D)
          temps[a] <- temps[a] + as.numeric(difftime(Sys.time(), debut, units = "secs"))
          if (a == "Held-Karp") meilleur <- total(t, D)
          opt[a] <- opt[a] + (total(t, D) - meilleur < 0.01)
        }
        if (ligne %% 10 == 0) incProgress(10 / N, detail = paste(ligne, "/", N))
      }
    })
    res <- list(taux = 100 * opt / N, temps = temps, n = N)
    saveRDS(res, garde)
    res
  })

  barres <- function(x, titre) {
    par(mar = c(4, 8, 3, 1))
    barplot(rev(x), horiz = TRUE, las = 1, col = "#0b6e75", main = titre)
  }
  output$taux <- renderPlot(barres(comparaison()$taux, paste("Meilleur trajet trouvé (%),", comparaison()$n, "voyages")))
  output$temps <- renderPlot(barres(comparaison()$temps, "Temps total (s)"))
}

shinyApp(ui, server)
