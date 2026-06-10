# app.R
# Aplicacion Shiny para analisis interactivo de clusters con datasets::USArrests

required_packages <- c("shiny", "ggplot2", "cluster")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Faltan paquetes requeridos. Instale con: install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))",
    call. = FALSE
  )
}

library(shiny)
library(ggplot2)
library(cluster)

# -----------------------------
# Funciones auxiliares
# -----------------------------

scale_or_raw <- function(data, scale_vars = TRUE) {
  x <- as.data.frame(data)
  if (scale_vars) {
    x <- as.data.frame(scale(x))
  }
  x
}

cluster_palette <- function(k) {
  if (exists("hcl.colors", envir = asNamespace("grDevices"))) {
    grDevices::hcl.colors(k, palette = "Dark 3")
  } else {
    grDevices::rainbow(k)
  }
}

make_distance <- function(x, method) {
  x <- as.matrix(x)

  if (method == "euclidean") {
    return(stats::dist(x, method = "euclidean"))
  }

  if (method == "manhattan") {
    return(stats::dist(x, method = "manhattan"))
  }

  cor_method <- switch(
    method,
    pearson = "pearson",
    spearman = "spearman",
    kendall = "kendall",
    eisen = "pearson",
    "pearson"
  )

  r <- suppressWarnings(stats::cor(t(x), method = cor_method, use = "pairwise.complete.obs"))
  r[is.na(r)] <- 0
  r <- pmax(pmin(r, 1), -1)

  # Definiciones usadas en esta app:
  # Pearson/Spearman/Kendall: d(i,j) = 1 - cor(i,j)
  # Eisen: d(i,j) = sqrt(2 * (1 - cor_pearson(i,j)))
  # La segunda es una transformacion usual de correlacion a distancia euclidea
  # entre perfiles estandarizados.
  if (method == "eisen") {
    d <- sqrt(pmax(0, 2 * (1 - r)))
  } else {
    d <- 1 - r
  }

  diag(d) <- 0
  d <- (d + t(d)) / 2
  stats::as.dist(d)
}

pretty_distance_name <- function(method) {
  switch(
    method,
    euclidean = "Euclidea",
    manhattan = "Manhattan",
    pearson = "Pearson: 1 - correlacion de Pearson",
    eisen = "Eisen: sqrt(2 * (1 - correlacion de Pearson))",
    spearman = "Spearman: 1 - correlacion de Spearman",
    kendall = "Kendall: 1 - correlacion de Kendall",
    method
  )
}

suggest_elbow <- function(k_values, y_values) {
  if (length(k_values) < 3 || length(unique(y_values)) < 2) {
    return(k_values[which.min(y_values)])
  }

  x <- (k_values - min(k_values)) / (max(k_values) - min(k_values))
  y <- (y_values - min(y_values)) / (max(y_values) - min(y_values))

  p1 <- c(x[1], y[1])
  p2 <- c(x[length(x)], y[length(y)])
  v <- p2 - p1
  numerator <- abs(v[1] * (p1[2] - y) - (p1[1] - x) * v[2])
  denominator <- sqrt(sum(v^2))
  distances <- numerator / denominator
  k_values[which.max(distances)]
}

compute_cluster_metrics <- function(x, d, max_k, seed) {
  n <- nrow(x)
  max_k <- max(3, min(max_k, n - 1))
  k_values <- 2:max_k

  wss <- numeric(length(k_values))
  silhouette_avg <- numeric(length(k_values))

  for (i in seq_along(k_values)) {
    set.seed(seed)
    km <- stats::kmeans(x, centers = k_values[i], nstart = 25)
    wss[i] <- km$tot.withinss
    silhouette_avg[i] <- mean(cluster::silhouette(km$cluster, d)[, 3])
  }

  set.seed(seed)
  gap <- cluster::clusGap(
    x,
    FUNcluster = function(data, k) {
      km <- stats::kmeans(data, centers = k, nstart = 25)
      list(cluster = km$cluster)
    },
    K.max = max_k,
    B = 50
  )

  gap_values <- gap$Tab[, "gap"]
  gap_se <- gap$Tab[, "SE.sim"]
  gap_k <- cluster::maxSE(gap_values, gap_se, method = "Tibs2001SEmax")

  list(
    plot_data = rbind(
      data.frame(k = k_values, valor = wss, metodo = "Codo / WSS"),
      data.frame(k = k_values, valor = silhouette_avg, metodo = "Silueta promedio"),
      data.frame(k = seq_len(max_k), valor = gap_values, metodo = "Gap statistic")
    ),
    recommendations = data.frame(
      Metodo = c("Codo / WSS", "Silueta promedio", "Gap statistic"),
      `k sugerido` = c(
        suggest_elbow(k_values, wss),
        k_values[which.max(silhouette_avg)],
        gap_k
      ),
      Criterio = c(
        "Mayor curvatura de la serie WSS",
        "Mayor silueta promedio",
        "Regla Tibshirani et al. 1-SE"
      ),
      check.names = FALSE
    )
  )
}

matrix_to_table <- function(m, digits = 3) {
  out <- as.data.frame(round(m, digits))
  out <- cbind(Variable = rownames(out), out)
  rownames(out) <- NULL
  out
}

make_pca_space <- function(x, clusters) {
  pca <- stats::prcomp(x, center = TRUE, scale. = FALSE)
  scores <- as.data.frame(pca$x[, 1:2, drop = FALSE])
  scores$Estado <- rownames(x)
  scores$Cluster <- factor(clusters)

  explained <- summary(pca)$importance[2, 1:2] * 100

  centers <- stats::aggregate(cbind(PC1, PC2) ~ Cluster, data = scores, FUN = mean)

  x_margin <- diff(range(scores$PC1)) * 0.12
  y_margin <- diff(range(scores$PC2)) * 0.12

  grid <- expand.grid(
    PC1 = seq(min(scores$PC1) - x_margin, max(scores$PC1) + x_margin, length.out = 220),
    PC2 = seq(min(scores$PC2) - y_margin, max(scores$PC2) + y_margin, length.out = 220)
  )

  dist_to_centers <- sapply(seq_len(nrow(centers)), function(i) {
    (grid$PC1 - centers$PC1[i])^2 + (grid$PC2 - centers$PC2[i])^2
  })

  grid$Cluster <- centers$Cluster[max.col(-dist_to_centers)]

  list(scores = scores, grid = grid, explained = explained)
}

# -----------------------------
# Interfaz
# -----------------------------

ui <- fluidPage(
  titlePanel("Analisis de clusters con USArrests"),

  sidebarLayout(
    sidebarPanel(
      h4("Configuracion"),
      checkboxInput(
        inputId = "scale_vars",
        label = "Estandarizar variables con z-score",
        value = TRUE
      ),
      selectInput(
        inputId = "dist_method",
        label = "Medida de distancia",
        choices = c(
          "Euclidea" = "euclidean",
          "Manhattan" = "manhattan",
          "Pearson" = "pearson",
          "Eisen" = "eisen",
          "Spearman" = "spearman",
          "Kendall" = "kendall"
        ),
        selected = "euclidean"
      ),
      selectInput(
        inputId = "cluster_method",
        label = "Metodo de clustering",
        choices = c(
          "K-Means" = "kmeans",
          "Aglomerativo jerarquico" = "hclust"
        ),
        selected = "hclust"
      ),
      conditionalPanel(
        condition = "input.cluster_method == 'hclust'",
        selectInput(
          inputId = "linkage",
          label = "Enlace jerarquico",
          choices = c(
            "Complete" = "complete",
            "Average" = "average",
            "Single" = "single",
            "Ward.D2" = "ward.D2"
          ),
          selected = "complete"
        )
      ),
      numericInput(
        inputId = "k_clusters",
        label = "Numero libre de clusters",
        value = 4,
        min = 2,
        max = 10,
        step = 1
      ),
      sliderInput(
        inputId = "max_k",
        label = "Maximo k para metodos de numero optimo",
        min = 3,
        max = 10,
        value = 8,
        step = 1
      ),
      numericInput(
        inputId = "seed",
        label = "Semilla aleatoria",
        value = 123,
        min = 1,
        step = 1
      ),
      width = 3
    ),

    mainPanel(
      tabsetPanel(
        tabPanel(
          "Datos",
          br(),
          p("La aplicacion usa datasets::USArrests, con 50 estados de EE.UU. y cuatro variables: Murder, Assault, UrbanPop y Rape."),
          tableOutput("data_table"),
          h4("Resumen"),
          tableOutput("summary_table")
        ),
        tabPanel(
          "Matrices",
          br(),
          h4("Matriz de correlaciones"),
          plotOutput("cor_heatmap", height = "430px"),
          h4("Matriz de covarianzas"),
          tableOutput("cov_table"),
          h4("Matriz de correlaciones"),
          tableOutput("cor_table")
        ),
        tabPanel(
          "Distancias",
          br(),
          h4("Medida seleccionada"),
          verbatimTextOutput("distance_note"),
          h4("Submatriz de distancias: primeros 10 estados"),
          tableOutput("distance_table")
        ),
        tabPanel(
          "Numero optimo de clusters",
          br(),
          p("Se comparan tres aproximaciones: codo/WSS, silueta promedio y gap statistic."),
          plotOutput("optimal_k_plot", height = "520px"),
          h4("Sugerencias de k"),
          tableOutput("optimal_k_table")
        ),
        tabPanel(
          "Clustering",
          br(),
          h4("Dendograma"),
          plotOutput("dendrogram_plot", height = "520px"),
          h4("Espacio de observaciones y regiones de clusters"),
          plotOutput("cluster_space_plot", height = "560px"),
          h4("Asignacion de estados a clusters"),
          tableOutput("cluster_assignment_table")
        )
      ),
      width = 9
    )
  )
)

# -----------------------------
# Servidor
# -----------------------------

server <- function(input, output, session) {
  raw_data <- reactive({
    datasets::USArrests
  })

  analysis_data <- reactive({
    scale_or_raw(raw_data(), input$scale_vars)
  })

  distance_object <- reactive({
    make_distance(analysis_data(), input$dist_method)
  })

  hierarchical_object <- reactive({
    stats::hclust(distance_object(), method = input$linkage %||% "complete")
  })

  clusters <- reactive({
    x <- analysis_data()
    k <- max(2, min(input$k_clusters, nrow(x) - 1))

    if (input$cluster_method == "kmeans") {
      set.seed(input$seed)
      km <- stats::kmeans(x, centers = k, nstart = 25)
      return(km$cluster)
    }

    stats::cutree(hierarchical_object(), k = k)
  })

  optimal_metrics <- reactive({
    compute_cluster_metrics(
      x = analysis_data(),
      d = distance_object(),
      max_k = input$max_k,
      seed = input$seed
    )
  })

  output$data_table <- renderTable({
    out <- raw_data()
    out <- cbind(Estado = rownames(out), out)
    rownames(out) <- NULL
    out
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$summary_table <- renderTable({
    x <- analysis_data()
    data.frame(
      Variable = names(x),
      Media = round(vapply(x, mean, numeric(1)), 3),
      Desvio = round(vapply(x, stats::sd, numeric(1)), 3),
      Minimo = round(vapply(x, min, numeric(1)), 3),
      Maximo = round(vapply(x, max, numeric(1)), 3),
      row.names = NULL,
      check.names = FALSE
    )
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$cor_heatmap <- renderPlot({
    cormat <- stats::cor(analysis_data())
    cor_long <- as.data.frame(as.table(cormat))
    names(cor_long) <- c("Variable_1", "Variable_2", "Correlacion")

    ggplot(cor_long, aes(x = Variable_1, y = Variable_2, fill = Correlacion)) +
      geom_tile(color = "white") +
      geom_text(aes(label = sprintf("%.2f", Correlacion)), size = 5) +
      scale_fill_gradient2(
        low = "#B2182B",
        mid = "white",
        high = "#2166AC",
        midpoint = 0,
        limits = c(-1, 1)
      ) +
      coord_equal() +
      labs(
        x = NULL,
        y = NULL,
        fill = "Correlacion",
        title = "Heatmap de la matriz de correlaciones"
      ) +
      theme_minimal(base_size = 13) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })

  output$cov_table <- renderTable({
    matrix_to_table(stats::cov(analysis_data()))
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$cor_table <- renderTable({
    matrix_to_table(stats::cor(analysis_data()))
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$distance_note <- renderText({
    paste0(
      "Distancia usada: ", pretty_distance_name(input$dist_method), "\n",
      "Estandarizacion: ", ifelse(input$scale_vars, "SI", "NO"), "\n\n",
      "Nota: K-Means optimiza distancias euclideas en el espacio de variables. ",
      "La distancia seleccionada se usa directamente en el metodo jerarquico y en el calculo de silueta."
    )
  })

  output$distance_table <- renderTable({
    dmat <- as.matrix(distance_object())
    idx <- seq_len(min(10, nrow(dmat)))
    matrix_to_table(dmat[idx, idx, drop = FALSE])
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$optimal_k_plot <- renderPlot({
    df <- optimal_metrics()$plot_data
    ggplot(df, aes(x = k, y = valor)) +
      geom_line() +
      geom_point(size = 2) +
      facet_wrap(~metodo, scales = "free_y", ncol = 1) +
      scale_x_continuous(breaks = sort(unique(df$k))) +
      labs(
        x = "Numero de clusters (k)",
        y = "Valor del criterio",
        title = "Metodos para evaluar el numero optimo de clusters"
      ) +
      theme_minimal(base_size = 13)
  })

  output$optimal_k_table <- renderTable({
    optimal_metrics()$recommendations
  }, striped = TRUE, hover = TRUE, spacing = "s")

  output$dendrogram_plot <- renderPlot({
    x <- analysis_data()
    k <- max(2, min(input$k_clusters, nrow(x) - 1))
    hc <- hierarchical_object()
    cols <- cluster_palette(k)

    plot(
      hc,
      labels = rownames(x),
      main = paste0(
        "Dendograma - ", pretty_distance_name(input$dist_method),
        " / enlace ", input$linkage %||% "complete"
      ),
      xlab = "Estados",
      sub = ""
    )
    stats::rect.hclust(hc, k = k, border = cols)
    legend(
      "topright",
      legend = paste("Grupo", seq_len(k)),
      fill = cols,
      border = NA,
      bty = "n",
      cex = 0.85
    )
  })

  output$cluster_space_plot <- renderPlot({
    x <- analysis_data()
    cl <- clusters()
    pca_space <- make_pca_space(x, cl)
    scores <- pca_space$scores
    grid <- pca_space$grid
    explained <- pca_space$explained
    k <- length(unique(scores$Cluster))
    cols <- cluster_palette(k)
    names(cols) <- sort(unique(scores$Cluster))

    ggplot() +
      geom_raster(data = grid, aes(x = PC1, y = PC2, fill = Cluster), alpha = 0.18) +
      geom_point(data = scores, aes(x = PC1, y = PC2, color = Cluster), size = 3) +
      geom_text(data = scores, aes(x = PC1, y = PC2, label = Estado, color = Cluster), vjust = -0.8, size = 3) +
      scale_fill_manual(values = cols) +
      scale_color_manual(values = cols) +
      labs(
        title = paste0(
          "Regiones de clusters en el plano PCA - ",
          ifelse(input$cluster_method == "kmeans", "K-Means", "Jerarquico aglomerativo")
        ),
        subtitle = "Las regiones se aproximan por cercania al centroide de cada grupo en el plano PCA.",
        x = sprintf("PC1 (%.1f%%)", explained[1]),
        y = sprintf("PC2 (%.1f%%)", explained[2])
      ) +
      theme_minimal(base_size = 13) +
      theme(legend.position = "right")
  })

  output$cluster_assignment_table <- renderTable({
    data.frame(
      Estado = rownames(analysis_data()),
      Cluster = clusters(),
      row.names = NULL
    )[order(clusters(), rownames(analysis_data())), ]
  }, striped = TRUE, hover = TRUE, spacing = "s")
}

# Operador auxiliar para valores nulos.
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

shinyApp(ui = ui, server = server)
