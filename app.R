# app.R --------------------------------------------------------------
library(shiny)
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(DT)
library(patchwork)

options(shiny.maxRequestSize = 1024^3)
options(shiny.sanitize.errors = FALSE)

ALLOWED_GROUPBY <- c("GMM","stage","cluster","seurat_clusters","orig.ident",
                     "DevelopmentalStage","DaysPostAmputation","CellCyclePhase")

# ===== ユーティリティ ===========================================================

# ident のセルに限定して gene の発現/メタを抽出
extract_gene_by_ident <- function(object, gene, ident,
                                  gene_layer, pseudotime_col = "Pseudotime",
                                  stage_col = "stage", assay = "RNA",
                                  label = ident, mat_cache = NULL) {
  keep  <- object@meta.data$orig.ident == ident
  cells <- rownames(object@meta.data)[keep]
  stopifnot(length(cells) > 0)
  scores <- object@meta.data[keep, pseudotime_col, drop = TRUE]
  stages <- object@meta.data[keep, stage_col, drop = TRUE]
  
  mat <- if (is.null(mat_cache[[gene_layer]])) {
    GetAssayData(object = object, assay = assay, layer = gene_layer)
  } else mat_cache[[gene_layer]]
  
  if (!gene %in% rownames(mat)) return(NULL)
  gene_vec <- mat[gene, cells, drop = TRUE]
  
  data.frame(
    gene = as.numeric(gene_vec),
    pseudotime = as.numeric(scores),
    stage_raw = stages,
    group = label,
    stringsAsFactors = FALSE
  )
}

# 2種（Xl/Pw）を結合
prepare_two_groups <- function(object, gene,
                               cfg1 = list(ident="STAR_Xor", gene_layer="data.STAR_Xor", label="Xl"),
                               cfg2 = list(ident="STAR_Por", gene_layer="data.STAR_Por", label="Pw"),
                               pseudotime_col="Pseudotime", stage_col="stage", assay="RNA",
                               mat_cache = NULL) {
  d1 <- extract_gene_by_ident(object, gene, cfg1$ident, cfg1$gene_layer,
                              pseudotime_col, stage_col, assay, label = cfg1$label, mat_cache = mat_cache)
  d2 <- extract_gene_by_ident(object, gene, cfg2$ident, cfg2$gene_layer,
                              pseudotime_col, stage_col, assay, label = cfg2$label, mat_cache = mat_cache)
  if (is.null(d1) || is.null(d2)) return(NULL)
  rbind(d1, d2)
}

# 擬時間プロット
plot_gene_over_pseudotime <- function(df, title = NULL, span = 0.9, point_size = 0.6) {
  ggplot(df, aes(x = pseudotime, y = gene, color = group)) +
    geom_point(alpha = 0.6, size = point_size) +
    geom_smooth(se = TRUE, span = span) +
    scale_color_manual(values = c("Xl" = "#669cff", "Pw" = "#ffa500")) +
    labs(x = "Pseudotime", y = "Expression", color = NULL, title = title) +
    theme_minimal()
}

# ステージプロット（連続/離散に自動対応）
plot_gene_over_stage <- function(df, title = NULL, span = 0.9, point_size = 0.6) {
  numeric_stage <- suppressWarnings(as.numeric(as.character(df$stage_raw)))
  df$stage_num <- numeric_stage
  if (all(!is.na(df$stage_num))) {
    ggplot(df, aes(x = stage_num, y = gene, color = group)) +
      geom_point(alpha = 0.6, size = point_size) +
      geom_smooth(se = TRUE, span = span) +
      scale_color_manual(values = c("Xl" = "#669cff", "Pw" = "#ffa500")) +
      scale_x_continuous(name = "Stage", breaks = sort(unique(df$stage_num))) +
      labs(y = "Expression", color = NULL, title = title) +
      theme_minimal()
  } else {
    ggplot(df, aes(x = as.factor(stage_raw), y = gene, color = group, group = group)) +
      stat_summary(fun = mean, geom = "line") +
      stat_summary(fun = mean, geom = "point", size = point_size) +
      stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2) +
      scale_color_manual(values = c("Xl" = "#669cff", "Pw" = "#ffa500")) +
      labs(x = "Stage", y = "Expression", color = NULL, title = title) +
      theme_minimal()
  }
}

# 種依存で layer を切り替えた発現を1本に結合して meta.data に追加
add_species_aware_feature <- function(obj, gene,
                                      layer_xl = "data.STAR_Xor",
                                      layer_pw = "data.STAR_Por",
                                      assay = "RNA",
                                      colname = NULL) {
  if (is.null(colname)) colname <- paste0("expr_", gene)
  md <- obj@meta.data
  stopifnot("orig.ident" %in% colnames(md))
  mx <- GetAssayData(obj, assay = assay, layer = layer_xl)
  mp <- GetAssayData(obj, assay = assay, layer = layer_pw)
  if (!gene %in% rownames(mx)) stop(sprintf("'%s' が layer '%s' に見つかりません。", gene, layer_xl))
  if (!gene %in% rownames(mp)) stop(sprintf("'%s' が layer '%s' に見つかりません。", gene, layer_pw))
  v <- rep(NA_real_, nrow(md)); names(v) <- rownames(md)
  cells_xl <- rownames(md)[md$orig.ident == "STAR_Xor"]
  cells_pw <- rownames(md)[md$orig.ident == "STAR_Por"]
  v[cells_xl] <- as.numeric(mx[gene, cells_xl, drop = TRUE])
  v[cells_pw] <- as.numeric(mp[gene, cells_pw, drop = TRUE])
  obj[[colname]] <- v
  obj
}

# 両 layer に遺伝子行があるかチェック
genes_exist_both <- function(obj, genes, layer_xl="data.STAR_Xor", layer_pw="data.STAR_Por", assay="RNA"){
  mx <- GetAssayData(obj, assay=assay, layer=layer_xl)
  mp <- GetAssayData(obj, assay=assay, layer=layer_pw)
  ok <- (genes %in% rownames(mx)) & (genes %in% rownames(mp))
  list(ok = setNames(ok, genes), missing = genes[!ok])
}

# DotPlot相当：種×group.by ごとの pct/avg を計算（x軸＝遺伝子+種に使う）
species_dot_stats <- function(obj, genes, group.by,
                              layer_xl="data.STAR_Xor", layer_pw="data.STAR_Por",
                              assay="RNA") {
  md <- obj@meta.data
  stopifnot(all(c("orig.ident", group.by) %in% colnames(md)))
  mx <- GetAssayData(obj, assay=assay, layer=layer_xl)
  mp <- GetAssayData(obj, assay=assay, layer=layer_pw)
  ok <- (genes %in% rownames(mx)) & (genes %in% rownames(mp))
  if (!all(ok)) stop(sprintf("layerに無い遺伝子: %s", paste(genes[!ok], collapse=", ")))
  
  cells_xl <- rownames(md)[md$orig.ident == "STAR_Xor"]
  cells_pw <- rownames(md)[md$orig.ident == "STAR_Por"]
  
  agg_one <- function(mat, cells, species_label) {
    g <- md[cells, group.by, drop=TRUE]
    do.call(rbind, lapply(genes, function(gn){
      v <- as.numeric(mat[gn, cells, drop=TRUE])
      res <- tapply(seq_along(v), g, function(idx){
        vv <- v[idx]; n <- length(vv)
        c(pct = if (n==0) 0 else sum(vv>0, na.rm=TRUE)/n,
          avg = if (n==0) NA_real_ else mean(vv, na.rm=TRUE))
      })
      res <- do.call(rbind, res)
      data.frame(gene=gn, group=rownames(res), species=species_label,
                 pct=as.numeric(res[, "pct"]), avg=as.numeric(res[, "avg"]))
    }))
  }
  dfx <- agg_one(mx, cells_xl, "Xl")
  dfp <- agg_one(mp, cells_pw, "Pw")
  d <- rbind(dfx, dfp)
  d$species <- factor(d$species, levels=c("Xl","Pw"))
  d
}

# ===== UI ====================================================================
ui <- fluidPage(
  titlePanel("Xl vs Pw 可視化ツール"),
  sidebarLayout(
    sidebarPanel(width = 3,
                 fileInput("rds", "Seuratオブジェクト(.rds)をアップロード", accept = ".rds"),
                 textInput("path", "ローカル/サーバ上のRDSパス（任意）", value = ""),
                 actionButton("loadBtn", "読み込む"),
                 hr(),
                 selectInput("groupby", "グループ化（Identsに設定）", choices = NULL),
                 checkboxInput("setIdents", "Identsを上で選んだ列に設定する", value = TRUE),
                 selectInput("reduction", "Reduction", choices = c("umap_rpca","umap","tsne","pca"), selected = "umap_rpca"),
                 sliderInput("ptsize", "点サイズ（全図：DotPlot以外）", min = 0, max = 3, value = 0.5, step = 0.1),
                 sliderInput("basesize", "文字サイズ（全図）", min = 10, max = 24, value = 14, step = 1),
                 hr(),
                 textInput("genes", "遺伝子（カンマ区切り）", value = "PRRX1,SOX9,COL2A1"),
                 textInput("feature_gene", "FeaturePlot用の遺伝子（1つ）", value = "PRRX1"),
                 textInput("layer_xl", "Xl layer", value = "data.STAR_Xor"),
                 textInput("layer_pw", "Pw layer", value = "data.STAR_Por"),
                 hr(),
                 numericInput("minpct", "Markers: min.pct", value = 0.1, min = 0, max = 1, step = 0.05),
                 numericInput("lfc", "Markers: logfc.threshold", value = 0.25, min = 0, max = 5, step = 0.05),
                 checkboxInput("onlypos", "Markers: only.pos", value = TRUE),
                 actionButton("runMarkers", "FindAllMarkers 実行")
    ),
    mainPanel(width = 9,
              tabsetPanel(
                tabPanel("UMAP",
                         plotOutput("p_umap_integrated",   height = 420),
                         plotOutput("p_umap_split_species",height = 420)
                ),
                tabPanel("Feature",
                         plotOutput("p_feat_single",         height = 420),
                         plotOutput("p_feat_split_species",  height = 420)
                ),
                tabPanel("Pseudotime",
                         plotOutput("p_pseudo_multi", height = 800)  # 縦大
                ),
                tabPanel("Stage",
                         plotOutput("p_stage_multi",  height = 800)  # 縦大
                ),
                tabPanel("Violin",
                         plotOutput("p_vln_bygroup",  height = 960)  # 2倍
                ),
                tabPanel("DotPlot",
                         plotOutput("p_dot", height = 550)           # Dotサイズはスライダー非適用
                ),
                tabPanel("Markers",
                         tags$small("使い方：左の group.by を Idents として設定 → しきい値を指定 → 「FindAllMarkers 実行」。"),
                         DTOutput("tbl_markers")
                )
              )
    )
  )
)

# ===== Server ================================================================
server <- function(input, output, session) {
  
  obj <- reactiveVal(NULL)
  
  # 読み込み
  observeEvent(input$loadBtn, {
    x <- NULL
    if (!is.null(input$rds)) x <- try(readRDS(input$rds$datapath), silent = TRUE)
    if (is.null(x) || inherits(x, "try-error")) {
      p <- trimws(input$path); if (nzchar(p)) x <- try(readRDS(p), silent = TRUE)
    }
    validate(need(!is.null(x) && inherits(x, "Seurat"), "Seuratオブジェクトを読み込めませんでした"))
    obj(x)
    
    # groupby 候補
    md_cols <- colnames(x@meta.data)
    choices <- unique(c(intersect(ALLOWED_GROUPBY, md_cols), md_cols))
    if (length(choices) == 0) choices <- "orig.ident"
    sel <- if ("GMM" %in% choices) "GMM" else if ("stage" %in% choices) "stage" else choices[1]
    updateSelectInput(session, "groupby", choices = choices, selected = sel)
    
    # reduction 候補（実在のみ）
    red_ok <- intersect(c("umap_rpca","umap","tsne","pca"), Reductions(x))
    if (length(red_ok) == 0) red_ok <- "pca"
    updateSelectInput(session, "reduction", choices = red_ok, selected = red_ok[1])
  })
  
  # Idents 設定を反映したオブジェクト
  current_obj <- reactive({
    x <- obj(); req(x)
    if (isTRUE(input$setIdents) && !is.null(input$groupby) && input$groupby %in% colnames(x@meta.data)) {
      try({ Idents(x) <- x@meta.data[[input$groupby]] }, silent = TRUE)
    }
    x
  })
  
  # 遺伝子リスト
  genes <- reactive({
    g <- trimws(unlist(strsplit(input$genes, ",")))
    unique(g[g != ""])
  })
  
  # 共通テーマ（文字サイズを各図で適用）
  apply_base_theme <- function(p) {
    p + theme(
      text        = element_text(size = input$basesize),
      axis.title  = element_text(size = input$basesize),
      axis.text   = element_text(size = input$basesize * 0.9),
      legend.text = element_text(size = input$basesize * 0.9),
      strip.text  = element_text(size = input$basesize)
    )
  }
  
  # ===== UMAP（統合 / 種別） =====
  output$p_umap_integrated <- renderPlot({
    x <- current_obj(); req(x)
    gb <- input$groupby; req(gb %in% colnames(x@meta.data))
    p <- DimPlot(x, reduction = input$reduction, group.by = gb, label = FALSE, pt.size = input$ptsize) +
      theme_classic(base_size = 12) +
      ggtitle(sprintf("UMAP by %s (integrated)", gb))
    apply_base_theme(p)
  })
  
  output$p_umap_split_species <- renderPlot({
    x <- current_obj(); req(x)
    gb <- input$groupby; req(gb %in% colnames(x@meta.data))
    p <- DimPlot(x, reduction = input$reduction, group.by = gb, split.by = "orig.ident",
                 label = FALSE, pt.size = input$ptsize) +
      theme_classic(base_size = 12) +
      ggtitle(sprintf("UMAP by %s (split by species)", gb))
    apply_base_theme(p)
  })
  
  # ===== Feature（種依存、タイトルなし） =====
  output$p_feat_single <- renderPlot({
    x <- current_obj(); req(x)
    g <- trimws(input$feature_gene); req(nzchar(g))
    ck <- genes_exist_both(x, g, input$layer_xl, input$layer_pw)
    validate(need(all(ck$ok), paste("見つからない遺伝子（layer未検出）:", paste(ck$missing, collapse=", "))))
    x2 <- add_species_aware_feature(x, g, layer_xl = input$layer_xl, layer_pw = input$layer_pw)
    p <- FeaturePlot(x2, features = paste0("expr_", g), reduction = input$reduction,
                     order = TRUE, cols = c("grey90","red"), pt.size = input$ptsize)
    apply_base_theme(p)
  })
  
  output$p_feat_split_species <- renderPlot({
    x <- current_obj(); req(x)
    g <- trimws(input$feature_gene); req(nzchar(g))
    ck <- genes_exist_both(x, g, input$layer_xl, input$layer_pw)
    validate(need(all(ck$ok), paste("見つからない遺伝子（layer未検出）:", paste(ck$missing, collapse=", "))))
    x2 <- add_species_aware_feature(x, g, layer_xl = input$layer_xl, layer_pw = input$layer_pw)
    p <- FeaturePlot(x2, features = paste0("expr_", g), reduction = input$reduction,
                     split.by = "orig.ident", cols = c("grey90","red"), pt.size = input$ptsize)
    apply_base_theme(p)
  })
  
  # ===== Pseudotime / Stage（複数遺伝子、縦大） =====
  output$p_pseudo_multi <- renderPlot({
    x <- current_obj(); req(x); gset <- genes(); req(length(gset) >= 1)
    mat_cache <- list()
    mat_cache[[input$layer_xl]] <- GetAssayData(x, assay = "RNA", layer = input$layer_xl)
    mat_cache[[input$layer_pw]] <- GetAssayData(x, assay = "RNA", layer = input$layer_pw)
    
    plots <- list(); skipped <- character(0)
    for (g in gset) {
      df <- prepare_two_groups(
        x, g,
        cfg1 = list(ident="STAR_Xor", gene_layer=input$layer_xl, label="Xl"),
        cfg2 = list(ident="STAR_Por", gene_layer=input$layer_pw, label="Pw"),
        pseudotime_col="Pseudotime", stage_col="stage", assay="RNA",
        mat_cache = mat_cache
      )
      if (is.null(df)) { skipped <- c(skipped, g); next }
      plots[[g]] <- plot_gene_over_pseudotime(df, title = g, point_size = input$ptsize)
    }
    validate(need(length(plots) > 0, paste("layerに行が見つからない遺伝子:", paste(skipped, collapse=", "))))
    
    plots <- lapply(plots, apply_base_theme)
    wrap_plots(plots, ncol = 2)
  })
  
  
  output$p_stage_multi <- renderPlot({
    x <- current_obj(); req(x); gset <- genes(); req(length(gset) >= 1)
    mat_cache <- list()
    mat_cache[[input$layer_xl]] <- GetAssayData(x, assay = "RNA", layer = input$layer_xl)
    mat_cache[[input$layer_pw]] <- GetAssayData(x, assay = "RNA", layer = input$layer_pw)
    
    plots <- list(); skipped <- character(0)
    for (g in gset) {
      df <- prepare_two_groups(
        x, g,
        cfg1 = list(ident="STAR_Xor", gene_layer=input$layer_xl, label="Xl"),
        cfg2 = list(ident="STAR_Por", gene_layer=input$layer_pw, label="Pw"),
        pseudotime_col="Pseudotime", stage_col="stage", assay="RNA",
        mat_cache = mat_cache
      )
      if (is.null(df)) { skipped <- c(skipped, g); next }
      plots[[g]] <- plot_gene_over_stage(df, title = g, point_size = input$ptsize)
    }
    validate(need(length(plots) > 0, paste("layerに行が見つからない遺伝子:", paste(skipped, collapse=", "))))
    
    plots <- lapply(plots, apply_base_theme)
    wrap_plots(plots, ncol = 2)
  })
  
  # ===== Violin（x軸 = group.by、split = 種）— Dotサイズはスライダー反映、縦960 =====
  output$p_vln_bygroup <- renderPlot({
    x <- current_obj(); req(x); g <- genes(); req(length(g) >= 1)
    gb <- input$groupby; req(gb %in% colnames(x@meta.data))
    p <- VlnPlot(x, features = g, split.by = "orig.ident", group.by = gb,
                 split.plot = TRUE, ncol = 1, pt.size = input$ptsize) +
      theme(legend.position = "none")
    apply_base_theme(p)
  })
  
  # ===== DotPlot（x軸＝遺伝子＋種；下側にラベル）— スライダー非適用 =====
  output$p_dot <- renderPlot({
    x  <- current_obj(); req(x)
    g  <- genes();       req(length(g) >= 1)
    gb <- input$groupby; req(gb %in% colnames(x@meta.data))
    
    df <- try(
      species_dot_stats(
        obj = x, genes = g, group.by = gb,
        layer_xl = input$layer_xl, layer_pw = input$layer_pw, assay = "RNA"
      ),
      silent = TRUE
    )
    validate(need(!inherits(df, "try-error"), as.character(df)))
    
    df$gene_species <- paste0(df$gene, " (", df$species, ")")
    lev <- as.vector(rbind(paste0(g, " (Xl)"), paste0(g, " (Pw)")))  # 遺伝子の順序を維持
    df$gene_species <- factor(df$gene_species, levels = lev)
    
    p <- ggplot(df, aes(x = gene_species, y = group)) +
      geom_point(aes(size = pct, color = avg)) +
      scale_size(range = c(1.5, 8), name = "Pct expressed") +
      scale_color_viridis_c(name = "Average expression", option = "magma") +
      labs(x = NULL, y = gb) +
      theme_minimal(base_size = 12) +
      theme(
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    apply_base_theme(p)
  })
  
  # ===== Markers（group.by を Idents として FindAllMarkers） =====
  markersDf <- eventReactive(input$runMarkers, {
    x <- current_obj(); req(x)
    withProgress(message = "FindAllMarkers 実行中...", value = 0.1, {
      FindAllMarkers(
        object = x,
        only.pos = isTRUE(input$onlypos),
        min.pct = input$minpct,
        logfc.threshold = input$lfc
      ) %>% arrange(desc(avg_log2FC))
    })
  })
  
  output$tbl_markers <- renderDT({
    df <- markersDf(); req(df)
    datatable(df, options = list(pageLength = 15, scrollX = TRUE), rownames = FALSE)
  })
}

shinyApp(ui, server)
