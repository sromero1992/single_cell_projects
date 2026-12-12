# ============================================================================
# TimeSCape v0.2 — Shiny GUI  (Seurat + SingleCellExperiment)
# Run with: shiny::runApp("app.R")
# ============================================================================

library(shiny)
library(bslib)
library(ggplot2)
library(rhandsontable)
library(pheatmap)
library(grid)
library(future)
library(future.apply)

# Source pipeline functions
# Load pipeline functions. In development (running from the TimeSCape_R source dir)
# they are sourced from R/. When the app is launched from the INSTALLED package via
# TimeSCape_GUI(), R/ is absent and the functions are taken from the loaded namespace.
.ts_rfiles <- c("estimate_phaseR.R","run_timescape.R","generate_heatmap.R","plot_gene.R","pathway_circadian.R")
if (all(file.exists(file.path("R", .ts_rfiles)))) {
  for (.f in .ts_rfiles) source(file.path("R", .f))
} else if (requireNamespace("TimeSCapeR", quietly = TRUE)) {
  .ns <- asNamespace("TimeSCapeR")
  for (.fn in c("run_timescape","estimate_phaseR","build_tmeta","generate_heatmap",
                "plot_gene_single",".get_meta",".get_matrix",
                "pull_genesets","phase_bin_analysis","auc_score_cells",
                "pathway_cosinor","plot_pathway_single","write_pathway_results",
                "save_batch_pathway_plots"))
    if (exists(.fn, envir = .ns, inherits = FALSE))
      assign(.fn, get(.fn, envir = .ns), envir = environment())
}

# Allow large .rds uploads through the GUI (default Shiny limit is only 5 MB).
options(shiny.maxRequestSize = 500 * 1024^2)

# ── UI ───────────────────────────────────────────────────────────────────────

ui <- bslib::page_sidebar(
  title = tags$span(
    tags$b("TimeSCape"), " v0.2  –  Circadian Rhythm Detection"
  ),
  theme = bslib::bs_theme(bootswatch = "flatly", base_font = "Helvetica Neue"),

  tags$head(tags$style(HTML("
    .section-header { color: #1a6ebd; font-weight: bold; margin-top: 8px; }
    .status-ok  { color: #27ae60; font-size: 0.85em; }
    .status-err { color: #c0392b; font-size: 0.85em; }
    .status-info{ color: #2980b9; font-size: 0.85em; }
    hr { margin: 6px 0; }
  "))),

  # ── SIDEBAR ───────────────────────────────────────────────────────────────
  sidebar = bslib::sidebar(
    width = 370,
    open  = "desktop",

    # ① LOAD DATA
    p(class="section-header", "① Load Object (.rds)"),
    fileInput("file_seurat", NULL, accept = ".rds",
              buttonLabel = "Browse .rds…", placeholder = "No file selected",
              width = "100%"),
    uiOutput("ui_load_status"),
    div(style="margin-top:4px;",
      textInput("out_dir", "Output folder (result CSVs):", value = "", width = "100%"),
      uiOutput("ui_browse_btn", inline = TRUE),
      helpText(style="font-size:0.75em; color:#555;",
               "Per-cell-type result spreadsheets are written here. Plot images use the Save buttons.")
    ),
    hr(),

    # ② DEFINE ZT METADATA
    p(class="section-header", "② Define ZT Time Metadata"),
    uiOutput("ui_col_selectors"),
    actionButton("btn_build_tmeta", "Build / Preview ZT Table",
                 width = "100%", class = "btn-primary btn-sm"),
    uiOutput("ui_tmeta_status"),
    hr(),

    # ③ ANALYSIS SETTINGS
    p(class="section-header", "③ Analysis Settings"),
    uiOutput("ui_celltype_sel"),
    selectInput("sel_norm", "Normalization:",
                choices = c(
                  "Library size → log1p  (recommended)" = "lib_size",
                  "Pre-normalized slot (NormData / logcounts)" = "logcounts",
                  "None  (raw counts or pre-normalized)"       = "none"
                ),
                selected = "lib_size", width = "100%"),
    helpText(style="font-size:0.78em; color:#555;",
      "lib_size: per-cell CPM×10k + log1p (safe across stages/replicates). ",
      "Pre-normalized: Seurat NormalizeData slot or SCE 'logcounts' assay. ",
      "none: pass counts as-is (use if already normalized externally)."),
    checkboxInput("chk_period12", "Use 12-hr period  (default: 24-hr)", value = FALSE),
    hr(),

    # ④ RUN ANALYSIS
    p(class="section-header", "④ Run Analysis  →  writes ALL + Confident"),
    fluidRow(
      column(6, actionButton("btn_run",     "▶  Run Analysis",  width="100%", class="btn-success btn-sm")),
      column(6, actionButton("btn_run_all", "▶▶  All Types",    width="100%", class="btn-success btn-sm"))
    ),
    uiOutput("ui_run_status"),
    hr(),

    # ⑤ GENERATE HEATMAP
    p(class="section-header", "⑤ Generate Heatmap"),
    checkboxInput("chk_strict_heat", "Show confident genes only  (recommended)", value = TRUE),
    checkboxInput("chk_circ_heat",   "Restrict to core circadian gene set",       value = FALSE),
    textInput("txt_custom_label", "Custom label:", value = "", width = "100%"),
    actionButton("btn_heatmap", "Generate Heatmap", width = "100%", class = "btn-info btn-sm"),
    hr(),

    # ⑥ GENE EXPLORER
    p(class="section-header", "⑥ Gene Explorer"),
    fluidRow(
      column(7, selectInput("sel_batch_type", "Batch plots:",
                            choices = c("Confident genes" = "1",
                                        "Non-confident"   = "2",
                                        "Classical circ." = "3"),
                            width = "100%")),
      column(5, br(), actionButton("btn_batch", "Save (Batch)",
                                   width = "100%", class = "btn-secondary btn-sm"))
    ),
    selectInput("sel_gene", "Single gene:", choices = NULL, width = "100%"),
    uiOutput("ui_gene_group_sel"),
    textInput("txt_gene", "Or type gene name:", value = "", width = "100%"),
    checkboxInput("chk_scdata", "Overlay single-cell data", value = TRUE),
    radioButtons("rad_style", "SC style:",
                 choices = c("Violin" = "violin", "Dots" = "dots"),
                 selected = "dots", inline = TRUE),
    actionButton("btn_plot_gene", "Plot Single Gene",
                 width = "100%", class = "btn-warning btn-sm")
  ),

  # ── MAIN PANEL ────────────────────────────────────────────────────────────
  bslib::navset_card_tab(
    id = "main_tabs",
    full_screen = TRUE,
    bslib::nav_panel(
      "Gene / Heatmap",
      div(class = "d-flex justify-content-end mb-2 gap-1",
          downloadButton("btn_save_png", "PNG", class = "btn-outline-secondary btn-sm"),
          downloadButton("btn_save_pdf", "PDF", class = "btn-outline-secondary btn-sm"),
          downloadButton("btn_save_svg", "SVG", class = "btn-outline-secondary btn-sm")),
      plotOutput("main_plot", height = "560px")
    ),
    bslib::nav_panel(
      "Pathway Rhythm",
      p(class = "section-header",
        "⑦ Pathway Circadian Analysis  (confident genes → enrich → AUCell rhythm)"),
      helpText(style = "font-size:0.78em; color:#555;",
        "Run Analysis on a cell type first. Offline enrichment (clusterProfiler + msigdbr) ",
        "bins that cell type's confident circadian genes by acrophase, then AUCell scores each ",
        "enriched pathway per cell and fits a cosinor — same F-test + correlation as the gene test. ",
        "Needs: msigdbr, clusterProfiler, AUCell, BiocParallel (openxlsx for the xlsx export)."),
      fluidRow(
        column(5, selectInput("pw_collection", "MSigDB collection:",
                 choices = c(
                   "C2 | KEGG (legacy)"         = "C2|CP:KEGG_LEGACY",
                   "C2 | Reactome"              = "C2|CP:REACTOME",
                   "C2 | WikiPathways"          = "C2|CP:WIKIPATHWAYS",
                   "C5 | GO Biological Process" = "C5|GO:BP",
                   "C5 | GO Molecular Function" = "C5|GO:MF",
                   "C5 | GO Cellular Component" = "C5|GO:CC"),
                 selected = "C2|CP:KEGG_LEGACY", width = "100%")),
        column(3, selectInput("pw_species", "Species:",
                 choices = c("Mouse" = "Mus musculus", "Human" = "Homo sapiens"),
                 selected = "Mus musculus", width = "100%")),
        column(2, numericInput("pw_binwidth", "Bin width (h):",
                 value = 2, min = 1, max = 12, step = 1, width = "100%")),
        column(2, selectInput("pw_violin_sel", "Overlay:",
                 choices = c("Violin" = "violin", "Dots" = "dots"),
                 selected = "violin", width = "100%"))
      ),
      fluidRow(
        column(4, actionButton("btn_pw_run", "▶  Run Enrichment + Scoring",
                 width = "100%", class = "btn-success btn-sm")),
        column(8, uiOutput("ui_pw_status"))
      ),
      hr(),
      fluidRow(
        column(8, selectInput("sel_pathway", "Pathway (confident first):",
                 choices = NULL, width = "100%")),
        column(4, br(), actionButton("btn_pw_plot", "Plot Pathway Rhythm",
                 width = "100%", class = "btn-warning btn-sm"))
      ),
      div(class = "d-flex justify-content-end mb-1 gap-1",
          downloadButton("btn_pw_png",  "PNG",            class = "btn-outline-secondary btn-sm"),
          downloadButton("btn_pw_pdf",  "PDF",            class = "btn-outline-secondary btn-sm"),
          downloadButton("btn_pw_xlsx", "Results (xlsx)", class = "btn-outline-secondary btn-sm")),
      plotOutput("pw_plot", height = "470px"),
      hr(),
      p(class = "section-header", "Enriched pathways by ZT phase bin"),
      div(style = "max-height:260px; overflow-y:auto;",
          tableOutput("pw_ora_table"))
    )
  )
)


# ── SERVER ───────────────────────────────────────────────────────────────────

server <- function(input, output, session) {

  rv <- reactiveValues(
    obj              = NULL,   # Seurat or SingleCellExperiment
    obj_type         = NULL,   # "Seurat" or "SCE"
    meta_data        = NULL,   # plain data.frame extracted once on load
    obj_path         = NULL,
    tmeta            = NULL,
    outdir           = getwd(),
    T1               = NULL,
    T2               = NULL,
    all_results      = NULL,
    current_plot     = NULL,
    current_celltype = NULL,
    status_run       = "Not yet run"
  )

  # ── Output folder: keep rv$outdir synced to the text field ──
  observeEvent(input$out_dir, {
    if (!is.null(input$out_dir) && nzchar(input$out_dir)) rv$outdir <- input$out_dir
  })

  # Browse for an output folder. Preferred: an IN-PAGE picker (shinyFiles), which
  # is reliable in a browser. Fallback: a native OS dialog, which can open behind
  # the browser window or fail depending on how R was launched.
  .sf_roots <- function() {
    r <- c(Home = normalizePath("~", mustWork = FALSE), "Working directory" = getwd())
    if (.Platform$OS.type == "windows") {
      drv <- paste0(LETTERS, ":/"); drv <- drv[file.exists(drv)]
      names(drv) <- sub("/$", "", drv); r <- c(r, drv)
    } else r <- c(r, Root = "/")
    r
  }
  have_sf <- requireNamespace("shinyFiles", quietly = TRUE)
  output$ui_browse_btn <- renderUI({
    if (have_sf)
      shinyFiles::shinyDirButton("dir_browse", "Browse\u2026", "Select output folder",
                                 class = "btn-sm btn-outline-secondary")
    else
      actionButton("btn_browse_out", "Browse\u2026 (native)",
                   class = "btn-sm btn-outline-secondary")
  })
  if (have_sf) {
    shinyFiles::shinyDirChoose(input, "dir_browse", roots = .sf_roots(), session = session)
    observeEvent(input$dir_browse, {
      p <- tryCatch(shinyFiles::parseDirPath(.sf_roots(), input$dir_browse),
                    error = function(e) character(0))
      if (length(p) && nzchar(p)) updateTextInput(session, "out_dir", value = as.character(p))
    })
  }
  observeEvent(input$btn_browse_out, {
    start <- if (!is.null(input$out_dir) && nzchar(input$out_dir)) input$out_dir else getwd()
    sel <- tryCatch({
      if (.Platform$OS.type == "windows")
        utils::choose.dir(default = start, caption = "Select TimeSCape output folder")
      else if (requireNamespace("tcltk", quietly = TRUE))
        tcltk::tk_choose.dir(default = start, caption = "Select TimeSCape output folder")
      else NA_character_
    }, error = function(e) NA_character_)
    if (!is.null(sel) && !is.na(sel) && nzchar(sel))
      updateTextInput(session, "out_dir", value = sel)
  })

  # ── ① LOAD OBJECT RDS ─────────────────────────────────────────────────────
  output$ui_load_status <- renderUI({ NULL })

  observeEvent(input$file_seurat, {
    req(input$file_seurat)
    withProgress(message = "Loading object…", value = 0.5, {
      tryCatch({
        obj <- readRDS(input$file_seurat$datapath)

        if (!inherits(obj, c("Seurat", "SingleCellExperiment", "SummarizedExperiment")))
          stop("The .rds file must contain a Seurat or SingleCellExperiment object. Got: ",
               class(obj)[1])

        obj_type <- if (inherits(obj, "Seurat")) "Seurat" else "SCE"

        rv$obj       <- obj
        rv$obj_type  <- obj_type
        rv$meta_data <- .get_meta(obj)
        rv$obj_path  <- input$file_seurat$datapath
        # Write result CSVs to a stable, findable folder next to the app
        # (the uploaded file lives in a temporary Shiny dir, so we do NOT use it).
        rv$outdir    <- file.path(getwd(), "TimeSCape_output",
                                  tools::file_path_sans_ext(input$file_seurat$name))
        dir.create(rv$outdir, showWarnings = FALSE, recursive = TRUE)
        updateTextInput(session, "out_dir", value = rv$outdir)

        ncells    <- ncol(obj)
        ngenes    <- nrow(obj)
        meta_cols <- colnames(rv$meta_data)

        output$ui_load_status <- renderUI(
          tags$p(class = "status-ok",
                 sprintf("✓ Loaded [%s]: %d cells × %d genes | %d metadata columns",
                         obj_type, ncells, ngenes, length(meta_cols)))
        )

        # Set parallel workers (half the cores, min 2)
        nw <- max(2, floor(parallel::detectCores() / 2))
        future::plan(future::multisession, workers = nw)

        # Update normalization selector to suggest pre-norm label based on type
        if (obj_type == "SCE") {
          updateSelectInput(session, "sel_norm",
            choices = c(
              "Library size → log1p  (recommended)"    = "lib_size",
              "logcounts assay (SCE pre-normalized)"   = "logcounts",
              "None  (raw counts or pre-normalized)"   = "none"
            ),
            selected = "lib_size"
          )
        } else {
          updateSelectInput(session, "sel_norm",
            choices = c(
              "Library size → log1p  (recommended)"              = "lib_size",
              "Seurat NormalizedData slot (pre-normalized)"      = "logcounts",
              "None  (raw counts or pre-normalized)"             = "none"
            ),
            selected = "lib_size"
          )
        }

      }, error = function(e) {
        output$ui_load_status <- renderUI(
          tags$p(class = "status-err", paste("✗", e$message))
        )
      })
    })
  })

  # ── ② COLUMN SELECTORS (appear once object is loaded) ─────────────────────
  output$ui_col_selectors <- renderUI({
    req(rv$obj)
    meta_cols <- colnames(rv$meta_data)
    # Guess defaults
    ct_default <- if ("cell_type"    %in% meta_cols) "cell_type"
                  else if ("celltype" %in% meta_cols) "celltype"
                  else meta_cols[1]
    zt_default <- if ("ZT_str"  %in% meta_cols) "ZT_str"
                  else if ("ZT"  %in% meta_cols) "ZT"
                  else if (any(grepl("(?i)^ZT", meta_cols, perl=TRUE)))
                       meta_cols[grepl("(?i)^ZT", meta_cols, perl=TRUE)][1]
                  else meta_cols[1]
    tagList(
      selectInput("sel_celltype_col", "Cell type column:",
                  choices = meta_cols, selected = ct_default, width = "100%"),
      selectInput("sel_zt_col", "ZT time column:",
                  choices = meta_cols, selected = zt_default, width = "100%"),
      selectInput("sel_group_col", "Group by column  (optional):",
                  choices = c("None", meta_cols), selected = "None", width = "100%"),
      helpText(style="font-size:0.78em; color:#555;",
        "Split analysis by a 2nd variable (e.g. cancer stage, replicate, treatment). ",
        "Each cell-type × group pair is analysed independently and saved to its own folder.")
    )
  })

  output$ui_tmeta_status <- renderUI({ NULL })

  # ── Helper: active group column (NULL when "None") ─────────────────────────
  active_group_col <- reactive({
    gc <- input$sel_group_col
    if (is.null(gc) || gc == "None" || !isTruthy(gc)) NULL else gc
  })

  # ── Group value picker in Gene Explorer ───────────────────────────────────
  output$ui_gene_group_sel <- renderUI({
    req(rv$obj)
    gc <- active_group_col()
    if (is.null(gc)) return(NULL)
    grp_vals <- sort(unique(as.character(rv$meta_data[[gc]])))
    selectInput("sel_gene_group",
                paste0(gc, " (group value to plot):"),
                choices = grp_vals, width = "100%")
  })

  # ── Build / Preview ZT table ──────────────────────────────────────────────
  observeEvent(input$btn_build_tmeta, {
    req(rv$obj, input$sel_zt_col)
    tryCatch({
      tmeta <- build_tmeta(rv$obj, input$sel_zt_col)
      rv$tmeta <- tmeta

      showModal(modalDialog(
        title   = "ZT Time Metadata  –  verify & adjust if needed",
        size    = "m",
        p("Numeric ZT hours are auto-parsed from the ZT string column. ",
          "Edit ZT_times if your format differs from 'ZTXX'."),
        rhandsontable::rHandsontableOutput("modal_tmeta_tbl"),
        footer = tagList(
          actionButton("btn_tmeta_save", "✔  Confirm & Close", class = "btn-success"),
          modalButton("Cancel")
        )
      ))
    }, error = function(e) {
      output$ui_tmeta_status <- renderUI(
        tags$p(class = "status-err", paste("✗", e$message))
      )
    })
  })

  output$modal_tmeta_tbl <- rhandsontable::renderRHandsontable({
    req(rv$tmeta)
    rhandsontable::rhandsontable(rv$tmeta, stretchH = "all", rowHeaders = NULL)
  })

  observeEvent(input$btn_tmeta_save, {
    updated <- rhandsontable::hot_to_r(input$modal_tmeta_tbl)
    if (!is.null(updated)) rv$tmeta <- updated
    removeModal()
    n <- nrow(rv$tmeta)
    output$ui_tmeta_status <- renderUI(
      tags$p(class = "status-ok",
             sprintf("✓ Tmeta set: %d time points (%s)", n,
                     paste(rv$tmeta$zt_str, collapse=", ")))
    )
    # Populate cell-type dropdown
    ct_vals <- sort(unique(as.character(rv$meta_data[[input$sel_celltype_col]])))
    updateSelectInput(session, "sel_celltype_run", choices = ct_vals)
  })

  # ── ③ CELL TYPE DROPDOWN ──────────────────────────────────────────────────
  output$ui_celltype_sel <- renderUI({
    selectInput("sel_celltype_run", "Cell Type:",
                choices = if (!is.null(rv$obj))
                  sort(unique(as.character(
                    rv$meta_data[[
                      if (!is.null(input$sel_celltype_col)) input$sel_celltype_col
                      else colnames(rv$meta_data)[1]
                    ]])))
                else "Load data first",
                width = "100%")
  })

  output$ui_run_status <- renderUI({
    tags$p(class = "status-info", rv$status_run)
  })

  # ── ④ RUN ANALYSIS (single cell type) ─────────────────────────────────────
  observeEvent(input$btn_run, {
    req(rv$obj, rv$tmeta, input$sel_celltype_run)
    ct <- input$sel_celltype_run
    rv$status_run <- paste("Running:", ct, "…")
    rv$current_celltype <- ct

    withProgress(message = paste("Analysing", ct, "…"), value = 0, {
      tryCatch({
        gc <- active_group_col()
        res <- run_timescape(
          obj            = rv$obj,
          celltype_col   = input$sel_celltype_col,
          zt_col         = input$sel_zt_col,
          tmeta          = rv$tmeta,
          rm_low_conf    = TRUE,
          period12       = input$chk_period12,
          custom_celltype = ct,
          plot_heat      = FALSE,
          norm_str       = input$sel_norm,
          outdir         = rv$outdir,
          group_col      = gc
        )
        rv$all_results <- res
        matching_key <- names(res)[startsWith(names(res),
                           gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(ct)))))]
        first_key <- if (length(matching_key) > 0) matching_key[1] else ct
        if (!is.null(res[[first_key]])) {
          rv$T1 <- res[[first_key]]$T1
          rv$T2 <- res[[first_key]]$T2
          n_conf <- sum(res[[first_key]]$T1$pvalue < 0.05 &
                        res[[first_key]]$T1$pvalue_corr < 0.05)
          rv$status_run <- sprintf("✓ Done: %d genes tested, %d confident → %s",
                                   nrow(rv$T1), n_conf,
                                   if (!is.null(gc)) paste0(ct, " (all groups)") else ct)
          conf_genes <- rv$T1$Genes[rv$T1$pvalue < 0.05 & rv$T1$pvalue_corr < 0.05]
          all_genes  <- rv$T1$Genes
          updateSelectInput(session, "sel_gene",
                            choices = c(conf_genes, setdiff(all_genes, conf_genes)))
        }
      }, error = function(e) {
        rv$status_run <- paste("✗ Error:", e$message)
      })
    })
  })

  # ── RUN ALL CELL TYPES ─────────────────────────────────────────────────────
  observeEvent(input$btn_run_all, {
    req(rv$obj, rv$tmeta)
    rv$status_run <- "Running all cell types…"
    withProgress(message = "Running all cell types…", value = 0, {
      tryCatch({
        res <- run_timescape(
          obj          = rv$obj,
          celltype_col = input$sel_celltype_col,
          zt_col       = input$sel_zt_col,
          tmeta        = rv$tmeta,
          rm_low_conf  = TRUE,
          period12     = input$chk_period12,
          plot_heat    = TRUE,
          norm_str     = input$sel_norm,
          outdir       = rv$outdir,
          group_col    = active_group_col()
        )
        rv$all_results <- res
        rv$status_run  <- sprintf("✓ All types done (%d combinations)", length(res))
      }, error = function(e) {
        rv$status_run <- paste("✗ Error:", e$message)
      })
    })
  })

  # ── ⑤ GENERATE HEATMAP ────────────────────────────────────────────────────
  observeEvent(input$btn_heatmap, {
    req(rv$T1, rv$current_celltype)
    ct      <- rv$current_celltype
    ct_safe <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(ct))))
    gc      <- active_group_col()
    grp_safe <- if (!is.null(gc) && isTruthy(input$sel_gene_group))
                  gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(input$sel_gene_group))))
                else NULL
    combo_name <- if (!is.null(grp_safe)) paste0(ct_safe, "_", grp_safe) else ct_safe
    ct_outdir  <- file.path(rv$outdir, combo_name)

    tryCatch({
      ph <- generate_heatmap(
        celltype    = combo_name,
        strict      = input$chk_strict_heat,
        custom_name = input$txt_custom_label,
        circ        = input$chk_circ_heat,
        period12    = input$chk_period12,
        outdir      = ct_outdir,
        return_obj  = TRUE
      )
      output$main_plot <- renderPlot({
        grid::grid.newpage()
        grid::grid.draw(ph$gtable)
      }, bg = "white")
      rv$current_plot <- list(type = "heatmap", ph = ph)
    }, error = function(e) {
      showNotification(paste("Heatmap error:", e$message), type = "error", duration = 8)
    })
  })

  # ── ⑥ BATCH GENE PLOTS ────────────────────────────────────────────────────
  observeEvent(input$btn_batch, {
    req(rv$T1, rv$tmeta, rv$current_celltype)
    ct      <- rv$current_celltype
    ct_safe <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(ct))))
    gc      <- active_group_col()
    grp_safe <- if (!is.null(gc) && isTruthy(input$sel_gene_group))
                  gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(input$sel_gene_group))))
                else NULL
    combo_name <- if (!is.null(grp_safe)) paste0(ct_safe, "_", grp_safe) else ct_safe
    ct_outdir  <- file.path(rv$outdir, combo_name)
    withProgress(message = "Saving batch plots…", value = 0, {
      tryCatch({
        save_batch_plots(
          tmeta      = rv$tmeta,
          cust_cells = combo_name,
          plot_type  = as.integer(input$sel_batch_type),
          period12   = input$chk_period12,
          outdir     = ct_outdir
        )
        showNotification("Batch plots saved!", type = "message")
      }, error = function(e) {
        showNotification(paste("Batch error:", e$message), type = "error", duration = 8)
      })
    })
  })

  # ── PLOT SINGLE GENE ──────────────────────────────────────────────────────
  observeEvent(input$btn_plot_gene, {
    req(rv$T1, rv$tmeta, rv$current_celltype)

    gene <- if (nchar(trimws(input$txt_gene)) > 0) trimws(input$txt_gene)
            else input$sel_gene
    if (is.null(gene) || gene == "") {
      showNotification("Select or type a gene name.", type = "warning"); return()
    }

    ct      <- rv$current_celltype
    ct_safe <- gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(ct))))
    gc      <- active_group_col()
    grp_safe <- if (!is.null(gc) && isTruthy(input$sel_gene_group))
                  gsub("^_|_$", "", gsub("_+", "_", gsub("[^[:alnum:]_]", "_", trimws(input$sel_gene_group))))
                else NULL
    combo_name <- if (!is.null(grp_safe)) paste0(ct_safe, "_", grp_safe) else ct_safe
    ct_outdir  <- file.path(rv$outdir, combo_name)

    tryCatch({
      p <- plot_gene_single(
        tmeta         = rv$tmeta,
        cust_cells    = combo_name,
        period12      = input$chk_period12,
        cust_gene     = gene,
        print_scdata  = input$chk_scdata,
        sce           = if (input$chk_scdata) rv$obj else NULL,
        celltype_col  = input$sel_celltype_col,
        zt_col        = input$sel_zt_col,
        use_violin    = (input$rad_style == "violin"),
        outdir        = ct_outdir
      )
      output$main_plot <- renderPlot({ print(p) }, bg = "white")
      rv$current_plot  <- list(type = "ggplot", p = p)
    }, error = function(e) {
      showNotification(paste("Plot error:", e$message), type = "error", duration = 8)
    })
  })

  # ── SAVE FIGURE DOWNLOADS ─────────────────────────────────────────────────
  # ── ⑦ PATHWAY CIRCADIAN ANALYSIS ───────────────────
  .pw_parse_coll <- function(x) {
    parts <- strsplit(x, "|", fixed = TRUE)[[1]]
    list(collection  = trimws(parts[1]),
         subcategory = if (length(parts) > 1) trimws(parts[2]) else "")
  }

  output$ui_pw_status <- renderUI({
    tags$p(class = "status-info",
           "Run Analysis on a cell type, then Run Enrichment + Scoring.")
  })

  observeEvent(input$btn_pw_run, {
    req(rv$T1, rv$tmeta, rv$current_celltype, rv$obj, rv$meta_data)
    for (pkg in c("msigdbr", "clusterProfiler", "AUCell", "BiocParallel")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        output$ui_pw_status <- renderUI(tags$p(class = "status-err",
          sprintf("✗ Package '%s' not installed. msigdbr/openxlsx from CRAN; clusterProfiler/AUCell/BiocParallel from Bioconductor.", pkg)))
        return()
      }
    }
    cc <- .pw_parse_coll(input$pw_collection)
    withProgress(message = "Pathway enrichment + AUCell scoring…", value = 0, {
      tryCatch({
        incProgress(0.05, detail = "Pulling gene sets…")
        genesets <- pull_genesets(collection  = cc$collection,
                                  subcategory = cc$subcategory,
                                  species     = input$pw_species)

        incProgress(0.15, detail = "Enriching ZT phase bins…")
        conf_mask <- rv$T1$pvalue < 0.05 & rv$T1$pvalue_corr < 0.05
        conf_mask[is.na(conf_mask)] <- FALSE
        if (sum(conf_mask) < 5)
          stop("Fewer than 5 confident circadian genes in this cell type — enrichment needs more.")
        pba <- phase_bin_analysis(rv$T1, conf_mask, genesets,
                                  bin_width = input$pw_binwidth)
        if (length(pba$phase_gs) == 0)
          stop("No pathways passed enrichment in any ZT bin. Try a wider bin width or another collection.")

        incProgress(0.30, detail = sprintf("AUCell scoring %d pathways…",
                                            length(pba$phase_gs)))
        auc_mat <- auc_score_cells(rv$obj, pba$phase_gs)

        incProgress(0.35, detail = "Cosinor on pathway activity…")
        pcos <- pathway_cosinor(auc_mat      = auc_mat,
                                meta         = rv$meta_data,
                                celltype_col = input$sel_celltype_col,
                                zt_col       = input$sel_zt_col,
                                tmeta        = rv$tmeta,
                                target_ct    = rv$current_celltype,
                                period12     = input$chk_period12)

        rv$pw_auc_mat <- auc_mat
        rv$pw_results <- pcos
        rv$pw_ora_tab <- if (length(pba$ora_results))
                           do.call(rbind, pba$ora_results) else NULL

        st     <- pcos$stats
        conf_p <- st$Pathway[st$pvalue < 0.05 & st$pvalue_corr < 0.05]
        rest_p <- setdiff(st$Pathway, conf_p)
        updateSelectInput(session, "sel_pathway", choices = c(conf_p, rest_p))

        output$ui_pw_status <- renderUI(tags$p(class = "status-ok",
          sprintf("✓ %d pathways scored, %d confident rhythmic (p<0.05 both). Pick one and Plot.",
                  nrow(st), length(conf_p))))
      }, error = function(e) {
        output$ui_pw_status <- renderUI(tags$p(class = "status-err",
                                               paste("✗", e$message)))
      })
    })
  })

  output$pw_ora_table <- renderTable({
    req(rv$pw_ora_tab)
    df   <- rv$pw_ora_tab
    keep <- intersect(c("Bin","Pathway","pvalue","p_adj","Overlap","RichFactor"),
                      colnames(df))
    head(df[, keep, drop = FALSE], 80)
  }, striped = TRUE, hover = TRUE, digits = 4, width = "100%")

  observeEvent(input$btn_pw_plot, {
    req(rv$pw_auc_mat, rv$pw_results, input$sel_pathway, rv$current_celltype)
    tryCatch({
      p <- plot_pathway_single(auc_mat        = rv$pw_auc_mat,
                               path_results   = rv$pw_results,
                               meta           = rv$meta_data,
                               celltype_col   = input$sel_celltype_col,
                               zt_col         = input$sel_zt_col,
                               tmeta          = rv$tmeta,
                               target_ct      = rv$current_celltype,
                               target_pathway = input$sel_pathway,
                               period12       = input$chk_period12,
                               use_violin     = (input$pw_violin_sel == "violin"))
      output$pw_plot     <- renderPlot({ print(p) }, bg = "white")
      rv$pw_current_plot <- p
    }, error = function(e) {
      showNotification(paste("Pathway plot error:", e$message),
                       type = "error", duration = 8)
    })
  })

  output$pw_plot <- renderPlot({
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "Run Enrichment + Scoring, pick a pathway, then Plot Pathway Rhythm.",
                        size = 4.2, colour = "#777777") +
      ggplot2::theme_void() +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  }, bg = "white")

  output$btn_pw_png <- downloadHandler(
    filename = function() paste0("TimeSCape_pathway_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content  = function(file) {
      req(rv$pw_current_plot)
      ggplot2::ggsave(file, rv$pw_current_plot, width = 10, height = 6.5,
                      dpi = 300, device = "png", bg = "white")
    })
  output$btn_pw_pdf <- downloadHandler(
    filename = function() paste0("TimeSCape_pathway_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf"),
    content  = function(file) {
      req(rv$pw_current_plot)
      ggplot2::ggsave(file, rv$pw_current_plot, width = 10, height = 6.5,
                      device = "pdf", bg = "white")
    })
  output$btn_pw_xlsx <- downloadHandler(
    filename = function() paste0("TimeSCape_pathways_",
                                 gsub("[^A-Za-z0-9]+", "_", rv$current_celltype), ".xlsx"),
    content  = function(file) {
      req(rv$pw_results)
      if (!requireNamespace("openxlsx", quietly = TRUE)) {
        showNotification("Install openxlsx for xlsx export.", type = "error"); return()
      }
      write_pathway_results(rv$pw_results, file, celltype = rv$current_celltype)
    })

  make_download <- function(fmt) {
    downloadHandler(
      filename = function() paste0("TimeSCape_", format(Sys.time(),"%Y%m%d_%H%M%S"), ".", fmt),
      content  = function(file) {
        req(rv$current_plot)
        cp <- rv$current_plot
        if (cp$type == "ggplot") {
          ggplot2::ggsave(file, cp$p, width=10, height=6.5, dpi=200,
                          device=fmt, bg="white")
        } else {
          if (fmt == "pdf") {
            pdf(file, width=10, height=8, bg="white")
          } else if (fmt == "svg") {
            svg(file, width=10, height=8, bg="white")
          } else {
            png(file, width=1600, height=1300, res=160, bg="white")
          }
          grid::grid.newpage(); grid::grid.draw(cp$ph$gtable)
          dev.off()
        }
      }
    )
  }
  output$btn_save_png <- make_download("png")
  output$btn_save_pdf <- make_download("pdf")
  output$btn_save_svg <- make_download("svg")

  # ── WELCOME PLOT ──────────────────────────────────────────────────────────
  output$main_plot <- renderPlot({
    ggplot2::ggplot() +
      ggplot2::annotate("text", x=0.5, y=0.55,
                        label="TimeSCape v0.2",
                        size=9, fontface="bold", colour="#1a6ebd") +
      ggplot2::annotate("text", x=0.5, y=0.42,
                        label="Load a Seurat or SingleCellExperiment .rds  →  pick metadata columns  →  run analysis",
                        size=4.2, colour="#555555") +
      ggplot2::theme_void() +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill="white", colour=NA))
  }, bg = "white")
}

shinyApp(ui, server)
