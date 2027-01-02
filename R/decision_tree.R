# Statistical Test Decision Tree (`LSTdecisionTree`).
# Pure 0-input analysis (`input_mode = "none"`) powered by `igraph`
# with native Vega-Lite v6 node+edge+label graph visualization via `jaspGraphsNg`.

# ── Option Schema ────────────────────────────────────────────────────────────

LSTDecisionTreeOptions <- jaspNg::jasp_options(
  n_outcome_variables     = jaspNg::opt_enum(c("nOutcomeOne", "nOutcomeMany"), default = "nOutcomeOne"),
  opt_n_outcome_one       = jaspNg::opt_bool(default = FALSE, alias = "nOutcomeOne"),
  opt_n_outcome_many      = jaspNg::opt_bool(default = FALSE, alias = "nOutcomeMany"),
  type_outcome_variables  = jaspNg::opt_enum(c("typeOutcomeCont", "typeOutcomeCat"), default = "typeOutcomeCont"),
  opt_type_outcome_cont   = jaspNg::opt_bool(default = FALSE, alias = "typeOutcomeCont"),
  opt_type_outcome_cat    = jaspNg::opt_bool(default = FALSE, alias = "typeOutcomeCat"),
  n_predictor             = jaspNg::opt_enum(c("onePredictor", "twoPlusPredictors"), default = "onePredictor"),
  opt_one_predictor       = jaspNg::opt_bool(default = FALSE, alias = "onePredictor"),
  opt_two_plus_predictors = jaspNg::opt_bool(default = FALSE, alias = "twoPlusPredictors"),
  type_predictor          = jaspNg::opt_enum(c("typePredictorCont", "typePredictorCat", "typePredictorBoth"), default = "typePredictorCat"),
  opt_type_predictor_cont = jaspNg::opt_bool(default = FALSE, alias = "typePredictorCont"),
  opt_type_predictor_cat  = jaspNg::opt_bool(default = FALSE, alias = "typePredictorCat"),
  opt_type_predictor_both = jaspNg::opt_bool(default = FALSE, alias = "typePredictorBoth"),
  n_cat_predictor         = jaspNg::opt_enum(c("nCatPredictorTwo", "nCatPredictorTwoPlus"), default = "nCatPredictorTwo"),
  opt_n_cat_two           = jaspNg::opt_bool(default = FALSE, alias = "nCatPredictorTwo"),
  opt_n_cat_two_plus      = jaspNg::opt_bool(default = FALSE, alias = "nCatPredictorTwoPlus"),
  # Classic QML shares name "repCatPredictor" between RadioButtonGroup and its "Same" RadioButton
  rep_cat_predictor       = jaspNg::opt_any(default = "noRepCatPredictor", alias = "repCatPredictor"),
  opt_no_rep_cat          = jaspNg::opt_bool(default = FALSE, alias = "noRepCatPredictor"),
  opt_mixed_rep_cat       = jaspNg::opt_bool(default = FALSE, alias = "mixedRepCatPredictor"),
  parametric_test         = jaspNg::opt_enum(c("parametric", "nonparametric"), default = "parametric"),
  opt_parametric          = jaspNg::opt_bool(default = FALSE, alias = "parametric"),
  opt_nonparametric       = jaspNg::opt_bool(default = FALSE, alias = "nonparametric"),
  display_full_tree       = jaspNg::opt_bool(default = TRUE)
)

# ── Cached igraph Tree Layout Step ───────────────────────────────────────────

.dt_nonparam_map <- c(
  "Pearson correlation or regression"                    = "Bootstrap correlation/regression, Spearman correlation, Kendall's tau",
  "Dependent t-test"                                     = "Bootstrapped t-test or Wilcoxon matched-pairs test",
  "Independent t-test or Point-biserial correlation"     = "Bootstrapped t-test or Mann-Whitney Test",
  "One-way repeated measures ANOVA"                      = "Bootstrapped ANOVA or Friedman's ANOVA",
  "One-way independent ANOVA"                            = "Robust ANOVA or Kruskal-Wallis test",
  "Multiple regression"                                  = "Bootstrapped multiple regression",
  "Factorial repeated measures ANOVA"                    = "Robust factorial repeated measures ANOVA",
  "Independent factorial ANOVA / multiple regression"    = "Robust independent factorial ANOVA / multiple regression",
  "Factorial mixed ANOVA"                                = "Robust factorial mixed ANOVA",
  "Multiple regression / ANCOVA"                         = "Robust ANCOVA / bootstrapped regression"
)

.dt_jasp_location_map <- c(
  "Pearson correlation or regression"                        = "Regression -> Correlation / Linear Regression",
  "Dependent t-test"                                         = "T-Tests -> Paired Samples T-Test",
  "Independent t-test or Point-biserial correlation"         = "T-Tests -> Independent Samples T-Test",
  "One-way repeated measures ANOVA"                          = "ANOVA -> Repeated Measures ANOVA",
  "One-way independent ANOVA"                                = "ANOVA -> ANOVA",
  "Multiple regression"                                      = "Regression -> Linear Regression",
  "Factorial repeated measures ANOVA"                        = "ANOVA -> Repeated Measures ANOVA",
  "Independent factorial ANOVA / multiple regression"        = "ANOVA -> ANOVA / Regression -> Linear Regression",
  "Factorial mixed ANOVA"                                    = "ANOVA -> Repeated Measures ANOVA",
  "Multiple regression / ANCOVA"                             = "ANOVA -> ANCOVA / Regression -> Linear Regression",
  "Logistic regression or biserial/point-biserial correlation" = "Regression -> Logistic Regression",
  "Pearson chi-square or likelihood ratio"                   = "Frequencies -> Contingency Tables",
  "Logistic regression"                                      = "Regression -> Logistic Regression",
  "Loglinear analysis"                                       = "Frequencies -> Log-Linear Regression",
  "MANOVA"                                                   = "ANOVA -> MANOVA",
  "Factorial MANOVA"                                         = "ANOVA -> MANOVA",
  "MANCOVA"                                                  = "ANOVA -> MANOVA"
)

.dt_clean_label <- function(s) {
  trimws(gsub("\\s+", " ", gsub("\\s*\n\\s*", " ", gsub("[[:digit:]]+$", "", s))))
}

.step_decision_tree_layout <- jaspNg::jasp_step(cache = "auto") %jasp% function(version = 1L) {
  # Exact Classic `LSTdecisionTree.R` directed tree topology via `igraph`
  decision_df <- data.frame(
    from = c(
      "One", "One", "Two or more", "Continuous", "Continuous", "Categorical", "Categorical",
      "Continuous2", "Continuous2", "One2", "One2", "Two or more2", "Two or more2", "Two or more2",
      "One3", "One3", "Two or more3", "Two or more3", "Two or more3", "One4",
      "Two or more4", "Two or more4", "Continuous3", "Categorical2", "Categorical2",
      "Continuous4", "Categorical3", "Categorical3", "Categorical3", "Both", "Continuous5",
      "Categorical4", "Continuous6", "Categorical5", "Both2", "Categorical6", "Categorical7",
      "Both3", "NULL", "Two", "Two", "More than two", "More than two", "NULL2", "NULL3",
      "NULL4", "NULL5", "NULL6", "NULL7", "NULL8", "NULL9", "NULL10", "NULL11", "NULL12",
      "NULL13", "NULL14", "NULL15", "Same", "Different", "Same2", "Different2", "NULL16",
      "Same3", "Different3", "Both4", "NULL17", "NULL18", "Different4", "NULL19", "Different5",
      "Different6", "NULL20", "NULL21", "NULL22",
      names(.dt_nonparam_map)
    ),
    to = c(
      "Continuous", "Categorical", "Continuous2", "One2", "Two or more2", "One3", "Two or more3",
      "One4", "Two or more4", "Continuous3", "Categorical2", "Continuous4", "Categorical3", "Both",
      "Continuous5", "Categorical4", "Continuous6", "Categorical5", "Both2", "Categorical6",
      "Categorical7", "Both3", "NULL", "Two", "More than two", "NULL2", "NULL3", "NULL4", "NULL5",
      "NULL6", "NULL7", "NULL8", "NULL9", "NULL10", "NULL11", "NULL12", "NULL13", "NULL14", "NULL15",
      "Same", "Different", "Same2", "Different2", "NULL16", "Same3", "Different3", "Both4", "NULL17",
      "NULL18", "Different4", "NULL19", "Different5", "Different6", "NULL20", "NULL21", "NULL22",
      names(.dt_nonparam_map),
      "Logistic regression or biserial/point-biserial correlation",
      "Pearson chi-square or likelihood ratio",
      "Logistic regression",
      "Loglinear analysis",
      "Logistic regression2",
      "MANOVA",
      "Factorial MANOVA",
      "MANCOVA",
      unname(.dt_nonparam_map)
    ),
    stringsAsFactors = FALSE
  )

  g <- igraph::graph_from_data_frame(decision_df, directed = TRUE)
  coords <- jaspNg::jasp_with_sandbox_guards(igraph::layout_as_tree(g))
  vnames <- igraph::vertex_attr(g, "name")

  nodes_df <- data.frame(
    id    = vnames,
    label = vapply(vnames, .dt_clean_label, character(1L), USE.NAMES = FALSE),
    x     = as.numeric(max(coords[, 2L]) - coords[, 2L]),
    y     = as.numeric(coords[, 1L]),
    stringsAsFactors = FALSE
  )
  nodes_df <- nodes_df[!grepl("^NULL", nodes_df$id), , drop = FALSE]
  rownames(nodes_df) <- NULL

  clean_edges <- decision_df[!(grepl("^NULL", decision_df$from) | grepl("^NULL", decision_df$to)), , drop = FALSE]
  extra_edges <- data.frame(
    from = c(
      "Continuous3", "Continuous4", "Categorical3", "Categorical3", "Categorical3",
      "Both", "Continuous5", "Categorical4", "Continuous6", "Categorical5", "Both2",
      "Categorical6", "Categorical7", "Both3"
    ),
    to = c(
      "Pearson correlation or regression", "Multiple regression", "Same3", "Different3",
      "Both4", "Multiple regression / ANCOVA", "Logistic regression or biserial/point-biserial correlation",
      "Different4", "Logistic regression", "Different5", "Different6", "MANOVA", "Factorial MANOVA", "MANCOVA"
    ),
    stringsAsFactors = FALSE
  )
  edges_pair <- rbind(clean_edges, extra_edges)
  i_from <- match(edges_pair$from, nodes_df$id)
  i_to   <- match(edges_pair$to, nodes_df$id)
  edges_pair$x1 <- nodes_df$x[i_from]
  edges_pair$y1 <- nodes_df$y[i_from]
  edges_pair$x2 <- nodes_df$x[i_to]
  edges_pair$y2 <- nodes_df$y[i_to]

  param_tests_1 <- c(
    names(.dt_nonparam_map),
    "Logistic regression or biserial/point-biserial correlation",
    "Pearson chi-square or likelihood ratio",
    "Logistic regression",
    "Loglinear analysis",
    "Logistic regression2"
  )
  param_tests_2 <- c("MANOVA", "Factorial MANOVA", "MANCOVA")
  p1 <- suppressWarnings(igraph::all_shortest_paths(g, from = "One", to = param_tests_1)$res)
  p2 <- suppressWarnings(igraph::all_shortest_paths(g, from = "Two or more", to = param_tests_2)$res)

  paths <- lapply(c(p1, p2), function(vp) {
    ids <- igraph::as_ids(vp)
    ids <- ids[!grepl("^NULL", ids)]
    n_id <- length(ids)
    param_id <- ids[n_id]
    list(
      node_ids   = ids,
      key        = gsub("[[:digit:]]+$", "", ids[-n_id]),
      parametric = .dt_clean_label(param_id),
      param_id   = param_id
    )
  })

  list(nodes_df = nodes_df, edges_pair = edges_pair, paths = paths)
}

.dt_selected_key <- function(n_out, type_out, n_pred, type_pred, n_cat, rep_cat) {
  parts <- character(0)
  parts[1L] <- if (identical(n_out, "nOutcomeOne")) "One" else "Two or more"
  if (identical(type_out, "typeOutcomeCont")) {
    parts[2L] <- "Continuous"
  } else if (identical(n_out, "nOutcomeOne")) {
    parts[2L] <- "Categorical"
  } else {
    return(NULL)
  }
  parts[3L] <- if (identical(n_pred, "onePredictor")) "One" else "Two or more"
  if (identical(type_pred, "typePredictorCont")) {
    if (!identical(n_out, "nOutcomeOne")) return(NULL)
    parts[4L] <- "Continuous"
  } else if (identical(type_pred, "typePredictorCat")) {
    parts[4L] <- "Categorical"
  } else if (identical(type_pred, "typePredictorBoth")) {
    if (!identical(n_pred, "twoPlusPredictors")) return(NULL)
    parts[4L] <- "Both"
  } else {
    return(NULL)
  }
  if (identical(type_pred, "typePredictorCat") && identical(n_pred, "onePredictor") &&
      identical(n_out, "nOutcomeOne") && identical(type_out, "typeOutcomeCont")) {
    parts <- c(parts, if (identical(n_cat, "nCatPredictorTwo")) "Two" else "More than two")
  }
  if ((identical(type_pred, "typePredictorCat") && identical(n_out, "nOutcomeOne")) ||
      (identical(type_out, "typeOutcomeCat") && identical(type_pred, "typePredictorBoth"))) {
    if (identical(rep_cat, "repCatPredictor")) {
      if (!identical(type_out, "typeOutcomeCont")) return(NULL)
      parts <- c(parts, "Same")
    } else if (identical(rep_cat, "mixedRepCatPredictor")) {
      if (!identical(n_pred, "twoPlusPredictors") || !identical(type_out, "typeOutcomeCont")) return(NULL)
      parts <- c(parts, "Both")
    } else {
      parts <- c(parts, "Different")
    }
  }
  parts
}

.dt_col_cx   <- c("0" = 0.65, "1" = 2.02, "2" = 3.39, "3" = 4.76, "4" = 6.13, "5" = 7.45, "6" = 9.72, "7" = 13.06)
.dt_col_hw   <- c("0" = 0.52, "1" = 0.52, "2" = 0.52, "3" = 0.52, "4" = 0.52, "5" = 0.46, "6" = 1.45, "7" = 1.55)
.dt_col_wrap <- c("0" = 12L,  "1" = 12L,  "2" = 12L,  "3" = 12L,  "4" = 11L,  "5" = 10L,  "6" = 32L,  "7" = 35L)

.dt_wrap_label <- function(text, col_idx) {
  w <- unname(.dt_col_wrap[as.character(as.integer(round(col_idx)))])
  if (is.na(w)) w <- 20L
  if (nchar(text) <= w) return(text)
  spaced <- gsub("([^ ])/([^ ])", "\\1/ \\2", text, perl = TRUE)
  lines <- strwrap(spaced, width = w)
  paste(trimws(gsub("([^ ])/ ([^ ])", "\\1/\\2", lines, perl = TRUE)), collapse = "\n")
}

.dt_build_vl6_tree <- function(layout, active_ids) {
  col_key <- function(v) as.character(as.integer(round(v)))
  map_cx <- function(v) unname(.dt_col_cx[col_key(v)])
  map_hw <- function(v) unname(.dt_col_hw[col_key(v)])

  nodes <- layout$nodes_df
  y_offset <- min(nodes$y)
  box_hh <- 0.42
  chart_w <- 1160L
  chart_h <- 760L
  yp_vec <- nodes$y - y_offset
  y_max_dom <- max(yp_vec) + 0.7
  y_min_dom <- -2.0
  px_per_y <- as.numeric(chart_h) / (y_max_dom - y_min_dom)
  line_h_px <- 10.0
  hdr_line_h_px <- 11.5

  nodes$status  <- ifelse(nodes$id %in% active_ids, "Selected Path", "Other Paths")
  nodes$cx      <- map_cx(nodes$x)
  nodes$hw      <- map_hw(nodes$x)
  nodes$x_lo    <- nodes$cx - nodes$hw
  nodes$x_hi    <- nodes$cx + nodes$hw
  nodes$yp      <- yp_vec
  nodes$y_lo    <- nodes$yp - box_hh
  nodes$y_hi    <- nodes$yp + box_hh
  nodes$wrapped <- mapply(.dt_wrap_label, nodes$label, nodes$x, SIMPLIFY = TRUE, USE.NAMES = FALSE)
  n_lines <- vapply(strsplit(nodes$wrapped, "\n", fixed = TRUE), length, integer(1L))
  nodes$y_text  <- nodes$yp - ((n_lines - 1.0) * 0.5) * (line_h_px / px_per_y)

  edges <- layout$edges_pair
  edges$x1p    <- map_cx(edges$x1) + map_hw(edges$x1)
  edges$x2p    <- map_cx(edges$x2) - map_hw(edges$x2)
  edges$y1p    <- edges$y1 - y_offset
  edges$y2p    <- edges$y2 - y_offset
  edges$status <- ifelse((edges$from %in% active_ids) & (edges$to %in% active_ids), "Selected Path", "Other Paths")

  hdr_y <- -1.25 - 0.5 * (hdr_line_h_px / px_per_y)
  headers_df <- data.frame(
    cx    = unname(.dt_col_cx),
    yp    = rep(hdr_y, 8L),
    label = c(
      "Outcome\nVariables", "Outcome\nType", "Predictor\nVariables", "Predictor\nType",
      "Predictor\nCategories", "Design /\nEntities", "Parametric\nTest", "Non-parametric\nAlternative"
    ),
    stringsAsFactors = FALSE
  )

  x_dom <- jaspGraphsNg::vl_scale(domain = c(0.0, 14.80))
  y_dom <- jaspGraphsNg::vl_scale(domain = c(y_max_dom, y_min_dom))
  status_dom <- c("Selected Path", "Other Paths")
  status_sc <- jaspGraphsNg::jg_discrete_color_scale(status_dom, custom_colors = c("#2CA02C", "#1F77B4"))
  col_leg <- jaspGraphsNg::vl_n(
    "status", title = "Decision Path", sort = status_dom,
    legend = jaspGraphsNg::vl_legend(title = "Decision Path"), scale = status_sc
  )

  l_edges <- jaspGraphsNg::vl_chart(edges) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.6, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x1p", title = "", axis = NULL, scale = x_dom),
      x2    = jaspGraphsNg::vl_field("x2p"),
      y     = jaspGraphsNg::vl_q("y1p", title = "", axis = NULL, scale = y_dom),
      y2    = jaspGraphsNg::vl_field("y2p"),
      color = col_leg
    )

  l_boxes <- jaspGraphsNg::vl_chart(nodes) |>
    jaspGraphsNg::vl_mark_rect(cornerRadius = 4, fillOpacity = 0.18, strokeOpacity = 0.92, strokeWidth = 1.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("x_lo", title = "", axis = NULL, scale = x_dom),
      x2      = jaspGraphsNg::vl_field("x_hi"),
      y       = jaspGraphsNg::vl_q("y_lo", title = "", axis = NULL, scale = y_dom),
      y2      = jaspGraphsNg::vl_field("y_hi"),
      fill    = col_leg,
      stroke  = col_leg,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Step / Test"),
        jaspGraphsNg::vl_tooltip("status:N", title = "Status")
      )
    )

  l_labels <- jaspGraphsNg::vl_chart(nodes) |>
    jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 8.5, lineHeight = line_h_px, lineBreak = "\n", clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("cx", title = "", axis = NULL, scale = x_dom),
      y    = jaspGraphsNg::vl_q("y_text", title = "", axis = NULL, scale = y_dom),
      text = jaspGraphsNg::vl_text("wrapped")
    )

  l_headers <- jaspGraphsNg::vl_chart(headers_df) |>
    jaspGraphsNg::vl_mark_text(align = "center", baseline = "middle", fontSize = 10.0, lineHeight = hdr_line_h_px, fontWeight = "bold", lineBreak = "\n", clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("cx", title = "", axis = NULL, scale = x_dom),
      y    = jaspGraphsNg::vl_q("yp", title = "", axis = NULL, scale = y_dom),
      text = jaspGraphsNg::vl_text("label")
    )

  jaspGraphsNg::vl_layer(list(l_edges, l_boxes, l_labels, l_headers)) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared", fill = "shared", stroke = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared", fill = "shared", stroke = "shared") |>
    jaspGraphsNg::vl_properties(width = chart_w, height = chart_h)
}

# ── Analysis 10: LSTdecisionTree ─────────────────────────────────────────────

#' Statistical Test Decision Tree (NEO R NG).
#' @export
LSTdecisionTree <- jaspNg::jasp_analysis(
  "LSTdecisionTree",
  options    = LSTDecisionTreeOptions,
  input_mode = "none"
) %jasp% function(opts) {
  report <- jaspNg::jasp_report()

  n_out <- .lst_resolve_radio(
    opts$n_outcome_variables, c("nOutcomeOne", "nOutcomeMany"),
    list(nOutcomeOne = opts$opt_n_outcome_one, nOutcomeMany = opts$opt_n_outcome_many), "nOutcomeOne"
  )
  type_out <- .lst_resolve_radio(
    opts$type_outcome_variables, c("typeOutcomeCont", "typeOutcomeCat"),
    list(typeOutcomeCont = opts$opt_type_outcome_cont, typeOutcomeCat = opts$opt_type_outcome_cat), "typeOutcomeCont"
  )
  n_pred <- .lst_resolve_radio(
    opts$n_predictor, c("onePredictor", "twoPlusPredictors"),
    list(onePredictor = opts$opt_one_predictor, twoPlusPredictors = opts$opt_two_plus_predictors), "onePredictor"
  )
  type_pred <- .lst_resolve_radio(
    opts$type_predictor, c("typePredictorCont", "typePredictorCat", "typePredictorBoth"),
    list(
      typePredictorCont = opts$opt_type_predictor_cont,
      typePredictorCat  = opts$opt_type_predictor_cat,
      typePredictorBoth = opts$opt_type_predictor_both
    ),
    "typePredictorCat"
  )
  n_cat <- .lst_resolve_radio(
    opts$n_cat_predictor, c("nCatPredictorTwo", "nCatPredictorTwoPlus"),
    list(nCatPredictorTwo = opts$opt_n_cat_two, nCatPredictorTwoPlus = opts$opt_n_cat_two_plus), "nCatPredictorTwo"
  )
  rep_raw <- opts$rep_cat_predictor
  rep_cat <- if (isTRUE(rep_raw)) {
    "repCatPredictor"
  } else {
    .lst_resolve_radio(
      if (is.character(rep_raw)) rep_raw else NULL,
      c("repCatPredictor", "noRepCatPredictor", "mixedRepCatPredictor"),
      list(noRepCatPredictor = opts$opt_no_rep_cat, mixedRepCatPredictor = opts$opt_mixed_rep_cat),
      "noRepCatPredictor"
    )
  }
  param_choice <- .lst_resolve_radio(
    opts$parametric_test, c("parametric", "nonparametric"),
    list(parametric = opts$opt_parametric, nonparametric = opts$opt_nonparametric), "parametric"
  )

  layout <- .step_decision_tree_layout(1L)
  sel_key <- .dt_selected_key(n_out, type_out, n_pred, type_pred, n_cat, rep_cat)

  matched <- NULL
  if (!is.null(sel_key)) {
    for (p in layout$paths) {
      if (length(p$key) == length(sel_key) && all(p$key == sel_key)) {
        matched <- p
        break
      }
    }
  }

  if (is.null(matched)) {
    report$callout(
      "no_match",
      "Not all required questions answered (or invalid combination of options selected).",
      level = "warning",
      title = "Decision Tree"
    )
    return(report)
  }

  active_ids <- matched$node_ids
  param_test <- matched$parametric
  nonparam_test <- if (param_test %in% names(.dt_nonparam_map)) unname(.dt_nonparam_map[[param_test]]) else NULL
  is_nonparam <- identical(param_choice, "nonparametric")
  chosen <- if (is_nonparam && !is.null(nonparam_test)) nonparam_test else param_test
  if (is_nonparam && !is.null(nonparam_test)) active_ids <- c(active_ids, nonparam_test)
  jasp_loc <- if (param_test %in% names(.dt_jasp_location_map)) unname(.dt_jasp_location_map[[param_test]]) else "JASP"

  report$text(
    "recommended_test",
    sprintf(
      "### Recommended Statistical Test: **%s**\n\n- **Selected Path:** %s\n- **Assumptions:** %s\n- **Where to find in JASP:** %s",
      chosen,
      paste(matched$key, collapse = " \u2192 "),
      if (is_nonparam) "Parametric assumptions not met (non-parametric / robust alternative)" else "Parametric assumptions met",
      jasp_loc
    ),
    title = "Test Choice"
  )

  report$table(
    "decision_summary",
    "Decision Tree Recommendation Summary",
    columns = list(
      jaspNg::jasp_col("path",          "Decision Path",              "string"),
      jaspNg::jasp_col("parametric",    "Parametric Test",            "string"),
      jaspNg::jasp_col("nonparametric", "Non-parametric Alternative", "string"),
      jaspNg::jasp_col("recommended",   "Recommended Choice",         "string"),
      jaspNg::jasp_col("jaspModule",    "JASP Analysis",              "string")
    ),
    rows = list(list(
      path          = paste(matched$key, collapse = " -> "),
      parametric    = param_test,
      nonparametric = nonparam_test %||% "Same as parametric",
      recommended   = chosen,
      jaspModule    = jasp_loc
    ))
  )

  if (isTRUE(opts$display_full_tree)) {
    report$plot("plots/decision_tree", "Statistical Test Decision Tree",
                .dt_build_vl6_tree(layout, active_ids), width = 1160L, height = 760L)
  }

  report
}
