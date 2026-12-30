# Statistical Test Decision Tree (`LSTdecisionTree`).
# Pure 0-input analysis (`input_mode = "none"`) powered by `igraph` + `tidyr`
# with native Vega-Lite v6 node+edge+box+label graph visualization via `jaspGraphsNg`.

# ── Option Schema ────────────────────────────────────────────────────────────

LSTDecisionTreeOptions <- jaspNg::jasp_options(
  n_outcome_variables    = jaspNg::opt_enum(c("nOutcomeOne", "nOutcomeMany"), default = "nOutcomeOne"),
  opt_n_outcome_one      = jaspNg::opt_bool(default = FALSE, alias = "nOutcomeOne"),
  opt_n_outcome_many     = jaspNg::opt_bool(default = FALSE, alias = "nOutcomeMany"),
  type_outcome_variables = jaspNg::opt_enum(c("typeOutcomeCont", "typeOutcomeCat"), default = "typeOutcomeCont"),
  opt_type_outcome_cont  = jaspNg::opt_bool(default = FALSE, alias = "typeOutcomeCont"),
  opt_type_outcome_cat   = jaspNg::opt_bool(default = FALSE, alias = "typeOutcomeCat"),
  n_predictor            = jaspNg::opt_enum(c("onePredictor", "twoPlusPredictors"), default = "onePredictor"),
  opt_one_predictor      = jaspNg::opt_bool(default = FALSE, alias = "onePredictor"),
  opt_two_plus_predictors = jaspNg::opt_bool(default = FALSE, alias = "twoPlusPredictors"),
  type_predictor         = jaspNg::opt_enum(c("typePredictorCont", "typePredictorCat", "typePredictorBoth"), default = "typePredictorCat"),
  opt_type_predictor_cont = jaspNg::opt_bool(default = FALSE, alias = "typePredictorCont"),
  opt_type_predictor_cat = jaspNg::opt_bool(default = FALSE, alias = "typePredictorCat"),
  opt_type_predictor_both = jaspNg::opt_bool(default = FALSE, alias = "typePredictorBoth"),
  n_cat_predictor        = jaspNg::opt_enum(c("nCatPredictorTwo", "nCatPredictorTwoPlus"), default = "nCatPredictorTwo"),
  opt_n_cat_two          = jaspNg::opt_bool(default = FALSE, alias = "nCatPredictorTwo"),
  opt_n_cat_two_plus     = jaspNg::opt_bool(default = FALSE, alias = "nCatPredictorTwoPlus"),
  # Note: in Classic QML, RadioButtonGroup and its "Same" RadioButton both have name "repCatPredictor"
  rep_cat_predictor      = jaspNg::opt_any(default = "noRepCatPredictor", alias = "repCatPredictor"),
  opt_no_rep_cat         = jaspNg::opt_bool(default = FALSE, alias = "noRepCatPredictor"),
  opt_mixed_rep_cat      = jaspNg::opt_bool(default = FALSE, alias = "mixedRepCatPredictor"),
  parametric_test        = jaspNg::opt_enum(c("parametric", "nonparametric"), default = "parametric"),
  opt_parametric         = jaspNg::opt_bool(default = FALSE, alias = "parametric"),
  opt_nonparametric      = jaspNg::opt_bool(default = FALSE, alias = "nonparametric"),
  display_full_tree      = jaspNg::opt_bool(default = TRUE)
)

# ── Cached igraph + tidyr Tree Layout Step ───────────────────────────────────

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
  s <- gsub("[[:digit:]]+$", "", s)
  s <- gsub("\\s*\n\\s*", " ", s)
  s <- gsub("\\s+", " ", s)
  trimws(s)
}

.step_decision_tree_layout <- jaspNg::jasp_step(cache = "auto") %jasp% function(version = 1L) {
  # Exact Classic `LSTdecisionTree.R` directed tree topology via `igraph` + `tidyr`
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
      "Pearson correlation or regression",
      "Dependent t-test",
      "Independent t-test or Point-biserial correlation",
      "One-way repeated measures ANOVA",
      "One-way independent ANOVA",
      "Multiple regression",
      "Factorial repeated measures ANOVA",
      "Independent factorial ANOVA / multiple regression",
      "Factorial mixed ANOVA",
      "Multiple regression / ANCOVA"
    ),
    to = c(
      "Continuous", "Categorical", "Continuous2", "One2", "Two or more2", "One3", "Two or more3",
      "One4", "Two or more4", "Continuous3", "Categorical2", "Continuous4", "Categorical3", "Both",
      "Continuous5", "Categorical4", "Continuous6", "Categorical5", "Both2", "Categorical6",
      "Categorical7", "Both3", "NULL", "Two", "More than two", "NULL2", "NULL3", "NULL4", "NULL5",
      "NULL6", "NULL7", "NULL8", "NULL9", "NULL10", "NULL11", "NULL12", "NULL13", "NULL14", "NULL15",
      "Same", "Different", "Same2", "Different2", "NULL16", "Same3", "Different3", "Both4", "NULL17",
      "NULL18", "Different4", "NULL19", "Different5", "Different6", "NULL20", "NULL21", "NULL22",
      "Pearson correlation or regression",
      "Dependent t-test",
      "Independent t-test or Point-biserial correlation",
      "One-way repeated measures ANOVA",
      "One-way independent ANOVA",
      "Multiple regression",
      "Factorial repeated measures ANOVA",
      "Independent factorial ANOVA / multiple regression",
      "Factorial mixed ANOVA",
      "Multiple regression / ANCOVA",
      "Logistic regression or biserial/point-biserial correlation",
      "Pearson chi-square or likelihood ratio",
      "Logistic regression",
      "Loglinear analysis",
      "Logistic regression2",
      "MANOVA",
      "Factorial MANOVA",
      "MANCOVA",
      "Bootstrap correlation/regression, Spearman correlation, Kendall's tau",
      "Bootstrapped t-test or Wilcoxon matched-pairs test",
      "Bootstrapped t-test or Mann-Whitney Test",
      "Bootstrapped ANOVA or Friedman's ANOVA",
      "Robust ANOVA or Kruskal-Wallis test",
      "Bootstrapped multiple regression",
      "Robust factorial repeated measures ANOVA",
      "Robust independent factorial ANOVA / multiple regression",
      "Robust factorial mixed ANOVA",
      "Robust ANCOVA / bootstrapped regression"
    ),
    stringsAsFactors = FALSE
  )

  g <- igraph::graph_from_data_frame(decision_df, directed = TRUE)
  coords <- .lst_with_null_device(igraph::layout_as_tree(g))
  vnames <- igraph::vertex_attr(g, "name")

  # Convert tree depth so Q1 is on the LEFT (x = 0) and non-parametric tests on the RIGHT (x = 7)
  max_depth <- max(coords[, 2L])
  x_left_to_right <- max_depth - coords[, 2L]
  y_pos <- coords[, 1L]

  nodes_df <- data.frame(
    id    = vnames,
    label = vapply(vnames, .dt_clean_label, character(1L), USE.NAMES = FALSE),
    x     = as.numeric(x_left_to_right),
    y     = as.numeric(y_pos),
    stringsAsFactors = FALSE
  )

  # Remove spacer NULL nodes and add direct skip-level edges (exact Classic logic)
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
  edges_pair$eid <- seq_len(nrow(edges_pair))

  # Use tidyr::pivot_longer to build edge endpoints table (matching Classic engine)
  edges_long <- as.data.frame(
    tidyr::pivot_longer(edges_pair, cols = c("from", "to"), names_to = "endpoint", values_to = "node_id")
  )
  idx_match <- match(edges_long$node_id, nodes_df$id)
  edges_long$x <- nodes_df$x[idx_match]
  edges_long$y <- nodes_df$y[idx_match]

  # Extract all 18 shortest paths to parametric tests using igraph::all_shortest_paths()
  param_tests_1 <- c(
    "Pearson correlation or regression",
    "Dependent t-test",
    "Independent t-test or Point-biserial correlation",
    "One-way repeated measures ANOVA",
    "One-way independent ANOVA",
    "Multiple regression",
    "Factorial repeated measures ANOVA",
    "Independent factorial ANOVA / multiple regression",
    "Factorial mixed ANOVA",
    "Multiple regression / ANCOVA",
    "Logistic regression or biserial/point-biserial correlation",
    "Pearson chi-square or likelihood ratio",
    "Logistic regression",
    "Loglinear analysis",
    "Logistic regression2"
  )
  param_tests_2 <- c("MANOVA", "Factorial MANOVA", "MANCOVA")

  p1 <- suppressWarnings(igraph::all_shortest_paths(g, from = "One", to = param_tests_1)$res)
  p2 <- suppressWarnings(igraph::all_shortest_paths(g, from = "Two or more", to = param_tests_2)$res)
  all_paths_raw <- c(p1, p2)

  paths <- lapply(all_paths_raw, function(vp) {
    ids <- igraph::as_ids(vp)
    ids <- ids[!grepl("^NULL", ids)]
    key_ids <- utils::head(ids, -1L)
    key_clean <- gsub("[[:digit:]]+$", "", key_ids)
    param_id <- utils::tail(ids, 1L)
    param_clean <- .dt_clean_label(param_id)
    list(
      node_ids    = ids,
      key         = key_clean,
      parametric  = param_clean,
      param_id    = param_id
    )
  })

  list(
    nodes_df   = nodes_df,
    edges_pair = edges_pair,
    edges_long = edges_long,
    paths      = paths
  )
}

.dt_selected_key <- function(n_out, type_out, n_pred, type_pred, n_cat, rep_cat) {
  parts <- character(0)
  # Q1
  parts[1L] <- if (identical(n_out, "nOutcomeOne")) "One" else "Two or more"
  # Q2
  if (identical(type_out, "typeOutcomeCont")) {
    parts[2L] <- "Continuous"
  } else if (identical(n_out, "nOutcomeOne")) {
    parts[2L] <- "Categorical"
  } else {
    return(NULL)
  }
  # Q3
  parts[3L] <- if (identical(n_pred, "onePredictor")) "One" else "Two or more"
  # Q4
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
  # Q5 (only 1 continuous outcome + 1 categorical predictor)
  if (identical(type_pred, "typePredictorCat") && identical(n_pred, "onePredictor") &&
      identical(n_out, "nOutcomeOne") && identical(type_out, "typeOutcomeCont")) {
    parts <- c(parts, if (identical(n_cat, "nCatPredictorTwo")) "Two" else "More than two")
  }
  # Q6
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

.dt_short_label <- function(s) {
  # Compact readable node labels for the horizontal Vega-Lite diagram (full text in tooltip)
  if (nchar(s) <= 28L) return(s)
  paste0(substr(s, 1L, 26L), "\u2026")
}

.dt_build_vl6_tree <- function(layout, active_ids) {
  nodes <- layout$nodes_df
  nodes$status <- ifelse(nodes$id %in% active_ids, "Selected Path", "Other Paths")
  nodes$short_label <- vapply(nodes$label, .dt_short_label, character(1L), USE.NAMES = FALSE)

  # Stretch x coordinates cleanly so test columns have extra horizontal room
  x_map <- c("0" = 0.0, "1" = 1.0, "2" = 2.0, "3" = 3.0, "4" = 4.0, "5" = 5.0, "6" = 6.2, "7" = 8.1)
  nodes$xp <- unname(x_map[as.character(as.integer(round(nodes$x)))])
  nodes$yp <- nodes$y

  edges <- layout$edges_long
  edges$xp <- unname(x_map[as.character(as.integer(round(edges$x)))])
  edges$yp <- edges$y
  # Mark an edge as selected iff BOTH endpoints are in active_ids
  pair_active <- (layout$edges_pair$from %in% active_ids) & (layout$edges_pair$to %in% active_ids)
  edges$status <- ifelse(pair_active[edges$eid], "Selected Path", "Other Paths")

  headers_df <- data.frame(
    xp    = c(0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.2, 8.1),
    yp    = rep(min(nodes$yp) - 1.4, 8L),
    label = c(
      "Outcome N", "Outcome Type", "Predictors N", "Predictor Type",
      "Categories", "Design", "Parametric Test", "Non-parametric"
    )
  )

  x_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(-0.4, 10.2)))
  y_dom <- jaspGraphsNg::vl_scale(domain = as.list(c(max(nodes$yp) + 1.0, min(nodes$yp) - 2.2)))

  col_dom <- c("Selected Path", "Other Paths")
  col_sc <- .lst_vl_color_scale(col_dom, c("#2CA02C", "#1F77B4"))
  col_enc <- jaspGraphsNg::vl_n("status", title = "Decision Path",
                                legend = jaspGraphsNg::vl_legend(title = "Decision Path"),
                                scale = col_sc)

  l_edges <- jaspGraphsNg::vl_chart(edges) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 1.6, opacity = 0.65, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x      = jaspGraphsNg::vl_q("xp", title = "", axis = NULL, scale = x_dom),
      y      = jaspGraphsNg::vl_q("yp", title = "", axis = NULL, scale = y_dom),
      detail = jaspGraphsNg::vl_n("eid"),
      color  = col_enc
    )

  l_nodes <- jaspGraphsNg::vl_chart(nodes) |>
    jaspGraphsNg::vl_mark_circle(size = 95, opacity = 0.92, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("xp", title = "", axis = NULL, scale = x_dom),
      y       = jaspGraphsNg::vl_q("yp", title = "", axis = NULL, scale = y_dom),
      color   = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("label:N", title = "Node / Test"),
        jaspGraphsNg::vl_tooltip("status:N", title = "Status")
      )
    )

  l_labels <- jaspGraphsNg::vl_chart(nodes) |>
    jaspGraphsNg::vl_mark_text(dx = 7, align = "left", baseline = "middle", fontSize = 9.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("xp", title = "", axis = NULL, scale = x_dom),
      y    = jaspGraphsNg::vl_q("yp", title = "", axis = NULL, scale = y_dom),
      text = jaspGraphsNg::vl_text("short_label")
    )

  l_headers <- jaspGraphsNg::vl_chart(headers_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", fontSize = 10.5, fontWeight = "bold", clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_q("xp", title = "", axis = NULL, scale = x_dom),
      y    = jaspGraphsNg::vl_q("yp", title = "", axis = NULL, scale = y_dom),
      text = jaspGraphsNg::vl_text("label")
    )

  jaspGraphsNg::vl_layer(l_edges, l_nodes, l_labels, l_headers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = 960L, height = 620L)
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
    opts$n_outcome_variables,
    c("nOutcomeOne", "nOutcomeMany"),
    flag_values = list(nOutcomeOne = opts$opt_n_outcome_one, nOutcomeMany = opts$opt_n_outcome_many),
    default = "nOutcomeOne"
  )
  type_out <- .lst_resolve_radio(
    opts$type_outcome_variables,
    c("typeOutcomeCont", "typeOutcomeCat"),
    flag_values = list(typeOutcomeCont = opts$opt_type_outcome_cont, typeOutcomeCat = opts$opt_type_outcome_cat),
    default = "typeOutcomeCont"
  )
  n_pred <- .lst_resolve_radio(
    opts$n_predictor,
    c("onePredictor", "twoPlusPredictors"),
    flag_values = list(onePredictor = opts$opt_one_predictor, twoPlusPredictors = opts$opt_two_plus_predictors),
    default = "onePredictor"
  )
  type_pred <- .lst_resolve_radio(
    opts$type_predictor,
    c("typePredictorCont", "typePredictorCat", "typePredictorBoth"),
    flag_values = list(
      typePredictorCont = opts$opt_type_predictor_cont,
      typePredictorCat  = opts$opt_type_predictor_cat,
      typePredictorBoth = opts$opt_type_predictor_both
    ),
    default = "typePredictorCat"
  )
  n_cat <- .lst_resolve_radio(
    opts$n_cat_predictor,
    c("nCatPredictorTwo", "nCatPredictorTwoPlus"),
    flag_values = list(nCatPredictorTwo = opts$opt_n_cat_two, nCatPredictorTwoPlus = opts$opt_n_cat_two_plus),
    default = "nCatPredictorTwo"
  )
  rep_raw <- opts$rep_cat_predictor
  rep_cat <- if (isTRUE(rep_raw)) {
    "repCatPredictor"
  } else {
    .lst_resolve_radio(
      if (is.character(rep_raw)) rep_raw else NULL,
      c("repCatPredictor", "noRepCatPredictor", "mixedRepCatPredictor"),
      flag_values = list(noRepCatPredictor = opts$opt_no_rep_cat, mixedRepCatPredictor = opts$opt_mixed_rep_cat),
      default = "noRepCatPredictor"
    )
  }
  param_choice <- .lst_resolve_radio(
    opts$parametric_test,
    c("parametric", "nonparametric"),
    flag_values = list(parametric = opts$opt_parametric, nonparametric = opts$opt_nonparametric),
    default = "parametric"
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
  if (is_nonparam && !is.null(nonparam_test)) {
    active_ids <- c(active_ids, nonparam_test)
  }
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
      nonparametric = if (is.null(nonparam_test)) "Same as parametric" else nonparam_test,
      recommended   = chosen,
      jaspModule    = jasp_loc
    ))
  )

  if (isTRUE(opts$display_full_tree)) {
    tree_spec <- .dt_build_vl6_tree(layout, active_ids)
    report$plot("plots/decision_tree", "Statistical Test Decision Tree", tree_spec, width = 960L, height = 620L)
  }

  report
}
