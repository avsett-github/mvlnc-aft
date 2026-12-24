# Generate standalone Statistica Sinica LaTeX tables from CSV/RDS results.

find_repo_file <- function(rel_path) {
  cands <- c(rel_path, file.path("..", rel_path))
  for (p in cands) {
    if (file.exists(p)) return(normalizePath(p))
  }
  stop("File not found: ", rel_path)
}

out_dir <- if (dir.exists("tables")) "tables" else "."

fmt_num <- function(x, digits = 3L) {
  rounded <- round(x, digits)
  ifelse(
    rounded < 0,
    paste0("$-$", sprintf(paste0("%.", digits, "f"), abs(rounded))),
    sprintf(paste0("%.", digits, "f"), rounded)
  )
}

fmt_int <- function(n) {
  s <- as.character(round(n))
  gsub("(?<=\\d)(?=(\\d{3})+$)", "{,}", s, perl = TRUE)
}

fmt_ci <- function(est, lo, hi, digits = 3L, sig = FALSE) {
  val_str <- fmt_num(est, digits)
  if (sig) val_str <- paste0("\\textbf{", val_str, "}")
  ci_str <- sprintf("[%s, %s]", fmt_num(lo, digits), fmt_num(hi, digits))
  list(val = val_str, ci = ci_str)
}

# ------------------------------------------------------------------------------
# Table 1: Monte Carlo Parameter Recovery (12 Scenarios)
# ------------------------------------------------------------------------------
sim_csv <- find_repo_file(
  file.path("simulation", "results", "Simulation_Replicates_Summary.csv")
)
sim_df <- read.csv(sim_csv, stringsAsFactors = FALSE)

sim_df$frob_B <- sqrt(
  (sim_df$B11_hat - sim_df$B11_true)^2 +
  (sim_df$B12_hat - sim_df$B12_true)^2 +
  (sim_df$B13_hat - sim_df$B13_true)^2 +
  (sim_df$B21_hat - sim_df$B21_true)^2 +
  (sim_df$B22_hat - sim_df$B22_true)^2 +
  (sim_df$B23_hat - sim_df$B23_true)^2
)
sim_df$frob_Sigma <- sqrt(
  (sim_df$Sigma11_hat - sim_df$Sigma11_true)^2 +
  (sim_df$Sigma12_hat - sim_df$Sigma12_true)^2 +
  (sim_df$Sigma21_hat - sim_df$Sigma21_true)^2 +
  (sim_df$Sigma22_hat - sim_df$Sigma22_true)^2
)
sim_df$abs_rho_err <- abs(sim_df$rho_hat - sim_df$rho_true)
sim_df$tol_met <- sim_df$converged & is.finite(sim_df$final_diff) &
  (sim_df$final_diff < 1e-4)

scens <- unique(sim_df[, c("scenario_id", "p_c_target", "K", "N_total")])
scens <- scens[order(scens$p_c_target, scens$K), ]

n_total_fits <- nrow(sim_df)
n_tol_met <- sum(sim_df$tol_met)
n_reps_each <- as.integer(round(mean(table(sim_df$scenario_id))))
worst_cens <- max(sim_df$max_cens_dim)

nonconv_rows <- sim_df[!sim_df$tol_met, ]
nonconv_note <- if (nrow(nonconv_rows) == 0L) {
  sprintf("All %s fits satisfied the $10^{-4}$ stopping tolerance.",
          fmt_int(n_total_fits))
} else {
  sprintf(
    paste0("All saved fits are included: %s of %s satisfied the $10^{-4}$ ",
           "stopping tolerance; %d reached the 200-iteration limit ",
           "(1 at $K=%d$, $p_c=%d\\%%$)."),
    fmt_int(n_tol_met), fmt_int(n_total_fits), nrow(nonconv_rows),
    nonconv_rows$K[1L], round(100 * nonconv_rows$p_c_target[1L])
  )
}

t1_rows <- character(0)
rates <- sort(unique(scens$p_c_target))
for (r_val in rates) {
  sub_r <- scens[scens$p_c_target == r_val, ]
  for (idx in seq_len(nrow(sub_r))) {
    sc <- sub_r[idx, ]
    d <- sim_df[sim_df$scenario_id == sc$scenario_id, ]
    grp <- if (idx == 1L) {
      sprintf("\\multirow{%d}{*}{$p_c = %d\\%%$}",
              nrow(sub_r), round(100 * r_val))
    } else {
      ""
    }
    row_line <- sprintf(
      " %s & $K = %d$ & %s & %s & %.4f & %.4f & %.4f & %.1f & %.1f \\\\",
      grp, sc$K, fmt_int(sc$N_total), fmt_int(round(mean(d$max_cens_dim))),
      mean(d$frob_B), mean(d$frob_Sigma), mean(d$abs_rho_err),
      mean(d$n_iters), mean(d$runtime_sec) / 60
    )
    t1_rows <- c(t1_rows, row_line)
  }
  t1_rows <- c(t1_rows, "\\hline")
}

t1_lines <- c(
  "\\documentclass[10pt]{article}",
  "\\usepackage[margin=0.65in]{geometry}",
  "\\usepackage{amsmath,amssymb,multirow,graphicx,caption}",
  "\\pagestyle{empty}",
  "\\begin{document}",
  "\\begin{table}[htbp]",
  "\\centering",
  "\\renewcommand{\\baselinestretch}{1.05}\\normalsize",
  sprintf(
    paste0("\\caption{Monte Carlo parameter recovery performance of the ",
           "proposed ECM algorithm across all %d experimental scenarios ",
           "($R=%d$ independent replications per scenario, %s total model ",
           "fits).}"),
    nrow(scens), n_reps_each, fmt_int(n_total_fits)
  ),
  "\\label{tab:sim_results}",
  "\\fontsize{9}{11}\\selectfont",
  "\\setlength{\\tabcolsep}{4pt}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{|ccccccccc|}",
  "\\hline",
  paste0(" & \\shortstack{Clusters\\\\($K$)} & \\shortstack{Total\\\\$N$} ",
         "& \\shortstack{Avg. Max\\\\Cens Dim} & "),
  paste0("  \\shortstack{Mean\\\\$\\|\\widehat{\\mathbf{B}} - ",
         "\\mathbf{B}_0\\|_F$} & "),
  paste0("  \\shortstack{Mean\\\\$\\|\\widehat{\\boldsymbol{\\Sigma}} - ",
         "\\boldsymbol{\\Sigma}_0\\|_F$} & "),
  paste0("  \\shortstack{Mean\\\\$|\\widehat{\\rho} - \\rho_0|$} & ",
         "\\shortstack{Mean\\\\Iter} & \\shortstack{Mean time\\\\(min)} \\\\"),
  "\\hline",
  t1_rows,
  "\\end{tabular}%",
  "}",
  "\\par\\vspace{0.8ex}\\noindent",
  "\\begin{minipage}{\\linewidth}",
  "\\footnotesize",
  sprintf(
    paste0("\\textit{Note:} $N = \\sum_{k=1}^K n_k$ denotes total cohort ",
           "size across $K$ centers. Avg. Max Cens Dim denotes the average ",
           "across $R=%d$ independent Monte Carlo replications of the maximum ",
           "institutional right-censoring dimension $\\max_{1 \\le k \\le K} ",
           "d_k$ within each simulated registry (with single worst-case ",
           "replication extremes reaching up to $d_k = %s$ under 60\\%% ",
           "censoring). For $p_c = 0\\%%$, we estimate parameters using the ",
           "complete-data conditional maximization algorithm. %s"),
    n_reps_each, fmt_int(worst_cens), nonconv_note
  ),
  "\\end{minipage}",
  "\\end{table}",
  "\\end{document}"
)
writeLines(t1_lines, file.path(out_dir, "Table1_Simulation.tex"))

# ------------------------------------------------------------------------------
# Table 2: OPTN Region 1 MLEs & 95% Bootstrap Percentile CIs
# ------------------------------------------------------------------------------
boot_csv <- find_repo_file(
  file.path("simulation", "results", "Region1_Bootstrap_SE_Summary_Table.csv")
)
boot_rds <- find_repo_file(
  file.path("simulation", "results",
            "Region1_Bootstrap_SE_Consolidated_Results.rds")
)
mle_rds <- find_repo_file(
  file.path("simulation", "results", "Region1_Fitted_MLE.rds")
)

bdf <- read.csv(boot_csv, stringsAsFactors = FALSE)
bres <- readRDS(boot_rds)
mfit <- readRDS(mle_rds)
rownames(bdf) <- bdf$Parameter

n_tot <- sum(mfit$n_k_vec)
k_tot <- length(mfit$n_k_vec)
b_cnt <- as.integer(bres$B_count)

build_reg_row <- function(var_name, label, digits = 3L, tr_digits = 3L,
                          suffix = "") {
  r1 <- bdf[paste0("B1_", var_name), ]
  r2 <- bdf[paste0("B2_", var_name), ]
  sig1 <- (r1$CI_95_Perc_Low > 0) || (r1$CI_95_Perc_High < 0)
  sig2 <- (r2$CI_95_Perc_Low > 0) || (r2$CI_95_Perc_High < 0)

  m1 <- fmt_ci(r1$MLE_Estimate, r1$CI_95_Perc_Low, r1$CI_95_Perc_High,
               digits, sig1)
  t1 <- fmt_ci(r1$Time_Ratio, r1$TR_CI_Lower, r1$TR_CI_Upper,
               tr_digits, sig1)
  m2 <- fmt_ci(r2$MLE_Estimate, r2$CI_95_Perc_Low, r2$CI_95_Perc_High,
               digits, sig2)
  t2 <- fmt_ci(r2$Time_Ratio, r2$TR_CI_Lower, r2$TR_CI_Upper,
               tr_digits, sig2)

  sprintf(
    " & %s & \\tc{%s}{%s} & \\tc{%s}{%s} & \\tc{%s}{%s} & \\tc{%s}{%s} \\\\%s",
    label, m1$val, m1$ci, t1$val, t1$ci, m2$val, m2$ci, t2$val, t2$ci, suffix
  )
}

row_int <- build_reg_row("Intercept", "Intercept", 3L, 1L, "[1.5pt]")
row_int <- sub("^ & ", "\\\\textbf{Baseline} & ", row_int)

rec_base <- list(
  c("age_n", "Recipient Age (Std)"),
  c("sex_recipient", "Recipient Male"),
  c("aa", "African American"),
  c("factor(blood_typ)B", "Blood Type B"),
  c("factor(blood_typ)AB", "Blood Type AB"),
  c("factor(blood_typ)O", "Blood Type O"),
  c("factor(bmi_grouping)2", "BMI: 30 to $<40$"),
  c("factor(bmi_grouping)3", "BMI: $\\ge 40$")
)

rec_clin <- list(
  c("dialysis_at_txp", "Dialysis at Transplant"),
  c("first_week_dial", "Delayed Graft Function"),
  c("perip_vasc_new", "Periph.\\ Vasc.\\ Disease"),
  c("hep_c", "Recipient Hep C Positive"),
  c("prev_tx_num", "Previous Transplants"),
  c("serum_creatinine", "Discharge Creatinine (Std)"),
  c("pra_final", "PRA Final (Std)")
)

donor_fac <- list(
  c("KDRI", "KDRI (Std)"),
  c("genderd_num", "Donor Male"),
  c("factor(hcvdr)D-R+", "HCV: $\\text{D}^-\\text{R}^+$"),
  c("factor(hcvdr)D+R-", "HCV: $\\text{D}^+\\text{R}^-$"),
  c("factor(hcvdr)D+R+", "HCV: $\\text{D}^+\\text{R}^+$")
)

center_fac <- list(
  c("log_n_k", "Log Center Size (Std)"),
  c("ctr_donPerc", "Unique Donor \\% (Std)"),
  c("ctr_malePerc", "Male \\% (Std)")
)

make_block <- function(title1, title2, spec) {
  out <- sprintf(
    "\\multirow{%d}{*}{\\shortstack[l]{\\textbf{%s}\\\\\\textbf{%s}}}",
    length(spec), title1, title2
  )
  rows <- vapply(spec, function(s) build_reg_row(s[1L], s[2L]), character(1))
  c(out, rows, "\\hline")
}

s11 <- bdf["sigma_11", ]
s22 <- bdf["sigma_22", ]
s12 <- bdf["sigma_12", ]
rho_r <- bdf["rho", ]
r12_r <- bdf["r_12", ]

sig_s11 <- (s11$CI_95_Perc_Low > 0) || (s11$CI_95_Perc_High < 0)
sig_s22 <- (s22$CI_95_Perc_Low > 0) || (s22$CI_95_Perc_High < 0)
sig_s12 <- (s12$CI_95_Perc_Low > 0) || (s12$CI_95_Perc_High < 0)
sig_r12 <- (r12_r$CI_95_Perc_Low > 0) || (r12_r$CI_95_Perc_High < 0)
sig_rho <- (rho_r$CI_95_Perc_Low > 0) || (rho_r$CI_95_Perc_High < 0)

f11 <- fmt_ci(
  s11$MLE_Estimate, s11$CI_95_Perc_Low, s11$CI_95_Perc_High, 3L, sig_s11
)
f22 <- fmt_ci(
  s22$MLE_Estimate, s22$CI_95_Perc_Low, s22$CI_95_Perc_High, 3L, sig_s22
)
f12 <- fmt_ci(
  s12$MLE_Estimate, s12$CI_95_Perc_Low, s12$CI_95_Perc_High, 3L, sig_s12
)
fr12 <- fmt_ci(
  r12_r$MLE_Estimate, r12_r$CI_95_Perc_Low, r12_r$CI_95_Perc_High, 3L, sig_r12
)
frho <- fmt_ci(
  rho_r$MLE_Estimate, rho_r$CI_95_Perc_Low, rho_r$CI_95_Perc_High, 3L, sig_rho
)

cov_rows <- c(
  paste0(
    "\\multirow{4}{*}{\\shortstack[l]{\\textbf{Covariance \\&}",
    "\\\\\\textbf{Clustering}}}"
  ),
  sprintf(
    paste0(
      " & Residual Variance ($\\widehat{\\Sigma}_{jj}$) & \\tc{%s}{%s} & ",
      "--- & \\tc{%s}{%s} & --- \\\\"
    ),
    f11$val, f11$ci, f22$val, f22$ci
  ),
  sprintf(
    paste0(
      " & Residual Covariance ($\\widehat{\\Sigma}_{12}$) & ",
      "\\multicolumn{2}{c}{\\rule{0pt}{1.05em}%s {\\scriptsize %s}} & ",
      "\\multicolumn{2}{c|}{%s {\\scriptsize %s}} \\\\"
    ),
    f12$val, f12$ci, f12$val, f12$ci
  ),
  sprintf(
    paste0(
      " & Latent Log-Correlation ($\\widehat{r}_{12}$) & ",
      "\\multicolumn{4}{c|}{\\rule{0pt}{1.05em}%s {\\scriptsize %s}} \\\\"
    ),
    fr12$val, fr12$ci
  ),
  sprintf(
    paste0(
      " & Intra-Cluster Correlation ($\\widehat{\\rho}$) & ",
      "\\multicolumn{4}{c|}{\\rule{0pt}{1.05em}%s {\\scriptsize %s}} ",
      "\\\\[1.5pt]"
    ),
    frho$val, frho$ci
  ),
  "\\hline"
)

t2_lines <- c(
  "\\documentclass[10pt]{article}",
  "\\usepackage[margin=0.45in]{geometry}",
  "\\usepackage{amsmath,amssymb,array,multirow,graphicx,caption}",
  "\\pagestyle{empty}",
  "\\begin{document}",
  "\\setcounter{table}{1}",
  "\\begin{table}[htbp]",
  "\\centering",
  sprintf(
    paste0("\\caption{Maximum likelihood estimates and 95\\%% cluster ",
           "bootstrap percentile confidence intervals for regression ",
           "coefficients and covariance components in the New England kidney ",
           "transplant registry ($N = %s$, $K = %d$ centers, $B = %d$ ",
           "bootstrap replicates).}"),
    fmt_int(n_tot), k_tot, b_cnt
  ),
  "\\label{tab:reg1_bootstrap}",
  "\\fontsize{7.8}{8.4}\\selectfont",
  "\\renewcommand{\\arraystretch}{0.82}",
  "\\setlength{\\extrarowheight}{1.8pt}",
  "\\setlength{\\tabcolsep}{4.9pt}",
  paste0(
    "\\newcommand{\\tc}[2]{\\shortstack{\\rule{0pt}{0.94em}#1",
    "\\\\[-0.9pt]{\\scriptsize #2}}}%"
  ),
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{|llcccc|}",
  "\\hline",
  paste0(" & & \\multicolumn{2}{c}{\\rule{0pt}{1.05em}\\textbf{Endpoint 1: ",
         "Allograft Failure}} & \\multicolumn{2}{c|}{\\textbf{Endpoint 2: ",
         "Patient Mortality}} \\\\"),
  "\\cline{3-6}",
  paste0("Category & Predictor & \\shortstack{\\rule{0pt}{0.96em}MLE\\\\",
         "\\,[95\\% CI]} & \\shortstack{\\rule{0pt}{0.96em}TR\\\\",
         "\\,[95\\% CI]} & \\shortstack{\\rule{0pt}{0.96em}MLE\\\\",
         "\\,[95\\% CI]} & \\shortstack{\\rule{0pt}{0.96em}TR\\\\",
         "\\,[95\\% CI]} \\\\[1.5pt]"),
  "\\hline",
  row_int,
  "\\hline",
  make_block("Recipient", "Baseline", rec_base),
  make_block("Recipient", "Clinical", rec_clin),
  make_block("Donor", "Factors", donor_fac),
  make_block("Center", "Factors", center_fac),
  cov_rows,
  "\\end{tabular}%",
  "}",
  "\\par\\vspace{0.3ex}\\noindent",
  "\\begin{minipage}{\\linewidth}",
  "\\fontsize{8.5}{10.2}\\selectfont",
  paste0("\\textit{Note:} Bold estimates denote significance at the 5\\% ",
         "level (95\\% bootstrap percentile CI excludes 0 for MLE and 1 for ",
         "TR). Reference categories: Female (Recipient and Donor), ",
         "Non-African American, Blood Type A, BMI $< 30\\text{ kg/m}^2$, and ",
         "HCV $\\text{D}^-\\text{R}^-$. Continuous variables are standardized ",
         "(Std) prior to estimation. Here $\\widehat{r}_{12} = ",
         "\\widehat{\\Sigma}_{12} / (\\widehat{\\Sigma}_{11}",
         "\\widehat{\\Sigma}_{22})^{1/2}$, and ",
         "$\\widehat{\\Sigma}_{12} = \\widehat{\\Sigma}_{21}$."),
  "\\end{minipage}",
  "\\end{table}",
  "\\end{document}"
)
writeLines(t2_lines, file.path(out_dir, "Table2_Application_MLE.tex"))

# ------------------------------------------------------------------------------
# Table 3: Misspecification Sensitivity Study (delta in {0, 0.5, 1})
# ------------------------------------------------------------------------------
mis_csv <- find_repo_file(
  file.path("simulation", "results", "Misspecification_Replicates_Summary.csv")
)
mis_df <- read.csv(mis_csv, stringsAsFactors = FALSE)
spec_names <- c(
  "0" = "Correctly Specified",
  "0.5" = "Moderate Departure",
  "1" = "Severe Departure"
)
deltas <- sort(unique(mis_df$delta))
n_mis_reps <- as.integer(round(nrow(mis_df) / length(deltas)))

mis_rows <- character(0)
for (dv in deltas) {
  d <- mis_df[mis_df$delta == dv, ]
  lbl <- spec_names[as.character(dv)]
  mis_rows <- c(mis_rows, sprintf(
    "%s & %.1f & %.4f & %.4f & %.4f & %.4f & %.4f (%.4f) \\\\",
    lbl, dv, mean(d$frob_B), mean(d$frob_Sigma), mean(d$frob_A),
    mean(d$frob_E), mean(d$rho_hat), stats::sd(d$rho_hat)
  ))
}

t3_lines <- c(
  "\\documentclass[10pt]{article}",
  "\\usepackage[margin=0.7in]{geometry}",
  "\\usepackage{amsmath,amssymb,graphicx,caption}",
  "\\pagestyle{empty}",
  "\\begin{document}",
  "\\renewcommand{\\thetable}{S1}",
  "\\begin{table}[htbp]",
  "\\centering",
  sprintf(
    paste0("\\caption{Performance of the clustered MVLNC estimator under ",
           "covariance misspecification with varying non-separability ",
           "parameter $\\delta \\in \\{0, 0.5, 1\\}$ ($K = 30$ clusters, ",
           "35\\%% right-censoring, $R = %d$ replications).}"),
    n_mis_reps
  ),
  "\\label{tab:misspecification}",
  "\\fontsize{9}{11}\\selectfont",
  "\\setlength{\\tabcolsep}{5pt}",
  "\\resizebox{\\linewidth}{!}{%",
  "\\begin{tabular}{|lcccccc|}",
  "\\hline",
  paste0("Specification & $\\delta$ & ",
         "\\shortstack{Mean\\\\$\\|\\widehat{\\mathbf{B}} - ",
         "\\mathbf{B}_0\\|_F$} & ",
         "\\shortstack{Mean\\\\$\\|\\widehat{\\boldsymbol{\\Sigma}} - ",
         "\\boldsymbol{\\Sigma}_0\\|_F$} & ",
         "\\shortstack{Mean\\\\$\\|\\widehat{\\mathbf{A}} - ",
         "\\mathbf{A}_\\delta\\|_F$} & ",
         "\\shortstack{Mean\\\\$\\|\\widehat{\\mathbf{E}} - ",
         "\\mathbf{E}_\\delta\\|_F$} & ",
         "\\shortstack{Mean $\\widehat{\\rho}$\\\\(SD)} \\\\"),
  "\\hline",
  mis_rows,
  "\\hline",
  "\\end{tabular}%",
  "}",
  "\\par\\vspace{0.8ex}\\noindent",
  "\\begin{minipage}{\\linewidth}",
  "\\footnotesize",
  paste0("\\textit{Note:} $\\delta = 0$ corresponds to the true separable ",
         "Kronecker structure. For $\\delta > 0$, cluster- and subject-level ",
         "covariances $\\mathbf{A}_\\delta$ and $\\mathbf{E}_\\delta$ depart ",
         "from strict proportionality."),
  "\\end{minipage}",
  "\\end{table}",
  "\\end{document}"
)
writeLines(t3_lines, file.path(out_dir, "Table_Misspecification.tex"))

cat("Generated Table1_Simulation.tex, Table2_Application_MLE.tex, and ",
    "Table_Misspecification.tex\n", sep = "")
