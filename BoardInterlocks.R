# Board interlocks Mexico 2001-2011 | Exploratory analysis and bipartite ERGM
# Juan Carlos Correa Nunez | exploratory reproducible script
# Input: two mode 2001-2011.xlsx (same directory as this script)
# Output: CSV summaries, PNG plots, RDS models in results_interlocks/
# Important: zeros may reflect missing coverage, not true absence.

options(stringsAsFactors = FALSE)
packages <- c("readxl", "igraph", "network", "ergm", "ggplot2")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing_packages)) install.packages(missing_packages, repos="https://cloud.r-project.org")
suppressPackageStartupMessages({library(readxl); library(igraph); library(network); library(ergm); library(ggplot2)})

input <- "two mode 2001-2011.xlsx"
if (!file.exists(input)) stop("Put the Excel file in the R working directory: ", getwd())
out <- "results_interlocks"
dir.create(out, showWarnings=FALSE, recursive=TRUE)
years <- 2001:2011
sheets <- excel_sheets(input)
if (!all(as.character(years) %in% sheets)) stop("Missing annual worksheets: ", paste(setdiff(as.character(years), sheets),collapse=", "))

# Avoid silently merging distinct names. Trim whitespace only.
# IMPORTANT: inspect homonyms, accents, name changes, and company identifier stability.
read_year <- function(year) {
  x <- as.data.frame(read_excel(input, sheet=as.character(year), col_names=TRUE,
                                .name_repair="minimal", na=c("", "NA")))
  directors <- trimws(as.character(x[[1]]))
  firms <- trimws(names(x)[-1])
  if (anyNA(directors) || any(!nzchar(directors))) stop("Blank director name: ",year)
  if (anyNA(firms) || any(!nzchar(firms)) || anyDuplicated(firms)) stop("Invalid/duplicate firm names: ",year)
  # Duplicate names are a data-quality issue, not evidence of distinct individuals.
  if (anyDuplicated(directors)) warning("Repeated director names in ",year, ": inspect before interpretation")
  raw <- as.matrix(x[-1]); storage.mode(raw) <- "character"
  vals <- suppressWarnings(matrix(as.numeric(raw),nrow=nrow(raw),ncol=ncol(raw)))
  if (anyNA(vals)) stop("Missing/non-numeric affiliations in ",year,"; do not treat as zero")
  if (!all(vals %in% c(0,1))) stop("Nonbinary affiliations in ",year)
  dimnames(vals) <- list(make.unique(directors,sep="__duplicate_"),firms)
  list(B=vals, director_labels=directors, year=year)
}
annual <- setNames(lapply(years,read_year),as.character(years))

summarize_year <- function(obj) {
  B <- obj$B
  active_d <- rowSums(B)>0; active_f <- colSums(B)>0
  # Keep all 177 company columns for descriptive coverage checks.
  W <- crossprod(B); diag(W) <- 0
  A <- (W>0)*1L
  n <- ncol(B); dyads <- n*(n-1)/2
  g <- graph_from_adjacency_matrix(A,mode="undirected",diag=FALSE)
  data.frame(year=obj$year, director_rows=nrow(B), firm_columns=n,
             active_directors=sum(active_d), active_firms=sum(active_f),
             affiliations=sum(B), interlocking_directors=sum(rowSums(B)>=2),
             firm_pairs_with_interlock=sum(A[upper.tri(A)]),
             shared_director_instances=sum(W[upper.tri(W)]),
             projected_density=sum(A[upper.tri(A)])/dyads,
             isolated_firm_columns=sum(degree(g)==0),
             transitivity_global=transitivity(g,type="global",isolates="zero"))
}
summary <- do.call(rbind,lapply(annual,summarize_year))
write.csv(summary,file.path(out,"annual_summary.csv"),row.names=FALSE)
print(summary,row.names=FALSE)

# Check year-to-year consistency and observed transitions in firm-pair interlocks.
# These are descriptive transitions, NOT a fitted longitudinal model.
transitions <- list()
for (i in 2:length(years)) {
  previous <- annual[[i-1]]$B; current <- annual[[i]]$B
  if (!identical(colnames(previous),colnames(current))) {
    stop("Company columns differ in ordering/names across years; reconcile IDs first")
  }
  P <- crossprod(previous)>0; C <- crossprod(current)>0
  diag(P) <- FALSE; diag(C) <- FALSE
  ix <- upper.tri(P)
  transitions[[i-1]] <- data.frame(from=years[i-1],to=years[i],
    formed=sum(!P[ix] & C[ix]), dissolved=sum(P[ix] & !C[ix]),
    persisted=sum(P[ix] & C[ix]), absent_both=sum(!P[ix] & !C[ix]))
}
transitions <- do.call(rbind,transitions)
write.csv(transitions,file.path(out,"firm_pair_transitions.csv"),row.names=FALSE)

# Firm-level annual panel; degree in the projected network and board size.
firm_panel <- do.call(rbind,lapply(annual,function(obj) {
  B <- obj$B; W <- crossprod(B); diag(W) <- 0
  data.frame(year=obj$year,firm=colnames(B),board_size=colSums(B),
             interlock_partners=colSums(W>0),shared_directors_total=colSums(W))
}))
write.csv(firm_panel,file.path(out,"firm_panel.csv"),row.names=FALSE)

p <- ggplot(summary,aes(year,firm_pairs_with_interlock)) +
  geom_line(linewidth=.7) + geom_point(size=2) +
  scale_x_continuous(breaks=years) +
  labs(x="Year",y="Firm pairs sharing >=1 director",
       title="Board interlocks: observed annual ties") + theme_minimal()
ggsave(file.path(out,"interlocks_by_year.png"),p,width=9,height=5,dpi=160)

# Bipartite ERGM: directors (mode 1) x companies (mode 2).
# An ERGM models affiliation ties, not automatically the projected firm network.
# Fit 2011 only as a first feasibility test. Keep all active directors/firms,
# excluding empty rows/columns as an explicitly conditional observation boundary.
# Sensitivity to that boundary is essential before publication.
B <- annual[["2011"]]$B
B <- B[rowSums(B)>0,colSums(B)>0,drop=FALSE]
nd <- nrow(B); nf <- ncol(B)
if (nd<2 || nf<2) stop("Insufficient active nodes for bipartite model")
M <- matrix(0L,nd+nf,nd+nf)
M[seq_len(nd),nd+seq_len(nf)] <- B
M[nd+seq_len(nf),seq_len(nd)] <- t(B)
net <- network(M,directed=FALSE,matrix.type="adjacency",bipartite=nd,
               loops=FALSE,ignore.eval=TRUE)
network.vertex.names(net) <- c(paste0("director_",seq_len(nd)),paste0("firm_",colnames(B)))

# Start with a stable baseline. More complex two-mode dependence terms
# should be motivated theoretically and evaluated for degeneracy.
set.seed(20261216)
fit0 <- ergm(net ~ edges, control=control.ergm(MCMLE.maxit=20))
saveRDS(fit0,file.path(out,"ergm_2011_edges.rds"))
cat("\nBaseline bipartite ERGM (2011):\n")
print(summary(fit0))

# Exploratory 2-star model: b1star(2) = director activity concentration;
# b2star(2) = board-size concentration. It may fail to converge or be degenerate.
# Keep this separate from the successful baseline; never report if diagnostics fail.
fit1 <- tryCatch(
  ergm(net ~ edges + b1star(2) + b2star(2),
       control=control.ergm(MCMLE.maxit=30)),
  error=function(e) {message("Extended model failed: ",conditionMessage(e)); NULL}
)
if (!is.null(fit1)) {
  saveRDS(fit1,file.path(out,"ergm_2011_stars_EXPLORATORY.rds"))
  print(summary(fit1))
  png(file.path(out,"ergm_2011_mcmc_diagnostics.png"),width=1200,height=800)
  try(mcmc.diagnostics(fit1),silent=TRUE)
  dev.off()
  # GOF simulations must be inspected, not treated as an automatic pass.
  gof1 <- tryCatch(gof(fit1 ~ degree + espartners,nsim=100),error=function(e) NULL)
  if (!is.null(gof1)) {
    saveRDS(gof1,file.path(out,"ergm_2011_gof.rds"))
    png(file.path(out,"ergm_2011_gof.png"),width=1200,height=800)
    try(plot(gof1),silent=TRUE)
    dev.off()
  }
}

cat("\nFiles saved to: ",normalizePath(out),"\n",sep="")
cat("\nINTERPRETATION WARNINGS:\n")
cat("1. Zero-only firms/directors may be unobserved, not truly inactive.\n")
cat("2. Check identities and coverage before longitudinal causal claims.\n")
cat("3. Triangles in firm projection may be induced by one director.\n")
cat("4. ERGM coefficients are conditional associations, not causal effects.\n")
cat("5. Inspect convergence, MCMC diagnostics and GOF before using extended estimates.\n")
