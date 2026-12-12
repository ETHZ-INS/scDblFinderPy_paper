library(ggplot2)
library(viridisLite)
library(reshape2)
library(patchwork)

# The GPU scDblFinderPy run is optional. Pass --no-gpu to leave its rows out,
# e.g. on a machine without a GPU (Snakemake does this with --config gpu=false).
# Without the flag, a missing GPU file is also skipped, with a warning.
NO_GPU <- "--no-gpu" %in% commandArgs(trailingOnly=TRUE)
read_gpu_csv <- function(path) {
  if (NO_GPU) {
    cat("--no-gpu given: leaving out the GPU scDblFinderPy results.\n")
    return(NULL)
  }
  if (!file.exists(path)) {
    cat("WARNING:", path, "not found: leaving out the GPU scDblFinderPy results.\n")
    return(NULL)
  }
  d <- read.csv(path)
  d$method <- paste0(d$method, " (GPU)")
  d
}

cat("Loading R-package benchmark results...\n")
e <- readRDS("results/benchmark.results_R.rds")

cat("Loading Python package performance...\n")
# Both CSVs use the same method names (scDblFinder.Py.clusters/.random), so
# tag each with its device before combining - otherwise the CPU and GPU rows
# for the same method would collide into a single row in the plot below.
py_cpu_res <- read.csv("results/scDblFinderPy_benchmark_metrics_CPU.csv")
py_cpu_res$method <- paste0(py_cpu_res$method, " (CPU)")
py_gpu_res <- read_gpu_csv("results/scDblFinderPy_benchmark_metrics_GPU.csv")

scrublet_res <- read.csv("results/scrublet_benchmark_metrics.csv")
vaeda_res <- read.csv("results/vaeda_benchmark_metrics.csv")
py_scdblfinder_res <- read.csv("results/py_scdblfinder_benchmark_metrics.csv")
py_res <- rbind(py_cpu_res, py_gpu_res, scrublet_res, vaeda_res, py_scdblfinder_res)
# Rename columns if needed to match e
# e has: dataset, method, seed, AUPRC, AUROC, elapsed

for (i in 1:nrow(py_res)) {
  e <- rbind(e, c(py_res$dataset[i], py_res$method[i], py_res$seed[i],
                   py_res$AUPRC[i], py_res$AUROC[i], py_res$elapsed[i]))
}

# Ensure formats
e$seed <- as.integer(e$seed)
e$AUPRC <- as.numeric(e$AUPRC)
e$AUROC <- as.numeric(e$AUROC)
e$elapsed <- as.numeric(e$elapsed)

# Every method here is run on 3 seeds (see run_R_benchmark.R /
# run_scDblFinderPy_benchmark.py etc.). Keep the full per-seed table around for the separate
# implementation-comparison figure below, but the main figure below
# summarises across seeds first, i.e. it plots the *average* AUPRC/AUROC
# per (dataset, method) - matching Pierre-Luc's request that the main
# figure show the seed-averaged AUPRC, not any single seed's value.
e_perseed <- e

cat("Averaging AUPRC/AUROC/elapsed across seeds for the main figure...\n")
e <- aggregate(cbind(AUPRC, AUROC, elapsed) ~ dataset + method, data=e, FUN=mean)

cat("Calculating metrics and ranks (as per paper script)...\n")
datmax <- sort(apply(reshape2::dcast(e, method~dataset, value.var="AUPRC")[,-1], 2, na.rm=TRUE, FUN=max))
metmax <- sort(apply(reshape2::dcast(e, dataset~method, value.var="AUPRC")[,-1], 2,
                     FUN=function(x){ mean(x, na.rm=TRUE) }))

met_levels <- names(metmax)

e$dataset <- factor(e$dataset, levels=names(datmax))
e$method <- factor(e$method, levels=met_levels)
levels(e$method) <- gsub("bcds","scds::bcds",levels(e$method))
levels(e$method) <- gsub("cxds","scds::cxds",levels(e$method))
levels(e$method) <- gsub("hybrid","scds::hybrid",levels(e$method))
levels(e$method) <- gsub("\\.Py","Py",levels(e$method))
levels(e$method) <- gsub("pyscDblFinder","pyscDblFinder.random", levels(e$method), fixed=TRUE)

getranks <- function(x){
  y <- rank(x)
  y[is.na(x)] <- NA
  y
}

tr <- reshape2::dcast(e, method~dataset, value.var="AUPRC")
row.names(tr) <- tr[,1]; tr <- tr[,-1]
tr2 <- apply(tr, 2, FUN=getranks)

e$AUPRC.rank <- apply(e[,1:2], 1, FUN=function(x) tr2[as.character(x[2]),as.character(x[1])])
e$point.colour <- viridisLite::viridis(100)[round(100*e$AUPRC)]
e$border.colour <- ifelse(e$AUPRC.rank>=(length(metmax)-0.5), "black", NA)
e$rounded <- round(e$AUPRC,2)
e$text.colour <- ifelse(e$rounded>=0.5,"black","white")
e$text.colour[e$AUPRC.rank==1] <- NA
e$text <- gsub("1\\.00","1.0",gsub("0\\.",".",sprintf("%.2f",e$AUPRC)))

scdbl.methods <- grep("scDblFinderPy", levels(e$method), value=TRUE, fixed=TRUE)

p1 <- ggplot(e, aes(dataset, method)) +
  geom_point(aes(size=AUPRC, colour=AUPRC.rank)) +
  scale_size(range=c(4,10)) +
  scale_colour_viridis_c(breaks=c(1, length(unique(e$method))), labels=c("worst","best"), guide=guide_colorbar(barheight=unit(1, "cm"))) +
  geom_point(data=e[e$AUPRC.rank==length(unique(e$method)),], shape=21, colour="black", aes(size=AUPRC), stroke=1.1, show.legend=FALSE) +
  geom_text(aes(label=text), size=3, colour=ifelse(e$AUPRC.rank>=5, "black", "white")) +
  labs(colour="AUPRC rank", x="Dataset") + theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        axis.text.y=element_text(hjust=0.5, size=10.5, face="bold",
                                 colour=ifelse(levels(e$method) %in% scdbl.methods,"black","grey30")),
        axis.title.y=element_blank(), panel.grid=element_blank())

# Running time per method: mean over datasets of the seed-averaged time, with
# error bars of +/- 1 SD across datasets (clipped at 0). (A plain geom_col on
# e would stack, i.e. sum, the datasets.)
time_summary <- do.call(rbind, lapply(split(e, e$method, drop=TRUE), function(d) {
  data.frame(method=d$method[1], mean=mean(d$elapsed), sd=sd(d$elapsed))
}))
time_summary$method <- factor(time_summary$method, levels=levels(e$method))

p2 <- ggplot(time_summary, aes(mean, method)) +
  geom_col(fill="darkblue", width=0.7) +
  geom_errorbar(aes(xmin=pmax(mean - sd, 0), xmax=mean + sd), width=0.3, colour="grey30") +
  theme_minimal() +
  theme(axis.text.y=element_blank(), axis.ticks.x=element_line(), panel.grid.minor = element_blank(),
        axis.text.x=element_text(angle=90, hjust=1, vjust=0.5)) +
  scale_x_reverse(breaks=scales::breaks_pretty(n=3)) +
  labs(x="Mean time per dataset (s)", y="Method")

# Number of cells per dataset, from the per-cell scores (one row per cell per
# method/seed; Scrublet's file is used only because it is the smallest).
percell <- data.table::fread("percell_scores/scrublet_percell_scores.csv",
                             select=c("dataset", "seed", "cell"))
ncells <- percell[, .(n_cells=data.table::uniqueN(cell)), by=dataset]
ncells <- as.data.frame(ncells)
rm(percell)
ncells <- ncells[ncells$dataset %in% levels(e$dataset), ]
ncells$dataset <- factor(ncells$dataset, levels=levels(e$dataset))
ncells$label <- ifelse(ncells$n_cells >= 1000,
                       paste0(formatC(ncells$n_cells / 1000, format="f", digits=1), "k"),
                       as.character(ncells$n_cells))

p_cells <- ggplot(ncells, aes(dataset, n_cells)) +
  geom_col(fill="grey60", width=0.7) +
  geom_text(aes(label=label), vjust=-0.4, size=2.8) +
  scale_y_continuous(expand=expansion(mult=c(0, 0.25)), breaks=scales::breaks_pretty(n=3)) +
  scale_x_discrete(drop=FALSE) +
  labs(y="Cells") + theme_minimal() +
  theme(axis.text.x=element_blank(), axis.title.x=element_blank(),
        panel.grid.major.x=element_blank(), panel.grid.minor=element_blank())

# Rows are ordered by each method's mean AUPRC across datasets (metmax above),
# so show that value right next to the rows to make the ranking explicit.
# Same mean as metmax: seed-averaged AUPRC, averaged over the datasets the
# method has a result for (aggregate() drops missing ones, like na.rm=TRUE).
mean_auprc <- aggregate(AUPRC ~ method, data=e, FUN=mean)
mean_auprc$text <- gsub("0\\.", ".", sprintf("%.3f", mean_auprc$AUPRC))

p3 <- ggplot(mean_auprc, aes(AUPRC, method)) +
  geom_col(fill="grey60", width=0.7) +
  geom_text(aes(label=text), hjust=-0.15, size=3) +
  scale_x_continuous(limits=c(0, max(mean_auprc$AUPRC) * 1.35),
                     breaks=scales::breaks_pretty(n=3),
                     expand=expansion(mult=c(0, 0))) +
  labs(x="Mean AUPRC") + theme_minimal() +
  theme(axis.text.y=element_blank(), axis.title.y=element_blank(),
        axis.ticks.x=element_line(), panel.grid.major.y=element_blank(),
        panel.grid.minor=element_blank(),
        axis.text.x=element_text(angle=90, hjust=1, vjust=0.5))

# Running time vs. dataset size: one point per (method, dataset), seed-averaged
# time; points of a method joined by a line. Both axes on log10 scale since
# cells and times each span orders of magnitude.
scatter_df <- merge(e[, c("dataset", "method", "elapsed")], ncells[, c("dataset", "n_cells")], by="dataset")
scatter_df <- scatter_df[order(scatter_df$method, scatter_df$n_cells), ]
method_shapes <- rep(c(16, 17, 15, 18, 1, 2, 0, 5, 3, 4, 8, 6, 7, 9, 10, 12),
                     length.out=nlevels(e$method))

p_scatter <- ggplot(scatter_df, aes(n_cells, elapsed, colour=method, shape=method, group=method)) +
  geom_line(alpha=0.6) +
  geom_point(size=2.3) +
  scale_x_log10(labels=scales::label_comma()) +
  scale_y_log10(labels=scales::label_comma()) +
  scale_shape_manual(values=method_shapes) +
  labs(x="Number of cells", y="Running time (s)", colour="Method", shape="Method") +
  guides(colour=guide_legend(reverse=TRUE), shape=guide_legend(reverse=TRUE)) +
  theme_minimal() +
  theme(panel.grid.minor=element_blank(), legend.position="right")

top <- (plot_spacer() + p_cells + plot_spacer() +
        p2 + p1 + p3) +
  plot_layout(ncol=3, widths=c(1,5,1.2), heights=c(1,5), guides="collect")
pp <- wrap_elements(full=top) / p_scatter +
  plot_layout(heights=c(7, 4)) +
  plot_annotation(tag_levels=list(c("A", "B")))

dir.create("figures", showWarnings=FALSE)
ggsave("figures/benchmark.pdf", pp, width=12.5, height=11.5, dpi=300)
#ggsave("benchmark_AUPRC_fig.png", pp, width=12, height=6.5, dpi=300)
cat("Main (seed-averaged) plot generated successfully!\n")

# --- Implementation comparison figure -------------------------------------
# Directly compares the two independent Python reimplementations of
# scDblFinder (this repo's scDblFinderPy vs. the separate pyscDblFinder
# port, https://github.com/omicverse/py-scDblFinder) seed by seed, per
# Pierre-Luc's follow-up: "if the current results hold, we could then in a
# separate figure use the results of the individual seeds to directly
# compare the two implementations." pyscDblFinder has no clusters/random
# distinction (one score per dataset/seed) and, despite its 'auto' PCA/kNN
# backends, no actual working GPU path end-to-end (its xgboost classifier
# has an internal device= knob that's never wired up through the public
# API) - so it only ever runs on CPU and is compared as such against BOTH
# of scDblFinder.Py's CPU and GPU runs, one point per (dataset, mode,
# device, seed); x=y line marks parity between implementations.
cat("Building implementation-comparison figure (scDblFinderPy vs. pyscDblFinder, per seed)...\n")

pysc_impl <- e_perseed[e_perseed$method == "pyscDblFinder", c("dataset", "seed", "AUPRC")]
names(pysc_impl)[names(pysc_impl) == "AUPRC"] <- "AUPRC_pyscDblFinder"

py_impl <- e_perseed[e_perseed$method %in% c(
  "scDblFinder.Py.clusters (CPU)", "scDblFinder.Py.random (CPU)",
  "scDblFinder.Py.clusters (GPU)", "scDblFinder.Py.random (GPU)"
), ]
py_impl$mode <- ifelse(grepl("clusters", py_impl$method, fixed=TRUE), "clusters", "random")
py_impl$device <- ifelse(grepl("(CPU)", py_impl$method, fixed=TRUE), "CPU", "GPU")
py_impl <- py_impl[, c("dataset", "mode", "device", "seed", "AUPRC")]
names(py_impl)[names(py_impl) == "AUPRC"] <- "AUPRC_scDblFinderPy"

cmp <- merge(pysc_impl, py_impl, by=c("dataset", "seed"))

p3 <- ggplot(cmp, aes(AUPRC_pyscDblFinder, AUPRC_scDblFinderPy, colour=dataset, shape=device)) +
  geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey50") +
  geom_point(size=2.5, alpha=0.85) +
  facet_wrap(~mode) +
  coord_equal(xlim=c(0,1), ylim=c(0,1)) +
  labs(x="AUPRC - pyscDblFinder (CPU)", y="AUPRC - scDblFinder.Py",
       title="Per-seed AUPRC: scDblFinder.Py vs. pyscDblFinder",
       colour="Dataset", shape="scDblFinder.Py device") +
  theme_minimal() +
  theme(legend.position="right")

ggsave("figures/benchmark_implementation_comparison.pdf", p3, width=10, height=5, dpi=300)
cat("Implementation-comparison plot generated successfully!\n")
