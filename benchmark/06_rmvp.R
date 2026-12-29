#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 4: rMVP. One step per call so each is timed separately:
#   import   MVP.Data: PLINK files -> rMVP big.matrix format
#   mlm      MLM with rMVP's own kinship (VanRaden) + the 3 shared PCs
#   farmcpu  FarmCPU with the 3 shared PCs (rMVP defaults: static bins, maxLoop 10)
# Usage: Rscript 06_rmvp.R <bench_dir> <trait> <import|mlm|farmcpu> <threads>
suppressPackageStartupMessages(library(rMVP))
a <- commandArgs(trailingOnly = TRUE)
bench <- normalizePath(a[1]); trait <- a[2]; step <- a[3]; ncpus <- as.integer(a[4])
d <- file.path(bench, trait)
r <- file.path(bench, "results", "rmvp", trait)
dir.create(r, recursive = TRUE, showWarnings = FALSE)
setwd(r)

if (step == "import") {
  ph <- read.table(file.path(d, "pheno.txt"), header = TRUE, sep = "\t", check.names = FALSE)
  write.table(data.frame(taxa = ph$IID, ph[[trait]], check.names = FALSE, fix.empty.names = FALSE)
              |> setNames(c("taxa", trait)), "phe.txt", sep = "\t", quote = FALSE, row.names = FALSE)
  MVP.Data(fileBed = file.path(d, "geno"), filePhe = "phe.txt", fileKin = FALSE, filePC = FALSE,
           out = "mvp", ncpus = ncpus, verbose = TRUE)
  quit(save = "no")
}

geno <- attach.big.matrix("mvp.geno.desc")
phe <- read.table("mvp.phe", header = TRUE)
map <- read.table("mvp.geno.map", header = TRUE)
ind <- read.table("mvp.geno.ind", header = FALSE)[, 1]
stopifnot(all(as.character(ind) == as.character(phe[, 1])))
pc <- read.table(file.path(d, "pcs.eigenvec"), header = FALSE, comment.char = "#")
cv <- as.matrix(pc[match(as.character(phe[, 1]), as.character(pc[, 2])), 3:5])
stopifnot(!anyNA(cv))

method <- switch(step, mlm = "MLM", farmcpu = "FarmCPU", stop("unknown step: ", step))
res <- MVP(phe = phe, geno = geno, map = map,
           CV.MLM = cv, CV.FarmCPU = cv, nPC.MLM = 0, nPC.FarmCPU = 0,
           method = method, ncpus = ncpus, vc.method = "BRENT",
           maxLoop = 10, method.bin = "static", file.output = FALSE, verbose = TRUE)
tab <- if (method == "MLM") res$mlm.results else res$farmcpu.results
out <- data.frame(SNP = map$SNP, CHR = map$CHROM, POS = map$POS,
                  Effect = tab[, 1], SE = tab[, 2], P = tab[, 3])
write.table(out, paste0(step, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)