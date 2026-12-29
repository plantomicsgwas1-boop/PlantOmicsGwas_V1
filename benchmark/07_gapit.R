#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
#
# Benchmark tool 5: GAPIT. One model per call so each is timed separately:
#   mlm      MLM with GAPIT's own kinship (VanRaden) + the 3 shared PCs
#   farmcpu  FarmCPU with the 3 shared PCs
#   blink    BLINK with the 3 shared PCs
# GAPIT keeps the whole numeric genotype matrix in memory, so it is run on the
# reduced marker panel. PCA.total = 0 makes GAPIT use the shared PCs (CV) only.
# Usage: Rscript 07_gapit.R <bench_dir> <trait> <mlm|farmcpu|blink>
suppressPackageStartupMessages(library(GAPIT))
a <- commandArgs(trailingOnly = TRUE)
bench <- normalizePath(a[1]); trait <- a[2]; step <- a[3]
model <- switch(step, mlm = "MLM", farmcpu = "FarmCPU", blink = "BLINK", stop("unknown model: ", step))
d <- file.path(bench, trait)
r <- file.path(bench, "results", "gapit", trait, step)
dir.create(r, recursive = TRUE, showWarnings = FALSE)
setwd(r)

# Read the PLINK .bed directly (counts of the A1 allele, 0/1/2).
read_bed <- function(prefix) {
  fam <- read.table(paste0(prefix, ".fam"), colClasses = "character")
  bim <- read.table(paste0(prefix, ".bim"), colClasses = c("integer", "character", "numeric", "integer", "character", "character"))
  n <- nrow(fam); m <- nrow(bim); nb <- ceiling(n / 4)
  con <- file(paste0(prefix, ".bed"), "rb")
  stopifnot(identical(as.integer(readBin(con, "raw", 3)), c(108L, 27L, 1L)))
  x <- matrix(as.integer(readBin(con, "raw", nb * m)), nb, m)
  close(con)
  lut <- c(2L, NA, 1L, 0L)  # 00 hom A1, 01 missing, 10 het, 11 hom A2
  g <- matrix(0L, n, m)
  for (k in 0:3) {
    rows <- seq(k + 1, by = 4, length.out = nb); keep <- rows <= n
    g[rows[keep], ] <- lut[((x %/% (4L^k)) %% 4L)[keep, , drop = FALSE] + 1L]
  }
  list(g = g, taxa = fam$V2, bim = bim)
}

t0 <- Sys.time()
b <- read_bed(file.path(d, "geno"))
GD <- data.frame(taxa = b$taxa, b$g, check.names = FALSE)
colnames(GD)[-1] <- b$bim$V2
GM <- data.frame(SNP = b$bim$V2, Chromosome = b$bim$V1, Position = b$bim$V4)
rm(b); invisible(gc())
ph <- read.table(file.path(d, "pheno.txt"), header = TRUE, sep = "\t", colClasses = c("character", "character", "numeric"))
Y <- data.frame(taxa = ph$IID, ph[[trait]]); colnames(Y)[2] <- trait
pc <- read.table(file.path(d, "pcs.eigenvec"), header = FALSE, comment.char = "#", colClasses = c("character", "character", rep("numeric", 3)))
CV <- data.frame(taxa = pc$V2, PC1 = pc$V3, PC2 = pc$V4, PC3 = pc$V5)
cat(sprintf("genotypes loaded: %d taxa x %d markers in %.1f s\n", nrow(GD), ncol(GD) - 1,
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

res <- GAPIT(Y = Y, GD = GD, GM = GM, CV = CV, PCA.total = 0, model = model, file.output = FALSE)
gw <- res$GWAS
out <- data.frame(SNP = gw$SNP, CHR = gw$Chromosome, POS = gw$Position, P = gw$P.value)
write.table(out, file.path(dirname(r), paste0(step, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)