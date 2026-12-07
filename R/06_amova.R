# =============================================================================
# R/06_amova.R
# AMOVA on Dataset 3 (318,939 LD-pruned SNPs, 166 non-clonal samples), grouped
# by geography and by ADMIXTURE cluster. Genotypes are read from the ADMIXTURE
# PLINK files (all_fixed.bed/.bim/.fam, checked against the HPRC md5s).
# Distance: Euclidean distance between individuals' allele dosages (missing
# genotypes set to the SNP mean). pegas::amova, 999 permutations.
# Output: MasterTables_v3/AMOVA_results.csv
# =============================================================================

source("F:/CassWGS/Paper_data/CassWGS_repo/R/00_config.R")
suppressPackageStartupMessages(library(pegas))
t3 <- readRDS(file.path(OUT_DIR, "table3.rds"))

# -----------------------------------------------------------------------------
# 1. PLINK files: copy from the working folder once, then check against the HPRC md5
# -----------------------------------------------------------------------------
OLD_ADMIX <- "F:/CassWGS/Data/2026_restart/2026_Final/ADMIXTURE"
NEW_ADMIX <- P("ADMIXTURE")
HPRC_MD5 <- c(bed = "a01f6a4fab321d5f125e51b0f64a2dd2",   # results/05_pca_admixture/admixture_all/
              bim = "20399bdb7521edca344f64f8d2625ce0",
              fam = "ccb95293af702670922c5dc19cccff8e")
for (ext in names(HPRC_MD5)) {
  dest <- file.path(NEW_ADMIX, paste0("all_fixed.", ext))
  if (!file.exists(dest)) file.copy(file.path(OLD_ADMIX, paste0("all_fixed.", ext)), dest, copy.date = TRUE)
  check(file.exists(dest), "missing ", dest)
  check(unname(tools::md5sum(dest)) == HPRC_MD5[[ext]], basename(dest), " differs from the HPRC copy")
}
say("all_fixed.bed/.bim/.fam present and identical to the HPRC copies")

fam <- read_table(file.path(NEW_ADMIX, "all_fixed.fam"), col_names = FALSE, show_col_types = FALSE)
ids <- short_id(fam$X2)
n_ind <- length(ids)
n_snp <- length(readLines(file.path(NEW_ADMIX, "all_fixed.bim")))
check(setequal(ids, NONCLONES) && n_ind == N_NONCLONES, "fam samples are not Non-Clones_Final")
check(n_snp == 318939, "bim has ", n_snp, " SNPs")

# -----------------------------------------------------------------------------
# 2. Read the .bed (SNP-major) in chunks and accumulate squared distances
# -----------------------------------------------------------------------------
bed_f <- file.path(NEW_ADMIX, "all_fixed.bed")
con <- file(bed_f, "rb")
magic <- readBin(con, "raw", 3)
check(identical(magic, as.raw(c(0x6c, 0x1b, 0x01))), "not a SNP-major PLINK .bed")
bytes_per_snp <- ceiling(n_ind / 4)

# allele-1 dosage for each 2-bit code: 00 -> 2, 01 -> missing, 10 -> 1, 11 -> 0
code_dose <- c(2L, NA, 1L, 0L)
lut <- t(sapply(0:255, function(b) code_dose[bitwAnd(bitwShiftR(b, c(0, 2, 4, 6)), 3L) + 1]))

XXt <- matrix(0, n_ind, n_ind); sq <- numeric(n_ind)
CHUNK <- 20000; done <- 0
while (done < n_snp) {
  m <- min(CHUNK, n_snp - done)
  raw_chunk <- readBin(con, "raw", m * bytes_per_snp)
  g <- lut[as.integer(raw_chunk) + 1L, ]                                # (bytes x SNPs) x 4
  g <- aperm(array(g, c(bytes_per_snp, m, 4)), c(3, 1, 2))              # 4 x bytes x SNPs
  g <- matrix(g, nrow = 4 * bytes_per_snp)[seq_len(n_ind), , drop = FALSE]  # individuals x SNPs
  mu <- colMeans(g, na.rm = TRUE)
  idx <- which(is.na(g), arr.ind = TRUE)
  if (nrow(idx)) g[idx] <- mu[idx[, 2]]
  XXt <- XXt + tcrossprod(g); sq <- sq + rowSums(g^2)
  done <- done + m
}
close(con)
check(done == n_snp, "read ", done, " of ", n_snp, " SNPs")
d2 <- outer(sq, sq, "+") - 2 * XXt
d2[d2 < 0] <- 0
D <- sqrt(d2); dimnames(D) <- list(ids, ids)
say("Distance matrix: ", n_ind, " x ", n_ind, " from ", n_snp, " SNPs")

# -----------------------------------------------------------------------------
# 3. Grouping factors (by sample name)
# -----------------------------------------------------------------------------
grp <- tibble(sample_id = ids) %>%
  left_join(select(t3, sample_id, population, subsite_code, admix_K7_dominant, admix_FL_K6_dominant),
            by = "sample_id") %>%
  mutate(population = as.character(population),
         region = if_else(population == "BR", "Bermuda", "Florida"),
         population_tbsplit = if_else(population == "TB", subsite_code, population))
check(!anyNA(grp$population) && !anyNA(grp$admix_K7_dominant), "grouping factors incomplete")

run_amova <- function(design, keep, formula_rhs, nperm = 999) {
  sel <- which(keep)
  d <- as.dist(D[sel, sel])
  df <- grp[sel, ] %>% mutate(across(everything(), factor))
  set.seed(1)
  fit <- pegas::amova(as.formula(paste("d ~", formula_rhs)), data = df, nperm = nperm)
  vc <- fit$varcomp
  sig <- vc$sigma2; names(sig) <- rownames(vc)
  tot <- sum(sig)
  levels_ <- rownames(vc)
  tibble(design = design, n = length(sel), level = levels_,
         df = fit$tab$df[match(levels_, rownames(fit$tab))],
         SSD = fit$tab$SSD[match(levels_, rownames(fit$tab))],
         sigma2 = sig, pct_variation = 100 * sig / tot,
         p = if ("P.value" %in% names(vc)) vc$P.value else NA_real_)
}
phi_of <- function(res) {
  s <- res$sigma2; names(s) <- res$level
  if (length(s) == 2) tibble(design = res$design[1], Phi = "Phi_ST", value = s[1] / sum(s))
  else tibble(design = res$design[1], Phi = c("Phi_CT", "Phi_SC", "Phi_ST"),
              value = c(s[1] / sum(s), s[2] / sum(s[2:3]), sum(s[1:2]) / sum(s)))
}

all166 <- rep(TRUE, n_ind); fl140 <- grp$region == "Florida"
res <- list(
  run_amova("All: populations", all166, "population"),
  run_amova("All: regions / populations", all166, "region/population"),
  run_amova("Florida: populations", fl140, "population"),
  run_amova("Florida: populations, TB split into TB2/TB3", fl140, "population_tbsplit"),
  run_amova("All: ADMIXTURE K=7 dominant cluster", all166, "admix_K7_dominant"),
  run_amova("Florida: ADMIXTURE K=6 (Florida run) dominant cluster", fl140, "admix_FL_K6_dominant"))

amova_tbl <- bind_rows(res)
phi_tbl <- bind_rows(map(res, phi_of))
check(nrow(filter(grp, region == "Florida")) == 140, "140 Florida samples")

write_csv(amova_tbl, file.path(OUT_DIR, "AMOVA_results.csv"))
write_csv(phi_tbl, file.path(OUT_DIR, "AMOVA_phi.csv"))
amova_tbl
phi_tbl
