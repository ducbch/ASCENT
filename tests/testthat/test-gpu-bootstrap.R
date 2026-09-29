## Tests for ASCENT_algorithm(gpu = TRUE): the input guards (no Python needed)
## and the end-to-end GPU bootstrap path (skipped unless a jax-capable Python is
## available; the backend runs on CPU via JAX_PLATFORMS=cpu for the unit test).

# ---- a small self-contained ASCENT object with one true + one null pair -------
make_toy <- function(seed = 1, n = 500) {
  set.seed(seed)
  log_nUMI  <- scale(rnorm(n))[, 1]
  log_nATAC <- scale(rnorm(n))[, 1]
  peak_sig  <- rbinom(n, 1, 0.4)          # drives gene_sig
  peak_null <- rbinom(n, 1, 0.4)          # independent of gene_null
  gene_sig  <- rpois(n, exp(-1 + 1.2 * peak_sig + 0.2 * log_nUMI))
  gene_null <- rpois(n, exp(-0.5 + 0.2 * log_nUMI))
  atac_sig  <- peak_sig  * rpois(n, 3) + peak_sig
  atac_null <- peak_null * rpois(n, 3) + peak_null

  rna  <- Matrix::Matrix(rbind(gene_sig, gene_null), sparse = TRUE)
  atac <- Matrix::Matrix(rbind(atac_sig, atac_null), sparse = TRUE)
  rownames(rna)  <- c("g_sig", "g_null"); rownames(atac) <- c("p_sig", "p_null")
  cells <- paste0("cell", seq_len(n)); colnames(rna) <- cells; colnames(atac) <- cells
  meta <- data.frame(cell = cells, log_nUMI = log_nUMI, log_nATAC = log_nATAC,
                     celltype = "target", stringsAsFactors = FALSE)
  CreateASCENTObj(
    rna = as(rna, "dgCMatrix"), atac = as(atac, "dgCMatrix"),
    meta.data = meta,
    peak.info = data.frame(gene = c("g_sig", "g_null"), peak = c("p_sig", "p_null"),
                           stringsAsFactors = FALSE),
    covariates = c("log_nUMI", "log_nATAC"), celltypes = "celltype")
}

gpu_python_or_skip <- function() {
  py  <- getOption("ascent.gpu_python", Sys.getenv("ASCENT_GPU_PYTHON", unset = "python"))
  bin <- if (file.exists(py)) py else Sys.which(py)
  if (!nzchar(bin)) skip("no Python interpreter available for the GPU backend")
  ok <- tryCatch(system2(bin, c("-c", shQuote("import jax")), stdout = FALSE, stderr = FALSE) == 0L,
                 error = function(e) FALSE)
  if (!isTRUE(ok)) skip("Python has no jax; skipping GPU backend test")
  Sys.setenv(JAX_PLATFORMS = "cpu")   # the unit test does not need a GPU
  bin
}

test_that("gpu = TRUE is ignored (with a message) outside the Wald bootstrap path", {
  obj <- make_toy()
  # score test: GPU note, then CPU score path with score columns
  expect_message(
    res <- ASCENT_algorithm(obj, celltype = "target", regr = "poisson",
                            test = "score", bootstrap = FALSE, gpu = TRUE),
    "gpu = TRUE")
  expect_true(all(c("score_beta", "score_p") %in% colnames(res@ASCENT.result)))
  # wald without bootstrap: GPU has no effect
  expect_message(
    ASCENT_algorithm(obj, celltype = "target", regr = "poisson",
                     test = "wald", bootstrap = FALSE, gpu = TRUE),
    "no effect")
})

test_that("gpu = TRUE runs the GPU bootstrap and recovers the true association", {
  bin <- gpu_python_or_skip()
  obj <- make_toy()
  res <- ASCENT_algorithm(obj, celltype = "target", ncores = 1L, regr = "poisson",
                          test = "wald", bootstrap = TRUE,
                          gpu = TRUE, gpu_R = 2000L, gpu_python = bin)@ASCENT.result

  expect_true(all(c("gene","peak","beta","se","z","p","boot_basic_p") %in% colnames(res)))
  expect_equal(nrow(res), 2L)
  bp <- res$boot_basic_p
  expect_true(all(bp > 0 & bp <= 1))                       # valid p-values
  sig  <- res$boot_basic_p[res$gene == "g_sig"]
  null <- res$boot_basic_p[res$gene == "g_null"]
  expect_lt(sig, 0.05)                                     # true pair is significant
  expect_gt(null, 0.05)                                    # null pair is not
})
