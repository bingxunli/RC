# Speed patch for the 3 final low-information endpoints.
# Keeps the CAUSE model structure but stops adaptive grid refinement earlier.
# Other 23 endpoints were fitted with the package default max_post_per_bin=0.001.
.orig_grid <- cause:::cause_grid_adapt
.b <- deparse(body(.orig_grid))
stopifnot(.b[1] == "{")
.new_body <- paste0("{\n  max_post_per_bin <- 0.05\n", paste(.b[-c(1, length(.b))], collapse = "\n"), "\n}")
.f <- .orig_grid
body(.f) <- parse(text = .new_body)[[1]]
.ns <- asNamespace("cause")
unlockBinding("cause_grid_adapt", .ns)
assign("cause_grid_adapt", .f, envir = .ns)
lockBinding("cause_grid_adapt", .ns)
cat("[coarse_grid_patch] forced max_post_per_bin = 0.05\n")
