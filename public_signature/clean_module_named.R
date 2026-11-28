# Load the tumour archetype gene signatures and give them their pipeline names.
# The .Rds stores them as AR / inflammation / NE1 / NE2 / cycling / hypoxia;
# scripts use AR / Inflammation / NE1 / NE2 / Cycling / Glycolysis.
# Renaming is done by name (not position) so it is robust to element order.

clean_module <- readRDS("~/VisHD/public_signature/clean_module.Rds")

name_map <- c(
  AR           = "AR",
  inflammation = "Inflammation",
  NE1          = "NE1",
  NE2          = "NE2",
  cycling      = "Cycling",
  hypoxia      = "Glycolysis"
)

stopifnot(setequal(names(clean_module), names(name_map)))
clean_module <- clean_module[names(name_map)]
names(clean_module) <- unname(name_map)

str(clean_module)
print(lengths(clean_module))

saveRDS(clean_module, "~/VisHD/public_signature/clean_module_named.Rds")
