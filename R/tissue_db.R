# =============================================================================
# tissue_db — Build tissue metadata database
# =============================================================================

#' @rdname tissue_db
#' @importFrom data.table fread fwrite data.table setorder
#' @export
setMethod("tissue_db",
  signature(metadata = "character", out_dir = "character"),
  function(metadata, out_dir) {

  message("IsoMerge::tissue_db")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  meta <- fread(metadata)
  message("  Samples: ", nrow(meta))

  # Expect columns: Sample_ID_adjusted, Biosample_tissue, Biosample_class, etc.
  required <- "Sample_ID_adjusted"
  if (!required %in% names(meta))
    stop("Metadata must have '", required, "' column")

  meta[, sample_id := Sample_ID_adjusted]
  if ("Biosample_tissue" %in% names(meta)) meta[, tissue := Biosample_tissue]
  else meta[, tissue := "Unknown"]

  if ("Biosample_class" %in% names(meta)) meta[, biosample_class := Biosample_class]
  else meta[, biosample_class := "Unknown"]

  # Auto-group tissues
  meta[, tissue_lower := tolower(tissue)]
  meta[, tissue_group := fcase(
    grepl("^brain", tissue_lower), "Brain",
    grepl("^heart", tissue_lower), "Heart",
    grepl("^liver", tissue_lower), "Liver",
    grepl("^muscle", tissue_lower), "Muscle",
    grepl("^kidney", tissue_lower), "Kidney",
    grepl("^ovary", tissue_lower), "Ovary",
    grepl("^testis", tissue_lower), "Testis",
    grepl("^large.intestine|^large_intestine", tissue_lower), "Large_Intestine",
    grepl("^spleen|lymph", tissue_lower), "Spleen",
    grepl("^adrenal", tissue_lower), "Adrenal_Gland",
    grepl("^embryo", tissue_lower), "Embryo",
    grepl("^eye|retina", tissue_lower), "Eye",
    grepl("^bone.marrow", tissue_lower), "Bone_Marrow",
    grepl("^thymus", tissue_lower), "Thymus",
    grepl("^lung", tissue_lower), "Lung",
    grepl("^peripheral.blood", tissue_lower), "Peripheral_Blood",
    grepl("pooled", tissue_lower), "Pooled_Reference",
    default = "Other"
  )]

  meta[, sample_class := fcase(
    grepl("tissue", tolower(biosample_class)), "Tissue",
    grepl("cell.line", tolower(biosample_class)), "Cell_Line",
    grepl("primary.cell", tolower(biosample_class)), "Primary_Cell",
    default = "Other"
  )]

  # Build combinations
  combos <- list()
  add_combo <- function(level, name, parent, sids, desc) {
    sids <- sort(unique(sids))
    if (length(sids) == 0) return()
    combos[[length(combos) + 1L]] <<- data.table(
      level = level, name = name, parent = parent,
      n_samples = length(sids), description = desc,
      sample_ids = paste(sids, collapse = ","))
  }

  add_combo("L5_all", "All_Samples", NA, meta$sample_id, "All samples")

  for (sc in unique(meta$sample_class))
    add_combo("L4_class", paste0("All_", sc), "All_Samples",
              meta[sample_class == sc, sample_id], paste("All", sc))

  for (tg in unique(meta[tissue_group != "Pooled_Reference", tissue_group])) {
    sids <- meta[tissue_group == tg, sample_id]
    add_combo("L2_tissue", tg, "All_Samples", sids, paste(tg, "- all subtypes"))

    for (sc in unique(meta[tissue_group == tg, sample_class])) {
      sc_ids <- meta[tissue_group == tg & sample_class == sc, sample_id]
      if (length(sc_ids) >= 2)
        add_combo("L3_tissue_class", paste0(tg, "_", sc), tg, sc_ids,
                  paste(tg, sc))
    }
  }

  combo_dt <- rbindlist(combos)
  setorder(combo_dt, level, -n_samples)
  combo_dt[, recommendation := fcase(
    n_samples >= 20, "Excellent",
    n_samples >= 10, "Good",
    n_samples >= 5, "Acceptable",
    n_samples >= 2, "Low",
    default = "Insufficient")]

  # Write
  fwrite(combo_dt, file.path(out_dir, "tissue_combinations.tsv"),
         sep = "\t", quote = FALSE)
  db_out <- meta[, .(sample_id, tissue, tissue_group, sample_class)]
  fwrite(db_out, file.path(out_dir, "tissue_db.tsv"),
         sep = "\t", quote = FALSE)

  message("  Groups: ", nrow(combo_dt))
  message("  Output: ", out_dir)
  invisible(combo_dt)
})
