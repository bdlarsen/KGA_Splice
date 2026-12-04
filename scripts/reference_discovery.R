# Identify candidates without modifying source files or the bank.
read_reference_selection <- function(path) {
    selection <- read.delim(path, colClasses = "character", check.names = FALSE,
                            quote = "", comment.char = "", na.strings = character())
    if (!identical(names(selection), c("sample_id", "person_id", "condition")) ||
        !nrow(selection) || anyNA(selection) || any(!nzchar(as.matrix(selection))))
        stop_reference("Selection must have non-empty sample_id, person_id, condition columns.")
    invisible(lapply(selection$sample_id, reference_id, "sample_id"))
    invisible(lapply(selection$person_id, reference_id, "person_id"))
    if (any(!selection$condition %in% c("nt", "puro")))
        stop_reference("Selection condition must be nt or puro.")
    if (anyDuplicated(selection$sample_id) || anyDuplicated(selection[c("person_id", "condition")]))
        stop_reference("Duplicate sample or person/condition in selection.")
    selection
}

discover_reference_bams <- function(selection, bank_samples, roots) {
    required <- c("sample_id", "person_id", "condition")
    if (!is.data.frame(selection) || !is.data.frame(bank_samples) ||
        !all(required %in% names(selection)) || !all(required %in% names(bank_samples)) ||
        anyNA(selection[required]) || anyNA(bank_samples[required]) ||
        anyDuplicated(selection$sample_id) || anyDuplicated(selection[c("person_id", "condition")]) ||
        anyDuplicated(bank_samples$sample_id))
        stop_reference("Invalid selection or bank identity metadata.")
    if (!length(roots) || anyNA(roots) || any(!nzchar(roots)) || any(!dir.exists(roots)))
        stop_reference("At least one existing scan directory is required.")
    roots <- unique(vapply(roots, normalizePath, "", winslash = "/", mustWork = TRUE))
    paths <- unique(unlist(lapply(roots, function(root)
        list.files(root, pattern = "\\.bam$", full.names = TRUE, recursive = TRUE,
                   ignore.case = TRUE)), use.names = FALSE))
    if (length(paths)) {
        paths <- unique(vapply(paths, normalizePath, "", winslash = "/", mustWork = TRUE))
        within_root <- vapply(paths, function(path)
            any(vapply(roots, function(root)
                startsWith(path, paste0(sub("/+$", "", root), "/")), logical(1))), logical(1))
        if (any(!within_root)) stop_reference("A scanned BAM resolves outside the chosen roots.")
    }
    output <- vector("list", nrow(selection))
    for (i in seq_len(nrow(selection))) {
        row <- selection[i, , drop = FALSE]
        found <- match(row$sample_id, bank_samples$sample_id)
        same_person <- bank_samples$person_id == row$person_id & bank_samples$condition == row$condition
        if (!is.na(found)) {
            if (bank_samples$person_id[found] != row$person_id ||
                bank_samples$condition[found] != row$condition)
                stop_reference("Existing sample has different person or condition: ", row$sample_id)
            output[[i]] <- data.frame(row, status = "already_in_bank", bam = "")
            next
        }
        if (any(same_person)) stop_reference("Person/condition already exists in bank: ", row$person_id)
        candidates <- unique(c(row$sample_id, paste0("G150-", row$sample_id)))
        names <- basename(paths)
        matched <- vapply(names, function(name) any(vapply(candidates, function(id)
            name == paste0(id, ".bam") || startsWith(name, paste0(id, "_")) ||
                startsWith(name, paste0(id, "-")), logical(1))), logical(1))
        matches <- paths[matched]
        if (length(matches) != 1L)
            stop_reference("Expected exactly one BAM for ", row$sample_id, "; found ", length(matches),
                           if (length(matches)) paste0(": ", paste(matches, collapse = "; ")) else ".")
        output[[i]] <- data.frame(row, status = "new", bam = matches)
    }
    result <- do.call(rbind, output)
    new_paths <- result$bam[result$status == "new"]
    if (anyDuplicated(new_paths)) stop_reference("One BAM matches multiple selected samples.")
    rownames(result) <- NULL
    result
}
