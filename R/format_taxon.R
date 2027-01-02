#' Format a taxon
#' 
#' Formats a taxon so that it will be properly italicized in a ggpplot
#'
#' @param x A string representing a phylum, class, etc.
#' @param rank Optional. The taxonomic rank of the strings in \code{x}, for
#'   example "Genus" or "g". Only the first letter is used, and case is ignored.
#'   It can be a single value or a vector the same length as \code{x}. If the
#'   rank letter prefixing a string matches this rank, the letter is omitted
#'   from the result. The default, \code{NULL}, keeps all rank letters.
#'
#' @returns The string with asterisks properly inserted.
#' @details If a taxon begins with an upper case letter followed by lower case letters and does not contain an underscore, it is wrapped in asterisks. If it begins with an upper case letter followed by lower case letters and contains an underscore, the portion before the underscore is wrapped in asterisks, the underscore removed and any letters following the underscore left alone. If a taxon contains all upper case letters or digits it is not a proper taxon and is left alone.
#'
#' If a string begins with a single lower case letter indicating the rank (for example p, c, o, f, g or s) followed by one or more underscores, as in "f__Pseudomonaceae_B", the rank letter is kept and separated from the rest by a space. The remainder is then formatted by the rules above, so "f__Pseudomonaceae_B" becomes "f *Pseudomonaceae* B".
#'
#' If \code{rank} is supplied and the rank letter prefix matches the first letter of \code{rank}, the prefix is dropped. For example, \code{format_taxon("g__Pseudomonas", rank = "Genus")} returns "*Pseudomonas*". A prefix that does not match \code{rank} is kept, so a mislabeled entry remains visible.
#' @export
#'
#' @examples
#' format_taxon("UAB")
#' format_taxon("Pseudomonas_B")
#' format_taxon("Pseudomonas")
#' format_taxon("f__Pseudomonaceae_B")
#' format_taxon("f__Pseudomonaceae")
#' format_taxon("g__Pseudomonas", rank = "Genus")
#' format_taxon("f__Pseudomonaceae_B", rank = "Family")
format_taxon <- function(x, rank = NULL) {
  x <- stringr::str_trim(x)

  if (!is.null(rank)) {
    if (!is.character(rank) || !length(rank) %in% c(1L, length(x))) {
      stop("'rank' must be NULL, or a character vector of length 1 or length(x)")
    }
    rank_letter <- tolower(substr(stringr::str_trim(rank), 1L, 1L))
  }

  # Rank-prefixed strings such as "f__Pseudomonaceae_B": split into the rank
  # letter and the taxon name, format the name, then restore the prefix.
  parts <- stringr::str_match(x, "^([a-z])_+([^_].*)$")
  has_rank <- !is.na(parts[, 1])
  # Omit the rank letter when it matches the rank of the classification column
  matches_rank <- if (is.null(rank)) FALSE else (parts[, 2] == rank_letter) %in% TRUE
  prefix <- ifelse(has_rank & !matches_rank, paste0(parts[, 2], " "), "")
  taxon <- ifelse(has_rank, stringr::str_trim(parts[, 3]), x)

  formatted <- dplyr::case_when(
    # Case 1: ALL uppercase and/or digits -> leave unchanged
    stringr::str_detect(taxon, "^[A-Z0-9]+$") ~ taxon,

    # Case 2: underscore + single letter suffix
    stringr::str_detect(taxon, "_[A-Za-z]$") ~
      stringr::str_replace(taxon, "^([^_]+)_([A-Za-z])$", "*\\1* \\2"),

    # Case 3: everything else -> italicize whole thing
    TRUE ~ paste0("*", taxon, "*")
  )

  stringr::str_trim(paste0(prefix, formatted))
}
