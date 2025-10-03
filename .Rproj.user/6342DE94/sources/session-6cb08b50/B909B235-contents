suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(stringi)
  library(stringdist)
  library(fuzzyjoin)
  library(AnnotationDbi)
  library(GO.db)
})

# ---------- Utility ----------
normalize_term <- function(x) {
  x |>
    stringi::stri_trans_general("Latin-ASCII") |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9 ]+", " ") |>
    stringr::str_squish()
}

`%||%` <- function(a, b) ifelse(is.null(a), b, a)

# Coercizione robusta: qualunque contenitore di sinonimi -> character()
coerce_to_char_vec <- function(x) {
  if (is.null(x)) return(character(0))
  
  # Se è un oggetto S4 (Bioconductor)
  if (methods::is(x, "S4")) {
    if (requireNamespace("S4Vectors", quietly = TRUE)) {
      if (methods::is(x, "Rle")) {
        x <- S4Vectors::runValue(x)
      } else if (methods::is(x, "CharacterList") || methods::is(x, "CompressedCharacterList")) {
        x <- as.character(unlist(x, use.names = FALSE))
      }
    }
    # Tentativo generico di coerce S4 -> character
    x <- tryCatch(methods::as(x, "character"), error = function(e) x)
  }
  
  # Se è una lista, appiattisci
  if (is.list(x)) x <- unlist(x, use.names = FALSE)
  
  # Forza a character (fail-safe)
  x <- tryCatch(as.character(x), error = function(e) character(0))
  x <- x[!is.na(x)]
  x <- x[nzchar(x)]
  
  # Alcune build concatenano più sinonimi con separatori | ; ///
  if (length(x)) {
    x <- unlist(strsplit(x, "\\s*(\\|{1,2}|;|///)\\s*"))
    x <- x[nzchar(x)]
  }
  
  unique(x)
}

# ---------- 1) Reference GO con sinonimi robusti ----------
build_go_reference <- function() {
  # Core GO: ID, TERM, ONTOLOGY
  go_core <- AnnotationDbi::select(
    GO.db,
    keys    = AnnotationDbi::keys(GO.db, keytype = "GOID"),
    columns = c("GOID", "TERM", "ONTOLOGY"),
    keytype = "GOID"
  ) |>
    dplyr::as_tibble() |>
    dplyr::distinct(GOID, TERM, ONTOLOGY, .keep_all = TRUE) |>
    dplyr::transmute(
      term_id    = GOID,
      term_name  = TERM,
      ontology   = ONTOLOGY,   # "BP","CC","MF"
      ref_source = "GO",
      term_norm  = normalize_term(TERM)
    )
  
  # Sinonimi: filtra automaticamente ciò che è leggibile, ignora il resto (fail-safe)
  syn_df <- tryCatch({
    syn_list <- AnnotationDbi::as.list(GOSYNONYM)
    if (is.null(syn_list)) {
      dplyr::tibble(term_id=character(), term_name=character(),
                    ontology=character(), ref_source=character(), term_norm=character())
    } else {
      dplyr::tibble(term_id = names(syn_list), raw = syn_list) |>
        dplyr::mutate(syn = lapply(raw, coerce_to_char_vec)) |>
        tidyr::unnest_longer(syn, values_to = "term_name", keep_empty = FALSE) |>
        dplyr::filter(!is.na(term_name) & term_name != "") |>
        dplyr::distinct(term_id, term_name) |>
        dplyr::left_join(go_core |> dplyr::select(term_id, ontology), by = "term_id") |>
        dplyr::mutate(
          ref_source = "GO",
          term_norm  = normalize_term(term_name)
        ) |>
        dplyr::distinct(term_id, term_name, ontology, ref_source, term_norm)
    }
  }, error = function(e) {
    message("Sinonimi GO parziali o non disponibili: ", conditionMessage(e))
    dplyr::tibble(term_id=character(), term_name=character(),
                  ontology=character(), ref_source=character(), term_norm=character())
  })
  
  dplyr::bind_rows(go_core, syn_df) |>
    dplyr::distinct(term_id, term_name, ontology, ref_source, term_norm)
}

# ---------- 2) Reference KEGG (se disponibile; altrimenti tabella vuota) ----------
build_kegg_reference <- function() {
  tryCatch({
    suppressPackageStartupMessages(library(KEGGREST))
    pw <- KEGGREST::keggList("pathway", "hsa")
    tibble(
      term_id    = names(pw),
      term_name  = as.character(pw),
      ontology   = "KEGG",
      ref_source = "KEGG",
      term_norm  = normalize_term(as.character(pw))
    ) |>
      dplyr::distinct()
  }, error = function(e) {
    message("KEGG non disponibile (offline?). Procedo solo con GO.")
    tibble(term_id=character(), term_name=character(), ontology=character(),
           ref_source=character(), term_norm=character())
  })
}

# ---------- 3) Matching (exact + fuzzy con Jaro–Winkler >= 0.92) ----------
match_terms <- function(df_terms, go_ref, kegg_ref, jw_threshold = 0.92) {
  ref_all <- dplyr::bind_rows(go_ref, kegg_ref) |>
    dplyr::distinct(term_id, term_name, ontology, ref_source, term_norm)
  
  df_terms2 <- df_terms |>
    janitor::clean_names() |>
    dplyr::mutate(published_norm = normalize_term(published_term))
  
  # EXACT
  exact <- df_terms2 |>
    dplyr::inner_join(ref_all, by = c("published_norm" = "term_norm")) |>
    dplyr::mutate(match_method = "exact", match_score = 1)
  
  # FUZZY sui rimanenti
  remaining <- dplyr::anti_join(df_terms2, exact |> dplyr::select(published_term), by = "published_term")
  
  fuzzy <- fuzzyjoin::stringdist_left_join(
    remaining, ref_all,
    by = c("published_norm" = "term_norm"),
    method = "jw",
    max_dist = 1 - jw_threshold,
    distance_col = "dist"
  ) |>
    dplyr::mutate(match_method = "fuzzy", match_score = 1 - dist) |>
    dplyr::filter(match_score >= jw_threshold)
  
  matched_all <- dplyr::bind_rows(exact, fuzzy) |>
    dplyr::arrange(dplyr::desc(match_score)) |>
    dplyr::group_by(published_term) |>
    dplyr::slice_max(order_by = match_score, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  
  # UNMATCHED
  unmatched <- dplyr::anti_join(df_terms2, matched_all |> dplyr::select(published_term), by = "published_term") |>
    dplyr::mutate(
      term_id    = NA_character_,
      term_name  = NA_character_,
      ontology   = NA_character_,
      ref_source = NA_character_,
      match_method = NA_character_,
      match_score  = NA_real_
    )
  
  # Output ordinato
  out <- dplyr::bind_rows(matched_all, unmatched) |>
    dplyr::relocate(ontology, term_id, term_name, ref_source, match_method, match_score,
                    .after = published_term) |>
    dplyr::arrange(dataset, priority, published_term)
  
  list(mapping = out, unmatched = unmatched)
}

# ---------- 4) Overrides manuali ----------
apply_overrides <- function(mapping_df, overrides_path) {
  if (!file.exists(overrides_path)) return(mapping_df)
  
  ov <- readr::read_csv(overrides_path, show_col_types = FALSE) |>
    janitor::clean_names()
  stopifnot(all(c("published_term","term_id") %in% names(ov)))
  
  mapping_df |>
    dplyr::left_join(ov, by = "published_term", suffix = c("", "_ov")) |>
    dplyr::mutate(
      term_id   = dplyr::coalesce(term_id_ov, term_id),
      term_name = dplyr::coalesce(term_name_ov, term_name),
      match_method = dplyr::if_else(!is.na(term_id_ov), "manual", match_method),
      match_score  = dplyr::if_else(!is.na(term_id_ov), 1, match_score),
      ontology     = dplyr::if_else(!is.na(term_id_ov) & is.na(ontology) & stringr::str_detect(term_id_ov, "^GO:"),
                                    "GO", ontology),
      ref_source   = dplyr::if_else(!is.na(term_id_ov) & is.na(ref_source) & stringr::str_detect(term_id_ov, "^GO:"),
                                    "GO", ref_source)
    ) |>
    dplyr::select(-dplyr::matches("_ov$"))
}

# ---------- 5) Validazione ----------
validate_mapping <- function(map_df, go_ref, kegg_ref) {
  valid_go   <- unique(go_ref$term_id)
  valid_kegg <- unique(kegg_ref$term_id)
  
  probs <- map_df |>
    dplyr::mutate(
      id_type = dplyr::case_when(
        stringr::str_detect(term_id %||% "", "^GO:")  ~ "GO",
        stringr::str_detect(term_id %||% "", "^hsa") ~ "KEGG",
        TRUE ~ NA_character_
      ),
      id_exists = dplyr::case_when(
        id_type == "GO"   ~ term_id %in% valid_go,
        id_type == "KEGG" ~ term_id %in% valid_kegg,
        TRUE              ~ is.na(term_id)
      )
    ) |>
    dplyr::filter(!id_exists)
  
  list(
    n_total     = nrow(map_df),
    n_matched   = sum(!is.na(map_df$term_id)),
    n_unmatched = sum(is.na(map_df$term_id)),
    problems    = probs
  )
}

# ---------- 6) Runner ----------
run_match <- function(
    terms_csv      = "reports/EV_proteome_published_terms_to_match.csv",
    overrides_csv  = "reports/EV_proteome_manual_overrides.csv",
    out_csv        = "reports/EV_proteome_published_terms_2025-10-02.csv",
    out_unmatched  = "reports/EV_proteome_published_terms_unmatched_2025-10-02.csv",
    jw_threshold   = 0.92
) {
  message("Carico termini pubblicati: ", terms_csv)
  terms <- readr::read_csv(terms_csv, show_col_types = FALSE) |>
    janitor::clean_names()
  
  message("Costruisco reference GO/KEGG…")
  go_ref   <- build_go_reference()
  kegg_ref <- build_kegg_reference()
  
  message("Matching (exact + fuzzy jw >= ", jw_threshold, ")…")
  res <- match_terms(terms, go_ref, kegg_ref, jw_threshold = jw_threshold)
  mapping <- res$mapping
  
  message("Applico overrides (se presenti)…")
  mapping2 <- apply_overrides(mapping, overrides_csv)
  
  message("Scrivo output…")
  readr::write_csv(mapping2, out_csv)
  readr::write_csv(mapping2 |> dplyr::filter(is.na(term_id)), out_unmatched)
  
  message("Validazione ID…")
  v <- validate_mapping(mapping2, go_ref, kegg_ref)
  
  message("Totale: ", v$n_total, " | Matched: ", v$n_matched, " | Unmatched: ", v$n_unmatched)
  if (nrow(v$problems)) {
    message("⚠️ Attenzione: ", nrow(v$problems), " righe con ID non validi.")
  } else {
    message("Validazione ID: OK")
  }
  
  invisible(list(summary = v, mapping = mapping2))
}
