# Librarys ----------------------------------------------------------------
# install.packages("pdftools", type = "source")
# install.packages("qpdf", type = "source")
# install.packages("contentanalysis", type = "source")
# install.packages("bibliometrix", type = "source")
# install.packages("revtools")
# install.packages("countrycode")
# install.packages("paletteer")
{
library(contentanalysis)
library(bibliometrix)
library(pdftools)
library(qpdf)
library(tidyverse)
library(ggplot2)
library(countrycode)
library(tidyr)
library(dplyr)
library(wordcloud)
library(forcats)
library(revtools)
library(stringr)
library(readr)
library(purrr)
library(paletteer)
library(stringi)
library(sf)
library(leaflet)
library(rnaturalearth)
library(rnaturalearthdata)
library(viridisLite)
library(ggrepel)
library(openxlsx)
library(tidytext)
library(igraph)
library(ggraph)
}

# Path --------------------------------------------------------------------

getwd()
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/")

getwd()
list.dirs()
list.files(path = "HCC/")
list.files(path = "Viral Hepatitis/")


# Bibliometric Analysis ---------------------------------------------------

#Script for read .txt and .ris
# SCRIPT RIS
safe_squish <- function(x){
  x <- ifelse(is.na(x), "", x)
  x <- str_replace_all(x, "[\r\n\t]+", " ")
  x <- str_squish(x)
  ifelse(x == "", NA_character_, x)
}

read_lines_robust <- function(file){
  x <- try(readLines(file, warn = FALSE, encoding = "UTF-8"), silent = TRUE)
  if (inherits(x, "try-error")) x <- readLines(file, warn = FALSE, encoding = "latin1")
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- gsub("<[[:alnum:]]{2,3}>", "", x)  # remove <c3><b3> etc
  x <- gsub("\r", "", x)
  x
}

split_ris_records <- function(lines){
  end_idx <- which(str_detect(lines, "^ER\\s*-"))
  if (!length(end_idx)) return(list(lines))
  start_idx <- c(1, end_idx[-length(end_idx)] + 1)
  map2(start_idx, end_idx, ~ lines[.x:.y])
}

guess_db <- function(f){
  f_low <- tolower(basename(f))
  dplyr::case_when(
    str_detect(f_low, "scopus") ~ "Scopus",
    str_detect(f_low, "embase") ~ "Embase",
    str_detect(f_low, "ebsco")  ~ "EBSCO",
    TRUE ~ "Unknown"
  )
}

parse_one_record <- function(rec_lines){
  rec_lines <- rec_lines[nzchar(rec_lines)]
  
  m <- str_match(rec_lines, "^([A-Z0-9]{2})\\s*-\\s*(.*)$")
  tag <- m[,2]
  val <- m[,3]
  is_cont <- is.na(tag) & str_detect(rec_lines, "^\\s+")
  
  out <- list()
  last_tag <- NA_character_
  
  for (i in seq_along(rec_lines)) {
    if (!is.na(tag[i])) {
      last_tag <- tag[i]
      out[[last_tag]] <- c(out[[last_tag]], val[i])
    } else if (is_cont[i] && !is.na(last_tag)) {
      out[[last_tag]][length(out[[last_tag]])] <-
        paste(out[[last_tag]][length(out[[last_tag]])], str_squish(rec_lines[i]))
    }
  }
  
  get1 <- function(tags){
    for (tg in tags) {
      if (!is.null(out[[tg]]) && length(out[[tg]]) > 0) return(out[[tg]][1])
    }
    NA_character_
  }
  get_all <- function(tags){
    vals <- unlist(out[tags], use.names = FALSE)
    vals <- vals[nzchar(vals)]
    vals
  }
  
  title    <- get1(c("TI","T1","CT"))
  journal  <- get1(c("JO","JF","T2","JA"))
  year_s   <- get1(c("PY","Y1","DA"))
  year     <- suppressWarnings(readr::parse_number(year_s))
  
  authors  <- unique(get_all(c("AU","A1","A2","A3")))
  keywords <- unique(get_all(c("KW","DE","ID","K1","K2")))
  abstract <- get1(c("AB","N2"))
  
  # Afilliation/Adress
  affil <- unique(get_all(c(
    "M1","M2","M3",
    "AD","C1","C2","C3",
    "AF","RP","IN","N1"
  )))
  
  #  published as fallback
  place <- unique(get_all(c("CY","PP","PI","PL")))
  
  tibble(
    title     = safe_squish(title),
    authors   = safe_squish(paste(authors, collapse = "; ")),
    journal   = ifelse(is.na(journal) | journal == "", "(No Journal)", safe_squish(journal)),
    year      = ifelse(is.na(year) | year < 1800 | year > (as.numeric(format(Sys.Date(), "%Y")) + 1),
                       NA_integer_, as.integer(year)),
    keywords  = safe_squish(paste(keywords, collapse = "; ")),
    abstract  = safe_squish(abstract),
    affil_raw = safe_squish(paste(affil, collapse = "; ")),
    place_raw = safe_squish(paste(place, collapse = "; "))
  )
}

read_ris_file <- function(file, corpus){
  db <- guess_db(file)
  message("RIS: ", basename(file), " | db=", db)
  
  lines <- read_lines_robust(file)
  recs  <- split_ris_records(lines)
  
  df <- map_dfr(recs, parse_one_record) %>%
    filter(!(is.na(title) & is.na(abstract))) %>%
    mutate(
      corpus      = corpus,
      database    = db,
      source_file = basename(file),
      .before = 1
    )
  df
}

read_folder_ris <- function(folder){
  full <- file.path(getwd(), folder)
  files <- list.files(full, pattern = "\\.ris$", full.names = TRUE, ignore.case = TRUE)
  
  message("\n== Pasta RIS: ", folder, " | arquivos: ", length(files), " ==")
  print(basename(files))
  
  if (!length(files)) return(tibble())
  bind_rows(lapply(files, read_ris_file, corpus = folder))
}

# Country without countrycode
build_country_regex <- function(){
  if (!requireNamespace("maps", quietly = TRUE)) {
    stop("'maps' not found. Need: install.packages('maps')")
  }
  cn <- unique(na.omit(maps::iso3166$mapname))
  cn <- str_replace_all(cn, ":", " ")
  cn <- unique(cn)
  
  aliases <- c(
    "USA" = "United States",
    "U.S.A." = "United States",
    "U.S." = "United States",
    "United States of America" = "United States",
    "UK" = "United Kingdom",
    "U.K." = "United Kingdom",
    "England" = "United Kingdom",
    "Scotland" = "United Kingdom",
    "Wales" = "United Kingdom",
    "Russia" = "Russian Federation",
    "Iran" = "Iran"
  )
  
  pats <- c(names(aliases), cn)
  pats <- pats[order(nchar(pats), decreasing = TRUE)]
  pats_esc <- str_replace_all(pats, "([\\W])", "\\\\\\1")
  regex <- paste0("\\b(", paste(pats_esc, collapse = "|"), ")\\b")
  list(regex = regex, aliases = aliases)
}

infer_countries <- function(affil_raw, place_raw, CR){
  txt <- paste(
    ifelse(is.na(affil_raw), "", affil_raw),
    ifelse(is.na(place_raw), "", place_raw),
    sep = " ; "
  ) |> str_squish()
  
  if (txt == "") return(tibble(country_all = NA_character_, country_main = NA_character_))
  
  hits <- str_extract_all(txt, CR$regex)[[1]]
  hits <- hits[!is.na(hits)]
  if (!length(hits)) return(tibble(country_all = NA_character_, country_main = NA_character_))
  
  hits_norm <- ifelse(hits %in% names(CR$aliases), CR$aliases[hits], hits)
  hits_norm <- unique(hits_norm)
  
  tibble(
    country_all  = paste(hits_norm, collapse = "; "),
    country_main = hits_norm[1]
  )
}

add_inferred_countries <- function(df){
  CR <- build_country_regex()
  df %>%
    mutate(.tmp = pmap(list(affil_raw, place_raw),
                       ~ infer_countries(..1, ..2, CR))) %>%
    tidyr::unnest(.tmp)
}

# Using functions
ris_vh  <- read_folder_ris("Viral Hepatitis")
ris_hcc <- read_folder_ris("HCC")

# 1) regex + aliases (without countrycode)
build_country_regex <- function(){
  if (!requireNamespace("maps", quietly = TRUE)) {
    stop("Pacote 'maps' não encontrado. Instale com: install.packages('maps')")
  }
  
  cn <- unique(na.omit(maps::iso3166$mapname))
  cn <- str_replace_all(cn, ":", " ")
  cn <- unique(cn)
  
  aliases <- c(
    "USA" = "United States",
    "U.S.A." = "United States",
    "U.S." = "United States",
    "United States of America" = "United States",
    "UK" = "United Kingdom",
    "U.K." = "United Kingdom",
    "England" = "United Kingdom",
    "Scotland" = "United Kingdom",
    "Wales" = "United Kingdom",
    "Russia" = "Russian Federation",
    "Iran, Islamic Republic of" = "Iran"
  )
  
  pats <- c(names(aliases), cn)
  pats <- pats[order(nchar(pats), decreasing = TRUE)]
  pats_esc <- str_replace_all(pats, "([\\W])", "\\\\\\1")
  regex <- paste0("\\b(", paste(pats_esc, collapse = "|"), ")\\b")
  
  list(regex = regex, aliases = aliases)
}

CR <- build_country_regex()

# 2) extract: return country_all + country_main
extract_countries <- function(affil_raw, place_raw = NA_character_, CR){
  txt <- paste(
    ifelse(is.na(affil_raw), "", affil_raw),
    ifelse(is.na(place_raw), "", place_raw),
    sep = " ; "
  ) |>
    str_replace_all("[\r\n\t]+", " ") |>
    str_squish()
  
  if (txt == "") {
    return(tibble(country_all = NA_character_, country_main = NA_character_))
  }
  
  hits <- str_extract_all(txt, CR$regex)[[1]]
  hits <- hits[!is.na(hits)]
  if (!length(hits)) {
    return(tibble(country_all = NA_character_, country_main = NA_character_))
  }
  
  # normalization aliases (USA -> United States etc.)
  hits_norm <- ifelse(hits %in% names(CR$aliases), CR$aliases[hits], hits)
  
  # country_main = more freqe
  tab <- sort(table(hits_norm), decreasing = TRUE)
  top <- names(tab)[1]
  
  tibble(
    country_all  = paste(unique(hits_norm), collapse = "; "),
    country_main = top
  )
}

# apply to data.frame ris_hcc
ris_hcc_countries <- ris_hcc %>%
  mutate(.tmp = pmap(list(affil_raw, place_raw), ~extract_countries(..1, ..2, CR))) %>%
  unnest(.tmp)

# bind all in "country"
# creating "country_filt" with 1 country (country_main > 1º of country_all > fallback por regex)
ris_hcc2 <- ris_hcc_countries %>%
  mutate(
    country = str_squish(paste(
      # ifelse(is.na(affil_raw),   "", affil_raw),
      ifelse(is.na(place_raw),   "", place_raw),
      ifelse(is.na(country_all), "", country_all),
      ifelse(is.na(country_main),"", country_main),
      sep = " "
    )),
    country = na_if(country, "")
  ) %>%
  mutate(
    country_all_first = ifelse(
      is.na(country_all),
      NA_character_,
      str_trim(str_split(country_all, " ", simplify = TRUE)[, 1])
    ),
    country_filt = coalesce(country_main, country_all_first)
  ) %>%
  select(-country_all_first)

ris_hcc2 <- ris_hcc2 %>%
  mutate(
    country_filt = if_else(
      is.na(country_filt) & str_detect(country, "\\bUnited States\\b"),
      "United States",
      country_filt
    )
  )

ris_hcc2 <- ris_hcc2 %>%
  select(-any_of(c("affil_raw", "place_raw", "country_all", "country_main", "country")))

# Apply to data.frame ris_vh
ris_vh_countries <- ris_vh %>%
  mutate(.tmp = pmap(list(affil_raw, place_raw), ~extract_countries(..1, ..2, CR))) %>%
  unnest(.tmp)

# Bind all in "country"
# Creating "country_filt" with 1 country (country_main > 1º of country_all > fallback por regex)
ris_vh2 <- ris_vh_countries %>%
  mutate(
    country = str_squish(paste(
      # ifelse(is.na(affil_raw),   "", affil_raw),
      ifelse(is.na(place_raw),   "", place_raw),
      ifelse(is.na(country_all), "", country_all),
      ifelse(is.na(country_main),"", country_main),
      sep = " "
    )),
    country = na_if(country, "")
  ) %>%
  mutate(
    country_all_first = ifelse(
      is.na(country_all),
      NA_character_,
      str_trim(str_split(country_all, " ", simplify = TRUE)[, 1])
    ),
    country_filt = coalesce(country_main, country_all_first)
  ) %>%
  select(-country_all_first)

ris_vh2 <- ris_vh2 %>%
  mutate(
    country_filt = if_else(
      is.na(country_filt) & str_detect(country, "\\bUnited States\\b"),
      "United States",
      country_filt
    )
  )

ris_vh2 <- ris_vh2 %>%
  select(-any_of(c("affil_raw", "place_raw", "country_all", "country_main", "country")))

# SCRIPT for PUBMED (TXT)
safe_squish <- function(x){
  x <- ifelse(is.na(x), "", x)
  x <- str_replace_all(x, "[\r\n\t]+", " ")
  x <- str_squish(x)
  ifelse(x == "", NA_character_, x)
}

coalesce_cols <- function(df, cols){
  cols <- cols[cols %in% names(df)]
  if (length(cols) == 0) return(rep(NA_character_, nrow(df)))
  out <- df[[cols[1]]]
  if (length(cols) > 1) for (nm in cols[-1]) out <- dplyr::coalesce(out, df[[nm]])
  as.character(out)
}

normalize_pubmed_bibliometrix <- function(df, corpus, source_file){
  tb <- tibble::as_tibble(df)
  
  title   <- coalesce_cols(tb, c("TI","T1","title","TI_AB"))
  authors <- coalesce_cols(tb, c("AU","AF","author","AU_UN"))
  journal <- coalesce_cols(tb, c("SO","JI","JO","journal","T2"))
  year_s  <- coalesce_cols(tb, c("PY","Y1","Year","DP"))
  year    <- suppressWarnings(readr::parse_number(year_s))
  abstract<- coalesce_cols(tb, c("AB","N2","Abstract"))
  
  affil <- coalesce_cols(tb, c("C1","AD","RP","AU_UN"))
  
  tibble(
    corpus      = corpus,
    database    = "PubMed",
    source_file = basename(source_file),
    title       = safe_squish(title),
    authors     = safe_squish(authors),
    journal     = ifelse(is.na(journal) | journal == "", "(No Journal)", safe_squish(journal)),
    year        = ifelse(is.na(year) | year < 1800 | year > (as.numeric(format(Sys.Date(), "%Y")) + 1),
                         NA_integer_, as.integer(year)),
    keywords    = NA_character_,
    abstract    = safe_squish(abstract),
    affil_raw   = safe_squish(affil)
  )
}

read_pubmed_txt <- function(file, corpus){
  message("PubMed: ", basename(file))
  df <- bibliometrix::convert2df(file, dbsource = "pubmed", format = "pubmed")
  normalize_pubmed_bibliometrix(df, corpus = corpus, source_file = file)
}

# Using function for PUBMED:
pub_hcc <- read_pubmed_txt("HCC/PUBMED.txt", corpus="HCC")
pub_vh  <- read_pubmed_txt("Viral Hepatitis/pubmed-HepatitisV-set.txt", corpus="Viral Hepatitis")

# Regex of country + aliases (without countrycode)
build_country_regex <- function(){
  if (!requireNamespace("maps", quietly = TRUE)) {
    stop("Pacote 'maps' não encontrado. Instale com: install.packages('maps')")
  }
  
  cn <- unique(na.omit(maps::iso3166$mapname))
  cn <- str_replace_all(cn, ":", " ")
  cn <- unique(cn)
  
  aliases <- c(
    "USA" = "United States",
    "U.S.A." = "United States",
    "U.S." = "United States",
    "United States of America" = "United States",
    "UK" = "United Kingdom",
    "U.K." = "United Kingdom",
    "England" = "United Kingdom",
    "Scotland" = "United Kingdom",
    "Wales" = "United Kingdom",
    "Russia" = "Russian Federation",
    "Iran, Islamic Republic of" = "Iran"
  )
  
  pats <- c(names(aliases), cn)
  pats <- pats[order(nchar(pats), decreasing = TRUE)]
  pats_esc <- str_replace_all(pats, "([\\W])", "\\\\\\1")
  regex <- paste0("\\b(", paste(pats_esc, collapse = "|"), ")\\b")
  
  list(regex = regex, aliases = aliases, canon = cn)
}

CR <- build_country_regex()

# Normalization of country (ex: CHINA -> China)
normalize_country <- function(x, CR){
  if (is.na(x) || x == "") return(NA_character_)
  
  # aliases case-insensitive
  ali_keys <- names(CR$aliases)
  m_ali <- match(tolower(x), tolower(ali_keys))
  if (!is.na(m_ali)) return(unname(CR$aliases[[m_ali]]))
  
  # canon (maps::iso3166$mapname) case-insensitive
  m_can <- match(tolower(x), tolower(CR$canon))
  if (!is.na(m_can)) return(CR$canon[[m_can]])
  
  x
}

# Extract case-insensitive
extract_countries_from_text <- function(txt, CR){
  txt <- ifelse(is.na(txt), "", txt) |>
    str_replace_all("[\r\n\t]+", " ") |>
    str_squish()
  
  if (txt == "") {
    return(tibble(country_all = NA_character_, country_main = NA_character_))
  }
  
  hits <- str_extract_all(txt, regex(CR$regex, ignore_case = TRUE))[[1]]
  hits <- hits[!is.na(hits)]
  if (!length(hits)) {
    return(tibble(country_all = NA_character_, country_main = NA_character_))
  }
  
  hits_norm <- vapply(hits, normalize_country, character(1), CR = CR)
  
  tab <- sort(table(hits_norm), decreasing = TRUE)
  top <- names(tab)[1]
  
  tibble(
    country_all  = paste(unique(hits_norm), collapse = "; "),
    country_main = top
  )
}

# Applying for PubMed (pub_hcc e pub_vh)
add_countries_pubmed <- function(df, CR){
  df %>%
    mutate(.tmp = map(affil_raw, ~extract_countries_from_text(.x, CR))) %>%
    unnest(.tmp) %>%
    mutate(
      country = str_squish(paste(
        ifelse(is.na(affil_raw),   "", affil_raw),
        ifelse(is.na(country_all), "", country_all),
        ifelse(is.na(country_main),"", country_main),
        sep = " ; "
      )),
      country = na_if(country, ""),
      
      country_all_first = ifelse(
        is.na(country_all),
        NA_character_,
        str_trim(str_split(country_all, ";", simplify = TRUE)[, 1])
      ),
      country_filt = coalesce(country_main, country_all_first),
      
      # correção adicional p/ United States em qualquer caixa
      country_filt = if_else(
        is.na(country_filt) & str_detect(country, regex("\\bUnited States\\b", ignore_case = TRUE)),
        "United States",
        country_filt
      )
    ) %>%
    select(-country_all_first)
}

pub_hcc2 <- add_countries_pubmed(pub_hcc, CR)
pub_vh2  <- add_countries_pubmed(pub_vh,  CR)

pub_hcc2 <- pub_hcc2 %>%
  select(-any_of(c("affil_raw", "place_raw", "country_all", "country_main", "country")))
pub_vh2 <- pub_vh2 %>%
  select(-any_of(c("affil_raw", "place_raw", "country_all", "country_main", "country")))

#Bind data.frames
data_all <- rbind(pub_hcc2, pub_vh2, ris_hcc2, ris_vh2)

readr::write_csv(data_all, "biblio_unificado_NEW_HCC_VH.csv")

## Vizualization ================================

biblio_df <- read.csv("biblio_unificado_NEW_HCC_VH.csv") #3472

# Using in a ggplot2 chart:
scale_colour_paletteer_d("MoMAColors::Exter")
scale_fill_paletteer_d("MoMAColors::Exter")

normalize_title <- function(x) {
  x %>%
    stri_trans_general("Latin-ASCII") %>%     
    str_to_lower() %>%                        
    str_replace_all("&amp;", " and ") %>%     
    str_replace_all("[[:punct:]]", " ") %>%   
    str_squish()                             
}

dedup_biblio <- function(df) {
  stopifnot(all(c("title","database","year","abstract") %in% names(df)))
  
  db_priority <- c(PubMed = 1, Scopus = 2, Embase = 3, EBSCO = 4, Other = 5)
  
  df %>%
    mutate(
      title_key   = normalize_title(title),
      db_rank     = db_priority[database] %||% 999L,
      abstr_len   = nchar(abstract %||% ""),
      year_rank   = if_else(is.na(year), -Inf, year)  # anos NA ficam por último
    ) %>%
    arrange(title_key, db_rank, desc(abstr_len), desc(year_rank)) %>%
    group_by(title_key) %>%
    slice_head(n = 1) %>%
    ungroup() %>%
    select(-title_key, -db_rank, -abstr_len, -year_rank)
}

n_before <- nrow(biblio_df)
biblio_df_dedup <- dedup_biblio(biblio_df)
n_after  <- nrow(biblio_df_dedup)

message("Registros antes: ", n_before)
message("Registros depois: ", n_after)
message("Duplicatas removidas: ", n_before - n_after)

dups_list <- biblio_df %>%
  mutate(title_key = normalize_title(title)) %>%
  add_count(title_key, name = "dup_n") %>%
  filter(dup_n > 1) %>%
  distinct(title) %>%
  arrange(title)
View(dups_list)

readr::write_csv(biblio_df_dedup, "biblio_deduplicated_NEW_HCC_VH.csv")

# Defining colours pallete
colors <- c(
  "1" = "#FFEC9DFF",
  "2" = "#FAC881FF",
  "3" = "#F4A464FF",
  "4" = "#E87444FF",
  "5" = "#D9402AFF",
  "6" = "#BF2729FF",
  "7" = "#912534FF",
  "8" = "#64243EFF",
  "9" = "#3D1B28FF",
  "10" = "#161212FF"
)

target_dbs <- c("PubMed","Scopus","Embase","EBSCO")

year_db_counts <- biblio_df_dedup %>%
  mutate(
    database4 = forcats::fct_other(database, keep = target_dbs, other_level = NA_character_),
    database4 = factor(database4, levels = target_dbs)
  ) %>%
  filter(!is.na(year), !is.na(database4)) %>%
  count(corpus, year, database4, name = "n")

if (requireNamespace("paletteer", quietly = TRUE)) {
  pal_vals <- as.character(paletteer::paletteer_d("MoMAColors::Exter", n = 4))
} else {
  pal_vals <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")  # alternativa
}

p1 <- ggplot(year_db_counts, aes(x = year, y = n, fill = database4)) +
  geom_col() +
  scale_fill_manual(values = pal_vals, name = "Database") +
  scale_x_continuous(breaks = sort(unique(year_db_counts$year))) +
  facet_wrap(~ corpus, ncol = 1, scales = "free_y") +
  labs(x = "Year", y = "Nº of publications") +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 16),
    strip.text = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    axis.title.x = element_text(size = 16)
  )
p1

# Database contribution
db_counts <- biblio_df_dedup |>
  count(corpus, database) |>
  group_by(corpus) |>
  mutate(percent = (n / sum(n)) * 100)

#Percent
p2 <- ggplot(db_counts, aes(x = corpus, y = percent, fill = database)) +
  geom_col(color = "white") +
  scale_fill_paletteer_d("MoMAColors::Exter") +
  coord_flip() +
  scale_y_continuous(
    breaks = c(0, 25, 50, 75, 100),
    limits = c(0, 100),
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Database"
  ) +
  theme_classic(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(angle = -45, vjust = 1.0),
        axis.text.x = element_text(angle = -90, hjust = -0.1, vjust = 0.4))
p2

#Numeric
p3 <- ggplot(db_counts, aes(x = corpus, y = n, fill = database)) +
  geom_col(color = "white") +
  scale_fill_paletteer_d("MoMAColors::Exter") +
  coord_flip() +
  labs(
    x = NULL,
    y = NULL,
    fill = "Database"
  ) +
  theme_classic(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(angle = -45, vjust = 1.0),
        axis.text.x = element_text(angle = -90, hjust = -0.1, vjust = 0.4))
p3

#Saving Images
# tiff(filename = "article_counts.tiff", width = 8, height = 5, units = "in", res = 300)
# p1
# dev.off()

ggsave(filename = "article_counts_1.svg",
       plot = p1,
       device = "svg",
       width = 8,
       height = 5)

ggsave(filename = "article_counts_2.svg",
       plot = p2,
       device = "svg",
       width = 4,
       height = 1)

ggsave(filename = "article_counts_3.svg",
       plot = p3,
       device = "svg",
       width = 4,
       height = 1)

# Keywords heatmap ----------------------------------------------

# Words vectors
# P = Hepatites virais
terms_P <- c(
  #Viral Hepatitis
  "viral hepatitis",
  "hepatitis a", "hepatitis b", "hepatitis c", "hepatitis d", "hepatitis e",
  "hepatitis b virus", "hepatitis c virus",
  "chronic hepatitis",
  "HAV", "HBV", "HCV", "HDV", "HEV",
  #HCC
  "hepatocellular carcinoma","liver cancer","hepatobiliary","HCC"
)

# I = Synalization
terms_I <- c(
  "signal transduction",
  "cell signaling", "cellular signaling",
  "molecular signaling",
  "neuroimmune", "psychoneuroimmunology",
  "adrenergic signaling",
  "serotonin signaling", "serotonergic",
  "cytokines",
  "microenvironment"
)

# MH = Mental Health (MeSH/Embase/Scopus/Ebsco)
terms_MH <- c(
  "mental disorders",
  "mental disease",
  "mood disorders",
  "major depressive disorder", "depressive disorder, major",
  "depression",
  "anxiety", "anxiety disorders", "anxiety disorder",
  "schizophrenia",
  "bipolar disorder",
  "personality disorders", "personality disorder",
  "substance-related disorders",
  "substance use disorder",
  "substance dependence",
  "substance abuse",
  "severe mental illness",
  "psychiatric disorders",
  "psychological distress",
  "quality of life",
  "psychosocial",
  "CES-D"
)

# Helpers
# words Normalization
norm_txt <- function(x) {
  x <- tolower(ifelse(is.na(x), "", x))
  if (requireNamespace("stringi", quietly = TRUE)) {
    x <- stringi::stri_trans_general(x, "Latin-ASCII")
  }
  x
}

# construct regex OR
mk_pattern <- function(terms) {
  esc <- tolower(terms) |>
    # escapa caracteres especiais
    str_replace_all("([\\^$.|?*+()\\[\\]{}\\\\])", "\\\\\\1") |>
    # espaços viram grupo [-_\\s]+ (ex.: "signal transduction" casa "signal-transduction", "signal_transduction", etc.)
    str_replace_all("\\s+", "[-_\\s]+")
  regex(paste0("(?<![A-Za-z0-9])(", paste(esc, collapse="|"), ")(?![A-Za-z0-9])"),
        ignore_case = TRUE)
}

pat_P  <- mk_pattern(terms_P)
pat_I  <- mk_pattern(terms_I)
pat_MH <- mk_pattern(terms_MH)

#Text normalization (title + abstract) and flags
df_annot <- biblio_df_dedup %>%
  mutate(
    # NAs for ""
    title_fix    = coalesce(title, ""),
    abstract_fix = coalesce(abstract, ""),
    text         = paste(title_fix, abstract_fix, sep = ". "),
    text_norm    = norm_txt(text),
    hit_P        = str_detect(text_norm, pat_P),
    hit_I        = str_detect(text_norm, pat_I),
    hit_MH       = str_detect(text_norm, pat_MH),
    n_blocks     = as.integer(hit_P) + as.integer(hit_I) + as.integer(hit_MH)
  ) %>%
  select(-title_fix, -abstract_fix) 

df_annot <- df_annot %>%
  mutate(
    matches_P  = ifelse(hit_P, str_extract_all(text_norm, pat_P) |> sapply(\(v) paste(unique(v), collapse="; ")), NA),
    matches_I  = ifelse(hit_I, str_extract_all(text_norm, pat_I) |> sapply(\(v) paste(unique(v), collapse="; ")), NA),
    matches_MH = ifelse(hit_MH, str_extract_all(text_norm, pat_MH) |> sapply(\(v) paste(unique(v), collapse="; ")), NA)
  )

#PICOs subgroups
##P & I & MH
biblio_df_all3 <- df_annot %>%
  filter(hit_P, hit_I, hit_MH) %>%
  select(corpus, database, title, authors, journal, year, keywords, abstract,
         hit_P, hit_I, hit_MH)

biblio_df_2plus <- df_annot %>%
  filter(n_blocks >= 2) %>%
  select(corpus, database, title, authors, journal, year, keywords, abstract,
         hit_P, hit_I, hit_MH, n_blocks)

cat("ALL3:", nrow(biblio_df_all3), " | 2+ blocks:", nrow(biblio_df_2plus), "\n")

# Saving CSVs
readr::write_csv(biblio_df_all3,  "biblio_PNI_filter_all3.csv")
readr::write_csv(biblio_df_2plus, "biblio_PNI_filter_2plus.csv")
readr::write_csv(df_annot, "biblio_PNI_VECTOR.csv")

#Counts
#Long format (article x blocs x terms)
counts_long <- df_annot %>%
  mutate(doc_id = row_number()) %>%                     
  select(doc_id, corpus, matches_P, matches_I, matches_MH) %>%
  pivot_longer(cols = starts_with("matches_"),
               names_to = "block", values_to = "matches") %>%
  mutate(block = recode(block,
                        matches_P = "P", matches_I = "I", matches_MH = "MH")) %>%
  filter(!is.na(matches), matches != "") %>%
  separate_rows(matches, sep = ";\\s*") %>%               
  mutate(term = str_trim(str_to_lower(matches))) %>%
  filter(term != "") %>%
  distinct(doc_id, corpus, block, term) %>%              
  group_by(corpus, block, term) %>%
  summarise(n = n(), .groups = "drop")

counts_long <- counts_long %>%
  mutate(
    term = str_replace_all(
      term,
      c(
        "^hepatitis-b$" = "hbv",
        "^hepatitis-c$" = "hcv"
      )
    )
  )

# optional, agregating after terms:
counts_long <- counts_long %>%
  group_by(across(-term)) %>% 
  summarise(term = term, .groups = "drop")

# completing grid (term × corpus)
heat_df <- counts_long %>%
  select(corpus, term, n) %>%
  group_by(corpus, term) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  complete(corpus, term, fill = list(n = 0)) %>%
  group_by(term) %>% mutate(total = sum(n)) %>% ungroup() %>%
  mutate(term = fct_reorder(term, total)) %>%
  select(-total)

heat_df_pct <- heat_df %>%
  group_by(corpus) %>%
  mutate(pct = 100 * n / sum(n, na.rm = TRUE)) %>%
  ungroup()

heat_df_pct %>% group_by(corpus) %>% summarise(soma_pct = sum(pct))

heat_df_ready <- heat_df_pct %>%
  mutate(corpus = factor(corpus, levels = c("HCC","Viral Hepatitis"))) %>%
  complete(corpus, term, fill = list(n = 0, pct = 0))

term_order <- heat_df_ready %>%
  group_by(term) %>%
  summarise(total_n = sum(n, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total_n)) %>%
  pull(term)

## Bins for %
heat_df_ready <- heat_df_ready %>%
  mutate(
    term = factor(term, levels = term_order),
    pct_bin = case_when(
      pct == 0 ~ "0%",
      pct > 0  & pct <= 1   ~ "0–1%",
      pct > 1  & pct <= 5   ~ "1–5%",
      pct > 5  & pct <= 10  ~ "5–10%",
      pct > 10 & pct <= 20  ~ "10–20%",
      pct > 20 & pct <= 40  ~ "20–40%",
      pct > 40              ~ ">40%"
    ),
    pct_bin = factor(pct_bin, levels = c("0%","0–1%","1–5%","5–10%","10–20%","20–40%",">40%"))
  )

## Heatmap with MoMAColors::Exter
heat_df_ready <- heat_df_ready %>%
  mutate(
    term   = factor(term),
    corpus = factor(corpus)
  )

# Heatmap with ggplot2 ----------------------------------------------------
nx <- nlevels(heat_df_ready$term)
ny <- nlevels(heat_df_ready$corpus)

p_heat <- ggplot(heat_df_ready, aes(x = term, y = corpus)) +
  geom_tile(aes(fill = pct_bin), colour = "black", linewidth = 0.5) +
  geom_vline(xintercept = seq(0.5, nx + 0.5, by = 1), colour = "black", linewidth = 0.5) +
  geom_hline(yintercept = seq(0.5, ny + 0.5, by = 1), colour = "black", linewidth = 0.5) +
  geom_text(aes(label = paste0(sprintf("%.1f", pct), "%\n(n=", n, ")")),
            color = "black", size = 3, lineheight = 0.9) +
  scale_fill_paletteer_d("MoMAColors::Exter", name = "% By Review Group") +
  coord_cartesian(expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid  = element_blank(),
    plot.title.position = "plot",
    panel.border = element_rect(colour = "grey15", fill = NA, linewidth = 1)
  )

p_heat

## Saving
ggsave("heatmap_pct_exter.svg", p_heat, width = 11, height = 2.3)
ggsave("heatmap_pct_exter.tiff", p_heat, width = 11, height = 2.3, dpi = 300)
readr::write_csv(heat_df_ready, "heatmap_pct_exter.csv")

# Heatmap by year ---------------------------------------------------------

counts_year_long <- df_annot %>%
  mutate(
    doc_id = row_number(),
    year   = suppressWarnings(as.integer(year))
  ) %>% 
  select(doc_id, corpus, year, matches_P, matches_I, matches_MH) %>%
  pivot_longer(
    cols = starts_with("matches_"),
    names_to = "block", values_to = "matches"
  ) %>%
  mutate(
    block = recode(block,
                   matches_P = "P",
                   matches_I = "I",
                   matches_MH = "MH")
  ) %>%
  filter(!is.na(matches), matches != "") %>%
  separate_rows(matches, sep = ";\\s*") %>%
  mutate(term = str_trim(str_to_lower(matches))) %>%
  filter(term != "") %>%
  distinct(doc_id, corpus, block, term, year) %>%
  filter(!is.na(year)) %>%
  group_by(corpus, block, term, year) %>%
  summarise(n = n(), .groups = "drop")

heat_df_year <- counts_year_long %>%
  select(corpus, term, year, n) %>%
  group_by(corpus, year, term) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  complete(corpus, term, fill = list(n = 0)) %>%
  group_by(term) %>% mutate(total = sum(n)) %>% ungroup() %>%
  mutate(term = fct_reorder(term, total)) %>%
  select(-total)

heat_df_pct_year <- heat_df_year %>%
  group_by(corpus, year) %>%
  mutate(pct = 100 * n / sum(n, na.rm = TRUE)) %>%
  ungroup()

heat_df_pct_year <- na.omit(heat_df_pct_year)

heat_df_ready <- heat_df_pct_year %>%
  mutate(term = as.factor(term)) %>%
  complete(corpus, term, year, fill = list(n = 0, pct = 0))

years_desc <- sort(unique(heat_df_ready$year), decreasing = TRUE)
heat_df_ready <- heat_df_ready %>%
  mutate(year_f = factor(year, levels = years_desc))

heat_df_ready2 <- heat_df_ready %>%
  mutate(n_bin = cut(
    n,
    breaks = c(-Inf, 0, 1, 3, 10, Inf),
    labels = c("0", "1", "2-3", "4-10", "> 10"),
    right = TRUE
  ))

# Heatmap using ComplexHeatmap --------------------------------------------

all_years <- sort(unique(heat_df_ready$year_f), decreasing = TRUE)

heat_df_ready_full <- heat_df_ready %>%
  group_by(corpus, term) %>%
  complete(year_f = all_years, fill = list(n = 0)) %>%
  ungroup()

# fuction for wide matrix
make_heat_mat <- function(df) {
  df %>%
    select(year_f, term, n) %>%
    pivot_wider(
      names_from = term,
      values_from = n,
      values_fill = 0
    ) %>%
    column_to_rownames("year_f") %>%
    as.matrix()
}

# creating two heatmaps by corpus
heatmap_list <- lapply(unique(heat_df_ready_full$corpus), function(c) {
  df_sub <- filter(heat_df_ready_full, corpus == c)
  mat <- make_heat_mat(df_sub)
  
  Heatmap(
    mat,
    name = paste0("Articles_", c),
    col = colorRamp2(
      c(0, 10, 20),
      c("#FFEC9DFF", "#F4A464FF", "#D9402AFF")
    ),
    cluster_rows = TRUE,             
    cluster_columns = TRUE,          
    show_row_names = TRUE,           
    show_column_names = TRUE,
    row_names_side = "left",         
    row_names_gp = gpar(fontsize = 10),
    column_names_gp = gpar(fontsize = 10),
    column_names_rot = 45,           
    column_title = paste0("Corpus: ", c),
    row_title = "Year",
    rect_gp = gpar(col = "black", lwd = 0.8), 
    border = TRUE
  )
})

# Combining heatmaps
ht_combined <- Reduce(`+`, heatmap_list)

draw(ht_combined, merge_legend = TRUE)

tiff(
   filename = "heatmap.tiff",
   width = 220,     
   height = 180,    
   units = "mm",
   res = 600)        # DPI (300 ou 600)
draw(ht_combined, merge_legend = TRUE)
dev.off()

# Heatmap using ggplot2 --------------------------------------------

# heat_df_ready2 <- heat_df_ready %>%
#   mutate(n_bin = cut(
#     n,
#     breaks = c(-Inf, 0, 1, 10, 20, Inf),
#     labels = c("0", "1", "2-10", "11-20", "> 20"),
#     right = TRUE
#   ))
# 
# p_heat_bin <- ggplot(heat_df_ready2, aes(x = term, y = year_f)) +
#   geom_tile(aes(fill = n_bin), colour = "black", linewidth = 0.5) +
#   scale_fill_paletteer_d("MoMAColors::Exter", name = "Articles by Year") +  # << discreta
#   facet_wrap(~ corpus, ncol = 2, scales = "free_y") +
#   labs(x = NULL, y = "Year") +
#   scale_x_discrete(drop = FALSE) +
#   theme_minimal(base_size = 12) +
#   theme(
#     panel.grid = element_blank(),
#     axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
#     strip.text = element_text(face = "bold")
#   )
# 
# ggsave("heatmap_pct_exter_year.svg", p_heat_bin, width = 10.5, height = 2.5)
# ggsave("heatmap_pct_exter_year.tiff", p_heat_bin, width = 9, height = 7, dpi = 300)
# readr::write_csv(heat_df_ready2, "heatmap_pct_exter_year.csv")

# WordCloud ---------------------------------------------------------------

df_annot <- read.csv("biblio_PNI_VECTOR.csv", fileEncoding = "UTF-8", encoding = "UTF-8")

data <- df_annot

# Creating  data.frame with 1 line by word
words_tokens <- data %>%
  select(abstract) %>%
  mutate(id = row_number()) %>%
  unnest_tokens(word, abstract, token = "words")

words_filters <- words_tokens %>%
  filter(!str_detect(word, "^[0-9]+$")) %>%      
  filter(nchar(word) > 2) %>%                    
  anti_join(stop_words, by = "word")            

# frequency by word
words_freq <- words_filters %>%
  count(word, sort = TRUE)

head(words_freq, 20)

data <- data %>%
  mutate(row_id = row_number())

# Tokenizing words of Abstract
data_long <- data %>%
  select(row_id, corpus, database, title, authors, journal, year,
         keywords, abstract, text, text_norm, hit_P, hit_I, hit_MH, n_blocks, matches_P,
         matches_I, matches_MH) %>%
  unnest_tokens(word, abstract, token = "words") %>%
  filter(!str_detect(word, "^[0-9]+$")) %>%  
  filter(nchar(word) > 2)                    

data_long <- data_long %>%
  anti_join(stop_words, by = "word")

# P = Viral Hepatitis
terms_P <- c(
  "viral hepatitis", "hcc", "tumor", "carcinogenesis", "cancer", "inflammatory",
  "hcv", "hav", "hbv", "hdv", "hev", "hepatitis",
  "hepatitis a", "hepatitis b", "hepatitis c", "hepatitis d", "hepatitis e",
  "hepatitis b virus", "hepatitis c virus",
  "chronic hepatitis", "ifn",
  "HAV", "HBV", "HCV", "HDV", "HEV"
)

# I = Synalization
terms_I <- c(
  "signal transduction", "proliferation", "resistance",
  "alcoholic",
  "alcoholism", "alzheimer’s",
  "cell signaling", "cellular signaling",
  "molecular signaling",
  "neuroimmune", "psychoneuroimmunology",
  "adrenergic signaling",
  "serotonin signaling", "serotonergic",
  "cytokines",
  "microenvironment", "inflammation"
)

palavras_chave <- c(
  #saúde-mental
  "mental disorders",
  "mental disease",
  "mood disorders",
  "major depressive disorder", "depressive disorder, major",
  "depression", "behavior",
  "anxiety", "anxiety disorders", "anxiety disorder",
  "schizophrenia",
  "bipolar disorder",
  "personality disorders", "personality disorder",
  "substance-related disorders",
  "substance use disorder",
  "substance dependence",
  "substance abuse",
  "severe mental illness",
  "psychiatric disorders",
  "psychological distress",
  "quality of life",
  "psychosocial",
  "CES-D",
  #Sinalizacao
  "signal transduction",
  "cell signaling", "cellular signaling",
  "molecular signaling",
  "neuroimmune", "psychoneuroimmunology",
  "adrenergic signaling",
  "serotonin signaling", "serotonergic",
  "cytokines", "cytokine",
  "microenvironment")

all_terms <- c(terms_P, terms_I, palavras_chave)

palavras_por_periodico <- data_long %>%
  group_by(corpus, word) %>%
  summarise(freq = n(), .groups = "drop") %>%
  arrange(corpus, desc(freq))

palavras_relevantes <- palavras_por_periodico %>%
  filter(word %in% all_terms)

palavras_relevantes <- palavras_relevantes %>%
  mutate(
    word = case_when(
      word %in% c("cytokine", "cytokines") ~ "cytokines",
      
      word == "hcc" ~ "HCC",
      word == "ifn" ~ "IFN",
      word %in% c("hav", "hbv", "hcv", "hdv", "hev") ~ toupper(word),
      
      TRUE ~ str_to_sentence(word)
    )
  ) %>%
  group_by(corpus, word) %>%
  summarise(freq = sum(freq), .groups = "drop")

palavras_HCC <- palavras_relevantes %>%
  filter(corpus == "HCC")

palavras_VH <- palavras_relevantes %>%
  filter(corpus == "Viral Hepatitis")

#scaling frequency
palavras_HCC <- palavras_HCC %>%
  mutate(freq_scaled = scales::rescale(freq, to = c(1, 100)))

palavras_VH <- palavras_VH %>%
  mutate(freq_scaled = scales::rescale(freq, to = c(1, 100)))

tiff("WordCloud_HCC.tiff", width = 2000, height = 2000, res = 600)
par(mar = c(1, 1, 1, 1))  
wordcloud(
  words = palavras_HCC$word,
  freq = palavras_HCC$freq,
  scale = c(3, 0.5),
  min.freq = 1,
  max.words = 100,
  random.order = FALSE,
  rot.per = 0.25,
  colors = "#AF3E3E") 
dev.off()

tiff("WordCloud_viral.tiff", width = 2000, height = 2000, res = 600)
par(mar = c(1, 1, 1, 1)) 
wordcloud(
  words = palavras_VH$word,
  freq = palavras_VH$freq,
  scale = c(3, 0.5),
  min.freq = 1,
  max.words = 100,
  random.order = FALSE,
  rot.per = 0.25,
  colors = "#B7B7B7") 
dev.off()

# World Map ---------------------------------------------------------------
biblio_df_dedup <- readr::read_csv("biblio_deduplicated_NEW_HCC_VH.csv")

biblio_df_clean <- biblio_df_dedup %>%
  filter(!is.na(country_filt))

# 1) Terms vectors 
# P = Hepatites virais and HCC
terms_P <- c(
  "viral hepatitis", "hcc", "tumor", "carcinogenesis", "cancer", "inflammatory",
  "hcv", "hav", "hbv", "hdv", "hev", "hepatitis",
  "hepatitis a", "hepatitis b", "hepatitis c", "hepatitis d", "hepatitis e",
  "hepatitis b virus", "hepatitis c virus",
  "chronic hepatitis", "ifn",
  "HAV", "HBV", "HCV", "HDV", "HEV"
)

# I = Sinalização (mantém e inclui variações)
terms_I <- c(
  "signal transduction", "proliferation", "resistance",
  "alcoholic",
  "alcoholism", "alzheimer’s",
  "cell signaling", "cellular signaling",
  "molecular signaling",
  "neuroimmune", "psychoneuroimmunology",
  "adrenergic signaling",
  "serotonin signaling", "serotonergic",
  "cytokines",
  "microenvironment", "inflammation"
)

terms_MH <- c(
  #saúde-mental
  "mental disorders",
  "mental disease",
  "mood disorders",
  "major depressive disorder", "depressive disorder, major",
  "depression", "behavior",
  "anxiety", "anxiety disorders", "anxiety disorder",
  "schizophrenia",
  "bipolar disorder",
  "personality disorders", "personality disorder",
  "substance-related disorders",
  "substance use disorder",
  "substance dependence",
  "substance abuse",
  "severe mental illness",
  "psychiatric disorders",
  "psychological distress",
  "quality of life",
  "psychosocial",
  "CES-D",
  #Sinalizacao
  "signal transduction",
  "cell signaling", "cellular signaling",
  "molecular signaling",
  "neuroimmune", "psychoneuroimmunology",
  "adrenergic signaling",
  "serotonin signaling", "serotonergic",
  "cytokines", "cytokine",
  "microenvironment")

# normalization
norm_txt <- function(x) {
  x <- tolower(ifelse(is.na(x), "", x))
  if (requireNamespace("stringi", quietly = TRUE)) {
    x <- stringi::stri_trans_general(x, "Latin-ASCII")
  }
  x
}

# constructing regex OR
mk_pattern <- function(terms) {
  esc <- tolower(terms) |>
    str_replace_all("([\\^$.|?*+()\\[\\]{}\\\\])", "\\\\\\1") |>
    str_replace_all("\\s+", "[-_\\s]+")
  regex(paste0("(?<![A-Za-z0-9])(", paste(esc, collapse="|"), ")(?![A-Za-z0-9])"),
        ignore_case = TRUE)
}

pat_P  <- mk_pattern(terms_P)
pat_I  <- mk_pattern(terms_I)
pat_MH <- mk_pattern(terms_MH)

# 3) Text normalization (title + abstract) e flags
df_annot <- biblio_df_clean %>%
  mutate(
    title_fix    = coalesce(title, ""),
    abstract_fix = coalesce(abstract, ""),
    text         = paste(title_fix, abstract_fix, sep = ". "),
    text_norm    = norm_txt(text),
    hit_P        = str_detect(text_norm, pat_P),
    hit_I        = str_detect(text_norm, pat_I),
    hit_MH       = str_detect(text_norm, pat_MH),
    n_blocks     = as.integer(hit_P) + as.integer(hit_I) + as.integer(hit_MH)
  ) %>%
  select(-title_fix, -abstract_fix) 

df_annot <- df_annot %>%
  mutate(
    matches_P  = ifelse(hit_P, str_extract_all(text_norm, pat_P) |> sapply(\(v) paste(unique(v), collapse="; ")), NA),
    matches_I  = ifelse(hit_I, str_extract_all(text_norm, pat_I) |> sapply(\(v) paste(unique(v), collapse="; ")), NA),
    matches_MH = ifelse(hit_MH, str_extract_all(text_norm, pat_MH) |> sapply(\(v) paste(unique(v), collapse="; ")), NA)
  )

df_annot <- df_annot %>%
  mutate(
    main_words = pmap_chr(
      list(matches_MH, matches_I, matches_P),
      ~{
        x <- c(..1, ..2, ..3)
        x <- x[!is.na(x) & x != ""]
        if (!length(x)) return(NA_character_)
        
        w <- str_split(paste(x, collapse = "; "), ";", simplify = FALSE)[[1]]
        w <- str_trim(w)
        w <- w[w != ""]
        w <- unique(w)
        
        paste(w, collapse = "; ")
      }
    )
  )

df_annot <- df_annot %>%
  filter(!is.na(main_words))

terms <- c(
  # "viral hepatitis", "hcc", "tumor", "cancer",
  # "hcv", "hav", "hbv", "hdv", "hev", "hepatitis",
  "alzheimer’s", "alzheimer's",
  "mood disorders",
  "major depressive disorder",
  "depressive disorder, major",
  "anxiety", "depression", "schizophrenia",
  "neuroimmune", "psychiatric disorders", "psychoneuroimmunology"
)

# regex: match case-insensitive
terms_esc <- stringr::str_replace_all(terms, "([\\W])", "\\\\\\1")
terms_esc <- stringr::str_replace_all(terms_esc, "\\\\ ", "\\\\s+") 
pattern <- paste0("(?i)\\b(", paste(terms_esc, collapse = "|"), ")\\b")

df_annot_filt <- df_annot %>%
  mutate(
    main_words_filt = str_extract_all(coalesce(main_words, ""), pattern) %>%
      lapply(function(x) {
        x <- unique(str_to_lower(str_trim(x)))
        if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
      }) %>%
      unlist()
  ) %>%
  filter(!is.na(main_words_filt))

# color palletes "rcartocolor::Antique"
pal10 <- c(
  "#FFEC9DFF",
  "#FAC881FF",
  "#F4A464FF",
  "#E87444FF",
  "#D9402AFF",
  "#BF2729FF",
  "#912534FF",
  "#64243EFF",
  "#3D1B28FF",
  "#161212FF"
)

# counts by corpus + country_filt
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
  dplyr::select(name, geometry)

# padronization for world$name
df_country_review <- df_annot_filt %>%
  mutate(
    Country = country_filt,
    Country = recode(
      Country,
      "United States" = "United States of America",
      "USA" = "United States of America",
      "United Kingdom" = "United Kingdom",
      "UK" = "United Kingdom",
      "Russia" = "Russian Federation",
      "UAE" = "United Arab Emirates",
      .default = Country
    )
  ) %>%
  count(corpus, Country, name = "n_papers")

reviews <- sort(unique(df_country_review$corpus))

world <- ne_countries(scale = "medium", returnclass = "sf")

world2 <- bind_rows(lapply(reviews, function(rw) {
  world %>% select(name, geometry) %>% mutate(corpus = rw)
})) %>%
  left_join(df_country_review, by = c("name" = "Country", "corpus" = "corpus")) %>%
  st_as_sf()

max_n <- max(world2$n_papers, na.rm = TRUE)

breaks <- unique(round(seq(0, max_n, length.out = 11)))

breaks <- sort(unique(breaks))
if (length(breaks) < 2) breaks <- c(0, max_n)

if (length(breaks) < 11) {
  breaks <- unique(round(seq(0, max_n, by = max(1, floor(max_n/10)))))
  breaks <- sort(unique(breaks))
}

breaks <- c(breaks, Inf)

bin_labels <- paste0("C", seq_len(length(breaks) - 1))

world2 <- world2 %>%
  mutate(
    bin = cut(
      n_papers,
      breaks = breaks,
      include.lowest = TRUE,
      right = TRUE,
      labels = bin_labels
    )
  )

bin_levels <- levels(world2$bin)
bin_breaks_num <- breaks[seq_len(length(breaks) - 1)]
bin_breaks_num2 <- breaks[2:length(breaks)]
bin_legend <- paste0(bin_breaks_num, "–", ifelse(is.infinite(bin_breaks_num2), paste0(max_n, "+"), bin_breaks_num2))

names(bin_legend) <- bin_levels

# 4) Labels: all countrys (>0)
short_country <- function(x) {
  dplyr::recode(
    x,
    "United States" = "USA",
    "United Kingdom" = "UK",
    "Russian Federation" = "Russia",
    "United Arab Emirates" = "UAE",
    .default = x
  )
}

labels_df <- world2 %>%
  st_make_valid() %>%
  filter(!is.na(n_papers) & n_papers > 0) %>%
  st_point_on_surface() %>%
  mutate(
    lon = st_coordinates(geometry)[, 1],
    lat = st_coordinates(geometry)[, 2],
    label = short_country(name)
  ) %>%
  st_drop_geometry()

#frequency
labels_df <- labels_df %>%
  mutate(
    label2 = paste0(label, " (", n_papers, ")")
  )

#Plot
map1 <- ggplot(world2) +
  geom_sf(aes(fill = bin), color = "white", linewidth = 0.15) +
  geom_label_repel(
    data = labels_df,
    aes(x = lon, y = lat, label = label2, alpha = 0.7), 
    size = 2.7,
    box.padding = 0.35,
    point.padding = 0.15,
    min.segment.length = 0,
    segment.size = 0.22,
    seed = 1,
    label.size = 0.15,
    fill = "white",
    color = "black",
    max.overlaps = Inf
  ) +
  scale_fill_manual(
    values = setNames(pal10[seq_along(bin_levels)], bin_levels),
    breaks = bin_levels,
    labels = bin_legend,
    name = "Nº Articles",
    na.value = "grey95",
    drop = FALSE
  ) +
  facet_wrap(~corpus, ncol = 1) +
  coord_sf(expand = FALSE) +
  theme_void() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

# Saving
tiff("Full_Article_map.tiff", width = 7.5, height = 6, units = "in", res = 400, compression = "lzw")
print(map1)
dev.off()

#Saving in svg
ggsave("Full_Article_map.svg", map1, width = 10.5, height = 2.5)

# Word Clouds and networkds -------------------------------------------------------------

getwd()
setwd("~/Documents/DataSets/Artigo 2 - Revisao/DataBases/ATUAL - HCC and Pshychoneuroimmunogy/")

# Network
data_hcc <- read.xlsx("HCC/Artigos Incluidos/Infos.xlsx")
data_vh <- read.xlsx("Viral Hepatitis/Artigos Incluidos/Infos_Viral.xlsx")

data_hcc$Review <- "HCC"
data_vh$Review <- "Viral Hepatitis"

data <- rbind(data_hcc, data_vh)
remove(data_hcc, data_vh)

data <- data %>%
  mutate(row_id = row_number())

# Tokenization of words for Abstract
data_long <- data %>%
  select(row_id, Title, Review, Abstract, DOI, PMID, Author, Year, Periodic, Country, Citations) %>%
  unnest_tokens(word, Abstract, token = "words") %>%
  filter(!str_detect(word, "^[0-9]+$")) %>%     
  filter(nchar(word) > 2)                       

data_long <- data_long %>%
  anti_join(stop_words, by = "word")

palavras_por_completo <- data_long %>%
  group_by(Periodic, word, Country, Review) %>%
  summarise(freq = n(), .groups = "drop") %>%
  arrange(Periodic, desc(freq))

# Vector for filtring
# Based on PICOs strategy
palavras_chave <- c(
  # Immune system
  "immune", "cytokine", "cytokines", "inflammation", "interleukin", "immunological", "immunity", "immunohistochemistry",
  "ifn", "inflammatory", "peripheral",
  
  # Nervous system
  "nervous", "cognitive", "neuro", "brain", "amyloid", "neurotransmitter", "mmse", "central", "hypothalamic", "psychological",
  
  # Mental Healthy
  "mental", "depression", "depressive", "depressed", "schizophrenia", "schizophrenic", "anxiety", "psychological", "stress", "cognitive", "sleep", "fatigue", "neuropsychological",
  
  # HCC and Liver
  "hcc", "hepatocellular", "carcinoma", "lihc", "liver", "tumor", "tumors", "hepatoma", "hepatic", "cirrhosis",
  
  # Interactions and mechanism
  "interaction", "interactions", "mechanism", "mechanisms", "modulation", "modulated", "signaling", "pathway", "pathways", "axis", "communication", "connectivity", "network",
  
  # Others for pathology
  "comorbidity", "comorbidities", "disease", "disorder", "symptom", "symptoms", "diagnosis", "stress", "apoptosis", "modulating"
)

#filtering
palavras_relevantes_new <- palavras_por_completo %>%
  filter(word %in% palavras_chave)

# Colours for country
country_colors <- c(
  "China"   = "#FFEC9DFF",
  "USA"     = "#FAC881FF",
  "Taiwan"  = "#F4A464FF",
  "Japan"   = "#E87444FF",
  "Poland"  = "#D9402AFF",
  "Brazil"  = "#BF2729FF",
  "Italy"   = "#912534FF",
  "Spain"   = "#64243EFF",
  "Iran"    = "#3D1B28FF",
  "UK"      = "#161212FF",
  "Germany" = "#FFEC9DFF",
  "Egypt"   = "#FAC881FF"
)


# Shapes of NÓS 
review_shapes <- c(
  "HCC"             = 15,
  "Viral Hepatitis" = 18
)

review_edge_colors <- c(
  "HCC"             = "#AF3E3E",
  "Viral Hepatitis" = "#B7B7B7"
)

# Date for net

data_net <- palavras_relevantes_new %>%
  group_by(word, Review, Country) %>%
  summarise(freq = sum(freq, na.rm = TRUE), .groups = "drop")

words_remove <- c(
  "central","diagnosis","immunohistochemistry","lihc","mechanism",
  "mechanisms","mmse","symptoms","peripheral", "pathways", "symptoms", "disease"
)

word_replace <- c(
  tumors      = "tumor",
  pathway     = "pathways",
  interaction = "interactions"
)

data_net_clean <- data_net %>%
  mutate(word = recode(word, !!!word_replace)) %>%
  filter(!word %in% words_remove)

df_common <- data_net_clean %>%
  mutate(country_word = paste(Country, word, sep = "_"))

# Review domince for nodes
node_review_dom <- df_common %>%
  group_by(country_word, Review) %>%
  summarise(freq_review_total = sum(freq, na.rm = TRUE), .groups = "drop") %>%
  group_by(country_word) %>%
  slice_max(freq_review_total, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(country_word, Review_dom = Review)

# nodes
nodes <- df_common %>%
  group_by(country_word, Country) %>%
  summarise(size = sum(freq, na.rm = TRUE), .groups = "drop") %>%
  left_join(node_review_dom, by = "country_word") %>%
  mutate(
    label_word = sub("^[^_]+_", "", country_word)  # pega tudo depois do 1º "_"
  ) %>%
  transmute(name = country_word, Country, Review_dom, size, label_word)

# Presence per Review
presence <- df_common %>%
  group_by(Review, country_word) %>%
  summarise(freq_review = sum(freq, na.rm = TRUE), .groups = "drop")

# loops for Review
edges_pairs <- presence %>%
  group_by(Review) %>%
  summarise(
    pairs = list({
      v <- sort(unique(country_word))
      if (length(v) == 0) return(NULL)
      loops <- cbind(v, v)
      if (length(v) >= 2) rbind(loops, t(combn(v, 2))) else loops
    }),
    .groups = "drop"
  ) %>%
  tidyr::unnest(pairs) %>%
  transmute(from = pairs[, 1], to = pairs[, 2], Review)

# weight edges
presence2 <- presence %>% select(Review, country_word, freq_review)

edges <- edges_pairs %>%
  dplyr::left_join(presence2, by = c("Review", "from" = "country_word")) %>%
  dplyr::mutate(freq_from = freq_review) %>%
  dplyr::select(-freq_review) %>%
  dplyr::left_join(presence2, by = c("Review", "to" = "country_word")) %>%
  dplyr::mutate(freq_to = freq_review) %>%
  dplyr::select(-freq_review) %>%
  dplyr::mutate(weight = dplyr::coalesce(freq_from, 0L) + dplyr::coalesce(freq_to, 0L)) %>%
  dplyr::select(from, to, Review, weight)

# graphs
g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)

gorder(g)

# layout by weight
E(g)$w_layout <- sqrt(E(g)$weight)

set.seed(1)
lay <- create_layout(
  g,
  layout  = "fr",
  niter   = 8000,
  weights = w_layout
)

# Manual spread for clarification
spread <- 2.4
lay$x <- lay$x * spread
lay$y <- lay$y * spread

ggraph(lay) +
  geom_edge_link(aes(width = weight, edge_colour = Review), alpha = 0.20) +
  geom_edge_loop(aes(width = weight, edge_colour = Review), alpha = 0.28) +
  geom_node_point(aes(size = size, color = Country, shape = Review_dom), alpha = 0.9) +
  geom_node_text(aes(label = label_word), size = 3, repel = TRUE) +
  scale_color_manual(values = country_colors, name = "Country") +
  scale_shape_manual(values = review_shapes, name = "Review") +
  scale_edge_colour_manual(values = review_edge_colors, name = "Review") +
  scale_edge_width(range = c(0.2, 2), guide = "none") +
  theme_void() +
  labs(size = "Word freq")

#By World Region
country_to_region <- c(
  "Brazil"  = "Latin America",
  "USA"     = "North America",
  "China"   = "East Asia",
  "Taiwan"  = "East Asia",
  "Japan"   = "East Asia",
  "Poland"  = "Europe",
  "Italy"   = "Europe",
  "Spain"   = "Europe",
  "UK"      = "Europe",
  "Germany" = "Europe",
  "Iran"    = "Middle East",
  "Egypt"   = "North Africa"
)

region_colors <- c(
  "Latin America" = "#BF2729FF",
  "North America" = "#FAC881FF",
  "Europe"        = "#64243EFF",
  "East Asia"     = "#E87444FF",
  "Middle East"   = "#161212FF",
  "North Africa"  = "#FFEC9DFF"
)

# Shapes by nodes
review_shapes <- c(
  "HCC"             = 15,
  "Viral Hepatitis" = 18
)

review_edge_colors <- c(
  "HCC"             = "#AF3E3E",
  "Viral Hepatitis" = "#B7B7B7"
)

data_net <- palavras_relevantes_new %>%
  group_by(word, Review, Country) %>%
  summarise(freq = sum(freq, na.rm = TRUE), .groups = "drop")

words_remove <- c(
  "central","diagnosis","immunohistochemistry","lihc","mechanism",
  "mechanisms","mmse","symptoms","peripheral", "pathways", "symptoms", "disease"
)

word_replace <- c(
  tumors      = "tumor",
  pathway     = "pathways",
  interaction = "interactions"
)

data_net_clean <- data_net %>%
  mutate(word = recode(word, !!!word_replace)) %>%
  filter(!word %in% words_remove)

data_net_clean <- data_net_clean %>%
  mutate(
    word = case_when(
      word %in% c("depressive", "depressed", "depression") ~ "Depression",
      word %in% c("inflammation", "inflammatory") ~ "Inflammation",
      word == "hcc" ~ "HCC",
      word == "ifn" ~ "IFN",
      word %in% c("hav", "hbv", "hcv", "hdv", "hev") ~ toupper(word),
      TRUE ~ str_to_sentence(word)
    )
  ) %>%
  group_by(Review, Country, word) %>%
  summarise(freq = sum(freq), .groups = "drop")

df_common <- data_net_clean %>%
  mutate(country_word = paste(Country, word, sep = "_"))

palavras_remover <- c(
  "Axis",
  "Interactions",
  "Symptom",
  "Connectivity",
  "Disorder"
)

df_common <- df_common[!df_common$word %in% palavras_remover, ]

# Review nodes
node_review_dom <- df_common %>%
  group_by(country_word, Review) %>%
  summarise(freq_review_total = sum(freq, na.rm = TRUE), .groups = "drop") %>%
  group_by(country_word) %>%
  slice_max(freq_review_total, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(country_word, Review_dom = Review)

# Nodes by region
nodes <- df_common %>%
  group_by(country_word, Country) %>%
  summarise(size = sum(freq, na.rm = TRUE), .groups = "drop") %>%
  left_join(node_review_dom, by = "country_word") %>%
  mutate(
    label_word = sub("^[^_]+_", "", country_word),
    Region = unname(country_to_region[Country])
  ) %>%
  mutate(Region = ifelse(is.na(Region), "Other/Unknown", Region)) %>%
  transmute(name = country_word, Country, Region, Review_dom, size, label_word)

# "Other/Unknown":
region_colors <- c(region_colors, "Other/Unknown" = "grey60")

# Presence by Review
presence <- df_common %>%
  group_by(Review, country_word) %>%
  summarise(freq_review = sum(freq, na.rm = TRUE), .groups = "drop")

# Edges ( loops) for Review
edges_pairs <- presence %>%
  group_by(Review) %>%
  summarise(
    pairs = list({
      v <- sort(unique(country_word))
      if (length(v) == 0) return(NULL)
      loops <- cbind(v, v)
      if (length(v) >= 2) rbind(loops, t(combn(v, 2))) else loops
    }),
    .groups = "drop"
  ) %>%
  tidyr::unnest(pairs) %>%
  transmute(from = pairs[, 1], to = pairs[, 2], Review)

# Weight of edges
presence2 <- presence %>% select(Review, country_word, freq_review)

edges <- edges_pairs %>%
  dplyr::left_join(presence2, by = c("Review", "from" = "country_word")) %>%
  dplyr::mutate(freq_from = freq_review) %>%
  dplyr::select(-freq_review) %>%
  dplyr::left_join(presence2, by = c("Review", "to" = "country_word")) %>%
  dplyr::mutate(freq_to = freq_review) %>%
  dplyr::select(-freq_review) %>%
  dplyr::mutate(weight = dplyr::coalesce(freq_from, 0L) + dplyr::coalesce(freq_to, 0L)) %>%
  dplyr::select(from, to, Review, weight)

# graph
g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)

# Layout FR
E(g)$w_layout <- sqrt(E(g)$weight)

set.seed(1)
lay <- create_layout(g, layout = "fr", niter = 8000, weights = w_layout)

spread <- 2.4
lay$x <- lay$x * spread
lay$y <- lay$y * spread

lay2 <- lay
lay2$x <- -lay2$x

# Plot (Colour by region)
p <- ggraph(lay) +
  geom_edge_link(aes(width = weight, edge_colour = Review), alpha = 0.20) +
  geom_edge_loop(aes(width = weight, edge_colour = Review), alpha = 0.28) +
  geom_node_point(aes(size = size, color = Region, shape = Review_dom), alpha = 0.9) +
  geom_node_text(aes(label = label_word), size = 5, repel = TRUE) +
  scale_color_manual(values = region_colors, name = "Region") +
  # coord_flip() +
  scale_shape_manual(values = review_shapes, name = "Review") +
  scale_edge_colour_manual(values = review_edge_colors, name = "Review") +
  scale_edge_width(range = c(0.2, 2), guide = "none") +
  theme_void() +
  labs(size = "Word freq")

ggsave(
  filename = "word_world_network.tiff",
  plot    = p,
  device  = "tiff",
  width   = 12,       # em polegadas (ajuste se quiser)
  height  = 10,
  units   = "in",
  dpi     = 600,      # 300 mínimo, 600 recomendado
  compression = "lzw" # padrão aceito por revistas
)

# Heatmap -----------------------------------------------------------------
# Map of Country -> Region
country_to_region <- c(
  "Brazil"  = "Latin America",
  "USA"     = "North America",
  "China"   = "East Asia",
  "Taiwan"  = "East Asia",
  "Japan"   = "East Asia",
  "Poland"  = "Europe",
  "Italy"   = "Europe",
  "Spain"   = "Europe",
  "UK"      = "Europe",
  "Germany" = "Europe",
  "Iran"    = "Middle East",
  "Egypt"   = "North Africa"
)

# df_hm
df_hm <- df_common %>%
  mutate(Region = unname(country_to_region[Country])) %>%   # adiciona Region
  group_by(word, Review, Country, Region) %>%
  summarise(freq = sum(freq, na.rm = TRUE), .groups = "drop")

reviews_order   <- c("HCC", "Viral Hepatitis")
countries_order <- c("China","Japan","Taiwan","USA","Brazil","Egypt","Germany","Iran","Italy","Poland","Spain","UK")
regions_order   <- c("East Asia","North America","Latin America","North Africa","Europe","Middle East")

# BASE
df_base <- df_hm %>%
  mutate(
    Review  = as.character(Review),
    Country = as.character(Country),
    Region  = as.character(Region),
    word    = as.character(word)
  ) %>%
  group_by(word, Review, Country, Region) %>%
  summarise(freq = sum(freq, na.rm = TRUE), .groups = "drop")

words_all <- df_base %>% distinct(word) %>% arrange(word) %>% pull(word)

# lookup Country -> Region
country_region_lkp <- df_base %>%
  distinct(Country, Region) %>%
  filter(!is.na(Region)) %>%
  mutate(
    Country    = as.character(Country),
    Region_lkp = as.character(Region)
  ) %>%
  select(Country, Region_lkp)

# GRID complement
df2 <- tidyr::expand_grid(
  word    = words_all,
  Review  = reviews_order,
  Country = countries_order
) %>%
  left_join(
    df_base %>% select(word, Review, Country, freq),
    by = c("word","Review","Country")
  ) %>%
  mutate(freq = tidyr::replace_na(freq, 0L)) %>%
  left_join(country_region_lkp, by = "Country") %>%
  mutate(
    Review  = factor(Review, levels = reviews_order),
    Country = factor(Country, levels = countries_order),
    Region  = factor(Region_lkp, levels = regions_order)
  ) %>%
  select(-Region_lkp)

# MATRIX (lines = word, columns = Review|Country)
df2 <- df2 %>%
  mutate(col_id = paste(as.character(Review), as.character(Country), sep = " | "))

word_map <- c(
  "Cytokine" = "Cytokines",
  "Molulated" = "Modulation",
  "Neuro" = "Nervous"
)

df_agg <- df2 %>%
  mutate(word = ifelse(word %in% names(word_map), word_map[word], word)) %>%
  group_by(word, Review, Country, Region, col_id) %>%
  summarise(freq = sum(freq), .groups = "drop")

mat_df <- df2 %>%
  select(word, col_id, freq) %>%
  pivot_wider(
    names_from = col_id,
    values_from = freq,
    values_fill = 0,
    values_fn = sum
  ) %>%
  arrange(match(word, words_all))

mat <- as.matrix(mat_df[, -1, drop = FALSE])
rownames(mat) <- mat_df$word
storage.mode(mat) <- "numeric"
mat[is.na(mat)] <- 0

# metadata by column
col_meta <- df2 %>%
  distinct(col_id, Review, Country, Region) %>%
  arrange(Review, Country)

mat <- mat[, col_meta$col_id, drop = FALSE]

# Colours
max_global <- max(df2$freq, na.rm = TRUE)
col_fun <- colorRamp2(
  c(0, max(1, round(max_global/3)), max_global),
  c("#FFFFFF", "#D25353", "#9E3B3B")
)

review_colors <- c("HCC" = "#AF3E3E", "Viral Hepatitis" = "#B7B7B7")

region_colors <- c(
  "Latin America" = "#BF2729FF",
  "North America" = "#FAC881FF",
  "Europe"        = "#64243EFF",
  "East Asia"     = "#E87444FF",
  "Middle East"   = "#161212FF",
  "North Africa"  = "#FFEC9DFF"
)

country_colors <- setNames(
  as.character(paletteer_d("PrettyCols::Autumn", n = 12)),
  countries_order
)

# SPLIT Review
column_split_main <- col_meta$Review

# anno_block: align_to (for Country)
country_index_list <- lapply(countries_order, function(ct) which(col_meta$Country == ct))
names(country_index_list) <- countries_order

keep <- lengths(country_index_list) > 0
country_index_list <- country_index_list[keep]
country_labels_use <- names(country_index_list)

country_panel_fun <- function(index, nm) {
  grid.rect(gp = gpar(fill = country_colors[nm], col = "grey30"))
  grid.text(nm, gp = gpar(fontsize = 10, fontface = "bold", col = "black"))
}

review_panel_fun <- function(index, nm) {
  grid.rect(gp = gpar(fill = review_colors[nm], col = "grey30"))
  grid.text(nm, gp = gpar(fontsize = 14, fontface = "bold", col = "black"))
}

# ANNOTATIONS
ha <- HeatmapAnnotation(
  Review = anno_block(
    labels = reviews_order,
    panel_fun = review_panel_fun
  ),
  Country = anno_block(
    labels    = country_labels_use,
    align_to = country_index_list,
    panel_fun = country_panel_fun
  ),
  Region = col_meta$Region,
  col = list(Region = region_colors),
  annotation_name_side = "left",
  annotation_height = unit(c(0.8, 0.7, 0.35), "cm"),
  annotation_name_gp = gpar(fontsize = 16),
  annotation_legend_param = list(
    title_gp  = gpar(fontsize = 16),
    labels_gp = gpar(fontsize = 16)
  )
)

#Heatmap
ht <- Heatmap(
  mat,
  name = "freq",
  col = col_fun,
  top_annotation = ha,
  column_split = column_split_main,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 14),
  column_names_gp = gpar(fontsize = 14),
  column_gap = unit(6, "mm"),
  rect_gp = gpar(col = "black", lwd = 0.2),
    heatmap_legend_param = list(
    title = "freq",
    title_gp  = gpar(fontsize = 14),
    labels_gp = gpar(fontsize = 14)
  )
)

tiff(
  filename = "heatmap_freq_V2.tiff",
  width = 400,      # largura em mm (ex: figura de 1 coluna)
  height = 220,     # altura em mm (ajuste conforme nº de palavras)
  units = "mm",
  res = 300        # DPI (300 ou 600)
)
draw(ht, merge_legend = FALSE)
dev.off()

# Bias Analysis Evaluation ------------------------------------------------
setwd("/Users/adrielnobile/Documents/DataSets/Artigo 2 - Revisao/BIAS/")

data_robs <- read.xlsx("Bias_Results.xlsx", sheet = 1)
data_jbicc <- read.xlsx("Bias_Results.xlsx", sheet = 2)
data_jbics <- read.xlsx("Bias_Results.xlsx", sheet = 3)

#ROBINS-I
df_domain <- data_robs %>%
  pivot_longer(
    cols = c(Low.risk, Moderate.risk, Serious.risk, Critical.risk),
    names_to = "Risk",
    values_to = "Count"
  )

data_robs <- data_robs %>%
  pivot_longer(
    cols = c(Low.risk, Moderate.risk, Serious.risk, Critical.risk),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(Author, Domínio) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

data_robs$Risk <- factor(
  data_robs$Risk,
  levels = c("Low.risk", "Moderate.risk", "Serious.risk", "Critical.risk")
)

ggROBS_1 <- ggplot(data_robs, aes(x = Domínio, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  facet_wrap(~ Author) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Low.risk" = "#84994F",
    "Moderate.risk" = "#FFE797",
    "Serious.risk" = "#FCB53B",
    "Critical.risk" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 12),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank()
  )

df_domain <- df_domain %>%
  select(Domínio, Author, Risk, Count) %>%
  pivot_wider(names_from = Author, values_from = Count) %>%
  mutate(
    Concordance = pmin(First, Second),
    Discordance = abs(First - Second)
  ) %>%
  group_by(Domínio) %>%
  summarise(
    Concordance = sum(Concordance),
    Discordance = sum(Discordance),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(Concordance, Discordance),
    names_to = "Type",
    values_to = "Value"
  ) %>%
  group_by(Domínio) %>%
  mutate(Percent = Value / sum(Value)) %>%
  ungroup()

ggROBS_2 <- ggplot(df_domain, aes(x = Domínio, y = Percent, fill = Type)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Concordance" = "#E5D8BF",
    "Discordance" = "#CC3636"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Agreement",
    title = "Overall correspondence between authors"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 11),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50")
  )

#Save
ggsave("ggROBS_1.tiff", plot = ggROBS_1, width = 7.5, height = 3, dpi = 600)
ggsave("ggROBS_2.tiff", plot = ggROBS_2, width = 6, height = 3, dpi = 600)

#JBI CC
df_domain <- data_jbicc %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  )

data_jbicc <- data_jbicc %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(Author, Pergunta.JBI) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

data_jbicc$Risk <- factor(
  data_jbicc$Risk,
  levels = c("Yes", "No", "Unclear", "Not.Applicable")
)

data_jbicc$Pergunta.JBI <- factor(
  data_jbicc$Pergunta.JBI,
  levels = c("Q1", "Q2", "Q3", "Q4", "Q5","Q6","Q7","Q8","Q9","Q10")
)

ggJBICC_1 <- ggplot(data_jbicc, aes(x = Pergunta.JBI, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  facet_wrap(~ Author) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Yes" = "#84994F",
    "Unclear" = "#FFE797",
    "Not.Applicable" = "gray",
    "No" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 12),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank()
  )

df_domain <- df_domain %>%
  select(Pergunta.JBI, Author, Risk, Count) %>%
  pivot_wider(names_from = Author, values_from = Count) %>%
  mutate(
    Concordance = pmin(First, Second),
    Discordance = abs(First - Second)
  ) %>%
  group_by(Pergunta.JBI) %>%
  summarise(
    Concordance = sum(Concordance),
    Discordance = sum(Discordance),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(Concordance, Discordance),
    names_to = "Type",
    values_to = "Value"
  ) %>%
  group_by(Pergunta.JBI) %>%
  mutate(Percent = Value / sum(Value)) %>%
  ungroup()

ggJBICC_2 <- ggplot(df_domain, aes(x = Pergunta.JBI, y = Percent, fill = Type)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Concordance" = "#E5D8BF",
    "Discordance" = "#CC3636"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Agreement",
    title = "Overall correspondence between authors"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 11),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50")
  )

#Save
ggsave("ggJBICC_1.tiff", plot = ggJBICC_1, width = 7.5, height = 3, dpi = 600)
ggsave("ggJBICC_2.tiff", plot = ggJBICC_2, width = 6, height = 3, dpi = 600)

#JBI CS
df_domain <- data_jbics %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  )

data_jbics <- data_jbics %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(Author, Pergunta.JBI) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

# definir ordem dos níveis de risco
data_jbics$Risk <- factor(
  data_jbics$Risk,
  levels = c("Yes", "No", "Unclear", "Not.Applicable")
)

data_jbics$Pergunta.JBI <- factor(
  data_jbics$Pergunta.JBI,
  levels = c("Q1", "Q2", "Q3", "Q4", "Q5","Q6","Q7","Q8","Q9","Q10")
)

# gráfico
ggJBICS_1 <- ggplot(data_jbics, aes(x = Pergunta.JBI, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  facet_wrap(~ Author) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Yes" = "#84994F",
    "Unclear" = "#FFE797",
    "Not.Applicable" = "gray",
    "No" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 12),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank()
  )

df_domain <- df_domain %>%
  select(Pergunta.JBI, Author, Risk, Count) %>%
  pivot_wider(names_from = Author, values_from = Count) %>%
  mutate(
    Concordance = pmin(First, Second),
    Discordance = abs(First - Second)
  ) %>%
  group_by(Pergunta.JBI) %>%
  summarise(
    Concordance = sum(Concordance),
    Discordance = sum(Discordance),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(Concordance, Discordance),
    names_to = "Type",
    values_to = "Value"
  ) %>%
  group_by(Pergunta.JBI) %>%
  mutate(Percent = Value / sum(Value)) %>%
  ungroup()

ggJBICS_2 <- ggplot(df_domain, aes(x = Pergunta.JBI, y = Percent, fill = Type)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Concordance" = "#E5D8BF",
    "Discordance" = "#CC3636"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Agreement",
    title = "Overall correspondence between authors"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 11),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50")
  )

#Save
ggsave("ggJBICS_1.tiff", plot = ggJBICS_1, width = 7.5, height = 3, dpi = 600)
ggsave("ggJBICS_2.tiff", plot = ggJBICS_2, width = 6, height = 3, dpi = 600)

# Concordance -------------------------------------------------------------
data_concord_robs <- read.xlsx("Bias_Results.xlsx", sheet = 4)
data_concord_jbicc <- read.xlsx("Bias_Results.xlsx", sheet = 5)
data_concord_jbics <- read.xlsx("Bias_Results.xlsx", sheet = 6)

#ROBINS-I
data_concord_robs <- data_concord_robs %>%
  pivot_longer(
    cols = c(Low.risk, Moderate.risk, Serious.risk, Critical.risk),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(Domain) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

data_concord_robs$Risk <- factor(
  data_concord_robs$Risk,
  levels = c("Low.risk", "Moderate.risk", "Serious.risk", "Critical.risk")
)

# gráfico
ggROBS_1 <- ggplot(data_concord_robs, aes(x = Domain, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 5
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Low.risk" = "#84994F",
    "Moderate.risk" = "#FFE797",
    "Serious.risk" = "#FCB53B",
    "Critical.risk" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 18),
    axis.text.y = element_text(colour = "black", size = 18),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 18),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank(),
    legend.position = "none"
  )

#Save
ggsave("concord_ggROBS_1.tiff", plot = ggROBS_1, width = 7, height = 5, dpi = 600)

#JBI CC
data_concord_jbicc <- data_concord_jbicc %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(JBI.Question) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

# definir ordem dos níveis de risco
data_concord_jbicc$Risk <- factor(
  data_concord_jbicc$Risk,
  levels = c("Yes", "No", "Unclear", "Not.Applicable")
)

data_concord_jbicc$JBI.Question <- factor(
  data_concord_jbicc$JBI.Question,
  levels = c("Q1", "Q2", "Q3", "Q4", "Q5","Q6","Q7","Q8","Q9","Q10")
)

# gráfico
ggJBICC_1 <- ggplot(data_concord_jbicc, aes(x = JBI.Question, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 5
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Yes" = "#84994F",
    "Unclear" = "#FFE797",
    "Not.Applicable" = "gray",
    "No" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 19),
    axis.text.y = element_text(colour = "black", size = 19),
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 18),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank(),
    legend.position = "none"
  )

#Save
ggsave("concord_ggJBICC_1.tiff", plot = ggJBICC_1, width = 7, height = 5, dpi = 600)

#JBI CS
data_concord_jbics <- data_concord_jbics %>%
  pivot_longer(
    cols = c(Yes, No, Unclear, Not.Applicable),
    names_to = "Risk",
    values_to = "Count"
  ) %>%
  group_by(JBI.Question) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

# definir ordem dos níveis de risco
data_concord_jbics$Risk <- factor(
  data_concord_jbics$Risk,
  levels = c("Yes", "No", "Unclear", "Not.Applicable")
)

data_concord_jbics$JBI.Question <- factor(
  data_concord_jbics$JBI.Question,
  levels = c("Q1", "Q2", "Q3", "Q4", "Q5","Q6","Q7","Q8","Q9","Q10")
)

ggJBICS_1 <- ggplot(data_concord_jbics, aes(x = JBI.Question, y = Percent, fill = Risk)) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = ifelse(Percent >= 0.05, scales::percent(Percent, accuracy = 1), "")),
    position = position_stack(vjust = 0.5),
    size = 5
  ) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(
    "Yes" = "#84994F",
    "Unclear" = "#FFE797",
    "Not.Applicable" = "gray",
    "No" = "#B45253"
  )) +
  labs(
    x = "Domains",
    y = "Percentage",
    fill = "Risk of bias"
  ) +
  theme_bw(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 19),
    axis.text.y = element_text(colour = "black", size = 19),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linetype = "dotted", color = "gray50"),
    panel.grid.minor.y = element_line(linetype = "dotted", color = "gray50"),
    strip.background = element_blank(),
    legend.position = "none"
  )

#Save
ggsave("concord_ggJBICS_1.tiff", plot = ggJBICS_1, width = 7, height = 5, dpi = 600)
