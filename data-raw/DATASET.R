path <- file.path(golem::get_golem_wd(), "inst", "extdata")
regex_pattern <- "A\\d{2}P\\w\\d$"

#-------------------------------------------------#

clinic <- read_tsv(file.path(path, "clinic.tsv")) %>% filter(!str_detect(C_2643_3798, "(suspi)|(angiosarcoma)|(Crohn)|(unknown)"))
# clinic <- clinic %>% filter(!str_detect(C_2643_3798, "(unknown)"))

clinic <- clinic %>%
  filter(str_detect(C_2643_3798, "(AOSD)|(SOJIA)|(FMF)|(CAPS)|(HIDS)|(TRAPS)|(Kawasaki)|(Pericarditis)|(control) "))

use_data(clinic, overwrite = TRUE)

batch_rna <- read_tsv(file.path(path, "batch_rna.tsv")) %>%
  arrange(Sample) %>%
  filter(str_detect(Sample, "A")) %>%
  mutate(Sample = str_remove_all(Sample, regex_pattern))
use_data(batch_rna, overwrite = TRUE)

gene_count_raw <- read_tsv(file = file.path(path, "gene_counts.tsv")) %>%
  rename(ensembl_gene_id = "gene_id") %>%
  select(c("ensembl_gene_id", matches(regex_pattern))) %>%
  set_colnames(colnames(.) %>% str_remove_all(regex_pattern))
use_data(gene_count_raw, overwrite = TRUE)

library("sva")

gene_count_normalized <- gene_count_raw %>%
  column_to_rownames(var = "ensembl_gene_id") %>%
  as.matrix() %>%
  round() %>%
  ComBat_seq(batch = pull(batch_rna, batch)) %>%
  DESeqDataSetFromMatrix(countData = ., colData = batch_rna, design = ~1) %>%
  vst(blind = TRUE) %>%
  assay() %>%
  as.data.frame()

use_data(gene_count_normalized, overwrite = TRUE)


metadata_clinic <- select(clinic, C_2643_3796, C_2643_3798) %>%
  mutate(
    C_2643_3798 = case_when(
      str_detect(C_2643_3798, regex("control", ignore_case = TRUE)) ~ "HV",
      str_detect(C_2643_3798, regex("AOSD|SOJIA", ignore_case = TRUE)) ~ "SD",
      TRUE ~ "oSAID"
    )
  ) %>%
  rename(condition = "C_2643_3798") %>%
  as.data.frame() %>%
  column_to_rownames("C_2643_3796") %>%
  mutate(across(everything(), as.factor))
metadata_clinic$condition <- relevel(metadata_clinic$condition, ref = "SD")
use_data(metadata_clinic, overwrite = TRUE)

l_files <- file.path(path, "deconvolution") %>%
  list.files(full.names = TRUE) %>%
  unlist() %>%
  sort()

l_names <- basename(l_files) %>%
  str_replace("deconvolution_(.*).tsv", "\\1")

deconvolution <- list.map(
  l_files,
  read_tsv(.) %>%
    select(c("cell_type", matches("A"))) %>%
    set_colnames(colnames(.) %>% str_remove("A")) %>%
    filter(!str_detect(cell_type, "uncharacterized"))
  ) %>%
  set_names(l_names)
use_data(deconvolution, overwrite = TRUE)

#-------------------------------------------------#

biology <- read_tsv(file = file.path(path, "biol_v1-3.tsv")) %>%
  select(c("ID", starts_with("V1."))) %>%
  rename_with(~str_remove(.x, "V1\\."), everything()) %>%
  column_to_rownames("ID") %>%
  t() %>%
  as.data.frame()
use_data(biology, overwrite = TRUE)

#-------------------------------------------------#

somascan_raw <- read_delim(file = file.path(path, "ImmunAID_SomaScan_batch_123456_fullynormalized_log_transformed_QC_PASS_2024_03_14.csv")) %>%
  column_to_rownames("AptName") %>%
  select(-seq(4)) %>%
  select(matches(regex_pattern)) %>%
  set_colnames(colnames(.) %>% str_remove_all(regex_pattern))
use_data(somascan_raw, overwrite = TRUE)

metadata_proteomics <- read_delim(file = file.path(path, "metadata_proteomics.tsv")) %>%
  rename(id = "ID", description = "FullName", gene_name = "Name", entrez_gene_id = "EntrezGeneID")
use_data(metadata_proteomics, overwrite = TRUE)

#-------------------------------------------------#

l_files <- file.path(path, "FACS") %>%
  list.files(full.names = TRUE) %>%
  unlist() %>%
  sort()

file_dates <- str_extract(l_files, "\\d{8}") %>%
  dmy() %>%
  sort() %>%
  as.character()
date_formatted <- str_replace_all(file_dates, "(\\d{4})\\-(\\d{2})\\-(\\d{2})", "\\3\\2\\1")
l_files <- sapply(date_formatted, function(x) str_which(l_files, x)) %>% unlist() %>% unique() %>% l_files[.]

l_facs <- list.map(
  l_files,
  f(x) ~read_delim(x) %>%
    column_to_rownames("Sample") %>%
    t() %>%
    as.data.frame() %>%
    select(matches(regex_pattern)) %>%
    set_colnames(colnames(.) %>% str_remove_all(regex_pattern)) %>%
    rownames_to_column("id")
)

facs_raw <- Reduce(function(x, y) full_join(x, y, by = "id"), l_facs) %>%
  column_to_rownames("id") %>%
  filter(!str_detect(rownames(.), " median | iqr ")) %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(rownames(.) %in% c(
    c(
      "B Cells in Live Cells",
      "NK Cells in Live Cells",
      "T Cells in Live Cells",
      "NKT Cells in Live Cells",
      "Monocytes in Live Cells",
      "Dendritic Cells in Live Cells"
    ),
    c(
      "Myeloid DCs in Dendritic Cells",
      "Plasmacytoid DCs in Dendritic Cells",
      "Non-Classical Monocytes in Monocytes",
      "Classical Monocytes in Monocytes",
      "Intermediate Monocytes in Monocytes",
      "CD8+ T Cells in T Cells",
      "CD4+ T Cells in T Cells"
    ),
    c(
      "Immature Transitional B Cells (T1) in B Cells",
      "Mature Transitional B Cells (T2) in B Cells",
      "Mature Transitional B Cells (T3) in B Cells",
      "Memory B Cells in B Cells",
      "Naive B Cells in B Cells",
      "Non-Switched Memory B Cells in B Cells",
      "Non-Transitional B Cells in B Cells",
      "Plasmablasts in B Cells",
      "Switched Memory B Cells in B Cells",
      "Transitional B Cells in B Cells"
    )))
use_data(facs_raw, overwrite = TRUE)

batch_facs <- map2_dfr(
  l_facs,
  seq_along(l_facs),
  ~ tibble(
    Sample = setdiff(colnames(.x), "id"),
    Batch = .y
  )
)
use_data(batch_facs, overwrite = TRUE)

#-------------------------------------------------#

luminex_raw  <- read_xlsx(file.path(path, "luminex.xlsx")) %>%
  select(Sample, matches("Visit-A")) %>%
  set_colnames(colnames(.) %>% str_replace_all(".*ID-(\\d{4,5}).*$", "\\1")) %>%
  column_to_rownames("Sample")

dupl_col <- colnames(luminex_raw) %>%
  duplicated(fromLast = TRUE) %>%
  which()

luminex_raw <- luminex_raw[, -dupl_col]  %>%
  mutate(across(everything(), as.numeric)) %>%
  rename_with(
    ~ ifelse(
      str_detect(., "^\\d{4}$"),
      str_pad(., width = 5, pad = "0"),
      .
    )
  ) %>%
  set_rownames(
    rownames(.) %>%
      str_replace_all("(GROalpha)", "\\1/CXCL1") %>%
      str_replace_all("al((ph)|(f))a", "\u03b1") %>%
      str_replace_all("beta", "\u03b2") %>%
      str_replace_all("gamma", "\u03b3") %>%
      str_replace_all("lambda", "\u03bb") %>%
      str_replace_all("_", "/") %>%
      str_replace_all("(Fractalkine)", "\\1/CX3CL1") %>%
      str_replace_all("(MDC)", "\\1/CCL22") %>%
      str_replace_all("(IP-10)", "CXCL10/\\1") %>%
      str_replace_all("(MCP-1)", "\\1/CCL2") %>%
      str_replace_all("(IL-28b)-(IFNλ3)", "\\2/\\1") %>%
      str_replace_all("(IL-37)-(IL-1F7)", "\\1/\\2") %>%
      str_replace_all("MIG/CXCL9", "CXCL9/MIG") %>%
      str_replace_all("IL\\.", "IL") %>%
      str_replace_all("\\.", "\\-")
  )

use_data(luminex_raw, overwrite = TRUE)

# TODO batch correction + normalized dataset

#-------------------------------------------------#

clinic_scores  <- read_csv(file.path(path, "disease_severity_scores.csv")) %>%
  column_to_rownames("...1")
use_data(clinic_scores, overwrite = TRUE)

sjadas <- read_xlsx(file.path(path, "all_sJADAS_scores.xlsx")) %>%
  distinct() %>%
  column_to_rownames("ID") %>%
  select(-Disease) %>%
  t() %>%
  as.data.frame() %>%
  set_rownames("sJADAS")
use_data(sjadas, overwrite = TRUE)

crp_saa <- list.map(
  c("CRP", "SAA"),
  f(x) ~read_csv(file.path(path, paste0(x, "_ELISA_Proteomics_ULiegeGIGA.csv"))) %>%
    select(c(Patient_id, concentration)) %>%
    set_colnames(c("Patient_id", x))
) %>% Reduce(function(x, y) full_join(x, y, by = "Patient_id"), .) %>%
  column_to_rownames("Patient_id") %>%
  t() %>%
  as.data.frame()
use_data(crp_saa, overwrite = TRUE)

l_files <- file.path(path, "ELISA") %>%
  list.files(full.names = TRUE)

s100 <- list.map(
  c("Calprotectin", "S100A12"),
  f(x) ~ list.map(
    seq(5),
    f(y) ~ {
      res <- read_xlsx(
      l_files %>%
        .[str_detect(., x)] %>%
        .[str_detect(., paste0("batch_", y))],
      skip = 5
    ) %>%
      filter(Visit == "A") %>%
      select(c(Patient_Id, matches(x)))
      duplicated_id <- pull(res, `Patient_Id`) %>%
        .[duplicated(.)]
      if (length(duplicated_id) > 0 )
        filter(res, `Patient_Id` != duplicated_id)
      else
        res
    }
  )
)

batch_s100 <- list.map(s100[[1]], f(x, y) ~rep(y, nrow(x))) %>%
  unlist()
use_data(batch_s100, overwrite = TRUE)

s100 <- list.map(s100, f(x) ~list.rbind(x)) %>%
  Reduce(function(x, y) full_join(x, y, by = "Patient_Id"), .) %>%
  column_to_rownames("Patient_Id") %>%
  t() %>%
  as.data.frame()
use_data(s100, overwrite = TRUE)

# TODO batch correction + normalized dataset

elisa_ku <- read_xlsx(file.path(path, "masterdocu_LUNA_FINAL_20122023.xlsx")) %>%
  select(`ImmunAID identifier`, matches("V1")) %>%
  select(-contains(c("Fever", "Max", "assessment", "date", "nano"))) %>%
  rename_with(~str_remove(.x, "\\s*V1\\.? ?\\-? ?"), everything()) %>%
  rename(`Neutrophils %` = "Neutrophils (%)") %>%
  rename_with(~ str_remove_all(.x, "\\s*\\([^)]*\\)"), everything()) %>%
  column_to_rownames("ImmunAID identifier") %>%
  mutate(across(everything(), as.numeric)) %>%
  t() %>%
  as.data.frame()
use_data(elisa_ku, overwrite = TRUE)

# TODO normalized dataset

clinic_scores_full <- elisa_ku %>%
  filter(rownames(.) %in% c("Ferritin", "Neutrophils", "Neutrophils %")) %>%
  list(clinic_scores, sjadas, crp_saa, .) %>%
  list.map(t(.) %>% as.data.frame() %>% rownames_to_column()) %>%
  Reduce(function(x, y) full_join(x, y, by = "rowname"), .) %>%
  column_to_rownames() %>%
  t() %>%
  as.data.frame()
use_data(clinic_scores_full, overwrite = TRUE)

# TODO normalized dataset

#-------------------------------------------------#

il1 <- read_xlsx(file.path(path, "IL-1_family_cytokines_measurements_Geneva_202311.xlsx")) %>%
  slice(-1) %>%
  filter(!str_detect(`sample ID`, "B"))  %>%
  filter(`sample ID` != (pull(., `sample ID`) %>% .[duplicated(.)])) %>%
  column_to_rownames("sample ID")  %>%
  mutate(across(everything(), ~na_if(.x, "TH"))) %>%
  mutate(across(everything(), as.numeric)) %>%
  t()
use_data(il1, overwrite = TRUE)

# TODO normalized dataset

#-------------------------------------------------#

file_name <- file.path(data_path, "MS", "RAW", "data") %>%
  list.files(full.names = TRUE)

l_ms <- list.map(
  file_name,
  f(x) ~ read_delim(x) %>%
    select(-starts_with("A")) %>%
    filter(QuickFilter != "spikeIN") %>%
    select(-QuickFilter)
)

ms_raw <- l_ms[-1] %>%
  Reduce(function(x, y) full_join(select(x, -ends_with("Name")), select(y, -ends_with("Name")), by = "MajorProteinIds"), .) %>%
  full_join(l_ms[[1]], ., by = "MajorProteinIds")

metadata_ms <- ms_raw %>%
  select(MajorProteinIds, GeneName, ProteinName) %>%
  set_colnames(c("id", "gene_name", "description"))

ms <- select(ms_raw, c(MajorProteinIds, matches(regex_pattern))) %>%
  set_colnames(colnames(.) %>% str_remove_all(regex_pattern)) %>%
  column_to_rownames("MajorProteinIds")
