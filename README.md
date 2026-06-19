# comparing_drug_success_and_data_for_model
This plots, compares and prepares drug success data for a model with data like drug_name,tissue_ratio,cell_ratio,cell_in_tissue_ratio,single_gene_target,has_mendelian_evidence,has_cancer_biomarker_evidence,has_cancer_driver_evidence ,Marketed

This takes a input like following

```txt
 gene            gene_name tissue_ratio cell_ratio cell_in_tissue_ratio
  <chr>           <chr>            <dbl>      <dbl>                <dbl>
1 ENSG00000000003 TSPAN6            1.45       1.22                 1.15
2 ENSG00000000005 TNMD              1.24       1.37                 1.43
3 ENSG00000000419 DPM1              2.15       1.41                 1.20
```

Script

R
```
#Loading needed libraries

# install.packages(c("tidyverse", "janitor","dplyr","crayon","writexl","ggrepel","reticulate"))
#py_install("chembl_webresource_client", pip = TRUE)
#install.packages(c("httr", "jsonlite", "purrr","furrr))
#install.packages("rlang")

library("rstudioapi")
library(tidyverse)
library(janitor)
library(dplyr)
library(writexl)
library(stringr)
library(tidyr)
library(readxl)
library(arrow)
library(rlang)
library(ggrepel)
library(reticulate)
library(crayon)



#Set path to current directory
setwd(dirname(getActiveDocumentContext()$path))

#*******************************************************************************
#******************PREPARATION OF DATABASE**************************************

# ---- 1) Load & clean ----
#************ My data***********************************************************


# -----1.1 Load the dataframe with Tissue, cell and Cells in tissue types enrichment ratios
all_enrichment_ratios<-readr::read_tsv("./extracted_data/combined_enrichment_ratios.tsv", guess_max = 1e5) %>%
  clean_names()

#************UP TO DATE PHASE DATA FROM CHEMBL**********************************


#First download the letest ChEMBL dataset(sqlite.tar.gz) from https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/
# Then extract it in bash -  tar -xvf .\chembl_37_sqlite.tar.gz

#Then connect to ChEMBL from R
#install.packages("RSQLite")

library(DBI)
library(RSQLite)

con <- dbConnect(SQLite(),"chembl_data/chembl_37/chembl_37_sqlite/chembl_37.db")

#test to see whether it is working
dbGetQuery(con, "SELECT COUNT(*) FROM drug_mechanism")

# Get needed drug data (human only)*****TO MAP TO GENE SYMBOLS*****
drug_gene_map <- dbGetQuery(con, "
SELECT DISTINCT
  m.chembl_id              AS molecule_chembl_id,
  m.pref_name              AS drug_name,
  cs.component_synonym     AS hgnc_symbol,
  m.max_phase,
  m.first_approval,
  m.withdrawn_flag,
  m.black_box_warning,
  dw.warning_type,
  dw.warning_country       AS warning_countries
FROM drug_mechanism dm
JOIN molecule_dictionary m
  ON dm.molregno = m.molregno
JOIN target_dictionary td
  ON dm.tid = td.tid
JOIN target_components tc
  ON td.tid = tc.tid
JOIN component_sequences cseq          
  ON tc.component_id = cseq.component_id
JOIN component_synonyms cs
  ON tc.component_id = cs.component_id
LEFT JOIN drug_warning dw
  ON dm.molregno = dw.molregno
WHERE
  cs.syn_type = 'GENE_SYMBOL'
  AND cseq.organism = 'Homo sapiens'
  AND m.veterinary = 0
")

# Change max level of withdrawn drugs to withdrawn
drug_gene_map <- drug_gene_map %>%
  mutate(
    max_phase = case_when(
      warning_type == "Withdrawn" ~ "Withdrawn",
      TRUE ~ as.character(max_phase)
    )
  )

#Disconnect from database
dbDisconnect(con)


#**********Map gene names to gene symbols for better accuracy*******************

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)
library(AnnotationDbi)

#load data
mapped_all <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(drug_gene_map$hgnc_symbol),
  columns = c("ENSEMBL", "SYMBOL"),
  keytype = "SYMBOL"
) %>%
  dplyr::filter(!is.na(ENSEMBL))


# add this to drug related genes
drug_gene_map_expanded <- drug_gene_map %>%
  left_join(mapped_all, by = c("hgnc_symbol" = "SYMBOL"))

#count matches

unmatched_ensembl <- drug_gene_map_expanded %>%
  anti_join(
    all_enrichment_ratios,
    by = c("ENSEMBL" = "gene")
  ) %>%
  distinct(ENSEMBL)

unmatched_gene_name <- drug_gene_map_expanded %>%
  anti_join(
    all_enrichment_ratios,
    by = c("hgnc_symbol" = "gene_name")
  ) %>%
  distinct(ENSEMBL)


paste("About",length(unique(unmatched_ensembl$ENSEMBL)),"ENSEMBL IDs and ",length(unique(unmatched_gene_name$ENSEMBL)),"Gene names from OPENTARGETS were not present in HPA")
print("Therefore I am joining these dataframes using gene names to retain maximum amount of data first, and then by gene symbol")

#************Add drug data to the enrichment dataset****************************

# -----------------------------------------
# STEP 1: First join by gene name
# -----------------------------------------

final_name_match <- drug_gene_map_expanded %>%
  left_join(
    all_enrichment_ratios,
    by = c("hgnc_symbol" = "gene_name")
  )

# -----------------------------------------
# STEP 2: Find rows still unmatched
# -----------------------------------------

still_unmatched <- final_name_match %>%
  filter(is.na(gene))

# -----------------------------------------
# STEP 3: Try matching those using ENSEMBL ID
# -----------------------------------------

id_matches <- still_unmatched %>%
  dplyr::select(names(drug_gene_map_expanded)) %>%
  left_join(
    all_enrichment_ratios,
    by = c("ENSEMBL" = "gene")
  )

# -----------------------------------------
# STEP 4: Keep successful name matches
# -----------------------------------------

successful_name_matches <- final_name_match %>%
  filter(!is.na(gene))

# -----------------------------------------
# STEP 5: Combine both datasets
# -----------------------------------------

final <- bind_rows(
  successful_name_matches,
  id_matches
)

# -----------------------------------------
# STEP 6: Count rows still unmatched
# -----------------------------------------

still_unmatched_count <- final %>%filter(is.na(gene)) %>%nrow()

paste(
  "Rows still unmatched after gene-name and ENSEMBL matching:",
  still_unmatched_count
)

unmatched_unique_genes<-length(unique(still_unmatched$ENSEMBL))

# -----------------------------------------
# OPTIONAL:
# show first 10 unmatched rows
# -----------------------------------------
print("Still the following were unmatched")
paste(unmatched_unique_genes,"genes")
unique(still_unmatched$ENSEMBL)


#drop rows with NAs for ratios
final <- final %>%
  filter(
    !is.na(tissue_ratio) &
      !is.na(cell_ratio) &
      !is.na(cell_in_tissue_ratio)
  )

# drop useless gene_name column
final_clean_drug_gene_map  <- final %>%dplyr::select(-gene_name)


# Keep only columns from final_clean_drug_gene_map
# that are NOT already present in all_enrichment_ratios

cols_to_add <- setdiff(
  colnames(final_clean_drug_gene_map),
  colnames(all_enrichment_ratios)
)

# also keep join column
cols_to_add <- c("ENSEMBL", cols_to_add)

# Join without duplicating columns

all_enrichment_ratios_with_updated_chembl <- all_enrichment_ratios %>%
  left_join(
    final_clean_drug_gene_map %>%
      dplyr::select(all_of(cols_to_add)),
    by = c("gene" = "ENSEMBL")
  )


# Add simple flags
all_enrichment_ratios_with_updated_chembl <- all_enrichment_ratios_with_updated_chembl %>%
  mutate(
    has_drug = !is.na(drug_name),
  )

# Save this for later use
saveRDS(all_enrichment_ratios_with_updated_chembl, "gene_drug_annotation_chembl37.rds")

#*************Check for genes with same gene symbols for accuracy***************

# Check for ambiguous symbols

ambiguous_symbols <- all_enrichment_ratios_with_updated_chembl %>%
  distinct(gene, gene_name) %>%
  count(gene_name) %>%
  filter(n > 1)

# Number of ambiguous symbols
n_ambiguous <- nrow(ambiguous_symbols)

n_affected_ensg <- all_enrichment_ratios_with_updated_chembl %>%
  distinct(gene, gene_name) %>%
  semi_join(ambiguous_symbols, by = "gene_name") %>%
  nrow()

paste("After filtering and joining by gene IDs")
paste(n_ambiguous,"ambiguous symbols were found affecting",n_affected_ensg,"gene IDs")

#actually see them
ambiguous_pairs <- all_enrichment_ratios_with_updated_chembl %>%
  distinct(gene, gene_name) %>%
  group_by(gene_name) %>%
  filter(n() > 1) %>%
  arrange(gene_name)

# ambiguous_pairs

# ----- Check whether these ambiguous data if present in drug related data
ambiguous_symbols <- ambiguous_pairs %>%
  distinct(gene_name) %>%
  pull(gene_name)


problem_in_drugs <- final_clean_drug_gene_map %>%
  filter(hgnc_symbol %in% ambiguous_symbols) %>%
  distinct(hgnc_symbol)

# ---error message
if (nrow(problem_in_drugs) == 0) {
  cat("\033[32m", 
      paste(nrow(problem_in_drugs),"Of those are drug related. Therefore I am going to drop them. Dropping",n_affected_ensg), 
      "\033[0m\n")
} else {
  cat("\033[31m", 
      paste(missing_in_new_drug_data, "of these absent genes were drug related"), 
      "\033[0m\n")
}
# ---

#Dropping useless ambiguous data
all_enrichment_ratios_with_updated_chembl <- all_enrichment_ratios_with_updated_chembl %>%
  filter(!gene_name %in% ambiguous_symbols)

paste("After cleaning",length(unique(all_enrichment_ratios_with_updated_chembl$gene)),"genes are left")

#***************ADD Mendalian disease classification from OPENTARGETS***********

g2p <- open_dataset("./opentargets_data/evidence_gene2phenotype/")

orphanet <- open_dataset("./opentargets_data/evidence_orphanet/")


# Extract disease annotations

g2p_disease_table <- g2p %>%
  dplyr::select(
    gene_name = targetFromSourceId,
    disease = diseaseFromSource
  ) %>%
  collect()

orpha_disease_table <- orphanet %>%
  dplyr::select(
    gene_name = targetFromSourceId,
    disease = diseaseFromSource
  ) %>%
  collect()

# Combine both datasets

disease_table <- bind_rows(
  g2p_disease_table,
  orpha_disease_table
) %>%
  distinct()

# Collapse diseases per gene into one string

disease_summary <- disease_table %>%
  group_by(gene_name) %>%
  summarise(
    mendelian_diseases = str_c(
      sort(unique(disease)),
      collapse = "; "
    ),
    has_mendelian_evidence = TRUE,
    .groups = "drop"
  )

# Join to main dataframe

all_enrichment_ratios_with_updated_chembl <-
  all_enrichment_ratios_with_updated_chembl %>%
  left_join(
    disease_summary,
    by = "gene_name"
  ) %>%
  mutate(
    has_mendelian_evidence =
      ifelse(is.na(has_mendelian_evidence), FALSE, TRUE)
  )

#****************ADD oncology classification -NEW*******************************
#*******************************************************************************
# Cancer data
#Can this gene guide therapy decisions?
evidence_cancer_biomarkers<-open_dataset("./opentargets_data/evidence_cancer_biomarkers/")

#Precision oncology BIOMARKER evidence
#Is this gene involved in cancer?
evidence_cancer_gene_census<-open_dataset("./opentargets_data/evidence_cancer_gene_census/")

# -----------------------------
# Cancer driver genes
# -----------------------------

cancer_driver_table <- evidence_cancer_gene_census %>%
  dplyr::select(
    gene = targetFromSourceId
  ) %>%
  distinct() %>%
  collect() %>%
  mutate(
    has_cancer_driver_evidence = TRUE
  )

# -----------------------------
# Cancer biomarker genes
# -----------------------------

cancer_biomarker_table <- evidence_cancer_biomarkers %>%
  dplyr::select(
    gene = targetId
  ) %>%
  distinct() %>%
  collect() %>%
  mutate(
    has_cancer_biomarker_evidence = TRUE
  )

# -----------------------------
# Join into main dataframe
# -----------------------------


all_enrichment_ratios_with_updated_chembl <-
  all_enrichment_ratios_with_updated_chembl %>%
  left_join(
    cancer_biomarker_table,
    by = "gene"
  ) %>%
  mutate(
    has_cancer_biomarker_evidence =
      ifelse(
        is.na(has_cancer_biomarker_evidence),
        FALSE,
        TRUE
      )
  )

all_enrichment_ratios_with_updated_chembl <-
  all_enrichment_ratios_with_updated_chembl %>%
  left_join(
    cancer_driver_table,
    by = "gene"
  ) %>%
  mutate(
    has_cancer_driver_evidence =
      ifelse(
        is.na(has_cancer_driver_evidence),
        FALSE,
        TRUE
      )
  )

#*******************Functions to calculate ratios*******************************

calculate_gene_percent <- function(data,
                                   gene_col,
                                   ratio_col,
                                   thresholds,
                                   phase_column,
                                   label = "All genes") {
  
  data %>%
    dplyr::select({{ gene_col }}, {{ ratio_col }}) %>%
    distinct({{ gene_col }}, .keep_all = TRUE) %>%
    crossing(threshold = thresholds) %>%
    mutate(exceeds = {{ ratio_col }} > threshold) %>%
    group_by(threshold) %>%
    summarise(
      n_genes = n(),
      n_exceeding = sum(exceeds, na.rm = TRUE),
      percent_exceeding = 100 * mean(exceeds, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(!!rlang::sym(phase_column) := label)
}



# ---Function to calculate ratios with phase data

calculate_gene_percentages <- function(data, thresholds, gene_col, phase_col, ratio_col) {
  
  gene_col  <- enquo(gene_col)
  phase_col <- enquo(phase_col)
  ratio_col <- enquo(ratio_col)
  
  gene_percentage_df <- data %>%
    # keep only columns we need
    dplyr::select(!!gene_col, !!phase_col, !!ratio_col) %>%
    
    # ensure one row per gene
    #distinct(!!gene_col, .keep_all = TRUE) %>%   #<=====IMPORTANT**************
    
    # expand thresholds
    crossing(threshold = thresholds) %>%
    
    # compute exceedance
    mutate(exceeds = !!ratio_col > threshold) %>%
    
    # aggregate
    group_by(!!phase_col, threshold) %>%
    summarise(
      n_genes = n(),
      n_exceeding = sum(exceeds, na.rm = TRUE),
      percent_exceeding = 100 * mean(exceeds, na.rm = TRUE),
      .groups = "drop"
    )
  
  return(gene_percentage_df)
}

#*******************************************************************************
#**************PLOT WITH DRUG/Gene NUMBERS *************************************
#*******************************************************************************

#--------Set value here---------------------------------------------------------
phase_column<-"max_phase"


analysis_type<-"drug"
#options "gene" "drug"

phases_used<-"marketed_or_other"
#options "all_phases" "marketed_or_other"

# Uncomment to  select threshold values.
threshold_name<-"Range of 1.5 to 5.5 best for Cell specificity"
thresholds <- seq(1.25,5.25,0.5)

# threshold_name<-"Range of 2 to 10 best for Tissue specificity"
# thresholds <- seq(1,10,1)


#Set axis names and plot title
drug_plot_title<-"Percentage of cell specific targets for different specificity levels"
x_axis_name<-"Top VS Runners Up Ratio"
y_axis_name<-"N cell specific/N total %"

#override auto y max with a value
y_max_method<-"manual"
y_max_limit<-50

one_plot_height<-3
one_plot_width<-4
#*********Change level orders according to plot directions
# ----- plot aesthetics
#Plot directions in panel
plots_along_x_axis<-"Ratio_type" #non oncology and oncology
plots_along_y_axis<-"Gene_type" #tissue_ratio cell_ratio z_ratio etc

# Ratios to use
ratios_to_use<-c("tissue_ratio","cell_ratio","cell_in_tissue_ratio")
#options "cell_ratio","cell_in_tissue_ratio","tissue_ratio"

#select datasets to plot

selected_datasets<-c("single_target_drugs","non_mendalian_single_target_drugs","non_CBM_single_target_drugs","non_CDR_single_target_drugs")

#options
# selected_datasets<-c("mean_all_target_drugs","single_target_drugs","mean_multi_target_drugs",
#                      "max_all_target_drugs","max_multi_target_drugs",
#                      "mendalian_single_target_drugs","mean_mendalian_multi_target_drugs",
#                      "non_mendalian_single_target_drugs","mean_non_mendalian_multi_target_drugs",
#                      "CBM_single_target_drugs","mean_CBM_multi_target_drugs",
#                      "non_CBM_single_target_drugs","mean_non_CBM_multi_target_drugs",
#                      "CDR_single_target_drugs","mean_CDR_multi_target_drugs",
#                      "non_CDR_single_target_drugs","mean_non_CDR_multi_target_drugs")

# may have patterns from "single_target_drugs","non_mendalian_single_target_drugs

#only selected levels
x_levels_order = ratios_to_use # uses the same order as above by default
y_levels_order<-selected_datasets # uses the same order as above by default

#-------------------------------------------------------------------------------
#*******************************************************************************
#*******************************************************************************


# First I am loading dataframes

#load all data
full_detail_database<-all_enrichment_ratios_with_updated_chembl

paste("CHEMBL had info on",length(unique(full_detail_database$drug_name)),"drugs")

drugs_with_no_proper_phase<-full_detail_database %>%filter(as.character(max_phase) == "-1")
paste(length(unique(drugs_with_no_proper_phase$drug_name)),"of those drugs had undetermined phases(-1)")

#dropping rows with undetermined drug phases (-1)
cat("dropping rows with undetermined drug phases (-1)")
full_detail_database <- full_detail_database %>%
  filter(as.character(max_phase) != "-1")


#only rows with drug data
full_detail_drug_database<-full_detail_database %>%filter(has_drug==TRUE)
print("for a few genes, There are few gene names in HPA for the same hgnc symbol from CHEMBL") 
print("Therefore I am dropping the few duplicated rows without exactly matching gene names")
# Count mismatched rows (including NA mismatches)
rows_to_drop <- sum(
  full_detail_drug_database$gene_name != full_detail_drug_database$hgnc_symbol |
    is.na(full_detail_drug_database$gene_name) |
    is.na(full_detail_drug_database$hgnc_symbol)
)

# Drop them
full_detail_drug_database <- full_detail_drug_database %>%
  filter(
    !(
      gene_name != hgnc_symbol |
        is.na(gene_name) |
        is.na(hgnc_symbol)
    )
  )

paste("out of ",length(unique(all_enrichment_ratios_with_updated_chembl$gene_name)),"total clean genes")

# Print result
cat("Duplicate rows dropped:", rows_to_drop, "\n")

# Some drugs were Withdrawn in some countries and had warnings in other countries
cat("Some Drugs have multiple warnings as they were Withdrawn and warnings were given ")
cat("I am keeping only the highest warning/Withdrawn")

# Columns to group by 
#(everything except max_phase)
#group_cols <- setdiff(names(full_detail_drug_database), "max_phase")
#just drug_name and gene
group_cols <-c("drug_name","hgnc_symbol")

#Check for those duplicate rows
duplicate_groups <- full_detail_drug_database %>%
  group_by(across(all_of(group_cols))) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n > 1)

n_duplicate_groups <- nrow(duplicate_groups)

paste(length(unique(duplicate_groups$drug_name)), "drugs had multiple different warnings. Keeping only the highest")

# Keep only highest phase per group
full_detail_drug_database <- full_detail_drug_database %>%
  group_by(across(all_of(group_cols))) %>%
  slice_max(order_by = max_phase, n = 1, with_ties = FALSE) %>%
  ungroup()


paste("checking for moere duplicate rows")


#dropping gene,gene_name columns and using hgnc_symbol only as it matches CHEMBL, and dropping other unwanted data 
#to prevent data duplication
#full_detail_drug_database <- full_detail_database %>%dplyr::select(-gene,-gene_name,-warning_countries)


# -----Change phases to marketed or not depending on the command

if (phases_used=="marketed_or_other") {
  paste("Using ",phases_used,"as phases")
  
  full_detail_drug_database <- full_detail_drug_database %>%
    mutate(
      max_phase = case_when(
        max_phase == "4" ~ "Marketed",
        max_phase %in% c("1", "2", "3", "Withdrawn") ~ "Other",
        TRUE ~ as.character(max_phase)
      )
    )
  
}

#Converting max phase values and ordering them
full_detail_drug_database <- full_detail_drug_database %>%
  mutate(
    max_phase = factor(
      max_phase,
      levels = c("1", "2", "3", "4", "Withdrawn","Other","Marketed"),
      ordered = TRUE
    )
  )



# -----check for rows without ratio values
cols_to_check <- c("tissue_ratio","cell_ratio", "cell_in_tissue_ratio","max_phase","drug_name")


rows_with_invalid <- full_detail_drug_database %>%
  filter(if_any(all_of(cols_to_check), ~ is.na(.) | is.nan(.) | is.infinite(.)))


num_rows_with_invalid <- nrow(rows_with_invalid)


invalid_counts <- sapply(
  full_detail_drug_database[cols_to_check],
  function(x) sum(is.na(x) | is.nan(x) | is.infinite(x))
)
paste(num_rows_with_invalid,"rows were found with missing ratios for drug related data and following is a summary")
invalid_counts


#*******************Prepare data for the model**********************************
#load
data_for_model<-full_detail_drug_database

#add target number column
data_for_model <- data_for_model %>%
  group_by(drug_name) %>%
  mutate(single_gene_target = n_distinct(na.omit(hgnc_symbol)) == 1) %>%
  ungroup()

#select data
data_for_model_selected<-data_for_model %>%dplyr::select(
    drug_name,
    hgnc_symbol,
    tissue_ratio,
    cell_ratio,
    cell_in_tissue_ratio,
    max_phase,
    single_gene_target,
    has_mendelian_evidence,
    has_cancer_biomarker_evidence,
    has_cancer_driver_evidence
  )



#----- select single gene target drugs
data_for_model_single_target <- data_for_model_selected %>%
  group_by(drug_name) %>%
  filter(n_distinct(hgnc_symbol) == 1) %>%
  ungroup()

#Drop hgnc column to combine with multi target data
data_for_model_single_target<-data_for_model_single_target%>%dplyr::select(-hgnc_symbol)

# ----- multi target data
data_for_model_multi_target_data <- data_for_model_selected %>%
  group_by(drug_name) %>%
  filter(n_distinct(hgnc_symbol) > 1) %>%
  ungroup()

# ----- mean

#check for any duplicate values - just for extra safety
data_for_model_multi_target_data %>%
  group_by(drug_name) %>%
  summarise(n_phases = n_distinct(max_phase)) %>%
  filter(n_phases > 1)

#calculate mean
# the length should be similar to the number of multi target drugs after mean calculation
data_for_model_multi_target_mean <- data_for_model_multi_target_data %>%
  group_by(drug_name) %>%
  summarise(
    across(
      all_of(cols_to_aggregate),
      ~ {
        x <- suppressWarnings(as.numeric(.x))
        x <- x[!(is.na(x) | is.nan(x) | is.infinite(x))]
        if (length(x) == 0) NA_real_ else mean(x)
      }
    ),
    
    max_phase = max(max_phase, na.rm = TRUE),
    single_gene_target = dplyr::first(single_gene_target),
    
    has_mendelian_evidence = any(has_mendelian_evidence, na.rm = TRUE),
    has_cancer_biomarker_evidence = any(has_cancer_biomarker_evidence, na.rm = TRUE),
    has_cancer_driver_evidence = any(has_cancer_driver_evidence, na.rm = TRUE),
    
    .groups = "drop"
  )


#add single target data and multi target mean data together
data_for_model_combined <- bind_rows(data_for_model_single_target,data_for_model_multi_target_mean)

#Change max phase to marketed
data_for_model_combined <- data_for_model_combined %>%mutate(Marketed = max_phase == "Marketed")
data_for_model_combined <-data_for_model_combined %>%dplyr::select(-max_phase)

#save this as a tsv for the model
readr::write_tsv(data_for_model_combined,"data_for_model_combined.tsv")


#*******************GATHER NEEDED DATA TO PLOT**********************************

# ----- Prepare DF with just max ratio for each drug----------------------------


cols_numeric <- c("tissue_ratio", "cell_ratio", "cell_in_tissue_ratio","max_phase")

all_drug_data_drug_max <- full_detail_drug_database %>%
  group_by(drug_name) %>%
  summarise(
    across(
      all_of(cols_numeric),
      ~ {
        x <- .x[!(is.na(.x) | is.nan(.x) | is.infinite(.x))]
        if (length(x) == 0) NA_real_ else max(x)
      }
    ),
    max_phase = {
      x <- max_phase[!is.na(max_phase)]
      if (length(x) == 0) {
        # return NA with same factor structure
        factor(NA, levels = levels(max_phase), ordered = is.ordered(max_phase))
      } else {
        max(x)
      }
    },
    .groups = "drop"
  )



# ----- Prepare DF with just mean ratio for each drug---------------------------
cols_to_aggregate <- c("tissue_ratio", "cell_ratio", "cell_in_tissue_ratio")

all_drug_data_drug_mean <- full_detail_drug_database %>%
  group_by(drug_name) %>%
  summarise(
    
    # ✅ Numeric columns
    across(
      all_of(cols_to_aggregate),
      ~ {
        x <- suppressWarnings(as.numeric(.x))
        x <- x[!(is.na(x) | is.nan(x) | is.infinite(x))]
        if (length(x) == 0) NA_real_ else mean(x)
      }
    ),
    
    # ✅ Robust max_phase handling
    max_phase = {
      # PRIORITY: withdrawn drugs
      if (any(withdrawn_flag == 1, na.rm = TRUE)) {
        "Withdrawn"
      } else {
        x_num <- suppressWarnings(as.numeric(max_phase))
        x_num <- x_num[!is.na(x_num)]
        
        if (length(x_num) == 0) {
          NA_character_
        } else {
          as.character(max(x_num))
        }
      }
    },
    
    .groups = "drop"
  )

#*********************Data selection********************************************

# ----- Get drugs that only affect one gene-------------------------------------
single_target_data <- full_detail_drug_database %>%
  group_by(drug_name) %>%
  filter(n_distinct(hgnc_symbol) == 1) %>%
  ungroup()

#check for more duplicate drug rows
paste("checking for any left dupicate data")
single_target_data %>%
  group_by(drug_name) %>%
  filter(n() > 1) %>%
  arrange(drug_name)

# ----- Get Drugs targeting more genes------------------------------------------

# ----- just all data
multi_target_data <- full_detail_drug_database %>%
  group_by(drug_name) %>%
  filter(n_distinct(hgnc_symbol) > 1) %>%
  ungroup()

# ----- mean

#check for any duplicate values
multi_target_data %>%
  group_by(drug_name) %>%
  summarise(n_phases = n_distinct(max_phase)) %>%
  filter(n_phases > 1)

#calculate mean
multi_target_data_mean <- multi_target_data %>%
  group_by(drug_name) %>%
  summarise(
    across(
      all_of(cols_to_aggregate),
      ~ {
        x <- suppressWarnings(as.numeric(.x))
        x <- x[!(is.na(x) | is.nan(x) | is.infinite(x))]
        if (length(x) == 0) NA_real_ else mean(x)
      }
    ),
    
    max_phase = max(max_phase, na.rm = TRUE),
    
    .groups = "drop"
  )



# -----max value only for multi target drugs
multi_target_data_only_in_max <- all_drug_data_drug_max %>%
  anti_join(
    single_target_data,
    by = "drug_name"
  )

#-------------------Get Drugs With Mendelian evidence---------------------------
#mendelian- considering any drug with a mendelian gene mendelian
mendalian_target_data <- full_detail_drug_database %>%
  filter(has_drug==TRUE & has_mendelian_evidence==TRUE)
mendalian_target_drug_list<-unique(mendalian_target_data$drug_name)

mendalian_single_target_data<- single_target_data %>%
  filter(trimws(drug_name) %in% trimws(mendalian_target_drug_list))

mean_mendalian_multi_target_data<- multi_target_data_mean %>%
  filter(trimws(drug_name) %in% trimws(mendalian_target_drug_list))

#non-mendalian

non_mendalian_single_target_data <- single_target_data %>%
  filter(!trimws(drug_name) %in% trimws(mendalian_target_drug_list))

mean_non_mendalian_multi_target_data<- multi_target_data_mean %>%
  filter(!trimws(drug_name) %in% trimws(mendalian_target_drug_list))


#-------------------Get Drugs With Cancer BioMarker evidence--------------------
#cancer biomarker- considering any drug with a cancer biomarker gene

CBM_target_data <- full_detail_drug_database %>%
  filter(has_drug==TRUE & has_cancer_biomarker_evidence==TRUE)
CBM_target_drug_list<-unique(CBM_target_data$drug_name)

CBM_single_target_data<- single_target_data %>%
  filter(trimws(drug_name) %in% trimws(CBM_target_drug_list))

mean_CBM_multi_target_data<- multi_target_data_mean %>%
  filter(trimws(drug_name) %in% trimws(CBM_target_drug_list))

#non-CBM
non_CBM_single_target_data <- single_target_data %>%
  filter(!trimws(drug_name) %in% trimws(CBM_target_drug_list))

mean_non_CBM_multi_target_data<- multi_target_data_mean %>%
  filter(!trimws(drug_name) %in% trimws(CBM_target_drug_list))

#-------------------Get Drugs With Cancer Driver evidence--------------------
#cancer Driver- considering any drug with a cancer Driver gene

CDR_target_data <- full_detail_drug_database %>%
  filter(has_drug==TRUE & has_cancer_driver_evidence==TRUE)
CDR_target_drug_list<-unique(CDR_target_data$drug_name)

CDR_single_target_data<- single_target_data %>%
  filter(trimws(drug_name) %in% trimws(CDR_target_drug_list))

mean_CDR_multi_target_data<- multi_target_data_mean %>%
  filter(trimws(drug_name) %in% trimws(CDR_target_drug_list))

#non-CDR
non_CDR_single_target_data <- single_target_data %>%
  filter(!trimws(drug_name) %in% trimws(CDR_target_drug_list))

mean_non_CDR_multi_target_data<- multi_target_data_mean %>%
  filter(!trimws(drug_name) %in% trimws(CDR_target_drug_list))

cat("**********************SUMMARY*****************************")
paste("Out of",length(all_drug_data_drug_mean$drug_name),"total drugs with phase data")
paste(length(single_target_data$drug_name),"had single gene targets")
paste(length(multi_target_data_mean$drug_name),"had multiple target genes")
cat("******")
paste("From",length(single_target_data$drug_name),"drugs with single gene targets")
paste(length(mendalian_single_target_data$drug_name),"had mendelian evidence")
paste(length(non_mendalian_single_target_data$drug_name),"did  not have mendelian evidence")

paste("From",length(multi_target_data_mean$drug_name),"drugs with multiple target genes")
paste(length(mean_mendalian_multi_target_data$drug_name),"had mendelian evidence")
paste(length(mean_non_mendalian_multi_target_data$drug_name),"did not have mendelian evidence")

cat("******")
paste("From",length(single_target_data$drug_name),"drugs with single gene targets")
paste(length(CBM_single_target_data$drug_name),"had CBM evidence")
paste(length(non_CBM_single_target_data$drug_name),"did  not have CBM evidence")

paste("From",length(multi_target_data_mean$drug_name),"drugs with multiple target genes")
paste(length(mean_CBM_multi_target_data$drug_name),"had CBM evidence")
paste(length(mean_non_CBM_multi_target_data$drug_name),"did not have CBM evidence")

cat("******")
paste("From",length(single_target_data$drug_name),"drugs with single gene targets")
paste(length(CDR_single_target_data$drug_name),"had CDR evidence")
paste(length(non_CDR_single_target_data$drug_name),"did  not have CDR evidence")

paste("From",length(multi_target_data_mean$drug_name),"drugs with multiple target genes")
paste(length(mean_CDR_multi_target_data$drug_name),"had CDR evidence")
paste(length(mean_non_CDR_multi_target_data$drug_name),"did not have CDR evidence")

#*******************************************************************************
#**********************Ratio Calculations***************************************
#*******************************************************************************

#-----------------------All drug related data------------------------------------

# Apply function to calculate the threshold passes for all drugs- max ratio
for (ratio in ratios_to_use) {
    
  dataframe_name <- paste("max_all_drugs", ratio, sep = "_")
  label_name<-"max_all_drugs"
    
  assign(
    dataframe_name,
    calculate_gene_percent(
      data = all_drug_data_drug_max,
      gene_col = drug_name,
      ratio_col = !!sym(ratio),
      thresholds = thresholds,
      phase_column = phase_column,
      label = label_name
    )
  )
}
  
# Apply function to calculate the threshold passes for all drugs- MEAN
for (ratio in ratios_to_use) {
    
  dataframe_name <- paste("mean_all_drugs", ratio, sep = "_")
  label_name<-"mean_all_drugs"
    
  assign(
    dataframe_name,
    calculate_gene_percent(
      data = all_drug_data_drug_mean,
      gene_col = drug_name,
      ratio_col = !!sym(ratio),
      thresholds = thresholds,
      phase_column = phase_column,
      label = label_name
    )
  )
}

# Run the second function with phase data for all drugs -MAX
for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("max_all_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = all_drug_data_drug_max,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# Run the second function with phase data for all drugs -MEAN
for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_all_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = all_drug_data_drug_mean,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

#---------------------Only selected data----------------------------------------

  
# Run the second function with phase data for 
# -----drugs targeting one gene
for (ratio in ratios_to_use) {
    
  dataframe_name <- paste("single_target_drugs", ratio, sep = "_")
    
  assign(
     dataframe_name,
     calculate_gene_percentages(
       data        = single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}
  
# -----drugs targeting multiple genes -max
  
for (ratio in ratios_to_use) {
    
  dataframe_name <- paste("max_multi_target_drugs", ratio, sep = "_")
    
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = multi_target_data_only_in_max,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting multiple genes -mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = multi_target_data_mean,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Mendalian genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mendalian_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mendalian_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Mendalian genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_mendalian_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_mendalian_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting non-Mendalian genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("non_mendalian_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = non_mendalian_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting non-Mendalian genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_non_mendalian_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_non_mendalian_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting CBM genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("CBM_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = CBM_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting CBM genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_CBM_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_CBM_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Non CBM genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("non_CBM_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = non_CBM_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Non CBM genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_non_CBM_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_non_CBM_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}



# -----drugs targeting CDR genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("CDR_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = CDR_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting CDR genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_CDR_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_CDR_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Non CDR genes -single target data

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("non_CDR_single_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = non_CDR_single_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

# -----drugs targeting Non CDR genes -multi target data mean

for (ratio in ratios_to_use) {
  
  dataframe_name <- paste("mean_non_CDR_multi_target_drugs", ratio, sep = "_")
  
  assign(
    dataframe_name,
    calculate_gene_percentages(
      data        = mean_non_CDR_multi_target_data,
      gene_col    = drug_name,
      phase_col   = !!rlang::sym(phase_column),
      ratio_col   = !!rlang::sym(ratio),  
      thresholds  = thresholds
    )
  )
}

#--------------------combine all these datasets---------------------------------


# Get object names matching pattern
df_names <- ls(pattern = "(target_drugs|all_drugs)")

# Keep only data frames
df_names <- df_names[sapply(df_names, function(x) is.data.frame(get(x)))]


#Remove wrong data frames listed - if there is any
not_proper_raio_dataframes<-c("missing_in_new_data_after_z_ratio")
df_names<-df_names[!df_names %in% not_proper_raio_dataframes]

# ----- Print names and count
cat(yellow("Following is the list of all available datasets\n"))
print(df_names)
cat(green("<======SELET DATASET TYPES FROM HERE*********\n"))
cat("Number of dataframes:", length(df_names), "\n")
cat(yellow("but using following selected datasets as selected by x_levels_order\n"))



#select just selected datasets above
selected_df_names <- unlist(
  lapply(selected_datasets, function(prefix) {
    df_names[startsWith(df_names, prefix)]
  })
)
selected_df_names 

df_list <- mget(df_names)

# Combine into one dataframe
combined_df <- dplyr::bind_rows(df_list, .id = "source_df")

# Separate data info and ratio info into 2

combined_df_separated <- combined_df %>%
  separate(
    col = source_df,
    into = c("Gene_type", "Ratio_type"),
    sep = "(?<=drugs)_"
  )


#---------------Add all drug lines to selected datasets-------------------------

# Add all drugs datasets to it, so it can be used in all the datasets as baseline
all_drugs_keywords<-c("all_drugs","mean_all_drugs","max_all_drugs")
  
all_drugs_datasets<-unlist(
  lapply(all_drugs_keywords, function(prefix) {
    df_names[startsWith(df_names, prefix)]
  })
)
  
selected_df_names_and_baseline<-c(selected_df_names,all_drugs_datasets)
  
# Load into list
df_list <- mget(selected_df_names_and_baseline)
  
#convert phase into character
df_list <- lapply(df_list, function(df) {
  df$max_phase <- as.character(df$max_phase)
  df
})


# Duplicating all_genes rows for all drug related genes - max value for multi targets
combined_df_separated_with_all_genes_integrated <- combined_df_separated %>%
  bind_rows(
    combined_df_separated %>%
      filter(Gene_type == "max_all_drugs") %>%
      mutate(
        Gene_type = "max_multi_target_drugs",
        # Category  = "all_genes_for_oncology"  # optional: update this too if needed
      )
  )

# Duplicating mean_all_genes rows for all the other selected datasets
for (dataset in selected_datasets) {
  combined_df_separated_with_all_genes_integrated <- combined_df_separated_with_all_genes_integrated %>%
    bind_rows(
      combined_df_separated %>%
        filter(Gene_type == "mean_all_drugs") %>%
        mutate(
          Gene_type = dataset,
          # Category  = "all_genes_for_oncology"  # optional: update this too if needed
        )
    )
}

#*************************
# pass it to the final df

final_df <- combined_df_separated_with_all_genes_integrated%>%
  mutate(
    Gene_type = recode(
      Gene_type,
      "max_all_drugs" = "max_all_target_drugs",
      "mean_all_drugs"="mean_all_target_drugs"
    )
  )


# ------------------------- Plot data ------------------------------------------

#set max y according to the selected thresholds first
max_y<- max(final_df$percent_exceeding[final_df$threshold>=min(thresholds)])
max_y<-ceiling(max_y / 5) * 5

#override y max
if (y_max_method=="manual") {
  max_y<-y_max_limit
}

#max_y<-35

#copy final df to plot df
plotting_df<-final_df



#Order facets according to selection above
plotting_df[[plots_along_x_axis]] <- factor(
  plotting_df[[plots_along_x_axis]],
  levels = x_levels_order
)

plotting_df[[plots_along_y_axis]] <- factor(
  plotting_df[[plots_along_y_axis]],
  levels = y_levels_order
)

#Drop rows that are not used in the selected plots- Because they are given NA in previous step
plotting_df <- plotting_df %>%
  filter(!is.na(Gene_type))


gene_plot<-ggplot(plotting_df,
                  aes(x = threshold,
                      y = percent_exceeding,
                      color = !!rlang::sym(phase_column),
                      group = !!rlang::sym(phase_column))) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_continuous(limits = c(0,max_y)) +
  scale_x_continuous(limits = c(min(thresholds),max(thresholds))) +
  labs(
    title = paste(drug_plot_title,threshold_name,sep = "-"),
    x = x_axis_name,
    y = y_axis_name,
    color = "Max Clinical Phase"
  ) +
  theme_minimal(base_size = 13)+
  scale_color_manual(
    values = c(
      #      "All phases" = "lightblue",
      "max_all_drugs" = "purple",
      "mean_all_drugs" = "black",
      "1" = "pink",
      "2" = "orange",
      "3" = "gold",
      "4" = "forestgreen",
      "Withdrawn"="grey",
      "-1"="white", #genes without proper data are invisible
      #The following are only for old phase data
      "Target of marketed drug"="forestgreen",
      "Target of phase 1 drug"="pink",
      "Target of phase 2 drug"="orange",
      "Target of phase 3 drug"="gold",
      "Target of withdrawn drug"="grey",
      "all genes from paper"="black",
      "paper_all_gene_drugs"="black",
      "Marketed"="forestgreen",
      "Other"="orange"
    )
  )+
  facet_grid(get(plots_along_y_axis)~get(plots_along_x_axis))

# add number of genes in each point

gene_plot <- gene_plot +
  geom_text_repel(aes(label = n_exceeding), size = 3)



gene_plot

#************************ saving data*******************************************

#create subfolder
gene_subfolder_name <- "drugwise_comparison_plots"

if (!dir.exists(gene_subfolder_name)) {
  dir.create(gene_subfolder_name)
}

#save plot
plot_saving_name <- paste0(paste(na.omit(unique(final_df$Ratio_type)), collapse = "_"),".png")
plot_saving_name<-paste(gene_subfolder_name,"/max_val_",plot_saving_name,sep = "")

#calculating width and height based on the number of plots to keep it consistant and comparable
plot_height<-length(unique(plotting_df[[plots_along_y_axis]])) * one_plot_height
plot_width<-length(unique(plotting_df[[plots_along_x_axis]])) * one_plot_width


#save the plot
ggsave(plot_saving_name,gene_plot, width = plot_width, height = plot_height, dpi = 150)

# save with custom name and size
custom_save_name<-"drug_success_significant_looking_comparisons_zoomed_1_5"
custom_save_name<-paste("./",gene_subfolder_name,"/",custom_save_name,".png",sep = "")
ggsave(custom_save_name,gene_plot, width = plot_width, height = plot_height, dpi = 150,limitsize = FALSE)

```
