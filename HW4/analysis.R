# Patikrinam ir atsisun2iam visas reikalingas bibliotekas (jei neatsiųstos)


cran_pkgs <- c("BiocManager", "readr", "dplyr", "tidyr", 
               "ggplot2", "pheatmap", "msigdbr")

bioc_pkgs <- c("GEOquery", "SummarizedExperiment", "tximport", 
               "DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi", 
               "clusterProfiler", "enrichplot")

for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

# išmetam nereikalingą Bioconductor paketą ir sujungiam reikalingas bibliotekas
# cran ir Bioc

all_pkgs <- c(setdiff(cran_pkgs, "BiocManager"), bioc_pkgs)
invisible(lapply(all_pkgs, library, character.only = TRUE))
message("Visos reikalingos bibliotekos suinstaliuotos ir užkrautos!")


# Nuskaitom pateiktą duomenų failą, pateikti path čia jei būtų naudojami 
# kiti duomenys

counts <- read.delim("data/DEG_data_lung_V3.tsv", row.names = 1)
colnames(counts)
summary(counts)


# Atsisunčiame duomenų failą jei dar jo neturime is NCBI
meta_file <- "samples_metadata.csv"

if (!file.exists(meta_file)) {
  gse <- getGEO("GSE52778", GSEMatrix = TRUE)
  pheno <- as.data.frame(colData(gse[[1]]))
  
  # Sulygiuojame eilutes tiksliai pagal counts stulpelių tvarką
  idx <- match(colnames(counts), pheno$geo_accession)
  stopifnot(!any(is.na(idx)))
  
  # Sutrumpiname NCBI pavadinimus 
  treatment_map <- c(
    "Untreated"               = "Control",
    "Dexamethasone"           = "Dex",
    "Albuterol"               = "Alb",
    "Albuterol_Dexamethasone" = "Alb_Dex"
  )
  
  metadata <- data.frame(
    sample_id = as.character(pheno$geo_accession[idx]),
    donor     = as.character(pheno$cell.line.ch1[idx]),
    treatment = unname(treatment_map[as.character(pheno$treatment.ch1[idx])]),
    method    = "Provided",
    stringsAsFactors = FALSE
  )
  
  # Patikrinam ar sutampa mėginių eilės tvarka tarp counts ir metadata taip pat
  # ar neatsirado NA eilučių
  stopifnot(
    all(colnames(counts) == metadata$sample_id),
    !any(is.na(metadata$treatment))
  )
  
  write.csv(metadata, meta_file, row.names = FALSE)
} else {
  metadata <- read.csv(meta_file, stringsAsFactors = FALSE)
  stopifnot(all(colnames(counts) == metadata$sample_id))
}

print(metadata)

# nuskaitom tabuliacija atskirta failą į data frame lentelę
fc_raw <- read.delim(
  "hw3_data/quant/counts/gene_counts.txt",
  comment.char = "#",
  check.names = FALSE,
  stringsAsFactors = FALSE
)


# paima visas eilutes ir tik 7-10 stulpelius. Pirmi 6 stulpeliai yra
# GenID Chr, Statm, End, Strand, Length
fc_counts <- fc_raw[, 7:10]    
rownames(fc_counts) <- fc_raw$Geneid

# regex paieška ir pakeitimas, kad iš ilgo BAM kelio liktų tik SRR.....
# .* - bet kokie simboliai prieš SRR ir po skaičių
# (SRR[0-9]+) - pirmoji grupė vienas ir daugiua skaičių
# \\1 pakeičia visą eilutę su tuo kas yra pirmoje grupėje
colnames(fc_counts) <- sub(".*(SRR[0-9]+).*", "\\1", colnames(fc_counts))



fc_slim <- cbind(Geneid = fc_raw$Geneid, Length = fc_raw$Length, fc_counts)
write.table(fc_slim, "hw3_data/featureCounts_clean.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

