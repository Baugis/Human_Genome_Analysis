# ==============================================================================
# HW4: Žmogaus plaučių ląstelių (GSE52778) RNR-seq analizė
# ------------------------------------------------------------------------------
# Darbo struktūra (pagal HW_IV.pdf):
#   0 dalis – paketų įdiegimas, aplinkos nustatymai ir aplankų sukūrimas
#   1 dalis – 24 profilių integracija ir žvalgomoji metodų analizė
#   2 dalis – DESeq2 diferencialinė raiška (Control vs Dex, design = ~ treatment)
#   3 dalis – funkcinis praturtinimas (GO BP ORA + MSigDB Hallmark GSEA)
# ==============================================================================


# ==============================================================================
# 0 DALIS. BIBLIOTEKOS IR APLINKOS PARUOŠIMAS
# ==============================================================================

# set.seed() – užfiksuoja atsitiktinių skaičių generatoriaus pradinę reikšmę.
# Tai būtina reprodukuojamumui: GSEA naudoja permutacijas, o geom_jitter() –
# atsitiktinį taškų pastūmimą, todėl su 42 kaskart gauname identišką rezultatą.
set.seed(42)

# cran_pkgs – vektorius su CRAN saugyklos paketų pavadinimais:
#   BiocManager – įrankis Bioconductor paketams diegti
#   readr       – greitas tekstinių failų skaitymas (reikalingas ir tximport)
#   dplyr       – lentelių manipuliavimas (filter, arrange, bind_rows ir kt.)
#   ggplot2     – pagrindinė grafikų kūrimo biblioteka
#   pheatmap    – šilumos žemėlapių (heatmap) braižymas su klasterizavimu
#   msigdbr     – MSigDB genų rinkinių (pvz., Hallmark) atsisiuntimas į R
#   rentrez     – NCBI SRA/Entrez užklausos (SRR -> GSM susiejimui)
cran_pkgs <- c("BiocManager", "readr", "dplyr",
               "ggplot2", "pheatmap", "msigdbr", "rentrez")

# bioc_pkgs – vektorius su Bioconductor saugyklos bioinformatikos paketais:
#   GEOquery             – GEO duomenų ir metaduomenų atsisiuntimas (getGEO)
#   SummarizedExperiment – duomenų konteineriai ir funkcijos assay(), colData()
#   tximport             – Salmon transkriptų įverčių suvedimas į genų lygį
#   DESeq2               – normalizacija, VST transformacija ir DEG analizė
#   apeglm               – log2FoldChange sutraukimo (shrinkage) metodas
#   org.Hs.eg.db         – žmogaus genų anotacijų bazė (Ensembl/Entrez/SYMBOL)
#   AnnotationDbi        – funkcijos mapIds() ir select() anotacijų bazėms
#   clusterProfiler      – funkcinio praturtinimo įrankiai enrichGO() ir GSEA()
#   enrichplot           – grafikai praturtinimui (dotplot, emapplot, gseaplot2)
bioc_pkgs <- c("GEOquery", "SummarizedExperiment", "tximport",
               "DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi",
               "clusterProfiler", "enrichplot")

# for ciklas tikrina kiekvieną CRAN paketą:
#   requireNamespace(pkg, quietly = TRUE) – patikrina, ar paketas jau įdiegtas
#     (quietly = TRUE nutildo papildomus pranešimus; ! apverčia TRUE/FALSE).
#   install.packages(pkg) – įdiegia paketą iš CRAN, jei jo dar nėra.
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# Tas pats patikrinimas Bioconductor paketams:
#   BiocManager::install(pkg, update = FALSE, ask = FALSE) –
#     update = FALSE – neatnaujina jau esamų paketų (greičiau ir saugiau);
#     ask = FALSE    – neklausia vartotojo patvirtinimo konsolėje.
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

# setdiff(cran_pkgs, "BiocManager") – išmeta BiocManager 
# c(..., bioc_pkgs) – sujungia CRAN ir Bioconductor paketų sąrašus į vieną.
all_pkgs <- c(setdiff(cran_pkgs, "BiocManager"), bioc_pkgs)

# lapply(all_pkgs, library, character.only = TRUE) – kiekvienam sąrašo tekstui
#   pritaiko library(), t. y. užkrauna paketą į aktyvią sesiją.
#   character.only = TRUE būtinas, nes pkg yra kintamasis su tekstu, ne simbolis.
#   invisible(...) – neleidžia išvesti ilgo užkrautų paketų sąrašo į konsolę.
invisible(lapply(all_pkgs, library, character.only = TRUE))

# message(...) – išveda informacinį pranešimą į konsolę.
message("Visos reikalingos bibliotekos suinstaliuotos ir užkrautos!")

# dir.create(...) – sukuria aplankus išsaugojamiems grafikams ir lentelėms.
#   showWarnings = FALSE – nerodo įspėjimo, jei aplankas jau egzistuoja.
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)


# ==============================================================================
# 1 DALIS. DUOMENŲ INTEGRACIJA IR ŽVALGOMOJI ANALIZĖ (24 PROFILIAI)
# ==============================================================================

# --- 1.1. Pateiktos matricos ir GSE52778 metaduomenų nuskaitymas ---

# counts – data.frame su pateikta 16 mėginių genų raiškos matrica.
#   read.delim(...) – skaito tabuliacija (\t) atskirtą failą.
#   row.names = 1   – 1-ąjį stulpelį (Entrez ID) paverčia eilučių pavadinimais.
counts <- read.delim("data/DEG_data_lung_V3.tsv", row.names = 1)

# meta_file – kelias į vietinį metaduomenų failą
meta_file <- "samples_metadata.csv"

# if (!file.exists(meta_file)) – jei failo dar nėra, parsisiunčiame iš NCBI GEO;
# jei jau yra, tiesiog nuskaitome iš disko.
if (!file.exists(meta_file)) {
  # getGEO(...) – parsisiunčia GSE52778 eksperimento aprašą iš NCBI GEO.
  #   GSEMatrix = TRUE – grąžina patogų ExpressionSet objektų sąrašą.
  gse <- getGEO("GSE52778", GSEMatrix = TRUE)
  
  # colData(gse[[1]]) – paima 1-ojo rinkinio mėginių savybių lentelę.
  # as.data.frame(...) – paverčia ją į įprastą R data.frame.
  pheno <- as.data.frame(colData(gse[[1]]))
  
  # match(a, b) – kiekvienam counts stulpelio pavadinimui (GSM...) randa jo
  #   eilutės indeksą pheno$geo_accession vektoriuje.
  idx <- match(colnames(counts), pheno$geo_accession)
  
  # stopifnot(...) – apsauginė patikra; sustabdo skriptą su klaida, jei bent
  #   vienas GSM nerastas (any(is.na(idx)) būtų TRUE).
  stopifnot(!any(is.na(idx)))
  
  # treatment_map – vardinis vektorius (žodynas) ilgiems NCBI pavadinimams
  #   sutrumpinti į patogias etiketes.
  treatment_map <- c(
    "Untreated"               = "Control",
    "Dexamethasone"           = "Dex",
    "Albuterol"               = "Alb",
    "Albuterol_Dexamethasone" = "Alb_Dex"
  )
  
  # metadata – tvarkinga 16 mėginių aprašymo lentelė:
  #   as.character(...) – užtikrina tekstinį tipą (ne factor);
  #   unname(...)       – nuima žodyno senus pavadinimus nuo gautų reikšmių;
  #   stringsAsFactors = FALSE – palieka tekstinius stulpelius kaip tekstą.
  metadata <- data.frame(
    sample_id        = as.character(pheno$geo_accession[idx]),
    donor            = as.character(pheno$cell.line.ch1[idx]),
    treatment        = unname(treatment_map[as.character(pheno$treatment.ch1[idx])]),
    method           = "Provided",
    stringsAsFactors = FALSE
  )
  
  # Patikriname, kad stulpelių ir eilučių tvarka tiksliai sutaptų, o treatment
  # neturėtų NA (tuščių) reikšmių.
  stopifnot(
    all(colnames(counts) == metadata$sample_id),
    !any(is.na(metadata$treatment))
  )
  
  # write.csv(...) – išsaugo metaduomenis CSV formatu.
  #   row.names = FALSE – nerašo nereikalingo eilučių numerių stulpelio (1..16).
  write.csv(metadata, meta_file, row.names = FALSE)
} else {
  # read.csv(...) – nuskaito anksčiau išsaugotą metadata failą iš disko.
  metadata <- read.csv(meta_file, stringsAsFactors = FALSE)
  stopifnot(all(colnames(counts) == metadata$sample_id))
}


# --- 1.2. HW3 rezultatų nuskaitymas: featureCounts ir Salmon (tximport) ---

# srrs – vektorius su 4 HW3 užduoties SRA mėginių kodais
srrs <- c("SRR1039512", "SRR1039514", "SRR1039517", "SRR1039520")

# fc_slim – kompaktiška featureCounts lentelė (be milžiniškų Chr/Start/End
#   egzonų koordinačių stulpelių, dėl kurių originalus gene_counts.txt užėmė
#   128 MB ir netilpo į GitHub 100 MB failo ribą).
#   row.names = 1       – Geneid (versijuotas Ensembl ID) tampa eilučių vardais.
#   check.names = FALSE – draudžia R savavališkai keisti stulpelių pavadinimus.
fc_slim <- read.delim(
  "hw3_data/featureCounts_clean.tsv",
  row.names        = 1,
  check.names      = FALSE,
  stringsAsFactors = FALSE
)

# Atrenkame tik 4 SRR skaitymų stulpelius (išmetame Length stulpelį).
fc_counts <- fc_slim[, srrs]

# file.path(...) – tvarkingai suklijuoja katalogų kelius su "/" skirtuku
#   kiekvienam srrs elementui: "hw3_data/quant/salmon/SRR.../quant.sf".
salmon_files <- file.path("hw3_data/quant/salmon", srrs, "quant.sf")

# names(...) – priskiria SRR kodus failų keliams; pagal šiuos pavadinimus
#   tximport() automatiškai pavadins sukurtos matricos stulpelius.
names(salmon_files) <- srrs

# Patikriname, ar visi 4 quant.sf failai tikrai egzistuoja diske.
stopifnot(all(file.exists(salmon_files)))

# tx2gene – susiejimo lentelė (1-as stulpelis: ENST transkriptas, 2-as: ENSG genas),
#   reikalinga Salmon transkriptų įverčiams suvesti į genų lygį.
tx2gene <- read.delim("hw3_data/tx2gene.tsv", stringsAsFactors = FALSE)

# tximport(...) – agreguoja Salmon transkriptų įverčius iki genų lygio:
#   files               – vardinis vektorius kelių į quant.sf failus;
#   type = "salmon"     – nurodo formatą (ieško Name, Length, TPM, NumReads);
#   tx2gene = tx2gene   – transkripto -> geno susiejimo lentelė;
#   countsFromAbundance = "no" – grąžina originalią NumReads sumą genui (ne
#     perskaičiuotą iš TPM), kad reikšmės būtų tiesiogiai palyginamos su raw
#     featureCounts ir pateiktos matricos skaitymų kiekiais.
txi <- tximport(
  files               = salmon_files,
  type                = "salmon",
  tx2gene             = tx2gene,
  countsFromAbundance = "no"
)

# round(txi$counts) – Salmon dėl tikimybinio fragmentų paskirstymo grąžina
#   trupmeninius skaičius; suapvaliname iki sveikųjų (DESeq2 reikalavimas).
salmon_counts <- round(txi$counts)


# --- 1.3. Genų ID suvienodinimas: Ensembl (GENCODE v50) -> Entrez ---

# clean_ensembl – pagalbinė funkcija, kuri nuima Ensembl versiją ir _PAR_Y
#   priesagą (pvz., "ENSG00000182378.15_PAR_Y" -> "ENSG00000182378"), nes
#   org.Hs.eg.db saugo tik bazinius ID be taško ir versijos.
#   sub(pattern, replacement, x) – regex pakeitimas:
#     "\\." – tikras taškas (dvigubas \\, kad R perduotų \. regex varikliui);
#     ".*$" – bet kokie simboliai nuo taško iki eilutės pabaigos;
#     ""    – pakeičiame į tuščią tekstą (t. y. ištriname).
clean_ensembl <- function(ids) {
  sub("\\..*$", "", ids)
}

# rowsum(mat, group) – sujungia eilutes, kurių bazinis Ensembl ID po versijos
#   nuėmimo sutapo (pvz., X ir _PAR_Y kopijas), ir SUSUMUOJA jų skaitymus.
# as.matrix(...) – užtikrina, kad abu objektai būtų skaičių matricos.
fc_mat <- rowsum(
  as.matrix(fc_counts[, srrs]),
  group = clean_ensembl(rownames(fc_counts))
)
salmon_mat <- rowsum(
  as.matrix(salmon_counts[, srrs]),
  group = clean_ensembl(rownames(salmon_counts))
)

# cat(...) – atspausdina suformatuotą tekstą į konsolę; nrow() – eilučių skaičius;
# intersect(a, b) – randa bendrus elementus; length() – suskaičiuoja jų kiekį.
cat("Unikalių Ensembl ID: featureCounts =", nrow(fc_mat),
    "| Salmon =", nrow(salmon_mat),
    "| Bendri =", length(intersect(rownames(fc_mat), rownames(salmon_mat))), "\n")

# union(a, b) – surenka visus unikalius Ensembl ID iš abiejų matricų.
all_ens <- union(rownames(fc_mat), rownames(salmon_mat))

# AnnotationDbi::mapIds(...) – konvertuoja Ensembl ID į NCBI Entrez ID:
#   x         = org.Hs.eg.db – žmogaus anotacijų duomenų bazė;
#   keys      = all_ens      – vektorius ID, kuriuos norime išversti;
#   column    = "ENTREZID"   – kokių naujų ID norime;
#   keytype   = "ENSEMBL"    – kokio tipo yra įvesties ID (keys);
#   multiVals = "first"      – jei 1 Ensembl rodo į kelis Entrez, imame pirmą
#                              (taip išvengiame skaitymų dubliavimo).
ens_to_entrez <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys      = all_ens,
  column    = "ENTREZID",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

cat("Ensembl ID be Entrez atitikmens (NA):", sum(is.na(ens_to_entrez)),
    "iš", length(all_ens), "\n")

# map_to_entrez – pagalbinė funkcija matricai perindeksuoti į Entrez ID:
#   mapping[rownames(mat)] – kiekvienai eilutei randa atitinkamą Entrez ID;
#   unname(...)            – nuima senuosius ENSG pavadinimus;
#   keep <- !is.na(entrez) – loginis filtras (atmetame ID be Entrez atitikmens);
#   drop = FALSE           – neleidžia matricai virsti vektoriumi;
#   rowsum(..., group)     – susumuoja atvejus, kai keli ENSG dalijasi 1 Entrez.
map_to_entrez <- function(mat, mapping) {
  entrez <- unname(mapping[rownames(mat)])
  keep   <- !is.na(entrez)
  rowsum(mat[keep, , drop = FALSE], group = entrez[keep])
}

fc_entrez     <- map_to_entrez(fc_mat, ens_to_entrez)
salmon_entrez <- map_to_entrez(salmon_mat, ens_to_entrez)

cat("Unikalių Entrez ID: Provided =", nrow(counts),
    "| featureCounts =", nrow(fc_entrez),
    "| Salmon =", nrow(salmon_entrez), "\n")

# Patikriname, kokia procentinė skaitymų dalis išliko perėjus į Entrez ID.
# colSums(mat) – susumuoja kiekvieno mėginio (stulpelio) skaitymus.
cat("Išlikusių skaitymų (%) featureCounts:\n")
print(round(100 * colSums(fc_entrez) / colSums(fc_mat), 2))
cat("Išlikusių skaitymų (%) Salmon:\n")
print(round(100 * colSums(salmon_entrez) / colSums(salmon_mat), 2))


# --- 1.4. SRR -> GSM susiejimas ir 24 profilių matricos sujungimas ---

# srr_file – vietinis kešo failas su SRR ir GSM kodų susiejimo lentele.
srr_file <- "srr_gsm_map.csv"

if (!file.exists(srr_file)) {
  # paste(srrs, collapse = " OR ") – sujungia į "SRR1 OR SRR2 OR ...".
  # rentrez::entrez_search(...) – ieško įrašų NCBI "sra" duomenų bazėje.
  search_res <- rentrez::entrez_search(db = "sra", term = paste(srrs, collapse = " OR "))
  
  # rentrez::entrez_fetch(...) – atsisiunčia rastų įrašų lentelę CSV tekstu:
  #   rettype = "runinfo" – SRA techninės metrikos ir GSM susiejimo tipas;
  #   retmode = "text"    – grąžina paprastą tekstą, kurį skaito read.csv(text=).
  runinfo_csv <- rentrez::entrez_fetch(
    db      = "sra",
    id      = search_res$ids,
    rettype = "runinfo",
    retmode = "text"
  )
  sra_map <- read.csv(text = runinfo_csv, stringsAsFactors = FALSE)
  # Pasiliekame tik reikiamus stulpelius ir išsaugome į diską.
  sra_map <- sra_map[, c("Run", "Experiment", "SampleName", "LibraryLayout")]
  write.csv(sra_map, srr_file, row.names = FALSE)
} else {
  sra_map <- read.csv(srr_file, stringsAsFactors = FALSE)
}

# Perrikiuojame sra_map eilutes tiksliai pagal srrs vektoriaus tvarką.
sra_map <- sra_map[match(srrs, sra_map$Run), ]
stopifnot(!any(is.na(sra_map$SampleName)))

# Reduce(intersect, list(...)) – intersect() priima tik 2 vektorius, o Reduce()
#   pritaiko ją iš eilės visiems 3 sąrašo elementams. Lieka tik bendri Entrez ID.
common_genes <- Reduce(intersect, list(
  rownames(counts),
  rownames(fc_entrez),
  rownames(salmon_entrez)
))
cat("Bendrų Entrez genų visuose 3 šaltiniuose:", length(common_genes), "\n")

# Išlygiuojame visų 3 matricų eilučių (common_genes) ir stulpelių tvarką.
mat_prov   <- as.matrix(counts[common_genes, metadata$sample_id])
mat_fc     <- fc_entrez[common_genes, srrs]
mat_salmon <- salmon_entrez[common_genes, srrs]

# paste0(...) – suklijuoja tekstą be tarpų, pridėdama metodo priesagą, nes tie
#   patys 4 GSM dabar pasikartos 3 kartus ir stulpelių vardai turi būti unikalūs.
colnames(mat_prov)   <- paste0(metadata$sample_id, "_Provided")
colnames(mat_fc)     <- paste0(sra_map$SampleName, "_featureCounts")
colnames(mat_salmon) <- paste0(sra_map$SampleName, "_Salmon")

# cbind(...) – suklijuoja 16 + 4 + 4 stulpelius į vieną bendrą 24 profilių matricą.
counts_24 <- cbind(mat_prov, mat_fc, mat_salmon)

# make_hw3_meta – funkcija HW3 4 mėginių metadata lentelės daliai sukurti:
#   method_name – metodo pavadinimas ("featureCounts" arba "Salmon").
make_hw3_meta <- function(method_name) {
  m_idx <- match(sra_map$SampleName, metadata$sample_id)
  stopifnot(!any(is.na(m_idx)))
  data.frame(
    sample_id        = paste0(sra_map$SampleName, "_", method_name),
    geo_id           = sra_map$SampleName,
    srr_id           = sra_map$Run,
    donor            = metadata$donor[m_idx],
    treatment        = metadata$treatment[m_idx],
    method           = method_name,
    stringsAsFactors = FALSE
  )
}

# meta_prov – 16 pateiktų mėginių dalis; NA_character_ = tekstinio tipo NA.
meta_prov <- data.frame(
  sample_id        = paste0(metadata$sample_id, "_Provided"),
  geo_id           = metadata$sample_id,
  srr_id           = NA_character_,
  donor            = metadata$donor,
  treatment        = metadata$treatment,
  method           = "Provided",
  stringsAsFactors = FALSE
)

# rbind(...) – suklijuoja tris metadata lenteles vieną po kitos (eilės tvarka
#   tiksliai atitinka counts_24 stulpelių tvarką).
metadata_24 <- rbind(
  meta_prov,
  make_hw3_meta("featureCounts"),
  make_hw3_meta("Salmon")
)

# Patikriname, kad tikrai turime 24 profilius ir visi ID sutampa ta pačia tvarka.
stopifnot(
  ncol(counts_24) == 24,
  nrow(metadata_24) == 24,
  all(colnames(counts_24) == metadata_24$sample_id)
)

# Išsaugome integruotus failus (col.names = NA įrašo tuščią langelį virš row.names
# stulpelio, kad kiti įrankiai nenustumtų antraščių per vieną poziciją į kairę).
write.table(counts_24, "counts_24.tsv", sep = "\t", quote = FALSE, col.names = NA)
write.csv(metadata_24, "metadata_24.csv", row.names = FALSE)


# --- 1.5. Metodų palyginimo metrikos (bibliotekų dydžiai ir išreikšti genai) ---

# metrics_24 – lentelė kiekvienam iš 24 profilių su trimis bazinėmis metrikomis:
#   library_size   – bendras skaitymų skaičius (colSums) 27 918 bendruose genuose;
#   expressed_ge10 – kiek genų turi bent 10 neapdorotų skaitymų (colSums loginei matricai);
#   zero_genes     – kiek genų turi lygiai 0 skaitymų.
metrics_24 <- data.frame(
  sample_id      = metadata_24$sample_id,
  geo_id         = metadata_24$geo_id,
  method         = metadata_24$method,
  library_size   = colSums(counts_24),
  expressed_ge10 = colSums(counts_24 >= 10),
  zero_genes     = colSums(counts_24 == 0),
  row.names      = NULL,
  stringsAsFactors = FALSE
)
write.csv(metrics_24, "results/part1_library_and_expressed_metrics.csv", row.names = FALSE)

# shared_gsms – 4 bendri GSM mėginiai, kuriuos turime visuose 3 metoduose.
shared_gsms <- sra_map$SampleName

# Atrenkame tik tuos 4 mėginius (12 eilučių) ir sutvarkome method factor tvarką.
metrics_shared <- dplyr::filter(metrics_24, geo_id %in% shared_gsms)
metrics_shared$method <- factor(metrics_shared$method,
                                levels = c("Provided", "featureCounts", "Salmon"))
cat("\n--- 1 dalis: bibliotekų dydžiai ir išreikšti genai (4 bendri GSM) ---\n")
print(metrics_shared)

# p_lib_24 – stulpelinis grafikas bibliotekų dydžiams palyginti (parodo SRR1039520 gylį):
#   aes(x, y, fill) – priskiria ašis ir stulpelių spalvą pagal metodą;
#   geom_col(position = "dodge") – stato 3 metodų stulpelius šalia vienas kito;
#   labs(...)       – antraštė, ašių pavadinimai ir legendos vardas;
#   theme_bw(...)   – švari balta tema su tinkleliu; base_size – bazinis šrifto dydis.
p_lib_24 <- ggplot(metrics_shared, aes(x = geo_id, y = library_size / 1e6, fill = method)) +
  geom_col(position = "dodge", width = 0.72) +
  labs(
    title = "Bibliotekų dydžiai 4 bendruose GSM mėginiuose (27 918 bendrų genų)",
    x     = "GEO mėginys (GSM)",
    y     = "Bendras skaitymų skaičius (mln.)",
    fill  = "Metodas"
  ) +
  theme_bw(base_size = 12)

print(p_lib_24)
# ggsave(...) – išsaugo ggplot grafiką į PNG failą (coliais, 300 dpi kokybė).
ggsave("figures/part1_library_sizes.png", p_lib_24, width = 8.5, height = 5, dpi = 300)


# --- 1.6. 24 profilių normalizacija (VST), PCA ir koreliacijų heatmap ---

# factor(..., levels = ...) – paverčia tekstą kategoriniu kintamuoju ir nustato
#   norimą lygių tvarką legendose bei grafikuose.
metadata_24$donor     <- factor(metadata_24$donor)
metadata_24$treatment <- factor(metadata_24$treatment,
                                levels = c("Control", "Alb", "Dex", "Alb_Dex"))
metadata_24$method    <- factor(metadata_24$method,
                                levels = c("Provided", "featureCounts", "Salmon"))

# DESeqDataSetFromMatrix() reikalauja sveikųjų skaičių (integer) matricos.
# stopifnot() patikrina, ar nėra trupmenų; storage.mode() pakeičia tipą iš double į integer.
stopifnot(all(counts_24 == round(counts_24)))
counts_24_int <- counts_24
storage.mode(counts_24_int) <- "integer"

# dds_24 – DESeq2 objektas tik normalizacijai ir žvalgomajai analizei.
#   design = ~ 1 – nurodo, kad čia neatliekame diferencialinės raiškos testavimo
#     (nes 24 profiliuose yra techniniai tų pačių 4 mėginių pakartojimai).
dds_24 <- DESeqDataSetFromMatrix(
  countData = counts_24_int,
  colData   = metadata_24,
  design    = ~ 1
)

# keep_24 – loginis vektorius: paliekame tik genus, turinčius ≥ 10 skaitymų bent
#   4 iš 24 profilių (pašaliname tylius / triukšmingus genus prieš VST ir koreliacijas).
keep_24 <- rowSums(DESeq2::counts(dds_24) >= 10) >= 4
cat("Genų po filtravimo (>=10 skaitymų bent 4 profiliuose):",
    sum(keep_24), "iš", nrow(dds_24), "\n")
dds_24_filt <- dds_24[keep_24, ]

# vst(dds, blind = TRUE) – dispersijos stabilizavimo transformacija (Variance
#   Stabilizing Transformation): kartu normalizuoja pagal bibliotekų dydį ir
#   suvienodina dispersiją tarp silpnai bei stipriai išreikštų genų.
#   blind = TRUE – transformacija visiškai neatsižvelgia į jokių grupių etiketes.
vsd_24 <- vst(dds_24_filt, blind = TRUE)

# plotPCA(...) – pagal nutylėjimą paima 500 kintamiausių genų ir apskaičiuoja PC1, PC2.
#   intgroup         – kuriuos colData stulpelius prijungti prie rezultatų lentelės;
#   returnData = TRUE – grąžina data.frame vietoj gatavo paveikslėlio.
pca_data <- plotPCA(
  vsd_24,
  intgroup   = c("geo_id", "donor", "treatment", "method"),
  returnData = TRUE
)

# attr(pca_data, "percentVar") – ištraukia paslėptą atributą su PC1/PC2 paaiškintos
#   dispersijos dalimi (pvz., 0.648 -> 64.8%).
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)

# pca_pairs – tik 4 bendrų GSM taškai (po 3 metodus), kad galėtume sujungti linijomis.
pca_pairs <- dplyr::filter(pca_data, geo_id %in% shared_gsms)

# p_pca_24 – PCA grafikas:
#   geom_line(..., inherit.aes = FALSE) – piešia pilkas linijas tik tarp to paties
#     geo_id trijų metodų, nepaveldėdamas spalvos/formos iš pagrindinio aes();
#   geom_point(size, alpha) – taškų dydis ir permatomumas;
#   geom_text(vjust = -1.1) – pakelia gydymo etiketę šiek tiek virš taško.
p_pca_24 <- ggplot(pca_data, aes(x = PC1, y = PC2, color = donor, shape = method)) +
  geom_line(data = pca_pairs, aes(x = PC1, y = PC2, group = geo_id),
            inherit.aes = FALSE, color = "grey60", linewidth = 0.5, alpha = 0.8) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_text(aes(label = treatment), vjust = -1.1, size = 2.5, show.legend = FALSE) +
  labs(
    title = "PCA: 16 pateiktų ir 8 HW3 profiliai (VST, 500 kintamiausių genų)",
    x     = paste0("PC1 (", percent_var[1], "%)"),
    y     = paste0("PC2 (", percent_var[2], "%)"),
    color = "Donoras",
    shape = "Metodas"
  ) +
  theme_bw(base_size = 12)

print(p_pca_24)
ggsave("figures/part1_pca_24.png", p_pca_24, width = 8.5, height = 5.5, dpi = 300)

# assay(vsd_24) – ištraukia įprastą skaičių matricą (genai × profiliai) iš vsd_24.
vsd_mat <- SummarizedExperiment::assay(vsd_24)

# cor(mat, method = "pearson") – suskaičiuoja Pearsono koreliaciją tarp kiekvienos
#   stulpelių poros (24 × 24 matrica per visus 16 208 filtruotus genus).
cor_mat <- cor(vsd_mat, method = "pearson")

# ann_col – spalvotos anotacijų juostelės heatmap viršui; pheatmap susieja jas
#   pagal rownames, todėl rownames privalo sutapti su cor_mat stulpelių vardais.
ann_col <- metadata_24[, c("donor", "treatment", "method")]
rownames(ann_col) <- metadata_24$sample_id

# pheatmap(...) – nubraižo koreliacijų šilumos žemėlapį su hierarchiniu klasteriavimu:
#   annotation_col = ann_col – prideda spalvotas juosteles virš stulpelių;
#   fontsize / _row / _col   – šriftų dydžiai;
#   border_color = NA        – išjungia tinklelio rėmelius aplink langelius.
ph_24 <- pheatmap(
  cor_mat,
  annotation_col = ann_col,
  main           = "Pearsono koreliacija tarp 24 profilių (VST, 16 208 genai)",
  fontsize       = 8,
  fontsize_row   = 7,
  fontsize_col   = 7,
  border_color   = NA
)
# ggsave() išsaugo pheatmap grafinį objektą ($gtable) į PNG.
ggsave("figures/part1_heatmap_24.png", plot = ph_24$gtable, width = 9.5, height = 8, dpi = 300)


# --- 1.7. Porinis metodų palyginimas ir labiausiai besiskiriantys genai ---

# estimateSizeFactors(...) – apskaičiuoja DESeq2 median-of-ratios mastelio
#   koeficientus (išlygina skirtingus bibliotekų gylius, pvz., SRR1039520).
dds_24_filt <- estimateSizeFactors(dds_24_filt)
cat("\n--- DESeq2 sizeFactors (24 profiliai) ---\n")
print(round(sizeFactors(dds_24_filt), 3))

# counts(..., normalized = TRUE) – padalina žalius skaičius iš sizeFactors.
norm_24 <- DESeq2::counts(dds_24_filt, normalized = TRUE)

# pairs_to_check – trijų metodų porų sąrašas palyginimui.
pairs_to_check <- list(
  c("Provided", "featureCounts"),
  c("Provided", "Salmon"),
  c("featureCounts", "Salmon")
)

# comp_rows – tuščias sąrašas, į kurį cikle rinksime po 1 rezultatų eilutę.
comp_rows <- list()

for (g in shared_gsms) {
  for (pr in pairs_to_check) {
    m1 <- pr[1]
    m2 <- pr[2]
    s1 <- paste0(g, "_", m1)
    s2 <- paste0(g, "_", m2)
    
    # Logaritmuojame su +1 pseudoskaičiumi (kad 0 nevirstų -Inf).
    # Skirtumas y - x yra log2 kartotinumas; |y - x| > 1 reiškia > 2× skirtumą.
    x <- log2(norm_24[, s1] + 1)
    y <- log2(norm_24[, s2] + 1)
    diff_log2 <- y - x
    
    # Pridedame naują eilutę į sąrašo galą (length + 1).
    # mean(abs(diff_log2) > 1) – loginiam vektoriui mean() duoda TRUE dalį (0..1).
    comp_rows[[length(comp_rows) + 1]] <- data.frame(
      geo_id           = g,
      comparison       = paste(m1, "vs", m2),
      pearson_vst      = round(cor(vsd_mat[, s1], vsd_mat[, s2], method = "pearson"), 4),
      spearman_vst     = round(cor(vsd_mat[, s1], vsd_mat[, s2], method = "spearman"), 4),
      median_abs_lfc   = round(median(abs(diff_log2)), 4),
      n_gt_2fold       = sum(abs(diff_log2) > 1),
      pct_gt_2fold     = round(100 * mean(abs(diff_log2) > 1), 2),
      stringsAsFactors = FALSE
    )
  }
}

# dplyr::bind_rows(...) – suklijuoja sąrašo lenteles į vieną data.frame.
comp_table <- dplyr::bind_rows(comp_rows)
write.csv(comp_table, "results/part1_pairwise_comparison.csv", row.names = FALSE)
cat("\n--- Porinis metodų palyginimas (4 bendri GSM) ---\n")
print(comp_table)

# rowMeans(...) – vidutinė normalizuota geno raiška per 4 bendruosius GSM kiekvienam metodui.
m_prov   <- rowMeans(norm_24[, paste0(shared_gsms, "_Provided")])
m_fc     <- rowMeans(norm_24[, paste0(shared_gsms, "_featureCounts")])
m_salmon <- rowMeans(norm_24[, paste0(shared_gsms, "_Salmon")])

# diff_df – lentelė kiekvienam filtruotam genui su poriniais log2 santykiais.
diff_df <- data.frame(
  entrez_id        = names(m_prov),
  mean_Provided    = m_prov,
  mean_FC          = m_fc,
  mean_Salmon      = m_salmon,
  lfc_FC_vs_Prov   = log2((m_fc + 1) / (m_prov + 1)),
  lfc_Sal_vs_Prov  = log2((m_salmon + 1) / (m_prov + 1)),
  lfc_Sal_vs_FC    = log2((m_salmon + 1) / (m_fc + 1)),
  stringsAsFactors = FALSE
)

# Pridedame žmogui suprantamus genų simbolius ir pilnus pavadinimus iš org.Hs.eg.db.
diff_df$symbol <- AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = diff_df$entrez_id,
  column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"
)
diff_df$genename <- AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = diff_df$entrez_id,
  column = "GENENAME", keytype = "ENTREZID", multiVals = "first"
)

# pmax(...) – elementas po elemento paima didžiausią reikšmę tarp 3 stulpelių.
diff_df$max_mean    <- pmax(diff_df$mean_Provided, diff_df$mean_FC, diff_df$mean_Salmon)
diff_df$max_abs_lfc <- pmax(
  abs(diff_df$lfc_FC_vs_Prov),
  abs(diff_df$lfc_Sal_vs_Prov),
  abs(diff_df$lfc_Sal_vs_FC)
)

# Atrenkame Top 20 didžiausius skirtumus turinčių gerai išreikštų genų (max_mean > 500).
# %>% (pipe) perduoda kairės rezultatą kaip 1-ąjį argumentą dešinės funkcijai.
top_diff <- diff_df %>%
  dplyr::filter(max_mean > 500) %>%
  dplyr::arrange(dplyr::desc(max_abs_lfc)) %>%
  head(20)

write.csv(top_diff, "results/part1_top20_discrepancy_genes.csv", row.names = FALSE)
cat("\n--- Top 20 didžiausių skirtumų tarp metodų (max_mean > 500) ---\n")
print(top_diff[, c("entrez_id", "symbol", "mean_Provided", "mean_FC", "mean_Salmon",
                   "lfc_FC_vs_Prov", "lfc_Sal_vs_Prov", "lfc_Sal_vs_FC")],
      row.names = FALSE)

# Skaičiuojame, kiek genų „dingsta“ (< 1) viename metode, nors kitame > 100.
cat("\nGenų su vidurkiu < 1 viename metode, bet > 100 kitame:\n")
cat("  FC < 1 & Prov > 100:         ", sum(m_fc < 1 & m_prov > 100), "\n")
cat("  FC & Salmon < 1 & Prov > 100:", sum(m_fc < 1 & m_salmon < 1 & m_prov > 100), "\n")
cat("  Salmon < 1 & Prov > 100:     ", sum(m_salmon < 1 & m_prov > 100), "\n")
cat("  Prov < 1 & Salmon > 100:     ", sum(m_prov < 1 & m_salmon > 100), "\n")

# scat_df – duomenys 3 porų sklaidos (scatter) grafikui.
scat_df <- dplyr::bind_rows(
  data.frame(comparison = "Provided vs featureCounts",
             x = log2(m_prov + 1), y = log2(m_fc + 1)),
  data.frame(comparison = "Provided vs Salmon",
             x = log2(m_prov + 1), y = log2(m_salmon + 1)),
  data.frame(comparison = "featureCounts vs Salmon",
             x = log2(m_fc + 1), y = log2(m_salmon + 1))
)
scat_df$diff_gt_2fold <- abs(scat_df$y - scat_df$x) > 1

# geom_abline(slope = 1, intercept = 0) – įstriža linija y = x (idealus sutapimas).
# facet_wrap(~ comparison) – padalija grafiką į 3 atskirus langelius pagal porą.
# scale_color_manual(...)  – rankiniu būdu priskiria spalvas FALSE/TRUE reikšmėms.
p_scatter <- ggplot(scat_df, aes(x = x, y = y, color = diff_gt_2fold)) +
  geom_point(alpha = 0.25, size = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
  facet_wrap(~ comparison) +
  scale_color_manual(values = c("FALSE" = "grey45", "TRUE" = "firebrick")) +
  labs(
    title = "Metodų palyginimas (4 bendrų GSM vidutinė normalizuota raiška)",
    x     = "1 metodas: log2(norm. count + 1)",
    y     = "2 metodas: log2(norm. count + 1)",
    color = "|Δ log2| > 1 (>2×)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p_scatter)
ggsave("figures/part1_scatter_methods.png", p_scatter, width = 10, height = 4.2, dpi = 300)


# ==============================================================================
# 2 DALIS. DIFERENCIALINĖ GENŲ RAIŠKOS ANALIZĖ (DESeq2)
# ------------------------------------------------------------------------------
# Pagal HW_IV.pdf reikalavimus:
#   - Naudojama TIK pateikta matrica (be HW3 duomenų)
#   - Lyginama TIK Dexamethasone vs Control (8 mėginiai: 4 Control + 4 Dex)
#   - Dizainas NETURI atsižvelgti į donorus -> design = ~ treatment
# Biologinis klausimas:
#   "Kurie genai skiriasi savo vidutine raiška tarp deksametazonu veikiamų ir
#    neveiktų žmogaus kvėpavimo takų lygiųjų raumenų ląstelių, neatsižvelgiant
#    į individualius skirtumus tarp donorų?"
# ==============================================================================

# --- 2.1. 8 mėginių atranka ir DESeq2 modelio paleidimas ---

# %in% – tikrina, ar kiekvienas treatment elementas yra c("Control", "Dex") aibėje.
meta_dex <- metadata[metadata$treatment %in% c("Control", "Dex"), ]

# factor(..., levels = c("Control", "Dex")) – Control tampa atskaitos lygiu,
#   todėl teigiamas log2FoldChange reikš didesnę raišką Dex mėginiuose.
meta_dex$treatment <- factor(meta_dex$treatment, levels = c("Control", "Dex"))
meta_dex$donor     <- factor(meta_dex$donor)
rownames(meta_dex) <- meta_dex$sample_id

# Atrenkame tik šių 8 mėginių stulpelius iš originalios pateiktos counts matricos.
counts_dex <- as.matrix(counts[, meta_dex$sample_id])
stopifnot(
  ncol(counts_dex) == 8,
  all(colnames(counts_dex) == meta_dex$sample_id),
  all(counts_dex == round(counts_dex))
)
storage.mode(counts_dex) <- "integer"

# dds_dex – DESeq2 objektas 8 mėginiams su modeliu ~ treatment (be donoro!).
dds_dex <- DESeqDataSetFromMatrix(
  countData = counts_dex,
  colData   = meta_dex,
  design    = ~ treatment
)

# keep_dex – atmetame labai silpnai išreikštus genus: paliekame tik tuos,
#   kurie turi ≥ 10 skaitymų bent 4 mėginiuose (mažiausios grupės dydis).
keep_dex <- rowSums(DESeq2::counts(dds_dex) >= 10) >= 4
cat("\n[DESeq2] Genų po filtravimo (>=10 skaitymų bent 4 iš 8 mėginių):",
    sum(keep_dex), "iš", nrow(dds_dex), "\n")
dds_dex <- dds_dex[keep_dex, ]

# DESeq(...) – vienu žingsniu atlieka: (1) size factors normalizaciją,
#   (2) genų dispersijos įvertinimą ir (3) neigiamos binominės regresijos
#   pritaikymą bei Wald statistinį testą.
dds_dex <- DESeq(dds_dex)


# --- 2.2. Rezultatų ištraukimas (Wald stat + apeglm shrinkage) ir anotacija ---

# results(...) – ištraukia nesutrauktus Wald testo rezultatus:
#   contrast = c("treatment", "Dex", "Control") – nurodo skaitiklį / vardiklį;
#   alpha = 0.05 – reikšmingumo slenkstis nepriklausomam filtravimui (independent filtering).
res_raw <- results(dds_dex, contrast = c("treatment", "Dex", "Control"), alpha = 0.05)

# lfcShrink(...) – stabilizuoja didelius triukšmingus log2FoldChange įverčius
#   mažai išreikštiems genams, nesugadindamas padj reikšmių:
#   coef = "treatment_Dex_vs_Control" – modelio koeficiento pavadinimas;
#   res  = res_raw                    – pradinė rezultatų lentelė;
#   type = "apeglm"                   – rekomenduojamas Bajeso sutraukimo metodas.
#   Svarbu: apeglm pašalina "stat" stulpelį, todėl jį iškart prisikopijuojame žemiau!
res_shr <- lfcShrink(
  dds_dex,
  coef = "treatment_Dex_vs_Control",
  res  = res_raw,
  type = "apeglm"
)

# Paverčiame rezultatų objektą į data.frame ir pridedame Entrez ID stulpelį.
res_dex_df <- as.data.frame(res_shr)
res_dex_df$entrez_id <- rownames(res_dex_df)

# Prisikopijuojame nesutrauktą LFC ir Wald statistiką (stat) iš res_raw (reikės GSEA!).
res_dex_df$raw_lfc   <- res_raw[rownames(res_dex_df), "log2FoldChange"]
res_dex_df$wald_stat <- res_raw[rownames(res_dex_df), "stat"]

# Anotuojame simboliu (SYMBOL) ir pilnu pavadinimu (GENENAME).
res_dex_df$symbol <- AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = res_dex_df$entrez_id,
  column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"
)
res_dex_df$genename <- AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = res_dex_df$entrez_id,
  column = "GENENAME", keytype = "ENTREZID", multiVals = "first"
)

# Sutvarkome stulpelių tvarką (ID ir pavadinimai pradžioje) ir surikiuojame pagal padj.
# na.last = TRUE – eilutės su NA padj nukeliamos į lentelės galą.
col_order <- c("entrez_id", "symbol", "genename", "baseMean",
               "log2FoldChange", "raw_lfc", "lfcSE", "wald_stat", "pvalue", "padj")
res_dex_df <- res_dex_df[, col_order]
res_dex_df <- res_dex_df[order(res_dex_df$padj, na.last = TRUE), ]

# Išsaugome pilną DESeq2 rezultatų lentelę pateikimui.
write.csv(res_dex_df, "results/deseq2_Dex_vs_Control.csv", row.names = FALSE)

# DEG atrankos kriterijai:
#   padj < 0.05 – Benjamini-Hochberg (FDR) korekcija kontroliuoja klaidingų atradimų dalį;
#   |log2FoldChange| >= 1 – bent 2 kartų raiškos pokytis (apeglm įvertis) biologinei prasmei.
sig_padj   <- !is.na(res_dex_df$padj) & res_dex_df$padj < 0.05
sig_strict <- sig_padj & abs(res_dex_df$log2FoldChange) >= 1

deg_summary_8 <- data.frame(
  comparison      = "Dex_vs_Control (design ~ treatment)",
  tested          = sum(!is.na(res_dex_df$padj)),
  sig_padj05      = sum(sig_padj),
  up_padj05       = sum(sig_padj & res_dex_df$log2FoldChange > 0),
  down_padj05     = sum(sig_padj & res_dex_df$log2FoldChange < 0),
  sig_padj05_lfc1 = sum(sig_strict),
  up_lfc1         = sum(sig_strict & res_dex_df$log2FoldChange >= 1),
  down_lfc1       = sum(sig_strict & res_dex_df$log2FoldChange <= -1)
)
write.csv(deg_summary_8, "results/deseq2_summary.csv", row.names = FALSE)
cat("\n--- DESeq2 suvestinė (8 mėginiai, ~ treatment) ---\n")
print(deg_summary_8)

cat("\n--- log2FoldChange (apeglm) pasiskirstymo santrauka ---\n")
print(summary(res_dex_df$log2FoldChange[!is.na(res_dex_df$padj)]))


# --- 2.3. log2FoldChange pasiskirstymo histograma ---

lfc_plot_df <- dplyr::filter(res_dex_df, !is.na(padj))

# geom_histogram(binwidth = 0.2) – sugrupuoja LFC į 0.2 pločio intervalus.
# coord_cartesian(xlim = c(-5, 5)) – priartina vaizdą prie [-5; 5] neišmesdamas
#   ekstremalių reikšmių iš skaičiavimo.
p_lfc_hist <- ggplot(lfc_plot_df, aes(x = log2FoldChange)) +
  geom_histogram(binwidth = 0.2, fill = "steelblue", color = "white", alpha = 0.85) +
  geom_vline(xintercept = c(-1, 0, 1), linetype = c("dashed", "solid", "dashed"),
             color = c("firebrick", "black", "firebrick")) +
  coord_cartesian(xlim = c(-5, 5)) +
  labs(
    title = "log2 Fold Change pasiskirstymas: Dex vs Control (apeglm, ~ treatment)",
    x     = "log2 Fold Change (apeglm)",
    y     = "Genų skaičius"
  ) +
  theme_bw(base_size = 12)

print(p_lfc_hist)
ggsave("figures/part2_lfc_distribution.png", p_lfc_hist, width = 8, height = 5, dpi = 300)


# --- 2.4. Volcano grafikas (Dex vs Control) ---

# case_when(...) – priskiria kiekvienam genui kategoriją pagal padj ir LFC ribas.
# pmax(padj, 1e-300) – neleidžia -log10(0) virsti begalybe (Inf).
volc_df <- lfc_plot_df %>%
  dplyr::mutate(
    neg_log10_padj = -log10(pmax(padj, 1e-300)),
    status = dplyr::case_when(
      padj < 0.05 & log2FoldChange >= 1  ~ "Padidėjęs (LFC ≥ 1)",
      padj < 0.05 & log2FoldChange <= -1 ~ "Sumažėjęs (LFC ≤ -1)",
      padj < 0.05                        ~ "Reikšmingas (|LFC| < 1)",
      TRUE                               ~ "Nereikšmingas"
    )
  )

# Top 10 reikšmingiausių genų (su simboliu), kad Volcano grafike matytųsi pavadinimai.
volc_labels <- volc_df %>%
  dplyr::filter(padj < 0.05, abs(log2FoldChange) >= 1, !is.na(symbol)) %>%
  dplyr::arrange(padj) %>%
  head(10)

p_volcano <- ggplot(volc_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.5, size = 1.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey35") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey35") +
  geom_text(data = volc_labels, aes(label = symbol),
            size = 2.8, vjust = -0.8, show.legend = FALSE, check_overlap = TRUE) +
  scale_color_manual(values = c(
    "Padidėjęs (LFC ≥ 1)"     = "firebrick",
    "Sumažėjęs (LFC ≤ -1)"    = "steelblue",
    "Reikšmingas (|LFC| < 1)" = "goldenrod3",
    "Nereikšmingas"           = "grey70"
  )) +
  labs(
    title = "Volcano grafikas: Dex vs Control (DESeq2 + apeglm, ~ treatment)",
    x     = "log2 Fold Change (apeglm)",
    y     = "-log10(padj)",
    color = "Kategorija"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

print(p_volcano)
ggsave("figures/part2_volcano_dex.png", p_volcano, width = 8.5, height = 6, dpi = 300)


# --- 2.5. Atrinktų Top 30 DEG šilumos žemėlapis (8 mėginiai) ---

# vst(dds_dex, blind = FALSE) – VST transformacija vizualizacijai.
#   blind = FALSE išnaudoja žinomą ~ treatment dizainą dispersijos kreivei.
vsd_dex <- vst(dds_dex, blind = FALSE)

top30_dex <- res_dex_df %>%
  dplyr::filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1) %>%
  dplyr::arrange(padj) %>%
  head(30)

if (nrow(top30_dex) >= 2) {
  hm_mat <- SummarizedExperiment::assay(vsd_dex)[top30_dex$entrez_id, , drop = FALSE]
  # ifelse(test, yes, no) – jei genui trūksta SYMBOL, paliekame Entrez ID.
  rownames(hm_mat) <- ifelse(is.na(top30_dex$symbol), top30_dex$entrez_id, top30_dex$symbol)
  
  # Spalvotos juostelės rodys ir treatment, ir donor (kad matytųsi baziniai skirtumai).
  ann_dex <- meta_dex[, c("treatment", "donor")]
  rownames(ann_dex) <- meta_dex$sample_id
  
  # scale = "row" – kiekvieną geną standartizuoja į z-įvertį (vidurkis 0, SD 1),
  #   kad spalvos lygintų pokytį tarp Control ir Dex, o ne absoliučius lygius.
  ph_dex <- pheatmap(
    hm_mat,
    scale          = "row",
    annotation_col = ann_dex,
    main           = "Top 30 DEG: Dex vs Control (VST, eilutės z-įvertis)",
    fontsize_row   = 8,
    fontsize_col   = 9,
    border_color   = NA
  )
  ggsave("figures/part2_heatmap_top30_dex.png", plot = ph_dex$gtable,
         width = 8.5, height = 7.5, dpi = 300)
}


# --- 2.6. Boxplot grafikai 3 biologiškai įdomiems genams ---

# Normalizuotos 8 mėginių raiškos reikšmės (size-factor korekcija).
norm_dex <- DESeq2::counts(dds_dex, normalized = TRUE)

# Pirmenybę teikiame klasikiniams gliukokortikoidų atsako genams (žr. PMC4057123
#   ir literatūrą), jei jie reikšmingi mūsų analizėje (padj < 0.05, |LFC| >= 1).
candidate_symbols <- c("ZBTB16", "CRISPLD2", "FKBP5", "DUSP1")
selected_genes <- res_dex_df %>%
  dplyr::filter(symbol %in% candidate_symbols,
                !is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1) %>%
  dplyr::arrange(padj) %>%
  head(3)

# Atsarginis pasirinkimas, jei tarp kandidatų būtų mažiau nei 3 reikšmingi genai.
if (nrow(selected_genes) < 3) {
  selected_genes <- res_dex_df %>%
    dplyr::filter(!is.na(padj), padj < 0.05, baseMean >= 50, abs(log2FoldChange) >= 1) %>%
    dplyr::arrange(padj) %>%
    head(3)
}

cat("\n--- 2 dalis: 3 pasirinkti biologiškai įdomūs genai ---\n")
print(selected_genes[, c("entrez_id", "symbol", "genename", "baseMean", "log2FoldChange", "padj")],
      row.names = FALSE)

# Sudarome ilgą lentelę (long format) ggplot2 boxplot grafikui.
# seq_len(n) – saugesnė 1:n alternatyva (jei n == 0, ciklas neprasisuka atgal).
sel_long <- dplyr::bind_rows(lapply(seq_len(nrow(selected_genes)), function(i) {
  eid <- selected_genes$entrez_id[i]
  sym <- ifelse(is.na(selected_genes$symbol[i]), eid, selected_genes$symbol[i])
  data.frame(
    symbol    = sym,
    sample_id = meta_dex$sample_id,
    donor     = meta_dex$donor,
    treatment = meta_dex$treatment,
    log2_norm = log2(norm_dex[eid, meta_dex$sample_id] + 1)
  )
}))

# geom_boxplot(outlier.shape = NA) – paslepia dubliuotus outlier taškus, nes
#   visus 8 realius mėginius parodome su geom_jitter() ir nuspalviname pagal donorą.
# scales = "free_y" – leidžia kiekvienam genui turėti savo optimalią y ašį.
p_box <- ggplot(sel_long, aes(x = treatment, y = log2_norm)) +
  geom_boxplot(aes(fill = treatment), alpha = 0.35, outlier.shape = NA, width = 0.55) +
  geom_jitter(aes(color = donor), width = 0.12, size = 3.2) +
  facet_wrap(~ symbol, scales = "free_y") +
  labs(
    title = "Pasirinktų Dex atsako genų raiška (Control vs Dex)",
    x     = "Gydymas",
    y     = "log2(normalizuotas skaičius + 1)",
    fill  = "Gydymas",
    color = "Donoras"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

print(p_box)
ggsave("figures/part2_selected_genes_boxplot.png", p_box, width = 9.5, height = 4.8, dpi = 300)


# ==============================================================================
# 3 DALIS. FUNKCINIS PRATURTINIMAS (GO BP ORA + MSigDB HALLMARK GSEA)
# ==============================================================================

# --- 3.1. ORA (Over-Representation Analysis) su GO Biological Process (BP) ---

# universe_genes – foninis genų sąrašas: VISI ištestuoti genai (kurių padj != NA).
#   Tai būtina, kad ORA lygintų DEG tik su plaučių ląstelėse realiai išreikštais
#   ir DESeq2 ištestuotais genais, o ne su visu žmogaus genomu (~20–30 tūkst.).
universe_genes <- res_dex_df$entrez_id[!is.na(res_dex_df$padj)]

# DEG sąrašai: visi, padidėjusios (UP) ir sumažėjusios (DOWN) raiškos genai.
deg_all  <- res_dex_df$entrez_id[sig_strict]
deg_up   <- res_dex_df$entrez_id[sig_strict & res_dex_df$log2FoldChange >= 1]
deg_down <- res_dex_df$entrez_id[sig_strict & res_dex_df$log2FoldChange <= -1]

cat("\n[ORA] Dex vs Control (padj < 0.05, |LFC| >= 1): ALL =",
    length(deg_all), "| UP =", length(deg_up), "| DOWN =", length(deg_down),
    "| universe =", length(universe_genes), "\n")

# run_go_ora – pagalbinė funkcija GO BP praturtinimui paleisti ir CSV išsaugoti:
#   gene          – tiriamųjų DEG Entrez ID vektorius;
#   universe      – foninis (visų ištestuotų genų) Entrez ID vektorius;
#   OrgDb         – žmogaus anotacijų duomenų bazė;
#   keyType       – ID tipas ("ENTREZID");
#   ont = "BP"    – ontologijos šaka: Biological Process;
#   pAdjustMethod = "BH" – Benjamini-Hochberg (FDR) korekcija;
#   pvalueCutoff / qvalueCutoff = 0.05 – reikšmingumo ribos;
#   readable = TRUE – geneID stulpelyje Entrez ID paverčia į genų simbolius.
run_go_ora <- function(genes, tag) {
  if (length(genes) < 10) {
    cat("  Praleidžiam GO BP (", tag, ") – per mažai genų:", length(genes), "\n")
    return(NULL)
  }
  ego <- enrichGO(
    gene          = genes,
    universe      = universe_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  ego_df <- as.data.frame(ego)
  cat("  GO BP (", tag, "): reikšmingų terminų =", nrow(ego_df), "\n")
  if (nrow(ego_df) > 0) {
    write.csv(ego_df, file.path("results", paste0("ora_go_bp_", tag, ".csv")), row.names = FALSE)
  }
  ego
}

ego_all  <- run_go_ora(deg_all,  "all")
ego_up   <- run_go_ora(deg_up,   "up")
ego_down <- run_go_ora(deg_down, "down")

# ORA vizualizacija Nr. 1: dotplot() (rodo GeneRatio, Count ir p.adjust).
if (!is.null(ego_all) && nrow(as.data.frame(ego_all)) > 0) {
  p_ora_dot <- enrichplot::dotplot(ego_all, showCategory = 15) +
    ggtitle("ORA GO BP (dotplot): Dex vs Control – visi DEG (|LFC| ≥ 1)")
  print(p_ora_dot)
  ggsave("figures/part3_ora_go_bp_all_dotplot.png", p_ora_dot, width = 9.5, height = 6.5, dpi = 300)
  
  # ORA vizualizacija Nr. 2: barplot() (stulpelinis grafikas su genų skaičiumi).
  p_ora_bar <- barplot(ego_all, showCategory = 15) +
    ggtitle("ORA GO BP (barplot): Dex vs Control – visi DEG (|LFC| ≥ 1)")
  print(p_ora_bar)
  ggsave("figures/part3_ora_go_bp_all_barplot.png", p_ora_bar, width = 9.5, height = 6.5, dpi = 300)
  
  # ORA vizualizacija Nr. 3: emapplot() (GO terminų panašumo tinklas).
  # pairwise_termsim() – pirmiausia apskaičiuoja genų persidengimą (Jaccard) tarp terminų.
  if (nrow(as.data.frame(ego_all)) >= 2) {
    ego_all_sim <- enrichplot::pairwise_termsim(ego_all)
    p_ora_emap  <- enrichplot::emapplot(ego_all_sim, showCategory = 15) +
      ggtitle("ORA GO BP (emapplot): susijusių procesų tinklas")
    print(p_ora_emap)
    ggsave("figures/part3_ora_go_bp_all_emapplot.png", p_ora_emap, width = 9.5, height = 7.5, dpi = 300)
  }
}

# Atskiros UP ir DOWN dotplot vizualizacijos palyginimui.
if (!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
  p_ora_up <- enrichplot::dotplot(ego_up, showCategory = 15) +
    ggtitle("ORA GO BP: padidėjusios raiškos DEG (LFC ≥ 1)")
  print(p_ora_up)
  ggsave("figures/part3_ora_go_bp_up_dotplot.png", p_ora_up, width = 9.5, height = 6.5, dpi = 300)
}
if (!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
  p_ora_down <- enrichplot::dotplot(ego_down, showCategory = 15) +
    ggtitle("ORA GO BP: sumažėjusios raiškos DEG (LFC ≤ -1)")
  print(p_ora_down)
  ggsave("figures/part3_ora_go_bp_down_dotplot.png", p_ora_down, width = 9.5, height = 6.5, dpi = 300)
}


# --- 3.2. GSEA (Gene Set Enrichment Analysis) su MSigDB Hallmark ---

# msigdbr versijos skiriasi argumentu ("collection" nuo v10 vs "category" senesnėse).
# formals(...) patikrina funkcijos parametrus ir automatiškai parenka tinkamą.
if ("collection" %in% names(formals(msigdbr::msigdbr))) {
  hallmark_raw <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
} else {
  hallmark_raw <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
}

# Panašiai parenkame Entrez stulpelio pavadinimą (ncbi_gene vs entrez_gene).
entrez_col <- if ("ncbi_gene" %in% colnames(hallmark_raw)) "ncbi_gene" else "entrez_gene"

# term2gene_h – 2 stulpelių lentelė, kurios reikalauja clusterProfiler::GSEA():
#   term = Hallmark kelio pavadinimas (gs_name); gene = Entrez ID (teksto formatu).
term2gene_h <- data.frame(
  term             = as.character(hallmark_raw$gs_name),
  gene             = as.character(hallmark_raw[[entrez_col]]),
  stringsAsFactors = FALSE
)
term2gene_h <- unique(dplyr::filter(term2gene_h, !is.na(gene), gene != ""))

# Rikiavimo metrika GSEA analizei – DESeq2 Wald statistika (wald_stat):
#   ji kartu atspindi ir pokyčio kryptį (+/-), ir statistinį tikslumą (LFC / SE),
#   todėl natūraliai mažiau išpučia silpnai išreikštus triukšmingus genus.
rank_df <- res_dex_df %>%
  dplyr::filter(!is.na(wald_stat), is.finite(wald_stat), !is.na(entrez_id)) %>%
  dplyr::arrange(dplyr::desc(abs(wald_stat))) %>%
  dplyr::distinct(entrez_id, .keep_all = TRUE)

# gene_list – vardinis skaičių vektorius, PRIVALOMAI surikiuotas mažėjimo tvarka.
gene_list <- rank_df$wald_stat
names(gene_list) <- as.character(rank_df$entrez_id)
gene_list <- sort(gene_list, decreasing = TRUE)

cat("\n[GSEA] Reitinguotų genų skaičius:", length(gene_list), "\n")

# clusterProfiler::GSEA(...) – atlieka MSigDB Hallmark praturtinimą:
#   geneList      – mažėjančia tvarka surikiuotas vardinis metrikų vektorius;
#   TERM2GENE     – kelio pavadinimo -> Entrez ID lentelė;
#   minGSSize = 15, maxGSSize = 500 – ignoruoja per mažus ir per didelius rinkinius;
#   pvalueCutoff  = 0.05 – grąžina tik statistiškai reikšmingus kelius;
#   pAdjustMethod = "BH" – FDR korekcija;
#   verbose = FALSE      – neapkrauna konsolės techniniais pranešimais.
set.seed(42)
gsea_h <- clusterProfiler::GSEA(
  geneList      = gene_list,
  TERM2GENE     = term2gene_h,
  minGSSize     = 15,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = FALSE
)

gsea_df <- as.data.frame(gsea_h)
cat("[GSEA] Reikšmingų Hallmark kelių (padj < 0.05):", nrow(gsea_df),
    "| NES > 0:", sum(gsea_df$NES > 0),
    "| NES < 0:", sum(gsea_df$NES < 0), "\n")

if (nrow(gsea_df) > 0) {
  # setReadable() – core_enrichment stulpelyje Entrez ID pakeičia į genų simbolius.
  gsea_h_read <- clusterProfiler::setReadable(gsea_h, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  gsea_df     <- as.data.frame(gsea_h_read)
  write.csv(gsea_df, "results/gsea_hallmark.csv", row.names = FALSE)
  
  # GSEA vizualizacija Nr. 1: horizontalus NES stulpelinis grafikas.
  #   gsub("_", " ", sub("^HALLMARK_", "", ID)) – sutrumpina ir pagražina pavadinimus.
  gsea_plot_df <- gsea_df %>%
    dplyr::mutate(
      pathway_clean = gsub("_", " ", sub("^HALLMARK_", "", ID)),
      direction     = ifelse(NES > 0, "Aktyvuotas (NES > 0)", "Slopinamas (NES < 0)")
    ) %>%
    dplyr::arrange(NES)
  gsea_plot_df$pathway_clean <- factor(gsea_plot_df$pathway_clean,
                                       levels = gsea_plot_df$pathway_clean)
  
  # geom_col() – piešia stulpelius, kurių ilgis lygus NES reikšmei.
  p_gsea_bar <- ggplot(gsea_plot_df, aes(x = NES, y = pathway_clean, fill = direction)) +
    geom_col(width = 0.72) +
    geom_vline(xintercept = 0, color = "black") +
    scale_fill_manual(values = c(
      "Aktyvuotas (NES > 0)" = "firebrick",
      "Slopinamas (NES < 0)" = "steelblue"
    )) +
    labs(
      title = "GSEA (MSigDB Hallmark): Dex vs Control (padj < 0.05)",
      x     = "Normalizuotas praturtinimo įvertis (NES)",
      y     = "Hallmark genų rinkinys",
      fill  = "Kryptis"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  
  print(p_gsea_bar)
  ggsave("figures/part3_gsea_hallmark_nes_barplot.png", p_gsea_bar,
         width = 9.5, height = max(4.5, 0.28 * nrow(gsea_plot_df) + 1.5), dpi = 300)
  
  # GSEA vizualizacija Nr. 2: gseaplot2() praturtinimo kreivės 2–3 įdomiausiems keliams.
  # Automatiškai parenkame iki 2 stipriausių teigiamų (NES > 0) ir 1 neigiamą (NES < 0).
  pos_ids <- gsea_df %>% dplyr::filter(NES > 0) %>% dplyr::arrange(dplyr::desc(NES)) %>% head(2) %>% dplyr::pull(ID)
  neg_ids <- gsea_df %>% dplyr::filter(NES < 0) %>% dplyr::arrange(NES) %>% head(1) %>% dplyr::pull(ID)
  selected_h_ids <- unique(c(pos_ids, neg_ids))
  
  # gseaplot2() grąžina sudėtinį grafiką (gglist), todėl saugome per png() ... dev.off().
  #   pvalue_table = TRUE – parodo NES, pvalue ir p.adjust lentelę ant grafiko.
  p_gsea_curves <- enrichplot::gseaplot2(
    gsea_h_read,
    geneSetID    = selected_h_ids,
    title        = "GSEA praturtinimo kreivės: pasirinkti Hallmark keliai",
    pvalue_table = TRUE
  )
  print(p_gsea_curves)
  
  png("figures/part3_gsea_hallmark_curves.png", width = 2600, height = 1900, res = 250)
  print(p_gsea_curves)
  dev.off()
}


# --- 3.3. Suvestinė ORA ir GSEA palyginimui bei sesijos informacija ---

if (!is.null(ego_all) && nrow(as.data.frame(ego_all)) > 0) {
  cat("\n=== TOP 10 GO BP (ORA, ALL) ===\n")
  print(head(as.data.frame(ego_all)[, c("ID", "Description", "GeneRatio", "p.adjust", "Count")], 10),
        row.names = FALSE)
}
if (!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
  cat("\n=== TOP 5 GO BP (ORA, UP) ===\n")
  print(head(as.data.frame(ego_up)[, c("ID", "Description", "GeneRatio", "p.adjust", "Count")], 5),
        row.names = FALSE)
}
if (!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
  cat("\n=== TOP 5 GO BP (ORA, DOWN) ===\n")
  print(head(as.data.frame(ego_down)[, c("ID", "Description", "GeneRatio", "p.adjust", "Count")], 5),
        row.names = FALSE)
}
if (nrow(gsea_df) > 0) {
  cat("\n=== MSigDB Hallmark (GSEA, reikšmingi) ===\n")
  print(gsea_df[, c("ID", "setSize", "NES", "p.adjust")], row.names = FALSE)
}

cat("\n=== Išsaugoti failai ===\n")
print(list.files("figures"))
print(list.files("results"))

# sessionInfo() – išveda R ir visų paketų versijas (reprodukuojamumo dokumentavimui).
sessionInfo()

