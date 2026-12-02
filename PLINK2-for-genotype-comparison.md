doing this in order to figure out genetic population of my dataset. want to determine isolines and whatever else PLINK will tell me about the population structure. 


the genotype file im using: `ALL_lines_minusSONG_diploid_hetero`
> this is in hapmap format, so early steps are conversion to VCF


analyses performed in: `compare_genos` folder on desktop


scripts from chatgpt so hopefully they work. this is all performed in R studio


Script 1: convert to vcf and other types of files
```

# ============================================================
# SOYBEAN GENOTYPE COMPARISON
# Step 1: HapMap -> VCF -> PLINK2 files
# ============================================================

# ---- 1. Paths ----

working_dir <- "C:/Users/rsalani/Desktop/compare_genos"

plink2_path <- file.path(
  working_dir,
  "plink2_win_avx2_20261107",
  "plink2.exe"
)

hapmap_file <- file.path(
  working_dir,
  "plink2_win_avx2_20261107",
  "ALL_lines_minusSONG_diploid_hetero.txt"
)

setwd(working_dir)

# ---- 2. Verify files ----

if (!file.exists(plink2_path)) {
  stop("PLINK2 executable not found.")
}

if (!file.exists(hapmap_file)) {
  stop("HapMap file not found.")
}

# ---- 3. Read HapMap file ----

hapmap <- read.delim(
  hapmap_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  na.strings = NULL
)

cat("HapMap dimensions:", dim(hapmap), "\n")

# ---- 4. Identify metadata and genotype columns ----

metadata_columns <- 11

metadata <- hapmap[, 1:metadata_columns]

genotypes <- hapmap[, (metadata_columns + 1):ncol(hapmap)]

sample_ids <- colnames(genotypes)

cat("Number of SNPs:", nrow(hapmap), "\n")
cat("Number of samples:", ncol(genotypes), "\n")

# ---- 5. Extract SNP information ----

snp_ids <- metadata[[1]]
chromosomes <- metadata[[3]]
positions <- metadata[[4]]
alleles <- metadata[[2]]

# ---- 6. Convert HapMap genotype calls to VCF ----

# Convert HapMap genotypes into allele pairs
convert_genotype <- function(gt) {
  
  gt <- toupper(trimws(gt))
  
  if (is.na(gt) || gt %in% c("NN", "--", "00", "N", "")) {
    return("./.")
  }
  
  # Normalize separators if present
  gt <- gsub("[/|]", "", gt)
  
  # Must contain exactly two alleles
  if (nchar(gt) != 2) {
    return("./.")
  }
  
  allele1 <- substr(gt, 1, 1)
  allele2 <- substr(gt, 2, 2)
  
  # Missing alleles
  if (allele1 == "N" || allele2 == "N") {
    return("./.")
  }
  
  # Determine REF and ALT using HapMap allele metadata
  return(c(allele1, allele2))
}

# ---- 7. Build VCF header ----

vcf_file <- file.path(working_dir, "soybean_genotypes.vcf")

vcf_header <- c(
  "##fileformat=VCFv4.2",
  paste0(
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t",
    paste(sample_ids, collapse = "\t")
  )
)

# ---- 8. Build VCF SNP records ----

vcf_records <- character(nrow(hapmap))

for (i in seq_len(nrow(hapmap))) {
  
  allele_calls <- lapply(
    genotypes[i, ],
    convert_genotype
  )
  
  # Collect observed alleles
  observed_alleles <- unlist(allele_calls)
  
  observed_alleles <- observed_alleles[
    observed_alleles != "./."
  ]
  
  # Reference and alternate alleles
  unique_alleles <- unique(observed_alleles)
  
  if (length(unique_alleles) == 0) {
    ref <- "N"
    alt <- "."
  } else {
    ref <- unique_alleles[1]
    
    if (length(unique_alleles) > 1) {
      alt <- paste(unique_alleles[-1], collapse = ",")
    } else {
      alt <- "."
    }
  }
  
  # Convert genotypes to numeric VCF GT format
  gt_strings <- vapply(
    allele_calls,
    function(gt) {
      
      if (length(gt) == 1 && gt == "./.") {
        return("./.")
      }
      
      a1 <- match(gt[1], c(ref, if (alt != ".") strsplit(alt, ",")[[1]]))
      a2 <- match(gt[2], c(ref, if (alt != ".") strsplit(alt, ",")[[1]]))
      
      paste0(a1 - 1, "/", a2 - 1)
    },
    character(1)
  )
  
  vcf_records[i] <- paste(
    chromosomes[i],
    positions[i],
    snp_ids[i],
    ref,
    alt,
    ".",
    "PASS",
    ".",
    "GT",
    paste(gt_strings, collapse = "\t"),
    sep = "\t"
  )
}

# ---- 9. Write VCF ----

writeLines(
  c(vcf_header, vcf_records),
  vcf_file
)

cat("VCF created:", vcf_file, "\n")

# ---- 10. Convert VCF into PLINK2 binary format ----

plink_args <- c(
  "--vcf", vcf_file,
  "--make-bed",
  "--allow-extra-chr",
  "--out", "soybean_genotypes"
)

plink_output <- system2(
  plink2_path,
  args = plink_args,
  stdout = TRUE,
  stderr = TRUE
)

cat(plink_output, sep = "\n")

cat("\nPLINK2 conversion complete.\n")
```

> this gave me 5 files: soybean_genotypes.bed, .bim, .fam, .txt, and .vcf


confirm what you got: 
```
# Set working directory
setwd("C:/Users/rsalani/Desktop/compare_genos")

# Count SNPs
bim <- read.table("soybean_genotypes.bim", header = FALSE)
cat("Number of SNPs:", nrow(bim), "\n")

# Count samples
fam <- read.table("soybean_genotypes.fam", header = FALSE)
cat("Number of samples:", nrow(fam), "\n")

# Display sample IDs
cat("\nSample IDs:\n")
print(fam[, 1:2])

# Check chromosome distribution
cat("\nChromosome distribution:\n")
print(table(bim[, 1]))

# Check genotype files
cat("\nFile sizes:\n")
print(file.info(c(
  "soybean_genotypes.bed",
  "soybean_genotypes.bim",
  "soybean_genotypes.fam",
  "soybean_genotypes.vcf",
  "soybean_genotypes.txt"
))[, "size"])
```


script 3: Calculate pairwise genotype similarity
```

# ============================================================
# SOYBEAN GENOTYPE COMPARISON
# Pairwise IBS Similarity
# ============================================================

setwd("C:/Users/rsalani/Desktop/compare_genos")

# ---- 1. Import distance matrix ----

distance_matrix <- as.matrix(
  read.table(
    "soybean_IBS.mdist",
    header = FALSE
  )
)

# ---- 2. Import sample IDs ----

sample_ids <- read.table(
  "soybean_IBS.mdist.id",
  header = FALSE,
  stringsAsFactors = FALSE
)

sample_names <- sample_ids[[2]]

# Assign row and column names
rownames(distance_matrix) <- sample_names
colnames(distance_matrix) <- sample_names

# ---- 3. Convert distance to similarity ----

similarity_matrix <- 1 - distance_matrix

write.csv(
  similarity_matrix,
  "soybean_IBS_similarity_matrix.csv"
)

# ---- 4. Rank accession pairs ----

pair_indices <- which(
  upper.tri(similarity_matrix),
  arr.ind = TRUE
)

pairwise_results <- data.frame(
  Accession_1 = rownames(similarity_matrix)[pair_indices[, 1]],
  Accession_2 = colnames(similarity_matrix)[pair_indices[, 2]],
  IBS_Similarity = similarity_matrix[pair_indices]
)

pairwise_results <- pairwise_results[
  order(-pairwise_results$IBS_Similarity),
]

# ---- 5. Save ranked results ----

write.csv(
  pairwise_results,
  "soybean_IBS_ranked_pairs.csv",
  row.names = FALSE
)

# ---- 6. Display results ----

cat("Total accessions:", length(sample_names), "\n")
cat("Total pairwise comparisons:", nrow(pairwise_results), "\n\n")

cat("TOP 20 MOST SIMILAR ACCESSION PAIRS:\n")

print(head(pairwise_results, 20))

cat("\nAnalysis complete!\n")
```
> this returns an IBS [Identity by State, which means two individuals carry the exact same allele (DNA variant)] pairwise chart and an ibs similarity matrix

(these are optional things to move forward with to analyze the population structure)
this is the plan from here:

01_pairwise_comparisons.R

02_IBS_heatmap.R

03_PCA.R

04_hierarchical_clustering.R

05_diversity_statistics.R

06_accession_genetic_distance.R
