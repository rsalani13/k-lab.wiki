skip file conversion cuz i have that


K's script includes GWAS section performed in R and some gene annotation connecting to soybase; wait on that. requires different script


check how many SNPs were filtered out 
```
wc -l soybean_117.bim

wc -l soybean_117_filtered.bim
```
right now filters take out 5% of one thing and 10% of two other things - i think i just want 5% for all 



important: 

Section A: Recover the physical location of significant blocks
The next section attempts to connect significant GAPIT markers to the original PLINK block information.

For each significant block, it retrieves:
- Chromosome.
- Starting position.
- Ending position.
- Block size.
- Number of SNPs.
- SNP IDs.
- P-value.
- Effect size, if available.
- Minor allele frequency, if available.

here are key stats from this script
```
filter_args <- c(
  "--bfile", input_prefix,
  "--chr-set", "20",
  "--maf", "0.05",
  "--geno", "0.05",
  "--mind", "0.05",
  "--make-bed",
  "--out", filtered_prefix
)
```



okay anyway here's code from chat, it also converted blocks to a BED file that i can attach to Jbrowse (wm82 v2)
```

# ============================================================
# SOYBEAN HAPLOTYPE BLOCK IDENTIFICATION
# ============================================================

# 1. Define input and output directories
input_dir <- "C:/Users/rsalani/Desktop/compare_genos"
output_dir <- "C:/Users/rsalani/Desktop/haplotype_blocks"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Input PLINK file prefix
input_prefix <- file.path(input_dir, "soybean_genotypes")

# Output prefixes
filtered_prefix <- file.path(output_dir, "soybean_filtered")
blocks_prefix <- file.path(output_dir, "soybean_blocks")

# 2. Check that the input files exist
required_files <- paste0(input_prefix, c(".bed", ".bim", ".fam"))

if (!all(file.exists(required_files))) {
  stop("One or more input files are missing. Check the file names and directory.")
}

# 3. Define PLINK executable
plink <- "C:/Users/rsalani/Desktop/PLINK1.9/plink.exe"

# Verify PLINK works
system2(plink, "--version")

# 4. Examine the original genotype data
bim <- read.table(paste0(input_prefix, ".bim"), header = FALSE)
fam <- read.table(paste0(input_prefix, ".fam"), header = FALSE)

cat("Original number of accessions:", nrow(fam), "\n")
cat("Original number of SNPs:", nrow(bim), "\n")
cat("Chromosomes present:\n")
print(sort(unique(bim$V1)))

# 5. Filter genotype data
# MAF threshold: 0.05
# SNP missingness threshold: 0.05
# Individual missingness threshold: 0.05

filter_args <- c(
  "--bfile", input_prefix,
  "--chr-set", "20",
  "--maf", "0.05",
  "--geno", "0.05",
  "--mind", "0.05",
  "--make-bed",
  "--out", filtered_prefix
)

filter_result <- system2(plink, filter_args, stdout = TRUE, stderr = TRUE)

cat(paste(filter_result, collapse = "\n"), "\n")

if (!file.exists(paste0(filtered_prefix, ".bed"))) {
  stop("Filtering failed. Review the PLINK output above.")
}

# 6. Check how many SNPs and accessions remain
filtered_bim <- read.table(paste0(filtered_prefix, ".bim"), header = FALSE)
filtered_fam <- read.table(paste0(filtered_prefix, ".fam"), header = FALSE)

cat("\nAfter filtering:\n")
cat("Accessions retained:", nrow(filtered_fam), "\n")
cat("SNPs retained:", nrow(filtered_bim), "\n")

# 7. Identify haplotype blocks
# Maximum distance between SNPs considered: 500 kb

block_args <- c(
  "--bfile", filtered_prefix,
  "--chr-set", "20",
  "--blocks", "no-pheno-req",
  "--blocks-max-kb", "500",
  "--out", blocks_prefix
)

block_result <- system2(plink, block_args, stdout = TRUE, stderr = TRUE)

cat(paste(block_result, collapse = "\n"), "\n")

# 8. Check that the block results were generated
blocks_file <- paste0(blocks_prefix, ".blocks.det")

if (!file.exists(blocks_file)) {
  stop("Haplotype block detection did not produce a .blocks.det file.")
}

# 9. Import and save the haplotype block results
blocks <- read.table(
  blocks_file,
  header = TRUE,
  stringsAsFactors = FALSE
)

cat("\nTotal haplotype blocks identified:", nrow(blocks), "\n")
print(head(blocks))

write.csv(
  blocks,
  file.path(output_dir, "soybean_haplotype_blocks.csv"),
  row.names = FALSE
)

cat("\nHaplotype block analysis complete!\n")
cat("Results saved in:", output_dir, "\n")


#this part converts blocks to a bed file that can be put into jbrowse
# Load haplotype block results
blocks <- read.table(
  "C:/Users/rsalani/Desktop/haplotype_blocks/soybean_blocks.blocks.det",
  header = TRUE,
  stringsAsFactors = FALSE
)

bed <- data.frame(
  chromosome = paste0("glyma.Wm82.gnm2.Gm", sprintf("%02d", as.numeric(blocks$CHR))),
  start = as.numeric(blocks$BP1) - 1,
  end = as.numeric(blocks$BP2),
  name = paste0("Haplotype_Block_", seq_len(nrow(blocks))),
  score = 0,
  strand = "."
)

bed <- bed[order(as.numeric(sub(".*Gm", "", bed$chromosome)), bed$start), ]

write.table(
  bed,
  "C:/Users/rsalani/Desktop/haplotype_blocks/soybean_haplotype_blocks.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
```

That being said, there are so many blocks. like a lot. idk if thats right. 

Looking at jbrowse; there are like 40 blocks between the two chromosome 8 peaks. 