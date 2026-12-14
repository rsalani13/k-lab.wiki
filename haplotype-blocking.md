skip plink and file conversion cuz i have that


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