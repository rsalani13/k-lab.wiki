done on isaac
/lustre/isaac24/proj/UTK0377/Rachel/kosuzu_wm82_comparison

```
conda activate snps
conda install mummer
```
both full genomes are already in this directory as fasta files

i want to extract and compare 100kb to either side of this region; im gonnna label it regionA

SNP | Chr | Pos | P.value
-- | -- | -- | --
ss715599910 | 8 | 17232852 | 2.76E-10
ss715602852 | 8 | 9330871 | 4.06E-08

### index ###
```
samtools faidx glyma.Kosuzu.gnm3.9GPW.genome_main.fna
samtools faidx glyma.Wm82.gnm4.4PTR.genome_main.fna
```


### extract candidate region ###
```
samtools faidx glyma.Kosuzu.gnm3.9GPW.genome_main.fna glyma.Kosuzu.gnm3.chr08:9230871-17332852 > kosuzu_chr8_regionA.fasta
 samtools faidx glyma.Wm82.gnm4.4PTR.genome_main.fna glyma.Wm82.gnm4.Gm08:9230871-17332852 > wm82_chr8_regionA.fasta
```

need some more conda stuff
```
 conda install -c conda-forge gnuplot
```

script
```
#!/bin/bash
#SBATCH --job-name=mummer
#SBATCH --account=ISAAC-UTK0377
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=48
#SBATCH --partition=short
#SBATCH --time=0-3:00:00
#SBATCH --output=mummer.out
#SBATCH --error=mummer.err
#SBATCH --qos=short
#SBATCH --mail-type=BEGIN,END,FAILED
#SBATCH --mail-user=rsalani@vols.utk.edu

eval "$(conda shell.bash hook)"
conda activate snps

# Alignment
nucmer --mum -p kosuzu_v_wm82_chr8_regionA kosuzu_chr8_regionA.fasta wm82_chr8_regionA.fasta

# Delta filter
delta-filter -i 80 -l 5000 kosuzu_v_wm82_chr8_regionA.delta > kosuzu_v_wm82_chr8_regionA.filtered.delta

# Visualize
mummerplot --png --filter --layout --large \
  -p kosuzu_v_wm82_chr8_regionA \
  kosuzu_v_wm82_chr8_regionA.filtered.delta

# Edit gnuplot script: dot size + colors
GP=kosuzu_v_wm82_chr8_regionA.gp

# Reduce dot size
sed -i 's/pt [0-9]\+/pt 0.2/g' $GP

# Standard MUMmer colors:
# Forward = red, Reverse = blue
sed -i 's/lc rgb "black"/lc rgb "red"/1' $GP
sed -i 's/lc rgb "black"/lc rgb "blue"/2' $GP

# Render plot
gnuplot $GP

# Coords output
show-coords -rcl \
  kosuzu_v_wm82_chr8_regionA.filtered.delta > kosuzu_v_wm82_chr8_regionA.coords
```

downloaded the png, theres an inversion at one of my qtls
<img width="663" height="663" alt="image" src="https://github.com/user-attachments/assets/3ca29a35-03f6-4ff7-9a6c-eedb5c5fcce8" />

identify the inversed bits
```
awk 'NR>5 && $1 ~ /^[0-9]+$/ && $3 > $4' \
> kosuzu_v_wm82_chr8_regionA.coords > reverse_alignments.txt
``` 

based on the picture, there's a big inversion a bit before relative position 7,000,000
Kosuzu start | Kosuzu end | Wm82 start | Wm82 end | Alignment length (Kosuzu) | Alignment length (Wm82) | Percent identity
-- | -- | -- | -- | -- | -- | -- 
 6841047 | 6875076  |  6755303 | 6789241  |    34030  |  33939  |    99.55  
 6881275 | 6886479  |  6796166 | 6801391  |     5205  |   5226  |    98.57 
 6898299 | 6911759  |  6868796 | 6882305  |    13461 |   13510  |    97.58  
 6947557 | 6954701  |  6852444 | 6845390  |     7145  |   7055  |    **95.89**
 6953767 | 6968264  |  6836979 | 6822495  |    14498  |  14485  |    **96.88**
 6957795 | 6963254  |  6811842 | 6817350  |     5460  |   5509  |    **90.48** 
 6968445 | 6990438  |  6916342 | 6938321  |    21994  |  21980  |    98.10 
 6990423 | 7036219  |  6938428 | 6984029  |    45797 |   45602  |    98.72  
 7040051 | 7070030  |  6986346 | 7016290  |    29980 |   29945  |    98.87  
 7075832 | 7085619  |  7023841 | 7033583  |     9788   |  9743  |    99.22  


for 90% one
Genome | Absolute coordinates
-- | --
Kosuzu | 16,188,665–16,194,124
Williams 82 | 16,042,712–16,048,220



<img width="1490" height="900" alt="image" src="https://github.com/user-attachments/assets/b3514ee0-088f-472e-a8c1-46abe5d6594c" />

### next steps ###
I think next steps are to isolate the inverted region and the gap at the other QTL to figure out their range and continuity... idk
