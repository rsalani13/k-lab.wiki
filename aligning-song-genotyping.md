the UT breeding lines were genotyped by the song lab but the existing labels (assigned based on Wm82 v4) dont correspond with those that we have from soybase (based on wm82 v2).

I've run into some issues trying to get them aligned. I'll be using supplementary table 2 from Song 2024 to line them up. 

In my song genotype table, the labels are
```
Gm01_10015701_G_A
```

The numbers corresponds to the numbers in song2024 table2 _Column B_

The values i need to switch it to are in _Column A_ , except they need "ss" added before the number in order to match what we have in my soybase table. 

### prep ###

i already have the song file w the lines being renamed to their correct names, and the mitochondrial DNA and scaffolding is removed.

I have an R script called simple_merge.r that can be used to combine tables based on SNP ID. 

The main table needs to be hapmap format. The table that is being added needs to just have the column name "rs#" with the ss________ SNP ID.

> the issue in the past has been misaligning the IDs based on differing Wm82 versions. hopefully we can get it right this time

### work ###
```
#!/lustre/isaac24/scratch/rsalani/envs/klab_env/bin/Rscript

#call cata.table package
library(data.table)

#import table
import_table_function <- function(data_file) {
        data_table <- fread(data_file, sep='\t', na.string=character())
        return(data_table)
}

#function to remove a column based on its name
#dont touch this
remove_column <- function(data_table, column_name) {
  data_table[, (column_name) := NULL]
  return(data_table)
}



#this is where you switch out the variable for the files listed in functions
data_table <- import_table_function("song_DNA_withIDs.csv")

updated_table <- remove_column(data_table, c("SNP_ID","chrom","pos???","Alleles"))

print(names(data_table))

fwrite(updated_table, "pt1_song_wRSonly.csv")
```

sed -i 's/--/NN/g' pt1_song_wRSonly.csv

## ignore all of that ^ ##
### start from scratch :( ###
resources are in the aligning_songfinal folder...
