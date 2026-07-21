# Workflow_thesis-

# Getting to know taxonomy data

## Loading libraries
```r
library(tidyverse)   # core data manipulation and plotting
library(tidylog)     # prints a summary of every operation (useful for checking what changed)
library(openxlsx)    # read/write Excel files
library(readr)       # fast file reading
```
## Creating a table & print it
```r
my_table <- tibble(
  col_a = 1:5,
  col_b = letters[1:5],
  col_c = seq(10, 50, by = 10),
  class = c("Alphaproteobacteria", "Gammaproteobacteria", "Gemmatimonaadota")
)
print(my_table)
```
## Filtering table
```r
filtered_table <- my_table %>% #pipe means "and then" 
  filter(class == "Alphaproteobacteria" | class == "Gammaproteobacteria") %>%
  glimpse()   #glimpse() shows columns as rows -> useful for wide tables

dim(filtered_table)  # check dimensions ->rows and columns
```
## Loading and splitting GTDB taxonomy

#split taxonomic levels from one semicolon into separate columns with seperate wider delim() 
#c indicates class levels in GTDB naming
```r
bacterial_taxonomy <- read_tsv("bac120_taxonomy.tsv", col_names = FALSE) %>%
  separate_wider_delim(
    delim = ";", X2,
    names = c("domain", "phylum", "class", "order", "family", "genus", "species")
  ) %>%
  glimpse()
```
## Counting genomes per phylum
```r
phylum_count <- bacterial_taxonomy %>%
  group_by(phylum) %>%
  count() %>%
  arrange(desc(n)) %>%
  print()
```
## Counting genomes per class
```r
class_count <- bacterial_taxonomy %>%
  group_by(class) %>%
  count() %>%
  arrange(desc(n)) %>%
  print()
```
## Filtering for Alpha- and Gammaproteobacteria
```r
alpha_gammaproteobacteria <- bacterial_taxonomy %>%
  filter(class == "c__Alphaproteobacteria" | class == "c__Gammaproteobacteria") %>%
  glimpse()
```
## Exporting accessions for those classes
```r
accession_alpha_gamma <- alpha_gammaproteobacteria %>%
  select(X1) %>%
  print() %>%
  write_tsv("accession_gamma.tsv", col_names = FALSE)
```
# Preparation of accessions 

## Cleaning accession numbers in R studio
```r
setwd("/Users/fia/Desktop/Bachelor thesis folder")
library(tidyverse)

bacterial_taxonomy <- read_tsv("bacterial_phyla_first_Sofia.tsv", col_names = FALSE)
```
#Remove GB_ and RS_ prefixes from accession column
```r
acessions_taxonomy <- bacterial_taxonomy %>%
  select(X1) %>%
  mutate(X1 = str_replace(X1, "GB_", "")) %>%
  mutate(X1 = str_replace(X1, "RS_", "")) %>%
  print()

write_csv(acessions_taxonomy, "acessions_taxonomy.csv", col_names = FALSE)
```
## Downloading genomes in Bash
```r
conda activate datasets_hmmer  # activate environment with datasets and hmmer tools

cat acessions_taxonomy.csv | while read i
do
  datasets download genome accession $i --include protein --filename ${i}.zip
done
```
## Unzipping all downloaded files
```r
while read accession; do
  unzip "${accession}.zip" -d "$accession"
done < accessions.csv
```
#datasets is an NCBI command-line tool. --include protein downloads the .faa (protein FASTA) file. Each genome is saved as a separate zip file named by its accession

## Test run with random genome selection

#Before running on all genomes, a test was done with 10 randomly selected genomes to check the file structure and renaming process.
```r
mkdir test
mv GCF* test          # move all GCF folders into test/
cd ~/Desktop/Bachelor\ thesis\ folder/test
```
## Renameing protein.faa files to use accession name
```r
for file in */*; do
  mv "$file" "${file%/*.faa}/${file%/*.faa}"
done
```
## Copying all protein files into a single 'all' folder
```r
mkdir all
for file in */*; do
  cp -n "$file" all/
done
```
## Renameing files in all/ to .faa extension
```r
for file in all/*; do
  *mv "$file" "${file%.*}".faa
done
```
## Merging modified .faa files and verifying them
```r
cat *_modified.faa > merged_bacteria.faa
```
### Checking how many unique genomes are in the merged file
```r
grep '^>' merged_bacteria.faa | cut -d'|' -f1 | uniq | wc -l
```
# HMMer screening for GvpA

## Running hmmersearch on all .faa files
```r
mkdir results

find . -type f -name '*.faa' | while read -r faa; do
  accession=$(basename "$(dirname "$faa")")
  stem=$(basename "$faa" .faa)
  outfile="results/${accession}.${stem}.gvpa.txt"
  echo "Running hmmsearch on $faa -> $outfile"
  hmmsearch gvpa.hmm "$faa" > "$outfile"
```
#hmmsearch compares each protein sequence against the GvpA HMM profile

#e-value measures how likely a match is by chance —> lower = better 

#score summarises match quality —> higher = better

#genomes with multiple GvpA-like proteins appear multiple times in the output.

## Merging and cleaning hmmsearch output in Bash

#### Merging and removing hashtags 

#merging all files into one and removing hashtags
```r
find . -type f -name '*.txt' | xargs grep -v '#' > all_hmmersearch_nohashtags.txt
```
### Replacing spaces with a single tab 
```r
sed 's/ \+/\t/g' all_hmmersearch_nohashtags.txt > all_hmmsearch_nohashtags_tidy.txt
```
#sed -> stream editor that modifies text
#s/ \+/\t/g -> replaces one or more spaces with a tab character

## Loading hmmsearch results in R studio
```r
library(readr)

all_hmmsearch_nohashtags_tidy <- read_delim(
  "Desktop/Bachelor thesis folder/all_hmmsearch_nohashtags_tidy.txt",
  delim = "\t", escape_double = FALSE, col_names = FALSE, trim_ws = TRUE
)

View(all_hmmsearch_nohashtags_tidy)  # open table viewer
```
# Analysing HMMer results & Taxonomy in R studio
```r
setwd("/Users/fia/Desktop/Bachelor thesis folder")
library(tidyverse)
library(tidylog)
```
## Loading hmmer results
```r
all_hmmsearch_nohashtags_tidy <- read_delim(
  "all_hmmsearch_nohashtags_tidy.txt",
  delim = "\t", escape_double = FALSE, col_names = FALSE, trim_ws = TRUE
)
```
## Filtering 
```r
hmm_search_filtered <- all_hmmsearch_nohashtags_tidy %>%
  filter(X6 >= 95) %>%
  mutate(overlap = str_sub(X1, start = 1, end = 13))  # first 13 chars = GCF accession
```
## Loading updated taxonomy file(from Vojtech)
```r
bacterial_tax <- read_tsv("bac_taxonomy_gtdb_ncbi.tsv")
```
## Joining and adding taxonomy info to hmmer hit
```r
hmm_taxonomy <- left_join(hmm_search_filtered, bacterial_tax, by = "overlap")
```
## Checking number of hits that have unmatched taxonomies
```r
sum(is.na(hmm_taxonomy$phylum))
```
#str_sub()-> extracts a substring

# Creating a plot in R studio

## Creating a bar chart
```r
hmm_taxonomy %>%
  filter(!is.na(phylum)) %>%
  count(phylum) %>%
  ggplot(aes(x = reorder(phylum, n), y = n)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_minimal() +
  labs(x = "Phylum", y = "Number of hits", title = "HMM hits per bacterial phylum")
  ```
  ![Rplot02](https://hackmd.io/_uploads/SJgqawgqWx.png)


## Creating a point chart 
```r
ggplot(aes(x = reorder(phylum, n), y = n, fill = phylum)) +
  geom_point(size = 5, alpha = 1, shape = 22, color = "black") +
  coord_flip() +
  theme(panel.grid.minor = element_blank(),
```
#reorder(phylum, n)-> sorts the phyla by count 

#coord_flip()-> rotates axes that phylum names appear horizontally

#theme_minimal()-> removes the grey background

#RColorBrewer-> insert color palette

![plot_polished](https://hackmd.io/_uploads/HkR_TPl9-l.jpg)




## Exporting GvpA - positive accessions for GFF download

### Exporting unique accessions of genomes with GvpA hits
```r
unique_accessions <- distinct(hmm_search_filtered, overlap)
write_tsv(unique_accessions, "gvp_positive_accessions.tsv", col_names = FALSE)
```
# Downloading & preparing GFF files

## Error step

### Downloading GFF files from NCBI
```r
conda activate datasets_hmmer

datasets download genome accession \
  --inputfile gvp_positive_accessions.tsv \
  --dehydrated --filename my-genomes.zip --include gff3
```
### Unzipping placeholder
```r
Unzip the placeholder
unzip my-genomes.zip -d my-genomes
```
### Rehydrateing
```r
datasets rehydrate --directory my-genomes
```
#Only 15,616 of 15,618 genomes downloaded successfully on first attempt. datasets rehydrate was run again to fetch the missing 2, but there were commands missing and it didn't work!

## "Downloading" files

#GFF files were transferred from the server to an external disc

## Adding GCF accession column to each GFF file
```r
for file in ./*/*.gff; do
  parent_dir=$(dirname "$file")
  parent_name=$(basename "$parent_dir")
  renamed="${parent_dir}/${parent_name}.gff"
  ```
## Rename the file to match its folder name
```r      
mv -- "$file" "$renamed"
```
## Add GCF accession as first column using awk
```r
  awk -v fname="$parent_name" 'BEGIN{FS=OFS="\t"} {print fname"\t"$0}' \
    "$renamed" > "${parent_dir}/${parent_name}_modified.gff"
done
```


#awk-> awk reads each row of the GFF file and prints the genome accession 

#followed by tab and original row -> effectively inserts a new first column containing the GCF identifier.

## Merging all modified GFF files

### Incomplete merge 
```r
find . -name "*_modified.gff" -print0 | xargs -0 cat > Volumes/Crucial\ X9/data/merged_gff.gff#
```
#first merge command produced a file with only 6,777 unique GCF accessions instead of the expected 15,618. 

#find . uses a relative path instead of absolute path

#output path is missing a leading / —> writes to Volumes/... instead of /Volumes/... -> saving file in wrong location

### Fixed merged command
```r
find /Volumes/Crucial\ X9/data/ -name "*_modified.gff" -print0 | xargs -0 cat > /Volumes/Crucial\ X9/data/merged_gff_new.gff
```
## Removing comment lines
```r
grep -v "^#" /Volumes/Crucial\ X9/data/merged_gff_new.gff > /Volumes/Crucial\ X9/data/merged_gff_nohashtags.gff
```
## Filtering CDS rows
```r
awk -F"\t" '$4 == "CDS"' /Volumes/Crucial\ X9/data/merged_gff_nohashtags.gff > /Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds_new.gff
```
#filtering for CDS rows keeps only protein-coding sequences -> needed to identify chromosomal positions of GvpA genes

# Joining GFF with HMmer Results

## R script -> Error

### First try did not merge correctly
```r
setwd("/Volumes/Crucial X9/data/")
library(tidyverse)

gff_table <- read_tsv("merged_gff_nohashtags_cds.gff", comment = "#", col_names = F)

cleaned_gff <- gff_table %>%
  filter(X4 == "CDS") %>%
  select(genome_id = X1, type = X4, start = X5, end = X6, accession = X10)

hmm_table <- read_tsv("hmm_taxonomy_final.tsv")
final_data <- left_join(cleaned_gff, hmm_table, by = "accession")
write_tsv(final_data, "gvp_genes_positions_taxonomy.tsv")
```
#join was by a single 'accession' column-> accession in the GFF (protein_id=WP_...) & in hmm table (GCF_...|WP_...) were in different formats-> nothing matched

### Second try -> splitting accession into two columns
```r
cleaned_gff <- gff_table %>%
  filter(X4 == "CDS") %>%
  select(genome_id = X1, type = X4, start = X5, end = X6, accession = X10) %>%
  separate_wider_delim(accession, delim = "|", names = c("column_a", "column_b"))
```
#Split accession column in hmm table
```r
hmm_table <- read_tsv("hmm_taxonomy_final.tsv") %>%
  separate_wider_delim(accession, delim = "|", names = c("column_a", "column_b"))

final_data <- left_join(cleaned_gff, hmm_table, by = c("column_a", "column_b"))
```
#R could not load 18GB of GFF files-> read tsv hung for hours

### Third try -> using fread() from data.table
```r
library(data.table)

gff_table <- fread(
  cmd = "grep -v '^#' merged_gff_nohashtags_cds.gff",
  sep = "\t", header = FALSE,
  select = c(1, 4, 5, 6, 10)  # only load needed columns
)

cleaned_gff <- gff_table[V4 == "CDS"] %>% 
```
#still hung for hours without comlpeting 

## Bash pipeline for joining

### Incomplete joining
```r
awk -F'\t' 'NR==FNR {
    key = $1;
    hmm[key] = $0
    next
}
FNR==1 { next }
{
    split($10, a, "protein_id=");
    split(a[2], b, ";");
    wp = b[1];
    key = $1 "|" wp;
    if (key in hmm)
        print $1 "\tCDS\t" $5 "\t" $6 "\t" hmm[key]
}' \
/Volumes/Crucial\ X9/data/hmm_taxonomy_final.tsv \
/Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds.gff \
> /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy.tsv
```
#file was created but empty-> nothing was merged

### Complete joining
```r
awk -F'\t' 'NR==FNR {
    if (NR==1) next;
    split($1, a, "|");
    gcf = a[1]; wp = a[2];
    hmm[$1] = $0;
    next
}
{
    split($10, a, "protein_id=");
    split(a[2], b, ";");
    wp = b[1];
    split($1, c, ".");
    key = c[1] "|" wp;
    if (key in hmm)
        print $1 "\tCDS\t" $5 "\t" $6 "\t" hmm[key]
}' \
/Volumes/Crucial\ X9/data/hmm_taxonomy_final.tsv \
/Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds.gff \
> /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy.tsv
```
# Identification of unmerged rows

# Finding unmerged rows
```r
awk -F'\t' 'NR==FNR {
    seen[$1] = 1;   # key by column 1 of merged file
    next
}
FNR==1 { print; next }
{
    if (!($1 in seen))
        print
}' \
/Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy.tsv \
/Volumes/Crucial\ X9/data/hmm_taxonomy_final.tsv \
> /Volumes/Crucial\ X9/data/unmerged_hmm_rows.tsv

wc -l /Volumes/Crucial\ X9/data/unmerged_hmm_rows.tsv
```
#24160-> same as whole hmm file —> nothing matched!

## Using column 5 of merged file as key
```r
/Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy.tsv | cut -f1,5

GCF_000013205|WP_011429717.1 -> 0 hits in gff
```
#WP accession was absent from GFF file for that genome —> no code error.

## Comparing unique GCF counts across files

#Unique GCFs in hmm table
```r
cut -f1 /Volumes/Crucial\ X9/data/hmm_taxonomy_final.tsv | cut -d'|' -f1 | sort -u | wc -l
```
#Unique GCFs in GFF file (merged — first attempt)
```r
cut -f1 /Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds.gff | sort -u | wc -l
```
#GFF merge was incomplete (only 6,777 of 15,618 genomes)
#redone with absolute path

## Final results

![Screenshot 2026-03-24 at 10.28.42](https://hackmd.io/_uploads/BJrLKRyiZx.png)

# Identifying and fixing column alignment issues

#Background:
The merged output file had a text description column (from the hmm table) that contained spaces. Since the file is tab separated, these spaces caused the description to split into multiple columns, pushing all taxonomy columns out of alignment for 5,416 rows. This was identified by checking whether column X30 contained the expected GCF accession.

## Step 1 — Identify misaligned rows in R
```r
# rows where X33 does not start with p__ = taxonomy columns are shifted
parsing_issue <- data %>%
  filter(!str_starts(X33, "p__"))

# rows where X30 correctly starts with GCF_ = properly aligned
table1 <- data %>%
  filter(str_starts(X30, "GCF_"))

# rows where X30 does NOT start with GCF_ = misaligned (5,416 rows)
table2 <- data %>%
  filter(!str_starts(X30, "GCF_"))

# save misaligned rows for inspection
write_tsv(table2, "table2.tsv")
```

## Step 2 — Fix alignment with awk (Bash)
```bash
# Takes first 22 columns fixed, collapses variable middle into one description
# column, then takes last 11 columns fixed
# Result: every row has the same number of columns regardless of description length
awk -F'\t' 'BEGIN{OFS="\t"}
NR==1 { print $0; next }
{
  n = NF
  left = ""
  for (i = 1; i <= 22; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-10; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 23; i <= n-11; i++) desc = desc (i>23 ? " " : "") $i
  print left OFS desc right
}' /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_new.tsv \
> /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv
```

### Step 3 — Verify the fix
```bash
# Check the fixed file has the same number of rows
wc -l /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv
# Expected: 24728

# Check the first two rows look correct
head -2 /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv | cat
```

## Result
The fixed file `gvp_genes_positions_taxonomy_fixed.tsv` has 24,728 rows with consistent column alignment throughout. All subsequent R plots use this fixed file.



# Creating plots in R studio

## Loading data and calculating gene length
```r
data <- read_tsv("gvp_genes_positions_taxonomy_new.tsv", col_names = FALSE) %>%
  rename(
    genome_id = X1,
    type      = X2,
    start     = X3,
    end       = X4,
    hmm_key   = X5,
    hmm_score = X10
  ) %>%
  mutate(length = end - start) #length is end - start
```

## Overall summary statistics
#printed to console — mean, median, SE, min, max of all gene lengths
```r
overall_statistics <- data %>%
  summarise(
    mean   = mean(length, na.rm = TRUE),
    median = median(length, na.rm = TRUE),
    se     = sd(length, na.rm = TRUE) / sqrt(n()),
    min    = min(length, na.rm = TRUE),
    max    = max(length, na.rm = TRUE),
    n      = n()
  )
print(overall_statistics)
```

## Per genome statistics

#calculates mean, median, SE, max and gene count per genome
```r
per_genome_stats <- data %>%
  group_by(genome_id) %>%
  summarise(
    mean       = mean(length, na.rm = TRUE),
    median     = median(length, na.rm = TRUE),
    se         = sd(length, na.rm = TRUE) / sqrt(n()),
    max        = max(length, na.rm = TRUE),
    gene_count = n()
  )
```

## Plot 1 — CDS length distribution histogram
```r
plot1_length_hist <- ggplot(data, aes(x = length)) +
  geom_histogram(binwidth = 50, fill = "#9ecae1", color = "white", alpha = 0.85) +
  theme_minimal() +
  labs(title = "CDS length distribution of GvpA hits",
       x = "Gene length (bp)", y = "Number of genes") +
  xlim(0, 800)
ggsave("plot1_length_histogram.pdf", plot1_length_hist, width = 7, height = 4)
  )
```

## Plot 2 — Gene count per genome boxplot
```r
plot2_gene_boxplot <- ggplot(per_genome_stats, aes(y = gene_count)) +
  geom_boxplot(fill = "#a6bddb", color = "#1F4E79", alpha = 0.8, width = 0.4) +
  theme_minimal() +
  labs(title = "Distribution of GvpA gene count per genome",
       x = "", y = "Number of GvpA genes per genome")
ggsave("plot2_gene_count_boxplot.pdf", plot2_gene_boxplot, width = 5, height = 6)
```

## Plot 3 — Gene length statistics per genome
#shows mean, median and max per genome as boxplots → coord_cartesian limits y axis without removing outliers
```r
plot3_per_genome <- per_genome_stats %>%
  pivot_longer(cols = c(mean, median, max), names_to = "statistic", values_to = "value") %>%
  ggplot(aes(x = statistic, y = value)) +
  geom_boxplot(fill = "#9ecae1", color = "#1F4E79", alpha = 0.85) +
  coord_cartesian(ylim = c(0, 700)) +
  theme_minimal() +
  labs(title = "Gene length statistics per genome",
       x = "Statistic", y = "Gene length (bp)")
ggsave("plot3_per_genome_stats.pdf", plot3_per_genome, width = 6, height = 4)
```

## Plot 4 — HMM score histogram
```r
plot4_hmm_hist <- ggplot(data, aes(x = hmm_score)) +
  geom_histogram(binwidth = 5, fill = "#a6bddb", color = "white", alpha = 0.85) +
  theme_minimal() +
  labs(title = "HMM score distribution of GvpA hits",
       x = "HMM score", y = "Number of hits")
ggsave("plot4_hmm_score_histogram.pdf", plot4_hmm_hist, width = 8, height = 5)
```

## Plot 5 — Top 10 genomes by gene count
#coord_flip() → GCF names on y axis so they are readable
```r
top10_genomes <- per_genome_stats %>%
  arrange(desc(gene_count)) %>%
  slice_head(n = 10)

plot5_top10_bar <- ggplot(top10_genomes, aes(x = reorder(genome_id, gene_count), y = gene_count)) +
  geom_bar(stat = "identity", fill = "#a6bddb", color = "#1F4E79", alpha = 0.85) +
  coord_flip() +
  theme_minimal() +
  labs(title = "Top 10 genomes by GvpA gene count",
       x = "Genome (GCF accession)", y = "Number of GvpA genes")
ggsave("plot5_top10_genomes_barplot.pdf", plot5_top10_bar, width = 8, height = 5)
```

# Identifying names of top 10 genomes

#checking which column contains taxonomy
```r
colnames(data)
```
#show us what's in those columns 
```r
data %>% select(genome_id, X32, X33, X34, X35, X36, X37, X38) %>% head(3)
```
#get taxonomy for top 10 genomes
```r
top10_taxonomy <- data %>%
  filter(genome_id %in% top10_genomes$genome_id) %>%
  select(genome_id, phylum = X33, class = X34, genus = X37, species = X38) %>%
  distinct()

print(top10_taxonomy)
```
# Parsing issue resolving 

```r
awk -F'\t' 'BEGIN{OFS="\t"}
NR==1 { print $0; next }
{
  n = NF
  # left fixed: cols 1-22
  left = ""
  for (i = 1; i <= 22; i++) left = left (i>1 ? OFS : "") $i
  # right fixed: last 11 cols
  right = ""
  for (i = n-10; i <= n; i++) right = right OFS $i
  # middle = description
  desc = ""
  for (i = 23; i <= n-11; i++) desc = desc (i>23 ? " " : "") $i
  print left OFS desc right
}' table2.tsv > table2_fixed.tsv
```

# Creating plots in R studio

## Loading data and calculating gene length
```r
# load fixed file and rename key columns
data <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE) %>%
  rename(
    genome_id = X1,
    type      = X2,
    start     = X3,
    end       = X4,
    hmm_key   = X5,
    hmm_score = X10
  ) %>%
  mutate(length = end - start) # length is end - start
```

## Overall summary statistics
```r
# mean, median, SE, min, max of all gene lengths — printed to console
overall_statistics <- data %>%
  summarise(
    mean   = mean(length, na.rm = TRUE),
    median = median(length, na.rm = TRUE),
    se     = sd(length, na.rm = TRUE) / sqrt(n()),
    min    = min(length, na.rm = TRUE),
    max    = max(length, na.rm = TRUE),
    n      = n()
  )
print(overall_statistics)
```

## Per genome statistics
```r
# calculates mean, median, SE, max and gene count per genome
per_genome_stats <- data %>%
  group_by(genome_id) %>%
  summarise(
    mean       = mean(length, na.rm = TRUE),
    median     = median(length, na.rm = TRUE),
    se         = sd(length, na.rm = TRUE) / sqrt(n()),
    max        = max(length, na.rm = TRUE),
    gene_count = n()
  )
print(per_genome_stats)
```

## Plot 0 — Overall mean and median bar chart
```r
summary_long <- overall_statistics %>%
  select(mean, median) %>%
  pivot_longer(everything(), names_to = "statistic", values_to = "value")

plot_overall <- ggplot(summary_long, aes(x = statistic, y = value)) +
  geom_bar(stat = "identity", fill = "#2E75B6", color = "#1F4E79", alpha = 0.85, width = 0.5) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14)) +
  labs(title = "Overall mean and median of GvpA gene lengths",
       x = "Statistic", y = "Gene length (bp)")
plot_overall
ggsave("plot0_overall_stats.pdf", plot_overall, width = 5, height = 5)
```

## Plot 1 — CDS length distribution histogram
```r
# binwidth = 10 for finer resolution; xlim cuts off rare outliers above 800bp
plot1_length_hist <- ggplot(data, aes(x = length)) +
  geom_histogram(binwidth = 10, fill = "#9ecae1", color = "white", alpha = 0.85) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14)) +
  labs(title = "CDS length distribution of GvpA hits",
       x = "Gene length (bp)", y = "Number of genes") +
  xlim(0, 800)
plot1_length_hist
ggsave("plot1_length_histogram.pdf", plot1_length_hist, width = 7, height = 4)
```

## Plot 2 — Gene count per genome boxplot
```r
plot2_gene_boxplot <- ggplot(per_genome_stats, aes(y = gene_count)) +
  geom_boxplot(fill = "#a6bddb", color = "#1F4E79", alpha = 0.8, width = 0.4) +
  theme_minimal() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14)) +
  labs(title = "Distribution of GvpA gene count per genome",
       x = "", y = "Number of GvpA genes per genome")
plot2_gene_boxplot
ggsave("plot2_gene_count_boxplot.pdf", plot2_gene_boxplot, width = 5, height = 6)
```

## Plot 3 — Per genome mean and median boxplot
```r
# only mean and median shown; coord_cartesian zooms in without removing outliers
plot3_per_genome <- per_genome_stats %>%
  pivot_longer(cols = c(mean, median), names_to = "statistic", values_to = "value") %>%
  ggplot(aes(x = statistic, y = value)) +
  geom_boxplot(fill = "#9ecae1", color = "#1F4E79", alpha = 0.85) +
  coord_cartesian(ylim = c(0, 700)) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14)) +
  labs(title = "Gene length statistics per genome",
       x = "Statistic", y = "Gene length (bp)")
plot3_per_genome
ggsave("plot3_per_genome_stats.pdf", plot3_per_genome, width = 5, height = 4)
```

## Plot 4 — HMM score histogram
```r
# binwidth = 1 for finer resolution
plot4_hmm_hist <- ggplot(data, aes(x = hmm_score)) +
  geom_histogram(binwidth = 1, fill = "#a6bddb", color = "white", alpha = 0.85) +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14)) +
  labs(title = "HMM score distribution of GvpA hits",
       x = "HMM score", y = "Number of hits")
plot4_hmm_hist
ggsave("plot4_hmm_score_histogram.pdf", plot4_hmm_hist, width = 8, height = 5)
```

## Plot 5 — Top 10 genomes by GvpA gene count
```r
# get top 10 genomes by gene count
top10_genomes <- per_genome_stats %>%
  arrange(desc(gene_count)) %>%
  slice_head(n = 10)

# get taxonomy for top 10 — X32 = genus, X33 = species in fixed file
top10_taxonomy <- data %>%
  filter(genome_id %in% top10_genomes$genome_id) %>%
  select(genome_id, phylum = X33, species = X33) %>%
  distinct(genome_id, .keep_all = TRUE)

# build clean label: species + GCF accession to make each bar unique
label_table <- top10_taxonomy %>%
  mutate(
    species_clean = str_replace(species, "s__", ""),
    label = species_clean
  ) %>%
  select(genome_id, label)

top10_plot_data <- top10_genomes %>%
  select(genome_id, gene_count) %>%
  left_join(label_table, by = "genome_id") %>%
  mutate(label = paste0(label, "\n(", genome_id, ")"))

plot5_top10_named <- ggplot(top10_plot_data,
    aes(x = reorder(label, gene_count), y = gene_count)) +
  geom_bar(stat = "identity", fill = "#a6bddb", color = "#1F4E79", alpha = 0.85) +
  coord_flip() +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 14),
        axis.text.y = element_text(size = 8)) +
  labs(title = "Top 10 genomes by GvpA gene count",
       x = "Species", y = "Number of GvpA genes")
plot5_top10_named
ggsave("plot5_top10_named.pdf", plot5_top10_named, width = 11, height = 6)
```

# Filtering GvpA sequences for phylogenetic tree

## Background
From the faa file containing ~47,000 sequences with any GvpA hit, 
the goal is to filter this down to the 24,728 high-confidence hits (score >= 95) 
that are in the final joined table, to use as input for the phylogenetic tree.

### Step 1 — Extract hmm_key column in R
```r
# extracted all unique protein IDs from the final data table
# hmm_key format is GCF_xxxxxx|WP_xxxxxx — matches the faa file headers
hmm_keys <- data %>%
  select(hmm_key) %>%
  distinct()

write_tsv(hmm_keys, "/Volumes/Crucial X9/data/hmm_keys_24728.txt", col_names = FALSE)
```
This created a plain text file with one protein ID per line, 
used by seqkit to know which sequences to keep.

### Step 2 — Check faa file header format (Bash)
```bash
# verify that the header format matches the hmm_key format
head -5 /Volumes/Crucial\ X9/data/all_sequences_with_any_hit_from_gvpa.faa
```
Result confirmed headers use the same format as hmm_key:
`>GCF_000005825|WP_012960856.1 MULTISPECIES: gas vesicle protein...`

### Step 3 — Install seqkit (Bash)
```bash
# seqkit is a tool for manipulating fasta/fastq files
# installed Homebrew first 
brew install seqkit
```

### Step 4 — Filtering sequences with seqkit (Bash)
```bash
#-f flag takes a file of pattern IDs to search for
# keeps only sequences whose header matches an ID in hmm_keys_24728.txt
seqkit grep -f /Volumes/Crucial\ X9/data/hmm_keys_24728.txt \
  /Volumes/Crucial\ X9/data/all_sequences_with_any_hit_from_gvpa.faa \
  > /Volumes/Crucial\ X9/data/gvpa_filtered_24728.faa
```

### Step 5 — Verifying result (Bash)
```bash
# counted sequences in filtered file (> marks every header line in fasta format)
grep -c "^>" /Volumes/Crucial\ X9/data/gvpa_filtered_24728.faa
```

### Results
- Patterns loaded: 24,137 unique protein IDs  
- Sequences in filtered file: 24,137  
- The difference from 24,728 rows in the data table is probably because some proteins 
appeared in multiple genomes. They only need one sequence in the faa file  
- Output file `gvpa_filtered_24728.faa` 

# Dereplication of GvpA sequences

## Background
IQ-TREE was slow on 24,137 sequences. Many were 100% identical, so dereplication
was performed to select one representative per identical group before alignment,
without losing any biological information.

## Step 1 — Install mmseqs2 (Bash)
```bash
brew install mmseqs2
```

## Step 2 — Run dereplication (Bash)
```bash
# --min-seq-id 1.0 groups only 100% identical sequences
# output prefix: gvpa_filtered_24728_derep
# mmseqs_tmp_derep: temporary working directory (created automatically)
mmseqs easy-cluster gvpa_filtered_24728.faa gvpa_filtered_24728_derep mmseqs_tmp_derep \
  --min-seq-id 1.0 --cov-mode 0 --seq-id-mode 1 --cluster-mode 2
```

## Step 3 — Check output (Bash)
```bash
# the representative sequences file is the input for alignment and IQ-TREE
grep -c ">" gvpa_filtered_24728_derep_rep_seq.fasta
```

## Result
- Input: 24,137 sequences
- Output (`gvpa_filtered_24728_derep_rep_seq.fasta`): **8,369 representative sequences**
- Reduction of ~65% by removing 100% identical duplicates
- File shared with Vojtěch for alignment and phylogenetic tree construction on the server

# Extracting neighbouring genes (+/- 2000 bp from GvpA hits)

### Background
For each GvpA hit in the final table we have the chromosomal start and end 
position. The goal is to find all other genes located within 2000 bp upstream 
and downstream of each GvpA hit by searching through the individual GFF files 
for each genome.

## Step 1 — Create the position window table in R
```r
# load the final joined table
genes_position <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE)

# select genome_id, start and end columns
# calculate window: start - 2000 and end + 2000
extracted_column<- genes_position %>%
  select(X1, X3,X4) %>%
  print()%>%
  mutate( X3 - 2000,X4 +2000)%>%
  print()%>%
  write_tsv("extracted_table.tsv", col_names = F)
```
Output: extracted_table.tsv with 5 columns:
genome_id, gvp_start, gvp_end, win_start, win_end

## Step 2 — Extract neighbouring genes from individual GFF files (Bash)
```bash
# for each GvpA hit, search the corresponding genome GFF file
# and extract all CDS genes within the +/- 2000 bp window
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    else
        echo "Missing GFF: $gff" >&2
    fi
done < "/Volumes/Crucial X9/data/extracted_table.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes.tsv"
```
Note: the gff file is passed directly to awk as an argument (not piped through 
grep) to avoid stdin consumption which caused the loop to stop working.

## Step 3 — Fix column alignment issue (Bash)
```bash
# the end position and attributes column were merged without a tab
# this awk script collapses the variable middle section back into one column
awk -F'\t' 'BEGIN{OFS="\t"}
{
  n = NF
  left = ""
  for (i = 1; i <= 7; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-1; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 8; i <= n-2; i++) desc = desc (i>8 ? " " : "") $i
  print left OFS desc right
}' "/Volumes/Crucial X9/data/neighbouring_genes.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv"
```

## Step 4 — Verify result (Bash)
```bash
# check number of rows
wc -l "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv"

# check first two rows look correct
head -2 "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv" | cut -f1,4,5,6,7
```

## Result
- Output file: neighbouring_genes_fixed.tsv
- Total rows: 4,601,004
- Each row contains: genome_id, feature type (CDS), start, end, strand, 
  and attributes including protein_id
- Confirmed correct for GCF_000005825.2 — neighbours include GvpN, GvpO 
  and GvpJ which are all known gas vesicle genes

  ## Extracting neighbouring genes — troubleshooting notes

### What went wrong and why

The first versions of the bash loop kept producing an empty output file (0 rows) 
despite the individual commands working correctly when tested manually.

The root cause was that **grep inside a while read loop consumes stdin**. 
In bash, when you pipe a file into a while loop with `done < file.tsv`, 
the loop reads the file through stdin. If any command inside the loop 
(like grep) also reads from stdin, it steals lines from the input file — 
causing the loop to stop after the first iteration or skip rows entirely.

**Attempts that failed:**
- Using `grep -v "^#" "$gff_file" | awk ...` inside the loop — grep consumed stdin
- Adding full quoted paths — did not fix the underlying stdin issue
- Using `< /dev/null` — did not work as expected in zsh

**What fixed it:**
Passing the GFF file directly to awk as an argument (`' "$gff"`) instead of 
piping through grep. This means awk reads the file itself rather than through 
stdin, so it cannot interfere with the loop's input. The `BEGIN { /^#/ { next } }` 
block inside awk handles the comment line skipping instead of grep.

**Other issues encountered:**
- The path `/Volumes/Crucial X9/data/` contains a space which caused 
  problems in some commands — fixed by always quoting paths with `" "`
- Column alignment issue in the output (end position and attributes merged 
  without tab) — fixed with the same awk column fix used earlier in the pipeline

# Extraction of neighbouring genes 2.0 
As GCF_900092015 showed 14000 matches we dicovered that there were 4 versions of this genome and 3 of them showed negative values at the start position. so we set the lower trashhold to 0 and extracted the table again as welll as repeated the following steps. 

## extracting the table without negative values
```r
setwd("/Volumes/Crucial X9/data/")
library(tidyverse)

genes_position <- read_tsv(("gvp_genes_positions_taxonomy_fixed.tsv"), col_names = FALSE)

#column X1,X3,X4

extracted_column<- genes_position %>%
  select(X1, X3,X4) %>%
  print()%>%
  mutate(start = pmax(0, X3 - 2000), end = pmax(0, X4 + 2000))%>%
  print()%>%
  write_tsv("extracted_table_complete.tsv", col_names = F)
```
## extracting neighbouring genes
```bash
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    else
        echo "Missing GFF: $gff" >&2
    fi
done < "/Volumes/Crucial X9/data/extracted_table_complete.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_positive.tsv"
```
## alignment issue
```bash
awk -F'\t' 'BEGIN{OFS="\t"}
{
  n = NF
  left = ""
  for (i = 1; i <= 7; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-1; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 8; i <= n-2; i++) desc = desc (i>8 ? " " : "") $i
  print left OFS desc right
}' "/Volumes/Crucial X9/data/neighbouring_genes_positive.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_fixed_positive.tsv"
```
## checking
```bash
wc -l "/Volumes/Crucial X9/data/neighbouring_genes_fixed_positive.tsv"
```
## removing dublicates
```r
neighbours <- read_tsv("/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv", col_names = FALSE)

nrow(neighbours)

# check how many unique rows there are
neighbours %>% distinct() %>% nrow()

neighbours_unique <- neighbours %>% distinct()

# verify
nrow(neighbours_unique)

# save the deduplicated file
write_tsv(neighbours_unique, "/Volumes/Crucial X9/data/neighbouring_genes_unique.tsv", col_names = FALSE)
```
## Preparing data for phylogenetic tree visualisation

### Background
Before visualising the phylogenetic tree in R using ggtree, several preparation 
steps were needed:
1. Extract chromosomal positions of GvpA hits with a +/- 2000 bp window
2. Find all neighbouring genes within that window from the individual GFF files
3. Fix column alignment issues
4. Remove duplicates
5. Join the 24K taxonomy table with the 8K dereplicated sequences to get 
   taxonomy for exactly the sequences in the tree

---

### Step 1 — Extract position window table in R
```r
setwd("/Volumes/Crucial X9/data/")
library(tidyverse)

genes_position <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE)

# select genome_id (X1), start (X3) and end (X4) columns
# calculate window: start - 2000 and end + 2000
# pmax(0, ...) prevents negative values for genes near the start of a contig
extracted_column <- genes_position %>%
  select(X1, X3, X4) %>%
  mutate(
    win_start = pmax(0, X3 - 2000),
    win_end   = X4 + 2000
  ) %>%
  write_tsv("extracted_table_complete.tsv", col_names = FALSE)
```

Note: 857 rows had win_start = 0 after the pmax() fix. These are genes located 
near the very start of a contig where subtracting 2000 would give a negative 
coordinate. Since GFF files use 1-based coordinates, 0 is not a valid position 
and would cause awk to match every CDS in the entire GFF file. This is handled 
in the bash step by clamping to 1.

---

### Step 2 — Extract neighbouring genes from individual GFF files (Bash)
```bash
# for each GvpA hit, search the corresponding genome GFF file
# and extract all CDS genes within the +/- 2000 bp window
# (( win_start < 1 )) && win_start=1 clamps any 0 values to 1
# the gff file is passed directly to awk (not piped through grep)
# to avoid stdin consumption which caused the loop to stop working
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    (( win_start < 1 )) && win_start=1
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    else
        echo "Missing GFF: $gff" >&2
    fi
done < "/Volumes/Crucial X9/data/extracted_table_complete.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_clamped.tsv"
```

Result: 4,601,004 rows

---

### Step 3 — Fix column alignment issue (Bash)
```bash
# the end position and attributes column were merged without a tab
# this awk script collapses the variable middle section back into one column
awk -F'\t' 'BEGIN{OFS="\t"}
{
  n = NF
  left = ""
  for (i = 1; i <= 7; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-1; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 8; i <= n-2; i++) desc = desc (i>8 ? " " : "") $i
  print left OFS desc right
}' "/Volumes/Crucial X9/data/neighbouring_genes_clamped.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_clamped_fixed.tsv"
```

Result: 4,601,004 rows — no rows lost, only column alignment fixed.
No duplicates found in this version (distinct() returned same number).

---

### Step 4 — Prepare fasta IDs for inner join (Bash)
```bash
# extract sequence IDs from the 8K dereplicated fasta file
# grep keeps only header lines (starting with >)
# sed removes the > character
# cut keeps only the ID before the first space
grep "^>" "/Volumes/Crucial X9/data/gvpa_filtered_24728_derep_rep_seq.fasta" | \
  sed 's/^>//' | cut -d' ' -f1 \
  > "/Volumes/Crucial X9/data/fasta_ids_8k.tsv"
```

Result: 8,369 unique protein IDs

---

### Step 5 — Inner join 24K taxonomy table with 8K sequences (R)
```r
# load the full 24K taxonomy table
data <- read_tsv("/Volumes/Crucial X9/data/gvp_genes_positions_taxonomy_fixed.tsv",
                 col_names = FALSE)

# load the 8K fasta IDs
fasta_ids <- read_tsv("/Volumes/Crucial X9/data/fasta_ids_8k.tsv", col_names = "X5")

# inner join — keeps only rows present in both tables
# X5 is the hmm_key column (GCF_xxxxxx|WP_xxxxxx format)
data_8k <- inner_join(data, fasta_ids, by = "X5")

# remove duplicates — keep one row per protein ID
data_8k_unique <- data_8k %>% distinct(X5, .keep_all = TRUE)

nrow(data_8k_unique)  # 8369

write_tsv(data_8k_unique, "/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv")
```

Result: 8,369 rows — one row per sequence, with full taxonomy attached

---

### Step 6 — Load tree and metadata in R (ggtree)
```r
library(ggtree)
library(ape)
library(tidyverse)

# read the tree — adjust the path to where you saved it
tree <- ape::read.tree("/Volumes/Crucial X9/data/tree_file_2.nwk")

# check it loaded correctly
print(tree)
length(tree$tip.label)

# load the taxonomy table
metadata <- read_tsv("/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv", col_names = FALSE) %>%
  select(label = X5, phylum = X28) %>%
  mutate(phylum = str_replace(phylum, "p__", ""))

# join tree with metadata and plot coloured by phylum
ggtree(tree, layout = "fan") %<+% metadata +
  geom_tippoint(aes(color = phylum), size = 0.5) +
  theme_tree2() +
  theme(legend.position = "right") +
  labs(color = "Phylum")

#check number of rows
metadata %>% filter(label %in% tree$tip.label) %>% nrow()
#result was 8369
```
### Load slow tree
```r
setwd("/Volumes/Crucial X9/data/")
library(RColorBrewer)
library(ggtree)
library(ape)
library(tidyverse)

# read the tree — adjust the path to where you saved it
tree <- ape::read.tree("/Volumes/Crucial X9/data/gvpa_filtered_24728_derep_rep_seq_aligned.fasta.treefile")

# check it loaded correctly
print(tree)
length(tree$tip.label)


# load the taxonomy table
metadata <- read_tsv("/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv", col_names = FALSE) %>%
  select(label = X5, phylum = X28) %>%
  mutate(phylum = str_replace(phylum, "p__", ""))

# join tree with metadata and plot coloured by phylum
ggtree(tree, layout = "fan") %<+% metadata +
  geom_tippoint(aes(color = phylum), size = 0.5)+
  theme_tree2() +
  theme(legend.position = "right") +
  labs(color = "Phylum")
```
## Neighbouring genes extraction 3.0 — contig ID filter

### Background
The previous extraction produced 4,601,004 rows which was too many. The issue 
was that some GvpA genes are located near the start of a contig (a DNA fragment). 
Since all contigs start from position 1, subtracting 2000 bp from a gene near 
the start would produce a window starting at 0 or a negative number. This caused 
awk to match CDS features across the entire contig or even across other contigs 
in the same genome, producing thousands of false neighbouring gene hits.

The fix: add the contig ID as an extra filter condition so that only genes on 
the exact same contig as the GvpA hit are included in the window search.

---

### Code 1 — Add contig ID to extracted table (Bash)
```bash
# for each GvpA hit in the extracted table, find which contig it belongs to
# by searching the corresponding GFF file for the exact start and end position
# contig ID is column 1 in the GFF file (e.g. NC_013791.2)
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v gid="$genome_id" \
            -v gs="$gvp_start" \
            -v ge="$gvp_end" \
            -v ws="$win_start" \
            -v we="$win_end" '
        /^#/ { next }
        $3 == "CDS" && $4 == gs && $5 == ge {
            print gid "\t" gs "\t" ge "\t" ws "\t" we "\t" $1
            exit
        }
        ' "$gff"
    fi
done < "/Volumes/Crucial X9/data/extracted_table_complete.tsv" \
> "/Volumes/Crucial X9/data/extracted_table_with_contig.tsv"
```

Result: 24,728 rows — same as input but with contig ID added as column 6.
Example row: GCF_000005825.2  3803711  3803971  3801711  3805971  NC_013791.2

## Clamping win_start to minimum of 1

### Background
After setting negative window start values to 0 using pmax(0, ...) in R, 
a further issue was discovered: a win_start value of 0 is still problematic 
in the bash loop. GFF files use 1-based coordinates — position 0 does not 
exist. When awk searches for features with $4 >= 0, it matches every single 
CDS feature in the entire contig since all positions are greater than or 
equal to 0.

This was discovered when genome GCF_900092015 showed approximately 14,000 
neighbouring gene matches — far more than biologically plausible. Investigation 
revealed the genome had 4 contig versions, 3 of which had GvpA genes starting 
near position 1, causing the subtracted window start to reach 0.

### Fix — clamp win_start to 1 inside the bash loop
```bash
# added as the first line inside the while loop
# (( win_start < 1 )) uses bash arithmetic evaluation
# if win_start is 0 or negative, it gets reset to 1 before being passed to awk
(( win_start < 1 )) && win_start=1
```

This line was added at the top of the while loop, before the gff path is 
defined:

```bash
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    (( win_start < 1 )) && win_start=1   # clamp to minimum of 1
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    fi
done < "/Volumes/Crucial X9/data/extracted_table_complete.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_clamped.tsv"
```

### Why this is separate from the pmax(0, ...) fix in R
- The R fix sets negative values to 0 — preventing negative numbers
- The bash fix sets 0 values to 1 — preventing the invalid GFF coordinate 0
- Both fixes together ensure win_start is always a valid GFF position (>= 1)

### Result
The clamping step alone did not reduce the row count significantly (4,601,004 
rows before and after) because only 857 rows had win_start = 0, and changing 
0 to 1 only shifts the window by 1 bp — not enough to exclude any genes. 
The real fix for the inflated row count came later with the contig ID filter 
(see Neighbouring genes extraction 3.0).
---

### Code 2 — Extract neighbouring genes with contig ID filter (Bash)
```bash
# same as before but with extra condition: $1 == cid
# this ensures only CDS features on the SAME contig as the GvpA hit are included
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end contig_id; do
    (( win_start < 1 )) && win_start=1
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" \
            -v cid="$contig_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $1 == cid && $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    else
        echo "Missing GFF: $gff" >&2
    fi
done < "/Volumes/Crucial X9/data/extracted_table_with_contig.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_contig.tsv"
```

---

### Fix column alignment (Bash)
```bash
awk -F'\t' 'BEGIN{OFS="\t"}
{
  n = NF
  left = ""
  for (i = 1; i <= 7; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-1; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 8; i <= n-2; i++) desc = desc (i>8 ? " " : "") $i
  print left OFS desc right
}' "/Volumes/Crucial X9/data/neighbouring_genes_contig.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_contig_fixed.tsv"

wc -l "/Volumes/Crucial X9/data/neighbouring_genes_contig_fixed.tsv"
```

---

### Result
| Version | Rows |
|---|---|
| Without contig filter | 4,601,004 |
| With contig filter | 143,783 |

The contig ID filter reduced the output by 97%, confirming that the previous 
high number was caused by windows spanning across entire contigs starting near 
position 0. The final output file is neighbouring_genes_contig_fixed.tsv.

## Extracting neighbouring gene accessions

### Background
Vojtěch requested a list of protein accessions for all neighbouring genes found 
in the clamped window, in the format GCF_xxxxxx|WP_xxxxxx. These accessions can 
be used for further analysis such as running MMseqs2 or searching for functional 
annotation of the neighbouring genes.

### Step 1 — Check which column contains the attributes
```r
neighbours <- read_tsv("/Volumes/Crucial X9/data/neighbouring_genes_contig_fixed.tsv", 
                       col_names = FALSE)

# check columns X8, X9, X10 to find the attributes column
neighbours %>% select(X8, X9, X10) %>% head(3)
```
Result confirmed that **X10** contains the attributes including `protein_id=`.

### Step 2 — Extract protein IDs and build accessions
```r
# extract protein_id from attributes column (X10)
# str_extract pulls out the protein_id value
# str_replace removes the protein_id= prefix
# paste0 combines the GCF accession (without version suffix) with the WP ID
# str_replace(X1, "\\..*", "") removes the version suffix from GCF (e.g. .2)
neighbour_ids <- neighbours %>%
  mutate(
    wp_id = str_extract(X10, "protein_id=([^;]+)") %>% 
            str_replace("protein_id=", ""),
    accession = paste0(str_replace(X1, "\\..*", ""), "|", wp_id)
  ) %>%
  select(accession) %>%
  distinct()  # keep only unique accessions

nrow(neighbour_ids)  # 134,989 unique accessions

write_tsv(neighbour_ids, "/Volumes/Crucial X9/data/neighbouring_gene_accessions.tsv", 
          col_names = FALSE)
```

### Result
- Output file: neighbouring_gene_accessions.tsv
- Total unique accessions: 134,989
- Format: GCF_xxxxxx|WP_xxxxxx (e.g. GCF_000005825|WP_012960862.1)
- These represent all unique neighbouring genes found within +/- 2000 bp 
  of every GvpA hit, filtered to the same contig

## Preparing data for phylogenetic tree visualisation

### Background
Before visualising the phylogenetic tree in R using ggtree, several preparation 
steps were needed:
1. Extract chromosomal positions of GvpA hits with a +/- 2000 bp window
2. Find all neighbouring genes within that window from the individual GFF files
3. Fix column alignment issues
4. Remove duplicates
5. Join the 24K taxonomy table with the 8K dereplicated sequences to get 
   taxonomy for exactly the sequences in the tree

---

### Step 1 — Extract position window table in R
```r
setwd("/Volumes/Crucial X9/data/")
library(tidyverse)

genes_position <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE)

# select genome_id (X1), start (X3) and end (X4) columns
# calculate window: start - 2000 and end + 2000
# pmax(0, ...) prevents negative values for genes near the start of a contig
extracted_column <- genes_position %>%
  select(X1, X3, X4) %>%
  mutate(
    win_start = pmax(0, X3 - 2000),
    win_end   = X4 + 2000
  ) %>%
  write_tsv("extracted_table_complete.tsv", col_names = FALSE)
```

Note: 857 rows had win_start = 0 after the pmax() fix. These are genes located 
near the very start of a contig where subtracting 2000 would give a negative 
coordinate. Since GFF files use 1-based coordinates, 0 is not a valid position 
and would cause awk to match every CDS in the entire GFF file. This is handled 
in the bash step by clamping to 1.

---

### Step 2 — Extract neighbouring genes from individual GFF files (Bash)
```bash
# for each GvpA hit, search the corresponding genome GFF file
# and extract all CDS genes within the +/- 2000 bp window
# (( win_start < 1 )) && win_start=1 clamps any 0 values to 1
# the gff file is passed directly to awk (not piped through grep)
# to avoid stdin consumption which caused the loop to stop working
while IFS=$'\t' read -r genome_id gvp_start gvp_end win_start win_end; do
    (( win_start < 1 )) && win_start=1
    gff="/Volumes/Crucial X9/data/${genome_id}/${genome_id}.gff"
    if [[ -f "$gff" ]]; then
        awk -F'\t' \
            -v ws="$win_start" \
            -v we="$win_end" \
            -v gid="$genome_id" '
        BEGIN { OFS="\t" }
        /^#/ { next }
        $3 == "CDS" && ($4 >= ws) && ($5 <= we) {
            print gid, $0
        }
        ' "$gff"
    else
        echo "Missing GFF: $gff" >&2
    fi
done < "/Volumes/Crucial X9/data/extracted_table_complete.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_clamped.tsv"
```

Result: 4,601,004 rows

---

### Step 3 — Fix column alignment issue (Bash)
```bash
# the end position and attributes column were merged without a tab
# this awk script collapses the variable middle section back into one column
awk -F'\t' 'BEGIN{OFS="\t"}
{
  n = NF
  left = ""
  for (i = 1; i <= 7; i++) left = left (i>1 ? OFS : "") $i
  right = ""
  for (i = n-1; i <= n; i++) right = right OFS $i
  desc = ""
  for (i = 8; i <= n-2; i++) desc = desc (i>8 ? " " : "") $i
  print left OFS desc right
}' "/Volumes/Crucial X9/data/neighbouring_genes_clamped.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_clamped_fixed.tsv"
```

Result: 4,601,004 rows — no rows lost, only column alignment fixed.
No duplicates found in this version (distinct() returned same number).

---

### Step 4 — Prepare fasta IDs for inner join (Bash)
```bash
# extract sequence IDs from the 8K dereplicated fasta file
# grep keeps only header lines (starting with >)
# sed removes the > character
# cut keeps only the ID before the first space
grep "^>" "/Volumes/Crucial X9/data/gvpa_filtered_24728_derep_rep_seq.fasta" | \
  sed 's/^>//' | cut -d' ' -f1 \
  > "/Volumes/Crucial X9/data/fasta_ids_8k.tsv"
```

Result: 8,369 unique protein IDs

---

### Step 5 — Inner join 24K taxonomy table with 8K sequences (R)
```r
# load the full 24K taxonomy table
data <- read_tsv("/Volumes/Crucial X9/data/gvp_genes_positions_taxonomy_fixed.tsv",
                 col_names = FALSE)

# load the 8K fasta IDs
fasta_ids <- read_tsv("/Volumes/Crucial X9/data/fasta_ids_8k.tsv", col_names = "X5")

# inner join — keeps only rows present in both tables
# X5 is the hmm_key column (GCF_xxxxxx|WP_xxxxxx format)
data_8k <- inner_join(data, fasta_ids, by = "X5")

# remove duplicates — keep one row per protein ID
data_8k_unique <- data_8k %>% distinct(X5, .keep_all = TRUE)

nrow(data_8k_unique)  # 8369

write_tsv(data_8k_unique, "/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv")
```

Result: 8,369 rows — one row per sequence, with full taxonomy attached

---

### Step 6 — Load tree and metadata in R (ggtree)
```r
library(ggtree)
library(ape)
library(tidyverse)

# read the tree — [[1]] selects the first tree from the file
tree <- ape::read.tree("/Volumes/Crucial X9/data/tree_file.nwk")[[1]]

# check
print(tree)           # Phylogenetic tree with 8369 tips
length(tree$tip.label) # 8369

# prepare metadata table — label must match tree tip labels exactly
metadata <- read_tsv("/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv",
                     col_names = FALSE) %>%
  select(label = X5, phylum = X33) %>%
  mutate(phylum = str_replace(phylum, "p__", ""))

# confirm all tips have metadata
metadata %>% filter(label %in% tree$tip.label) %>% nrow()  # 8369

# plot tree coloured by phylum
# %<+% is ggtree's operator for joining metadata to the tree
p <- ggtree(tree, layout = "rectangular") %<+% metadata +
  geom_tippoint(aes(color = phylum), size = 0.3) +
  theme_tree2() +
  theme(legend.position = "right") +
  labs(color = "Phylum")
p
```
