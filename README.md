
# Preparation of accessions 

## Cleaning accession numbers in R studio
```r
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
conda activate datasets_hmmer  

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

## Test run with random genome selection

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
## Loading updated taxonomy file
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

## Exporting GvpA - positive accessions for GFF download

### Exporting unique accessions of genomes with GvpA hits
```r
unique_accessions <- distinct(hmm_search_filtered, overlap)
write_tsv(unique_accessions, "gvp_positive_accessions.tsv", col_names = FALSE)
```
# Downloading & preparing GFF files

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

## Merging all modified GFF files
```
find /Volumes/Crucial\ X9/data/ -name "*_modified.gff" -print0 | xargs -0 cat > /Volumes/Crucial\ X9/data/merged_gff_new.gff
```
## Removing comment lines
```
grep -v "^#" /Volumes/Crucial\ X9/data/merged_gff_new.gff > /Volumes/Crucial\ X9/data/merged_gff_nohashtags.gff
```
## Filtering CDS rows
```
awk -F"\t" '$4 == "CDS"' /Volumes/Crucial\ X9/data/merged_gff_nohashtags.gff > /Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds_new.gff
```

# Joining GFF with HMmer Results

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


## Using column 5 of merged file as key
```r
/Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy.tsv | cut -f1,5

GCF_000013205|WP_011429717.1 -> 0 hits in gff
```


## Comparing unique GCF counts across files

#Unique GCFs in hmm table
```r
cut -f1 /Volumes/Crucial\ X9/data/hmm_taxonomy_final.tsv | cut -d'|' -f1 | sort -u | wc -l
```
#Unique GCFs in GFF file (merged — first attempt)
```r
cut -f1 /Volumes/Crucial\ X9/data/merged_gff_nohashtags_cds.gff | sort -u | wc -l
```
#redone with absolute path

# Identifying and fixing column alignment issues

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

## Step 2 — Fix alignment with awk 
```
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
```
# Check the fixed file has the same number of rows
wc -l /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv
# Expected: 24728

# Check the first two rows look correct
head -2 /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv | cat
```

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

```r
library(tidyverse)
library(ggplot2)
library(ggtext)

data <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE) %>%
  rename(genome_id = X1, type = X2, start = X3, end = X4,
         hmm_key = X5, hmm_score = X10) %>%
  mutate(
    length = end - start,
    phylum = case_when(
      str_starts(X28, "p__") ~ str_replace(X28, "p__", ""),
      str_starts(X33, "p__") ~ str_replace(X33, "p__", ""),
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(phylum))

per_genome_stats <- data %>%
  group_by(genome_id, phylum) %>%
  summarise(
    mean       = mean(length, na.rm = TRUE),
    median     = median(length, na.rm = TRUE),
    se         = sd(length, na.rm = TRUE) / sqrt(n()),
    max        = max(length, na.rm = TRUE),
    gene_count = n(),
    .groups    = "drop"
  )

hmm_cutoff <- 90
```
# Plot 1 — CDS length distribution 

```r
data_p1 <- data %>%
  mutate(group = if_else(phylum == "Actinomycetota",
                         "Actinomycetota", "Other Phyla"))

medians_p1 <- data_p1 %>%
  group_by(group) %>%
  summarise(med = median(length, na.rm = TRUE), .groups = "drop")

plot1 <- ggplot(data_p1, aes(x = length)) +
  geom_histogram(data = select(data_p1, -group),
                 binwidth = 5, fill = "grey70", colour = "white") +
  geom_histogram(aes(fill = group), binwidth = 5, colour = "white") +
  geom_vline(data = medians_p1, aes(xintercept = med),
             linetype = "dashed", colour = "black", linewidth = 0.6) +
  geom_text(data = medians_p1,
            aes(x = med, y = Inf, label = paste0("Median: ", round(med), " bp")),
            hjust = -0.1, vjust = 1.5, size = 3.5, inherit.aes = FALSE) +
  facet_wrap(~group) +
  scale_fill_manual(values = c("Actinomycetota" = "#de2d26",
                               "Other Phyla"    = "#756bb1"),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  coord_cartesian(xlim = c(130, 620)) +
  theme_classic(base_size = 12) +
  theme(panel.background = element_rect(fill = "grey92", colour = NA),
        strip.background = element_rect(fill = "grey95"),
        strip.text       = element_text(face = "bold")) +
  labs(x = "Gene length (bp)", y = "Number of genes")

plot1
ggsave("plot1_gvpa_length_distribution.pdf", plot1, width = 10, height = 5)
```
# PLOT 2: HMM score distribution 
 ```
plot2 <- ggplot(data, aes(x = hmm_score)) +
  geom_histogram(binwidth = 1, fill = "#4575b4", colour = "white") +
  geom_vline(xintercept = hmm_cutoff, linetype = "dashed",
             colour = "firebrick", linewidth = 0.8) +
  annotate("text", x = hmm_cutoff + 1, y = Inf,
           label = paste0("Cutoff (", hmm_cutoff, ")"),
           hjust = 0, vjust = 1.5, colour = "firebrick", fontface = "bold") +
  scale_x_continuous(breaks = seq(90, 140, 5)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  coord_cartesian(xlim = c(89, 141)) +
  theme_classic(base_size = 12) +
  labs(x = "HMM score", y = "Number of hits")

plot2
ggsave("plot2_hmm_score_histogram.pdf", plot2, width = 8, height = 5)
```
# PLOT 3: Phylum-level taxonomic distribution 
```
phylum_pct <- data %>%
  distinct(genome_id, phylum) %>%
  count(phylum, name = "n_genomes") %>%
  mutate(pct = n_genomes / sum(n_genomes) * 100)

phylum_pct_plot <- phylum_pct %>%
  mutate(phylum_plot = if_else(pct < 1, "Other", phylum)) %>%
  group_by(phylum_plot) %>%
  summarise(pct = sum(pct), .groups = "drop") %>%
  mutate(phylum_plot = factor(
    phylum_plot,
    levels = c("Other", setdiff(phylum_plot[order(pct)], "Other"))
  ))

plot3 <- ggplot(phylum_pct_plot, aes(x = pct, y = phylum_plot)) +
  geom_segment(aes(x = 0, xend = pct, yend = phylum_plot),
               colour = "grey60", linewidth = 0.8) +
  geom_point(size = 4, colour = "#756bb1") +
  # for a different colour per phylum instead, use:
  # geom_point(aes(colour = phylum_plot), size = 4, show.legend = FALSE)
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            hjust = -0.5, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_classic(base_size = 12) +
  labs(x = "Percentage of genomes (%)", y = "Phylum")

plot3
ggsave("plot3_taxonomy_lollipop.pdf", plot3, width = 8, height = 4.5)
```

# PLOT 4: Mean GvpA copies per genome by phylum 
```
phylum_copies <- per_genome_stats %>%
  group_by(phylum) %>%
  summarise(
    n_genomes   = n(),
    total_hits  = sum(gene_count),
    mean_copies = mean(gene_count),
    se          = sd(gene_count) / sqrt(n()),
    .groups     = "drop"
  ) %>%
  arrange(mean_copies) %>%
  mutate(
    phylum_label = paste0(phylum, "\nn = ", format(n_genomes, big.mark = ",")),
    phylum_label = factor(phylum_label, levels = phylum_label)
  )

overall_mean <- mean(per_genome_stats$gene_count)

plot4 <- ggplot(phylum_copies, aes(x = phylum_label, y = mean_copies)) +
  geom_hline(yintercept = overall_mean, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(ymin = mean_copies - se, ymax = mean_copies + se),
                width = 0.2, colour = "grey30", na.rm = TRUE) +
  geom_point(aes(size = total_hits), shape = 21, fill = "#756bb1", colour = "grey20", stroke = 0.6) +
  scale_size_continuous(
    name   = "Number of hits",
    trans  = "log10",
    breaks = c(10, 100, 1000, 10000),
    range  = c(2.2, 6.5),
    labels = scales::comma
  ) +
  annotate("text", x = 0.6, y = overall_mean,
           label = paste0("Overall mean = ", round(overall_mean, 2)),
           hjust = 0, vjust = -0.7, size = 3.5, colour = "grey30") +
  coord_cartesian(ylim = c(1, NA)) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x       = element_text(angle = 45, hjust = 1),
    plot.title        = element_text(face = "bold", size = 14),
    legend.position   = c(0.14, 0.80),
    legend.background = element_rect(fill = "white", colour = "grey80")
  ) +
  labs(
    x = "Phylum",
    y = expression("Mean " * italic("gvpA") * " copy number per genome ± SE")
  )

plot4
ggsave("plot4_mean_copies_per_phylum.pdf", plot4, width = 10, height = 7)
```

# PLOT 5: Top 10 genomes by GvpA gene count 
```
top10_genomes <- per_genome_stats %>%
  arrange(desc(gene_count)) %>%
  slice_head(n = 10)

top10_taxonomy <- data %>%
  filter(genome_id %in% top10_genomes$genome_id) %>%
  select(genome_id, species = X33) %>%
  distinct(genome_id, .keep_all = TRUE) %>%
  mutate(species = str_replace(species, "s__", ""))

top10_plot_data <- top10_genomes %>%
  select(genome_id, gene_count) %>%
  left_join(top10_taxonomy, by = "genome_id") %>%
  mutate(label = paste0(species, " (", genome_id, ")"))

y_max <- max(top10_plot_data$gene_count) + 2

plot5 <- ggplot(top10_plot_data,
                aes(x = reorder(label, gene_count), y = gene_count)) +
  geom_segment(aes(xend = reorder(label, gene_count), y = 0, yend = gene_count),
               colour = "grey70", linewidth = 0.8) +
  geom_point(size = 8, colour = "#756bb1") +
  geom_text(aes(label = gene_count), vjust = -1.8, size = 10) +
  scale_y_continuous(breaks = seq(0, y_max, by = 2),
                     limits = c(0, y_max),
                     expand = expansion(mult = c(0, 0))) +
  theme_classic(base_size = 16) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 17),
        plot.title  = element_text(face = "bold", size = 14)) +
  labs(
       x = "Species", y = "Number of GvpA genes")

plot5
ggsave("plot5_top10_genomes.pdf", plot5, width = 17, height = 12)
```

# Identifying names of top 10 genomes

#checking which column contains taxonomy
```r
colnames(data)
```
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


# Filtering GvpA sequences for phylogenetic tree

## Extract hmm_key column in R
```r
hmm_keys <- data %>%
  select(hmm_key) %>%
  distinct()

write_tsv(hmm_keys, "/Volumes/Crucial X9/data/hmm_keys_24728.txt", col_names = FALSE)
```
```bash
# verify that the header format matches the hmm_key format
head -5 /Volumes/Crucial\ X9/data/all_sequences_with_any_hit_from_gvpa.faa
```

## Installation seqkit 
```
brew install seqkit
```

## Filtering sequences with seqkit 
```
seqkit grep -f /Volumes/Crucial\ X9/data/hmm_keys_24728.txt \
  /Volumes/Crucial\ X9/data/all_sequences_with_any_hit_from_gvpa.faa \
  > /Volumes/Crucial\ X9/data/gvpa_filtered_24728.faa
```
```
grep -c "^>" /Volumes/Crucial\ X9/data/gvpa_filtered_24728.faa
```

# Dereplication of GvpA sequences

## Installation of mmseqs2 
```
brew install mmseqs2
```

## Dereplication 

```bash
mmseqs easy-cluster gvpa_filtered_24728.faa gvpa_filtered_24728_derep mmseqs_tmp_derep \
  --min-seq-id 1.0 --cov-mode 0 --seq-id-mode 1 --cluster-mode 2
```

## Checking output 
```
grep -c ">" gvpa_filtered_24728_derep_rep_seq.fasta
```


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
