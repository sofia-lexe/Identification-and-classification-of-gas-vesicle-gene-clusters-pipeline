
# Preparation of accessions 

## Cleaning accession numbers in R studio
```
library(tidyverse)

bacterial_taxonomy <- read_tsv("bacterial_phyla_first_Sofia.tsv", col_names = FALSE)
```
#Remove GB_ and RS_ prefixes from accession column
```
acessions_taxonomy <- bacterial_taxonomy %>%
  select(X1) %>%
  mutate(X1 = str_replace(X1, "GB_", "")) %>%
  mutate(X1 = str_replace(X1, "RS_", "")) %>%
  print()

write_csv(acessions_taxonomy, "acessions_taxonomy.csv", col_names = FALSE)
```
## Downloading genomes 
```
conda activate datasets_hmmer  

cat acessions_taxonomy.csv | while read i
do
  datasets download genome accession $i --include protein --filename ${i}.zip
done
```
## Unzipping all downloaded files
```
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
parsing_issue <- data %>%
  filter(!str_starts(X33, "p__"))

table1 <- data %>%
  filter(str_starts(X30, "GCF_"))

table2 <- data %>%
  filter(!str_starts(X30, "GCF_"))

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
wc -l /Volumes/Crucial\ X9/data/gvp_genes_positions_taxonomy_fixed.tsv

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
# Plot 1: CDS length distribution 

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

# Filtering GvpA sequences for phylogenetic tree

## Extract hmm_key column in R
```r
hmm_keys <- data %>%
  select(hmm_key) %>%
  distinct()

write_tsv(hmm_keys, "/Volumes/Crucial X9/data/hmm_keys_24728.txt", col_names = FALSE)
```
```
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

## Creating the position window table in R
```r
genes_position <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE)

extracted_column<- genes_position %>%
  select(X1, X3,X4) %>%
  print()%>%
  mutate( X3 - 2000,X4 +2000)%>%
  print()%>%
  write_tsv("extracted_table.tsv", col_names = F)
```

## Extracting neighboring genes from individual GFF files 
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
done < "/Volumes/Crucial X9/data/extracted_table.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes.tsv"
```

## Column alignment 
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
}' "/Volumes/Crucial X9/data/neighbouring_genes.tsv" \
> "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv"
```

## Verifying result
```
wc -l "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv"

head -2 "/Volumes/Crucial X9/data/neighbouring_genes_fixed.tsv" | cut -f1,4,5,6,7
```

## extracting the table without negative values
```
library(tidyverse)

genes_position <- read_tsv(("gvp_genes_positions_taxonomy_fixed.tsv"), col_names = FALSE)

extracted_column<- genes_position %>%
  select(X1, X3,X4) %>%
  print()%>%
  mutate(start = pmax(0, X3 - 2000), end = pmax(0, X4 + 2000))%>%
  print()%>%
  write_tsv("extracted_table_complete.tsv", col_names = F)
```
## Extraction of neighboring genes via clamping 
```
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
## extracting neighbouring genes with contig ID filter 
```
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

## Preparing data for phylogenetic tree visualisation


### Extraction position window table in R
```r
library(tidyverse)

genes_position <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE)

extracted_column <- genes_position %>%
  select(X1, X3, X4) %>%
  mutate(
    win_start = pmax(0, X3 - 2000),
    win_end   = X4 + 2000
  ) %>%
  write_tsv("extracted_table_complete.tsv", col_names = FALSE)
```

### Preparation of fasta IDs for inner join 
```
grep "^>" "/Volumes/Crucial X9/data/gvpa_filtered_24728_derep_rep_seq.fasta" | \
  sed 's/^>//' | cut -d' ' -f1 \
  > "/Volumes/Crucial X9/data/fasta_ids_8k.tsv"
```
### Inner join 24K taxonomy table with 8K sequences 
```
data <- read_tsv("/Volumes/Crucial X9/data/gvp_genes_positions_taxonomy_fixed.tsv",
                 col_names = FALSE)

fasta_ids <- read_tsv("/Volumes/Crucial X9/data/fasta_ids_8k.tsv", col_names = "X5")

data_8k <- inner_join(data, fasta_ids, by = "X5")

data_8k_unique <- data_8k %>% distinct(X5, .keep_all = TRUE)

nrow(data_8k_unique)  # 8369

write_tsv(data_8k_unique, "/Volumes/Crucial X9/data/gvpa_8k_with_taxonomy_unique.tsv")
```
### MAFT
```
mafft --thread 20 --auto /scratch/tlaskal/tree_gvp/gvpa_filtered_24728_derep_rep_seq.fasta > /scratch/tlaskal/tree_gvp/gvpa_filtered_24728_derep_rep_seq_aligned.fasta
```
### IQ- Tree 
```
iqtree -s /scratch/tlaskal/tree_gvp/gvpa_filtered_24728_derep_rep_seq_aligned.fasta -B 1000 -alrt 1000 -T 24
```
### Fast Tree
```
FastTree results/gvpA_aligned.faa > results/treefile.nwk
```
## Extraction of neighbouring gene accessions

### Checking which column contains the attributes
```
neighbours <- read_tsv("/Volumes/Crucial X9/data/neighbouring_genes_contig_fixed.tsv", 
                       col_names = FALSE)

neighbours %>% select(X8, X9, X10) %>% head(3)
```
### Extracting protein IDs and build accessions
```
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
### Identifying which gvpA-containing genomes also carry a neighboring gvpC gene
```
library(tidyverse)

data <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv", col_names = FALSE,
                 show_col_types = FALSE) %>%
  mutate(
    genome_base = str_extract(X1, "GCF_[0-9]+"),
    phylum = case_when(
      str_starts(X28, "p__") ~ str_replace(X28, "p__", ""),
      str_starts(X33, "p__") ~ str_replace(X33, "p__", ""),
      TRUE ~ NA_character_),
    species = if_else(str_starts(X33, "s__"), str_replace(X33, "s__", ""), NA_character_)
  )

n_genomes <- n_distinct(data$genome_base)

neigh <- read_tsv("neighbouring_gene_accessions.tsv", col_names = "accession",
                  show_col_types = FALSE) %>%
  mutate(wp_id = str_extract(accession, "WP_[^|]+"),
         genome_base = str_extract(accession, "GCF_[0-9]+"))

ids <- read_tsv("gvpC_wp_ids_GA21.txt", col_names = "wp_id", show_col_types = FALSE)

gvpc_genomes <- neigh %>% inner_join(ids, by = "wp_id") %>% distinct(genome_base)

dual <- data %>%
  filter(genome_base %in% gvpc_genomes$genome_base) %>%
  group_by(genome_base) %>%
  summarise(genome_id = first(X1), phylum = first(phylum),
            species = first(species), n_gvpA = n(), .groups = "drop")

cat("\nGvpC candidates (bit score >= 21):", nrow(ids), "\n")
cat("dual genomes:", nrow(dual), " (", round(nrow(dual) / n_genomes * 100, 2),
    "% of", n_genomes, ")\n")
cat("gvpA only:", n_genomes - nrow(dual), " (",
    round((n_genomes - nrow(dual)) / n_genomes * 100, 2), "%)\n")
print(dual %>% count(phylum, sort = TRUE))

phylum_totals <- data %>% distinct(genome_base, phylum) %>% count(phylum, name = "n_total")
print(dual %>% count(phylum, name = "n_dual") %>%
        left_join(phylum_totals, by = "phylum") %>%
        mutate(pct_of_phylum = round(n_dual / n_total * 100, 1)))

write_tsv(dual, "genomes_gvpA_and_gvpC_GA21.tsv")
```
### Plot: taxonomic exclusivity of gvpC
```
library(tidyverse)

d <- tibble(
  phylum = c("Cyanobacteriota","Actinomycetota", "Bacillota", "Pseudomonadota",
              "Other"),
  with_gvpC = c(449, 0, 0, 0, 0),
  total     = c(965, 1562, 401, 12551, 119)
) %>%
  mutate(
    pct    = 100 * with_gvpC / total,
    label  = sprintf("%.1f%%  (%s of %s)", pct,
                     format(with_gvpC, big.mark = ","),
                     format(total, big.mark = ",")),
    phylum = factor(phylum, levels = rev(phylum)),   
    hit    = with_gvpC > 0
  )

p <- ggplot(d, aes(x = pct, y = phylum)) +
  geom_segment(aes(x = 0, xend = pct, yend = phylum, colour = hit),
               linewidth = 1.6) +
  geom_point(aes(colour = hit), size = 7) +
  geom_text(aes(label = label, fontface = if_else(hit, "bold", "plain")),
            hjust = -0.15, size = 5.5, colour = "grey15") +
  scale_colour_manual(values = c(`TRUE` = "#756bb1", `FALSE` = "grey60"),
                      guide = "none") +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0.01, 0.05))) +
  labs(x = expression("Genomes with " * italic(gvpC) * " in the genomic vicinity of " * italic(gvpA) * " (%)"),
       y = NULL) +
  theme_classic(base_size = 18) +
  theme(axis.text.y = element_text(face = "italic", colour = "black"),
        axis.text.x = element_text(colour = "black"))
print("plot_gvpC_by_phylum_lollipop")
ggsave("plot_gvpC_by_phylum_lollipop.pdf", p, width = 9, height = 4.8)
ggsave("plot_gvpC_by_phylum_lollipop.png", p, width = 9, height = 4.8, dpi = 300)
```
## Generation of a Color strip dataset for iTol
```
library(tidyverse)

tree_text <- read_file("gvpa_filtered_24728_derep_rep_seq_aligned.fasta.treefile")

tip_ids <- str_extract_all(tree_text, "GCF_[0-9]+\\.[0-9]+\\|WP_[0-9]+\\.[0-9]+")[[1]] %>%
  unique()

tax_data <- read_tsv("gvp_genes_positions_taxonomy_fixed.tsv",
                     col_names = FALSE, show_col_types = FALSE) %>%
  mutate(
    
    gcf_id = str_extract(X1, "GCF_[0-9]+\\.[0-9]+"),
    wp_id  = str_extract(X1, "WP_[0-9]+\\.[0-9]+"),
    tip_id = paste0(gcf_id, "|", wp_id),
    phylum = case_when(
      str_starts(X28, "p__") ~ str_replace(X28, "p__", ""),
      str_starts(X33, "p__") ~ str_replace(X33, "p__", ""),
      TRUE ~ "Other"
    )
  ) %>%
  distinct(tip_id, .keep_all = TRUE)

tip_tax <- tibble(tip_id = tip_ids) %>%
  left_join(tax_data, by = "tip_id") %>%
  mutate(phylum = replace_na(phylum, "Other"))

top5_phyla <- tip_tax %>%
  filter(phylum != "Other") %>%
  count(phylum, sort = TRUE) %>%
  slice_head(n = 5) %>%
  pull(phylum)

tip_tax <- tip_tax %>%
  mutate(phylum_group = if_else(phylum %in% top5_phyla, phylum, "Other"))

palette_colors <- c("#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00")
color_map <- setNames(
  c(palette_colors[seq_along(top5_phyla)], "#bdbdbd"),
  c(top5_phyla, "Other")
)

tip_tax <- tip_tax %>%
  mutate(hex_color = color_map[phylum_group])

legend_labels <- names(color_map)
legend_colors <- unname(color_map)
legend_shapes <- rep("1", length(legend_labels))

header_lines <- c(
  "DATASET_COLORSTRIP",
  "SEPARATOR TAB",
  "DATASET_LABEL\tPhylum",
  "COLOR\t#000000",
  "LEGEND_TITLE\tPhylum",
  paste("LEGEND_SHAPES", paste(legend_shapes, collapse = "\t"), sep = "\t"),
  paste("LEGEND_COLORS", paste(legend_colors, collapse = "\t"), sep = "\t"),
  paste("LEGEND_LABELS", paste(legend_labels, collapse = "\t"), sep = "\t"),
  "STRIP_WIDTH\t40",
  "MARGIN\t5",
  "DATA"
)

data_lines <- paste(tip_tax$tip_id, tip_tax$hex_color, tip_tax$phylum_group, sep = "\t")

writeLines(c(header_lines, data_lines), "itol_phylum_exact_match.txt")
```
## iTol annotation file
```
library(ape)
library(dplyr)
library(data.table)

tree <- read.tree("results/gvpA_iqtree.treefile")
tree_tips <- tibble(leaf_id = tree$tip.label) %>%
  mutate(gcf_accession = sub("\\|.*$", "", leaf_id))

# Expected columns: gcf_accession, phylum, has_gvpC (1 or 0)
metadata <- fread("data/genome_taxonomy_and_neighborhoods.tsv")

merged_data <- tree_tips %>%
  left_join(metadata, by = "gcf_accession")

phylum_colors <- c(
  "Actinomycetota"  = "#E41A1C",
  "Bacillota"       = "#377EB8",
  "Cyanobacteriota" = "#4DAF4A",
  "Pseudomonadota"  = "#984EA3",
  "Chloroflexota"   = "#FF7F00"
)

phylum_strip <- merged_data %>%
  mutate(
    phylum_grouped = ifelse(!is.na(phylum) & phylum %in% names(phylum_colors), phylum, "Other"),
    color = ifelse(phylum_grouped == "Other", "#B0B0B0", phylum_colors[phylum_grouped])
  ) %>%
  select(leaf_id, color, phylum_grouped)

phylum_header <- c(
  "DATASET_COLORSTRIP",
  "SEPARATOR TAB",
  "DATASET_LABEL\tPhylum Distribution",
  "COLOR\t#000000",
  "STRIP_WIDTH\t25",
  "LEGEND_TITLE\tPhylum",
  paste("LEGEND_SHAPES", paste(rep(1, 6), collapse = "\t"), sep = "\t"),
  paste("LEGEND_COLORS", paste(c(unname(phylum_colors), "#B0B0B0"), collapse = "\t"), sep = "\t"),
  paste("LEGEND_LABELS", paste(c(names(phylum_colors), "Other"), collapse = "\t"), sep = "\t"),
  "DATA"
)

writeLines(phylum_header, "itol_annotations/itol_phylum_exact_match.txt")
write.table(
  phylum_strip,
  file = "itol_annotations/itol_phylum_exact_match.txt",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE
)

gvpc_binary <- merged_data %>%
  mutate(has_gvpC = ifelse(is.na(has_gvpC), -1, has_gvpC)) %>% # 1 = present, 0 = absent, -1 = missing
  select(leaf_id, has_gvpC)

gvpc_header <- c(
  "DATASET_BINARY",
  "SEPARATOR TAB",
  "DATASET_LABEL\tgvpC Co-occurrence",
  "COLOR\t#1F78B4",
  "FIELD_SHAPES\t1",
  "FIELD_LABELS\tgvpC present",
  "FIELD_COLORS\t#1F78B4",
  "DATA"
)

writeLines(gvpc_header, "itol_annotations/itol_gvpc_presence.txt")
write.table(
  gvpc_binary,
  file = "itol_annotations/itol_gvpc_presence.txt",
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE, append = TRUE
)
```
