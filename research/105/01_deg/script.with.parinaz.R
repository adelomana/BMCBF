rm(list = ls())

#
# -1. packages installation
#

# use the following block of code if libraries are not installed in your computer

# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# 
# BiocManager::install("tximport")
# BiocManager::install("DESeq2")
# BiocManager::install('rhdf5')
# BiocManager::install('this.path')
# BiocManager::install('ramify')
# BiocManager::install('crayon')
# BiocManager::install('apeglm')

library(tximport)       # required to read input files
library(DESeq2)         # the library that will call DEGs
library(crayon)         # so the messages are blue
library(this.path)      # necessary to locate where this file is
library(ggplot2)        # useful for plotting
library(ramify)         # necessary for the clip function
library(rhdf5)          # necessary for reading the input files
library(dplyr)          # necessary for filtering data using %>%

#
# 0. user-defined variables
#

# set your working directory. This is an option, but you can change as you prefer.
# please be familiar with getwd() and setwd(), very useful commands to define your working directory, which is critical to know where the outputs will be
script_path = this.dir()
script_path
setwd(script_path) 

kallisto_dir = "kallisto_output"
results_dir = 'DEGs_DESeq2'

# 
# 1. get todays working data: kallisto output from two conditions
#


list.files('kallisto_output')
list.files('kallisto_output/HI_PM_PM-375-Ctrl-1_processed/kallisto_output_HI_PM_PM-375-Ctrl-1_reverse/')
df = read.csv('kallisto_output/HI_PM_PM-375-Ctrl-1_processed/kallisto_output_HI_PM_PM-375-Ctrl-1_reverse/abundance.tsv', sep='\t')
View(df)

#
# 2. get annotation mapping from transcript to genes
#
download.file("https://github.com/pachterlab/kallisto-transcriptome-indices/releases/download/v1/human_index_standard.tar.xz", destfile = "human_index_standard.tar.xz", mode = "wb")
untar("human_index_standard.tar.xz")
t2g = read.csv('t2g.txt', sep='\t', header = FALSE)
View(t2g)

# retrieve an annotation file for better interpretation of genes.
# can be recreated as follows:
#library(biomaRt)
#mart = useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", version = 108)
#annotation = getBM(attributes = c("ensembl_transcript_id", "ensembl_gene_id", "external_gene_name", "gene_biotype", "description"), mart = mart)
#write.table(annotation, "annotation_ensembl108.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
download.file("https://ireigogn.hi.is/index.php/s/6jeEz2gLzQ5fB22/download/annotation.tsv", destfile = "annotation.tsv")
annotation_file = '/Users/adrian/software/kallisto/human_index_standard/annotation.tsv'
full_annotation = read.csv(annotation_file, sep='\t')
annotation <- full_annotation %>% distinct(ensembl_gene_id, .keep_all = TRUE)

#
# 3. define metadata
#
paths = list.files(kallisto_dir, pattern = '^abundance\\.h5$', recursive = TRUE, full.names = TRUE)
paths = paths[grepl('_reverse/', paths)]
labels = sapply(strsplit(paths, split='/',fixed=TRUE), function(x) (x[2]))
conditions = rep(rep(c('control', 'mutant', 'WT'), each = 3), times = 2)

metadata = data.frame(labels)
metadata$replicate = replicates
metadata$condition = conditions
metadata$path = paths

working_metadata = metadata[grepl('PM-375-', metadata$labels) & metadata$condition %in% c('WT', 'mutant'), ]
working_metadata$condition = factor(working_metadata$condition, levels = c('WT', 'mutant'))

metadata = working_metadata

View(working_metadata)

control_flag = 'WT'
drug_flag = 'mutant'
design_name = 'condition'

#
# 4. bring the expression profiles into DESeq2
#
txi = tximport(metadata$path, type="kallisto", tx2gene=t2g)

dds = DESeqDataSetFromTximport(txi, colData=metadata, design=~condition) 
dds$condition = relevel(dds$condition, ref="WT")

# 5. minimal filter on undetected genes: at least 10 reads in three samples.
# additional filters should happen a posteriori, because removing a lot of genes would affect DESeq2 assumptions
# Raw counts: one row per gene, one column per sample
counts_matrix = counts(dds)

cat("size before counts filtering:", nrow(dds), "\n")


# Which samples belong to each condition
is_with = dds$condition == drug_flag
is_without = dds$condition == control_flag

# Median count of each gene within each condition
median_with = apply(counts_matrix[, is_with], 1, median)
median_without = apply(counts_matrix[, is_without], 1, median)

# Keep genes with a median of at least 10 counts in at least one condition
keep = median_with >= 10 | median_without >= 10
dds = dds[keep, ]
cat("size after counts filtering:", nrow(dds), "\n")

#
# 6. Statistical test
#

# Fit model, either Wald or LRT test
dds = DESeq(dds)

# 6.1.get p-values / padj for H0: log2FC = 0
resultsNames(dds)
res <- results(dds, alpha = 0.05)

# 6.2 Shrink LFC for stable effect-size reporting
res_shr <- lfcShrink(dds, coef = "treatment_with_vs_without", type = "apeglm")
# visualize shrinkage
plotMA(res, ylim = c(-5, 5))
plotMA(res_shr, ylim = c(-5, 5))

# 3.6. Build a final table with:
#    - padj from res0 (correct for the H0: LFC = 0 test)
#    - shrunken LFC from res0_shr (recommended for reporting/thresholding)
full_results <- data.frame(
  gene_id = rownames(res),
  padj = res$padj,
  log2FC_shr = res_shr$log2FoldChange,
  stringsAsFactors = FALSE
)

# add counts differences: A is always control, B is always treatment
level_A = control_flag
level_B = drug_flag
print('levels, should be control and treatment')
print(level_A)
print(level_B)

norm_counts <- counts(dds, normalized = TRUE)
idx_A <- which(colData(dds)[[design_name]] == level_A)
idx_B <- which(colData(dds)[[design_name]] == level_B)
print('indexes')
print(idx_A)
print(idx_B)

median_A <- rowMedians(norm_counts[, idx_A, drop = FALSE])
median_B <- rowMedians(norm_counts[, idx_B, drop = FALSE])
delta_counts <- median_B - median_A
names(delta_counts) <- rownames(norm_counts)
full_results$delta_counts <- delta_counts[match(full_results$gene_id, names(delta_counts))]

tpm_mat <- txi$abundance
median_TPM_A <- matrixStats::rowMedians(tpm_mat[, idx_A, drop = FALSE])
median_TPM_B <- matrixStats::rowMedians(tpm_mat[, idx_B, drop = FALSE])
names(median_TPM_A) <- rownames(tpm_mat)
names(median_TPM_B) <- rownames(tpm_mat)
full_results$median_TPM_A <- median_TPM_A[full_results$gene_id]
full_results$median_TPM_B <- median_TPM_B[full_results$gene_id]

# add gene names and descriptions
tempo = sapply(strsplit(rownames(full_results), split='.',fixed=TRUE), function(x) (x[1]))
rownames(full_results) = tempo
length(tempo)
sub = annotation[annotation$ensembl_gene_id %in% tempo, ]
dim(sub)
sub = sub[, c(3, 4, 5, 6)]
sub$description2 = sapply(strsplit(sub$description, split='[Source',fixed=TRUE), function(x) (x[1]))
rownames(sub) <- sub$ensembl_gene_id

full_results$gene_name = sub[rownames(full_results), 'external_gene_name']
full_results$biotype = sub[rownames(full_results), 'gene_biotype']
full_results$description2 = sub[rownames(full_results), 'description2']

full_results = full_results[, c('gene_id', 'gene_name', 'biotype', 'description2', 'padj', 'log2FC_shr', 'delta_counts', 'median_TPM_A', 'median_TPM_B')]

full_results = full_results[order(full_results$padj), ]

# 6.4. Storing full and final "biologically relevant" subset (you define thresholds)
# next is probably one of the most important lines of this script
responders = subset(full_results, !is.na(padj) & padj < 0.05 & abs(log2FC_shr) >= 1 & abs(delta_counts) >= 50)
responders = responders[order(responders$padj), ]

# no response
no_responders = full_results[!full_results$gene_id %in% responders$gene_id, ]

# report values
dim(full_results)
dim(no_responders)
sum(full_results$padj < 0.05, na.rm = TRUE)
dim(responders)

# final column names for the journal tables
internal_names = c('gene_id', 'gene_name', 'biotype', 'description2', 'padj', 'log2FC_shr', 'delta_counts', 'median_TPM_A', 'median_TPM_B')
final_names = c('Ensembl gene ID', 'Gene symbol', 'Gene biotype', 'Description', 'Adjusted P value (BH)', 'log2 FC treatment (shrunken)', 'Difference in median normalized counts', 'Median TPM A', 'Median TPM B')
stopifnot(identical(colnames(full_results), internal_names))
full_results_out = full_results
colnames(full_results_out) = final_names
responders_out = responders
colnames(responders_out) = final_names

# store results
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
filename = paste(results_dir, '/effect_', design_name, '_', drug_flag, '_vs_', control_flag, '.full.tsv', sep='')
write.table(full_results_out, file=filename, quote=FALSE, sep='\t', row.names=FALSE)

filename = paste(results_dir, '/effect_', design_name, '_', drug_flag, '_vs_', control_flag, '.responders.tsv', sep='')
write.table(responders_out, file=filename, quote=FALSE, sep='\t', row.names=FALSE)

#
# 7. visualization
#

# 7.1. a simple PCA
plotPCA(rlog(dds), intgroup=c(design_name)) + ggtitle(paste(design_name, drug_flag, control_flag))

# 7.2. a simple volcano plot
plotting_x = responders$log2FC_shr
y = responders$padj
epsilon = min(y[y !=0])
plotting_y = -log10(y + epsilon) 
df = data.frame(plotting_x=plotting_x, plotting_y=plotting_y)
reds = df[df$plotting_x > 0, ]
blues = df[df$plotting_x < 0, ]

plotting_x = no_responders$log2FC_shr
plotting_y = -log10(no_responders$padj)
blacks = data.frame(plotting_x=plotting_x, plotting_y=plotting_y)

p <- ggplot() + 
  geom_point(data=reds, aes(plotting_x, plotting_y), color = "red", size=1, shape=19, alpha=0.5, stroke=0) + 
  geom_point(data=blues, aes(plotting_x, plotting_y), color = "blue", size=1, shape=19, alpha=0.5, stroke=0) +
  geom_point(data=blacks, aes(plotting_x, plotting_y), color = "black", size=1, shape=19, alpha=0.1, stroke=0) +
  labs(x='log2FC', y='-log10 adj P') + 
  theme_linedraw() 
filename = paste(results_dir, '/', design_name, '_', drug_flag, '_vs_', control_flag, '.simple_volcano.pdf', sep='')
ggsave(filename, plot = p)

#
# 5.4. a rather elaborated volcano including TPM values
#
plotting_x = responders$log2FC_shr
y = responders$padj
epsilon = min(y[y !=0])
plotting_y = -log10(y + epsilon) 
plotting_z = log10(rowMeans(responders[, c('median_TPM_A', 'median_TPM_B')]))

df = data.frame(plotting_x=clip(plotting_x, .min=-3, .max=3), 
                plotting_y=clip(plotting_y, .min=0, .max=38),
                plotting_z=clip(plotting_z, .min=0, .max=3))

reds = df[df$plotting_x > 0, ]
blues = df[df$plotting_x < 0, ]

plotting_x = no_responders$log2FC_shr
plotting_y = -log10(no_responders$padj)
blacks = data.frame(plotting_x=clip(plotting_x, .min=-3, .max=3), plotting_y=clip(plotting_y, .min=0, .max=38))

p <- ggplot() +  
  geom_point(data=reds, aes(x=plotting_x, y=plotting_y, color=plotting_z), , size=3, shape=19, alpha=2/3, stroke=0) + 
  geom_point(data=blues, aes(plotting_x, plotting_y, color=plotting_z), size=3, shape=19, alpha=2/3, stroke=0) +
  geom_point(data=blacks, aes(plotting_x, plotting_y), color = "black", size=1, shape=19, alpha=1/3, stroke=0) +
  labs(x=expression('Expression difference [log'[2]~'FC]'), y=expression('Significance [log'[10]~'adjusted P]'), color=expression('Expression average [log'[10]~'TPM]'), title=paste(design_name, drug_flag, control_flag)) + 
  theme_linedraw() +
  geom_segment(aes(x=-1, xend=-1, y=-log10(0.05), yend=50), linetype=2) +
  geom_segment(aes(x=1, xend=1, y=-log10(0.05), yend=50), linetype=2) +
  geom_segment(aes(x=-8, xend=-1, y=-log10(0.05), yend=-log10(0.05)), linetype=2) +
  geom_segment(aes(x=1, xend=8, y=-log10(0.05), yend=-log10(0.05)), linetype=2) +
  xlim(-3, 3) + 
  ylim(-1, 38) +
  scale_color_viridis_c(option = "cividis") 
filename = paste(results_dir, '/', design_name, '_', drug_flag, '_vs_', control_flag, '.elaborated_volcano.pdf', sep='')
ggsave(filename, plot = p)

