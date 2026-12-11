rm(list = ls())

#
# -1. install libraries
# 
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("DESeq2")

#
# 0. load libraries
#
library(DESeq2)
library(tximport)
library(crayon) 
library(ggplot2)
library(stringr)
library(ramify) # this is for clip, for the volcano
library(dplyr)

#
# 0. user-defined variables
#
setwd("~/scratch/")
kallisto_dir = "/Users/adrian/research/bmcbf/105/profiles"
results_dir = '/Users/adrian/research/bmcbf/105/degs/lung'

#
# 1. generate gene to transcript mapping
#
t2g_file = '/Users/adrian/software/kallisto/human_index_standard/t2g.txt'
t2g = read.csv(t2g_file, sep='\t', header=FALSE)
dim(t2g)

annotation_file = '/Users/adrian/software/kallisto/human_index_standard/annotation.tsv'
full_annotation = read.csv(annotation_file, sep='\t')
annotation <- full_annotation %>% distinct(ensembl_gene_id, .keep_all = TRUE)

#
# 2. define full metadata
#
dirnames = list.dirs(kallisto_dir, full.names=TRUE, recursive=FALSE)
dirnames = dirnames[grep('_reverse', dirnames)]
labels = sapply(strsplit(dirnames, split='/',fixed=TRUE), function(x) (x[8]))
labels = str_remove(labels, '_reverse')
labels = str_remove(labels, 'kallisto_output_')
metadata = data.frame(labels)

paths = file.path(dirnames, 'abundance.h5')
metadata$path = paths

metadata$cellline = c(rep('375', 9), rep('Lung', 9))
metadata$genotype = rep(c(rep('control', 3), rep('mut', 3), rep('wt', 3)), times = 2)
metadata$genotype = factor(metadata$genotype, levels = c('wt', 'mut', 'control'))
metadata$replicate = rep(c("one", "two", "three"), times = 6)

metadata <- metadata[metadata$cellline == 'Lung', ]

View(metadata)

#
# 3.contrast
#
design_name = 'genotype'
control_flag = 'wt'
drug_flag = 'mut'

cat(blue(paste('working on', drug_flag, 'vs', control_flag)), fill=TRUE)

coef_name = paste(design_name, drug_flag, 'vs', control_flag, sep='_')

# 3.2. read quantification files and define design
txi = tximport(metadata$path, type="kallisto", tx2gene=t2g)
dds <- DESeqDataSetFromTximport(txi, colData = metadata, design = ~ genotype)
print(c('and the reference is', control_flag))
dds[[ design_name ]] <- relevel(dds[[ design_name ]], ref = control_flag)
  
# 3.3. minimal filter on undetected genes: at least 10 reads in three samples.
# additional filters should happen a posteriori, because removing a lot of genes would affect DESeq2 assumptions
cat(blue(paste('size before counts filtering:', dim(dds)[1], sep=' ')), fill=TRUE)
group_medians = sapply(levels(dds[[design_name]]), function(g) apply(counts(dds)[, dds[[design_name]] == g, drop=FALSE], 1, median))
print(head(group_medians))
keep <- rowSums(group_medians >= 10) >= 1
dds <- dds[keep,]
cat(blue(paste('size after counts filtering:', dim(dds)[1], sep=' ')), fill=TRUE)

# 3.5. LRT for mut vs wt using all nine samples
dds$construct = factor(ifelse(dds[[design_name]] == 'control', 'control', 'wt_or_mut'))
dds$mutation = factor(ifelse(dds[[design_name]] == drug_flag, 'yes', 'no'), levels=c('no', 'yes'))
design(dds) = ~construct + mutation
dds_all = DESeq(dds, test='LRT', reduced=~construct)
print(resultsNames(dds_all))
res_all = results(dds_all, name='mutation_yes_vs_no', alpha=0.05)
summary(res_all)
plotDispEsts(dds_all)

# 3.6. Same test using only wt and mut samples
dds_sub = dds[, dds[[design_name]] %in% c(control_flag, drug_flag)]
dds_sub[[design_name]] = droplevels(dds_sub[[design_name]])
design(dds_sub) = ~genotype
dds_sub = DESeq(dds_sub, test='LRT', reduced=~1)
res_sub = results(dds_sub, name=coef_name, alpha=0.05)
summary(res_sub)

# 3.7. Compare the two
sig_all = rownames(res_all)[which(res_all$padj < 0.05)]
sig_sub = rownames(res_sub)[which(res_sub$padj < 0.05)]
cat(blue(paste('all samples:', length(sig_all), '| wt and mut only:', length(sig_sub), '| shared:', length(intersect(sig_all, sig_sub)))), fill=TRUE)
plot(res_all$log2FoldChange, res_sub[rownames(res_all), 'log2FoldChange'], xlab='LFC all samples', ylab='LFC wt and mut only', pch=16, cex=0.3)
abline(0, 1, col='gray')
  
 # 3.8 Shrink LFC for stable effect-size reporting
res_shrunk = lfcShrink(dds_all, coef='mutation_yes_vs_no', type='apeglm', res=res_all)
summary(res_shrunk)
plotMA(res_all, ylim=c(-3, 3), main='unshrunken')
plotMA(res_shrunk, ylim=c(-3, 3), main='apeglm shrunken')
  
# 3.9. Build a final table with:
#    - padj from res0 (correct for the H0: LFC = 0 test)
#    - shrunken LFC from res0_shr (recommended for reporting/thresholding)
full_results <- data.frame(
  gene_id = rownames(res_all),
  padj = res_all$padj,
  log2FC_shr = res_shrunk$log2FoldChange,
  stringsAsFactors = FALSE
)
  
# add counts differences: A is always control, B is always treatment
level_A = control_flag
level_B = drug_flag
print('levels, should be control and treatment')
print(level_A)
print(level_B)
  
norm_counts <- counts(dds_all, normalized = TRUE)
idx_A <- which(colData(dds_all)[[design_name]] == level_A)
idx_B <- which(colData(dds_all)[[design_name]] == level_B)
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
responders = subset(full_results, !is.na(padj) & padj < 0.05 & abs(log2FC_shr) >= 1 & abs(delta_counts) >= 50)
responders = responders[order(responders$padj), ]
  
# no response
no_responders = full_results[!full_results$gene_id %in% responders$gene_id, ]

# report values
dim(full_results)
dim(no_responders)
sum(full_results$padj < 0.05, na.rm = TRUE)
sum(full_results$padj < 0.05 & abs(full_results$log2FC_shr) >= 1, na.rm = TRUE)
sum(full_results$padj < 0.05 & abs(full_results$log2FC_shr) >= 1 & abs(full_results$delta_counts) >= 50, na.rm = TRUE)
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

