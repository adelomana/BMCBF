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

# record versions, so all contrasts can be checked to come from the same R and DESeq2
print(R.version.string)
print(packageVersion('DESeq2'))

#
# 0. user-defined variables
#
setwd("~/scratch/")
kallisto_dir = "/Users/adrian/research/bmcbf/094/results/profiles"
results_dir = '/Users/adrian/research/bmcbf/094/results/degs'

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
dirnames = dirnames[grep('_processed', dirnames)]
labels = sapply(strsplit(dirnames, split='/',fixed=TRUE), function(x) (x[9]))
labels = str_remove(labels, '_processed')
metadata = data.frame(labels)

paths = file.path(dirnames, paste0("kallisto_output_", labels, "_reverse"), 'abundance.h5')
metadata$path = paths

metadata$drug = c(rep('azm', 6), rep('dmso', 12), rep('ep317', 6))
metadata$cpad = c(rep('no', 3), rep('yes', 3), rep('no', 6), rep('yes', 6),rep('no', 3), rep('yes', 3))
metadata$batch <- c(rep('aeg13', 9), rep('aeg14', 3), rep('aeg13', 3), rep('aeg14', 9))
metadata$replicate = rep(c("one", "two", "three"), times = 8)

metadata <- metadata[metadata$cpad == 'no', ]

View(metadata)

#
# 3. third contrast: EP317 effect versus AZM effect, all 12 clean samples
#    each pair is one DMSO sample and its matched drug sample within a batch, so pair also absorbs batch
#    drug is coded as two indicators: any_drug (AZM or EP317 versus DMSO) and is_ep317 (EP317 versus AZM)
#    full ~ pair + any_drug + is_ep317 is the same model as ~ pair + drug, and the coefficient of is_ep317 is the EP317 effect minus the AZM effect
#    LRT: full versus reduced ~ pair + any_drug, one degree of freedom, asks only whether the AZM and EP317 effects differ
#
design_name = 'drug'
control_flag = 'azm'   # reference level, so the coefficient is EP317 relative to AZM
drug_flag = 'ep317'
cat(blue(paste('working on', drug_flag, 'vs', control_flag, 'effects, each against its own DMSO')), fill=TRUE)

metadata$pair = paste(metadata$batch, metadata$replicate, sep='_')
metadata$any_drug = ifelse(metadata$drug == 'dmso', 'no', 'yes')
metadata$is_ep317 = ifelse(metadata$drug == 'ep317', 'yes', 'no')
working_metadata = metadata
print(table(working_metadata$pair, working_metadata$drug))
print(table(working_metadata$drug, paste(working_metadata$any_drug, working_metadata$is_ep317)))

# 3.2. read quantification files and define design
txi = tximport(working_metadata$path, type="kallisto", tx2gene=t2g)
dds <- DESeqDataSetFromTximport(txi, colData = working_metadata, design = ~ pair + any_drug + is_ep317)
print(c('and the reference is', control_flag))
dds[[ design_name ]] <- relevel(factor(dds[[ design_name ]]), ref = control_flag)   # drug is not in the design any more, so make it a factor here

# 3.3. minimal filter on undetected genes: median of at least 10 reads in at least one of the three groups.
cat(blue(paste('size before counts filtering:', dim(dds)[1], sep=' ')), fill=TRUE)
group_medians <- sapply(unique(dds$drug), function(g) {
  apply(counts(dds)[, dds$drug == g, drop=FALSE], 1, median)
})
print(head(group_medians))
keep <- rowSums(group_medians >= 10) >= 1
dds <- dds[keep,]
cat(blue(paste('size after counts filtering:', dim(dds)[1], sep=' ')), fill=TRUE)

# 3.4. Fit model, LRT test
levels(dds$drug)       # the reference, azm, is the first level
dds <- DESeq(dds, test = "LRT", reduced = ~ pair + any_drug)
resultsNames(dds)
the_coef = 'is_ep317_yes_vs_no'   # EP317 effect minus AZM effect
print(the_coef)
# name the coefficient explicitly to be safe
res <- results(dds, name = the_coef, alpha = 0.05)
summary(res)
plotDispEsts(dds)

# 3.5 Shrink LFC for stable effect-size reporting
res_shr <- lfcShrink(dds, coef = the_coef, type = "apeglm")

plotMA(res, ylim = c(-5, 5), main = paste('no shrink', drug_flag, 'vs', control_flag))
plotMA(res_shr, ylim = c(-5, 5), main = paste('shrink', drug_flag, 'vs', control_flag))

# 3.6. Build a final table with:
#    - padj from the LRT (H0: the AZM and EP317 effects are equal)
#    - shrunken LFC of the EP317 effect relative to the AZM effect
full_results <- data.frame(
  gene_id = rownames(res),
  padj = res$padj,
  log2FC_shr = res_shr$log2FoldChange,
  stringsAsFactors = FALSE
)

# add counts differences: difference of differences, (EP317 - DMSO in aeg14) - (AZM - DMSO in aeg13), on one normalization
norm_counts <- counts(dds, normalized = TRUE)
idx_dmso_aeg13 = which(dds$drug == 'dmso' & dds$batch == 'aeg13')
idx_azm = which(dds$drug == 'azm')
idx_dmso_aeg14 = which(dds$drug == 'dmso' & dds$batch == 'aeg14')
idx_ep317 = which(dds$drug == 'ep317')
print('indexes: dmso aeg13, azm, dmso aeg14, ep317')
print(idx_dmso_aeg13)
print(idx_azm)
print(idx_dmso_aeg14)
print(idx_ep317)

median_dmso_aeg13 = rowMedians(norm_counts[, idx_dmso_aeg13, drop = FALSE])
median_azm = rowMedians(norm_counts[, idx_azm, drop = FALSE])
median_dmso_aeg14 = rowMedians(norm_counts[, idx_dmso_aeg14, drop = FALSE])
median_ep317 = rowMedians(norm_counts[, idx_ep317, drop = FALSE])
delta_counts = (median_ep317 - median_dmso_aeg14) - (median_azm - median_dmso_aeg13)
names(delta_counts) <- rownames(norm_counts)
full_results$delta_counts <- delta_counts[match(full_results$gene_id, names(delta_counts))]

tpm_mat <- txi$abundance
full_results$median_TPM_dmso_aeg13 = matrixStats::rowMedians(tpm_mat[, idx_dmso_aeg13, drop = FALSE])[match(full_results$gene_id, rownames(tpm_mat))]
full_results$median_TPM_azm = matrixStats::rowMedians(tpm_mat[, idx_azm, drop = FALSE])[match(full_results$gene_id, rownames(tpm_mat))]
full_results$median_TPM_dmso_aeg14 = matrixStats::rowMedians(tpm_mat[, idx_dmso_aeg14, drop = FALSE])[match(full_results$gene_id, rownames(tpm_mat))]
full_results$median_TPM_ep317 = matrixStats::rowMedians(tpm_mat[, idx_ep317, drop = FALSE])[match(full_results$gene_id, rownames(tpm_mat))]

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

full_results = full_results[, c('gene_id', 'gene_name', 'biotype', 'description2', 'padj', 'log2FC_shr', 'delta_counts', 'median_TPM_dmso_aeg13', 'median_TPM_azm', 'median_TPM_dmso_aeg14', 'median_TPM_ep317')]

# ranking for functional enrichment: signed LRT statistic, equivalent to a signed Wald z for this one degree of freedom test
# pmax guards against tiny negative LRT statistics from floating point rounding, which would give NaN in sqrt
ranking = data.frame(gene_id = rownames(res), gene_name = full_results$gene_name, stat = sign(res$log2FoldChange) * sqrt(pmax(res$stat, 0)))

# 6.4. Storing full and final "biologically relevant" subset (you define thresholds)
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
internal_names = c('gene_id', 'gene_name', 'biotype', 'description2', 'padj', 'log2FC_shr', 'delta_counts', 'median_TPM_dmso_aeg13', 'median_TPM_azm', 'median_TPM_dmso_aeg14', 'median_TPM_ep317')
final_names = c('Ensembl gene ID', 'Gene symbol', 'Gene biotype', 'Description', 'Adjusted P value (BH)', 'log2 FC EP317 vs AZM effect (shrunken)', 'Difference of differences in median normalized counts', 'Median TPM DMSO AEG13', 'Median TPM AZM', 'Median TPM DMSO AEG14', 'Median TPM EP317')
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

filename = paste(results_dir, '/effect_', design_name, '_', drug_flag, '_vs_', control_flag, '.ranking.tsv', sep='')
write.table(ranking, file=filename, quote=FALSE, sep='\t', row.names=FALSE)

# genes significant in the LRT, kept regardless of the fold change and counts filters
significant = full_results[which(full_results$padj < 0.05), ]
significant = significant[order(significant$padj), ]
print(significant[, c('gene_name', 'padj', 'log2FC_shr', 'delta_counts')])
significant_out = significant
colnames(significant_out) = final_names
filename = paste(results_dir, '/effect_', design_name, '_', drug_flag, '_vs_', control_flag, '.significant.tsv', sep='')
write.table(significant_out, file=filename, quote=FALSE, sep='\t', row.names=FALSE)
