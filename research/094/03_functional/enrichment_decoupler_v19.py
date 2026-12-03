# Functional enrichment of the DESeq2 contrasts with decoupler (univariate linear model, ULM).
# Input: one ranking file per contrast with columns gene_id, gene_name, stat (signed test statistic).
# Output: one heatmap per resource (hallmarks and CollecTRI TFs; columns: contrasts), a table of scores,
# and a table of the categories significant in at least one contrast with score and adjusted P,
# plus, for hallmarks only, the GSEA leading edge computed by decoupler (decoupler.pl.leading_edge).
# Stars mark every cell significant at FDR < 0.05; no DEG-based filter is applied.
import numpy
import pandas
import scipy.stats
import scipy.cluster.hierarchy
import matplotlib
matplotlib.use('Agg')   # leading_edge draws a figure for every call; draw off screen and close it
import matplotlib.pyplot
import decoupler

matplotlib.pyplot.rcParams['font.family'] = 'Inter'
matplotlib.pyplot.rcParams['font.size'] = 11

input_dir = '/Users/adrian/research/bmcbf/094/results/degs'
output_dir = '/Users/adrian/scratch'
version = 'v19'

contrasts = {
    'AZM vs DMSO': 'effect_drug_azm_vs_dmso.ranking.tsv',
    'EP317 vs DMSO': 'effect_drug_ep317_vs_dmso.ranking.tsv',
    'EP317 vs AZM': 'effect_drug_ep317_vs_azm.ranking.tsv',
}
fdr_threshold = 0.05
top_targets = 50    # TFs: how many of the most strongly changed targets to list per significant TF and contrast
min_abs_score = 4.5   # display filter for the heatmaps only: a row needs an absolute ULM score of at least this in some contrast

# 1. build a contrasts x genes matrix of signed statistics, indexed by gene symbol
rows = {}
for name, filename in contrasts.items():
    df = pandas.read_csv(input_dir + '/' + filename, sep='\t', keep_default_na=False, na_values=['', 'NA'])
    n_no_symbol = df['gene_name'].isna().sum()
    n_no_stat = df['stat'].isna().sum()
    if n_no_symbol:
        print('WARNING: {}: {} genes have no gene symbol and are excluded (the resources use symbols)'.format(name, n_no_symbol))
    if n_no_stat:
        print('WARNING: {}: {} genes have no statistic and are excluded'.format(name, n_no_stat))
    df = df.dropna(subset=['gene_name', 'stat'])
    # if two Ensembl IDs share a symbol, keep the one with the strongest statistic
    df = df.reindex(df['stat'].abs().sort_values(ascending=False).index).drop_duplicates('gene_name')
    rows[name] = df.set_index('gene_name')['stat']
    print('{}: {} genes used'.format(name, len(rows[name])))
stats = pandas.DataFrame(rows).T
# keep genes measured in every contrast, so all columns are scored on the same gene universe
stats = stats.dropna(axis=1)
print('genes shared by all contrasts:', stats.shape[1])

# 2. prior knowledge networks
networks = {
    'Hallmarks': decoupler.op.hallmark(organism='human'),
    'TFs (CollecTRI)': decoupler.op.collectri(organism='human'),
}

# 3. score every contrast against every network, with BH correction within each network and contrast
results = []
for resource, net in networks.items():
    scores, pvalues = decoupler.mt.ulm(data=stats, net=net)
    for contrast in scores.index:
        padj = scipy.stats.false_discovery_control(pvalues.loc[contrast].values, method='bh')
        results.append(pandas.DataFrame({'resource': resource, 'contrast': contrast, 'source': scores.columns,
                                         'score': scores.loc[contrast].values, 'pvalue': pvalues.loc[contrast].values, 'padj': padj}))
results = pandas.concat(results, ignore_index=True)
results.to_csv(output_dir + '/enrichment_decoupler_' + version + '.tsv', sep='\t', index=False)

# leading genes, hallmarks only: the GSEA leading edge as implemented in decoupler (decoupler.pl.leading_edge).
# It ranks all genes by the contrast's statistic, computes the GSEA running enrichment score of the set,
# and returns the set's genes up to the peak of that score. All leading-edge genes are kept, in ranking order.
# decoupler has no leading edge for signed networks (leading_edge ignores weights), so none is given for TFs.
# Leading edges are given only where the hallmark is significant in that contrast; elsewhere the cells are left empty.
leading_rows = []
hallmark_net = networks['Hallmarks']
for contrast in contrasts:
    ranked = pandas.DataFrame({'stat': stats.loc[contrast]})
    sub = results[(results['resource'] == 'Hallmarks') & (results['contrast'] == contrast) & (results['padj'] < fdr_threshold)]
    for source in sub['source']:
        figure, genes = decoupler.pl.leading_edge(df=ranked, net=hallmark_net, stat='stat', name=source, return_fig=True)
        matplotlib.pyplot.close(figure)
        set_size = int(hallmark_net.loc[hallmark_net['source'] == source, 'target'].isin(ranked.index).sum())
        leading_rows.append({'resource': 'Hallmarks', 'contrast': contrast, 'source': source, 'n_targets': set_size,
                             'n_leading': len(genes), 'fraction_leading': len(genes) / set_size, 'leading_genes': ';'.join(genes)})

# TFs: the most strongly changed targets, ranked by the absolute ranking statistic, whatever their direction and
# whatever CollecTRI's mode of regulation. Only where the TF is significant in that contrast; at most top_targets listed.
tf_net = networks['TFs (CollecTRI)']
for contrast in contrasts:
    gene_stat = stats.loc[contrast]
    sub = results[(results['resource'] == 'TFs (CollecTRI)') & (results['contrast'] == contrast) & (results['padj'] < fdr_threshold)]
    for source in sub['source']:
        targets = pandas.Index(tf_net.loc[tf_net['source'] == source, 'target'].unique()).intersection(gene_stat.index)
        ranked_targets = gene_stat[targets].abs().sort_values(ascending=False).index[:top_targets]
        leading_rows.append({'resource': 'TFs (CollecTRI)', 'contrast': contrast, 'source': source, 'n_targets': len(targets),
                             'top_targets': ';'.join(ranked_targets)})

leading_columns = ['resource', 'contrast', 'source', 'n_targets', 'n_leading', 'fraction_leading', 'leading_genes', 'top_targets']
results = results.merge(pandas.DataFrame(leading_rows, columns=leading_columns), on=['resource', 'contrast', 'source'], how='left')
results[['n_targets', 'n_leading']] = results[['n_targets', 'n_leading']].astype('Int64')   # whole numbers, left empty where not computed

# table for the categories significant in at least one contrast: one row per category and contrast
significant_sources = results.loc[results['padj'] < fdr_threshold, ['resource', 'source']].drop_duplicates()
categories = results.merge(significant_sources, on=['resource', 'source'])
categories = categories.assign(significant=categories['padj'] < fdr_threshold)
categories['contrast'] = pandas.Categorical(categories['contrast'], categories=list(contrasts), ordered=True)
categories = categories.sort_values(['resource', 'source', 'contrast'])
categories = categories[['resource', 'source', 'contrast', 'score', 'padj', 'significant', 'n_targets', 'n_leading', 'fraction_leading', 'leading_genes', 'top_targets']]
categories.columns = ['Resource', 'Category', 'Contrast', 'ULM score', 'Adjusted P value (BH)', 'Significant', 'Genes or targets measured', 'Leading edge genes (n)', 'Leading edge fraction', 'Leading edge genes (GSEA, decoupler; significant hallmarks only)', 'Top {} targets by absolute statistic (significant TFs only)'.format(top_targets)]
categories.to_csv(output_dir + '/enrichment_decoupler_' + version + '.categories.tsv', sep='\t', index=False)
print('categories table: {} categories, {} rows'.format(len(significant_sources), len(categories)))

# summary: per resource, the union of sources significant in any of the three contrasts
union = results.loc[results['padj'] < fdr_threshold, ['resource', 'source']].drop_duplicates().sort_values(['resource', 'source'])
print('\nunion of significant sources across the three contrasts, FDR < {}:'.format(fdr_threshold))
for resource in networks:
    tested = results.loc[results['resource'] == resource, 'source'].nunique()
    print('  {}: {} of {} tested'.format(resource, (union['resource'] == resource).sum(), tested))
union.to_csv(output_dir + '/enrichment_decoupler_' + version + '.union.tsv', sep='\t', index=False)

# 4. heatmap: per resource, every source significant in at least one contrast, rows ordered by hierarchical clustering
panels = []
for resource in networks:
    sub = results[results['resource'] == resource]
    score = sub.pivot(index='source', columns='contrast', values='score')[list(contrasts)]
    padj = sub.pivot(index='source', columns='contrast', values='padj')[list(contrasts)]
    significant_any = padj.index[(padj < fdr_threshold).any(axis=1)]
    significant = [s for s in significant_any if score.loc[s].abs().max() >= min_abs_score]
    print('{}: {} significant in at least one contrast, {} of them with an absolute score of at least {} somewhere, shown in the heatmap'.format(resource, len(significant_any), len(significant), min_abs_score))
    left_out = [s for s in significant_any if s not in significant]
    if left_out:
        print('  significant but left out of the figure (all absolute scores below {}), scores per contrast:'.format(min_abs_score))
        print(score.loc[left_out].assign(max_abs=score.loc[left_out].abs().max(axis=1)).sort_values('max_abs', ascending=False).drop(columns='max_abs').round(2).to_string())
    if len(significant) == 0:
        print('WARNING: {}: nothing reaches FDR < {}, so this panel is left out of the heatmap'.format(resource, fdr_threshold))
        continue
    order = list(significant)
    linkage = None
    if len(order) >= 3:
        # cluster rows on their three scores: euclidean distance keeps both direction and strength, average linkage, leaves in optimal order
        linkage = scipy.cluster.hierarchy.linkage(score.loc[order].values, method='average', metric='euclidean', optimal_ordering=True)
        order = [order[i] for i in scipy.cluster.hierarchy.leaves_list(linkage)]
    panels.append((resource, score.loc[order], padj.loc[order], linkage))

# one figure per resource: dendrogram on the left, heatmap, row names on the right, colour bar at the far right
file_tags = {'Hallmarks': 'hallmarks', 'TFs (CollecTRI)': 'tfs'}
for resource, score, padj, linkage in panels:
    n = len(score.index)
    figure = matplotlib.pyplot.figure(figsize=(7, 0.22 * n + 1.6))
    labels = [s.replace('HALLMARK_', '') for s in score.index]
    label_space = max(0.8, 0.085 * max(len(l) for l in labels))   # room for the row names, scaled to the longest one
    grid = figure.add_gridspec(1, 4, width_ratios=[1.2, 3, label_space, 0.15], wspace=0.02, left=0.02, right=0.9, top=1 - 0.5 / (0.22 * n + 1.6), bottom=1.1 / (0.22 * n + 1.6))
    dendrogram_ax = figure.add_subplot(grid[0, 0])
    ax = figure.add_subplot(grid[0, 1])
    colorbar_ax = figure.add_subplot(grid[0, 3])

    if linkage is not None:
        scipy.cluster.hierarchy.dendrogram(linkage, orientation='left', ax=dendrogram_ax, no_labels=True, color_threshold=0, above_threshold_color='0.4')
        dendrogram_ax.set_ylim(10 * n, 0)   # first leaf at the top, matching the heatmap rows
    dendrogram_ax.axis('off')

    vmax = numpy.nanmax(numpy.abs(score.values))
    image = ax.imshow(score.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
    sig_r, sig_c = numpy.where(padj.values < fdr_threshold)
    ax.scatter(sig_c, sig_r, s=30, marker='*', color='black', edgecolors='none')
    ax.yaxis.tick_right()
    ax.set_yticks(range(n))
    ax.set_yticklabels(labels, size=8)
    ax.set_xticks(range(len(contrasts)))
    ax.set_xticklabels(list(contrasts), rotation=30, ha='right', rotation_mode='anchor', size=9)
    ax.tick_params(length=0)
    ax.set_title(resource, size=11, loc='left')
    for spine in ax.spines.values():
        spine.set_visible(False)

    colorbar = figure.colorbar(image, cax=colorbar_ax)
    colorbar.set_label('ULM score', size=8)
    colorbar.ax.tick_params(labelsize=7)
    figure.text(0.02, 0.01, 'star: FDR < {}; rows: significant in at least one contrast with an absolute score of at least {} in at least one'.format(fdr_threshold, min_abs_score), size=8)
    matplotlib.pyplot.savefig(output_dir + '/enrichment_decoupler_' + version + '.' + file_tags[resource] + '.png', dpi=200)
    matplotlib.pyplot.close(figure)
