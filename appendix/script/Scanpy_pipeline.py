#%%
#https://scanpy.readthedocs.io/en/stable/tutorials
import pandas as pd
import numpy as np
import scanpy as sc
import os
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns
# import scvi
import argparse

# Set plotting parameters
mpl.rcParams['xtick.labelsize'] = 12
mpl.rcParams['ytick.labelsize'] = 12
mpl.rcParams['axes.titlesize'] = 15
mpl.rcParams['axes.spines.top'] = False
mpl.rcParams['axes.spines.right'] = False
mpl.rcParams['font.sans-serif'] = 'DejaVu Sans'
mpl.rcParams['figure.dpi'] = 300
mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42

#%%
#=================================================================
#+++++++++++++++++++++++Step 0-1 Parser  +++++++++++++++++++++++++
#=================================================================

parser = argparse.ArgumentParser(description="scRNA-seq Scanpy pipeline")
parser.add_argument('--count_table', type=str, required=True, help='Path to count table file')
parser.add_argument('--gff_file', type=str, required=True, help='Path to GFF3 annotation file')
parser.add_argument('--output_dir', type=str, required=True, help='Directory to save outputs')
parser.add_argument('--overlap', type=str, required=True, help='Allow overlapping genes (T/F)')

args = parser.parse_args()

count_table = args.count_table
gff_file = args.gff_file
output_dir = args.output_dir
Overlap = args.overlap

#%%
# count_table="/research/groups/ma1grp/home/zyu/work_2025/scRNA_5_May/concatemer/4_extract_mapping_10k/0_3_umi_gene_count/TS_CDS.gene.tsv.gz"
# gff_file="/research/groups/ma1grp/home/zyu/work_2025/ref/ref/Ma_L5H_1_polished_original.gff3"
# output_dir="/research/groups/ma1grp/home/zyu/work_2025/scRNA_6_June/learning_new_tools/scvi"
# Overlap = "F"

print("========Parameters setting========")
print(f"Count table: {count_table}")
print(f"GFF file: {gff_file}")
print(f"Output directory: {output_dir}")
print(f"Allow overlapping genes: {Overlap}")
print("==================================")
#=================================================================
#+++++++++++++++++++++++Step 0-2 Read gff file  ++++++++++++++++++
#=================================================================
sample_name = count_table.split("/")[-1].split(".")[0]
output_path = os.path.join(output_dir, sample_name)
if not os.path.exists(output_path):
    os.makedirs(output_path)

gff = pd.read_csv(gff_file,sep="\t", comment='#', names=['chrom', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame', 'attribute'])
chrom_length = gff.loc[0, 'end']
gff = gff[gff['source'].notna()]
gff['name'] = gff['attribute'].str.replace("^.*;Name=", "", regex=True).str.replace(";.*$", "", regex=True)
gff['locus_tag'] = gff['attribute'].str.replace("^.*;locus_tag=", "", regex=True).str.replace(";.*$", "", regex=True)
gff['gene_id'] = gff['attribute'].str.replace("^.*;gene=", "", regex=True).str.replace(";.*$", "", regex=True).str.replace("ID=", "", regex=True)

gff = gff[['chrom', 'start', 'end', 'strand', 'name', 'locus_tag','gene_id']]
gff_info = gff[['locus_tag', 'gene_id']]
gff_tab = gff_info.copy()
gff_tab['renamed_locus_tag'] =gff_tab['gene_id'].str.replace("APILKD_.*","",regex=True) + gff_tab['locus_tag'].str.replace("^.*_", "_", regex=True)

#%%
#=================================================================
#+++++++++++++++++++++++Step 1 import count table ++++++++++++++++
#=================================================================
#Step 1-1 Import count table
counts = pd.read_csv(count_table, sep="\t", index_col=0)

#%%
def rename_counts_index(input_counts, gff_tab):
    rename_counts_tab = pd.DataFrame({'locus_tag': input_counts.index})
    rename_counts_tab = pd.merge(rename_counts_tab, gff_tab, on='locus_tag', how='left')
    rename_counts = input_counts.copy()
    rename_counts.index = rename_counts_tab['renamed_locus_tag']
    return rename_counts

#Step 1-2 Process the count table
if Overlap == "T":
    multiple_genes = counts[counts.index.str.contains(",")]
    single_genes = counts[~counts.index.str.contains(",")]
    new_counts = single_genes.reset_index()
    cell_barcodes = counts.columns
    for i in range(len(cell_barcodes)):
        # print(f"Processing cell {i+1}/{len(cell_barcodes)}")
        cell = cell_barcodes[i]
        multiple_genes_df = multiple_genes[[cell]]
        single_genes_df = single_genes[[cell]]
        multiple_genes_df_no_zero = multiple_genes_df[multiple_genes_df[cell] > 0].reset_index()
        multiple_genes_df_no_zero['gene'] = multiple_genes_df_no_zero['gene'].str.split(',')
        multiple_genes_df_no_zero = multiple_genes_df_no_zero.explode('gene')
        new_df = single_genes_df.add(multiple_genes_df_no_zero.set_index('gene'), fill_value=0).astype(int).reset_index()
        new_counts[cell] = new_df[cell]
    new_counts = new_counts.set_index('gene')
#Step 1-3 Save the processed count table
    check_counts = counts.iloc[:, 0:100]
    new_check_counts = new_counts.iloc[:, 0:100]
    check_counts .to_csv(os.path.join(output_path, "0_1_" + sample_name + "_raw_count.tsv"), sep="\t", index=True)
    new_check_counts.to_csv(os.path.join(output_path, "0_2_" + sample_name + "_new_count.tsv"), sep="\t", index=True)

#%%
#Step 1-4 Create AnnData object
if Overlap == "T":
    print("Overlapping genes are allowed")
    re_named_counts = rename_counts_index(new_counts, gff_tab)
    adata = sc.AnnData(X=re_named_counts.T)
    adata.obs_names = re_named_counts.columns
    adata.var_names = re_named_counts.index
    print("Number of cells:", adata.n_obs)
    print("Number of genes:", adata.n_vars)
else:
    print("Overlapping genes are not allowed")
    re_named_counts = rename_counts_index(counts, gff_tab)
    adata = sc.AnnData(X=re_named_counts.T)
    adata.obs_names = re_named_counts.columns
    adata.var_names = re_named_counts.index
    print("Number of cells:", adata.n_obs)
    print("Number of genes:", adata.n_vars)

#%%
#=================================================================
#+++++++++++++++++++++++Step 2 nCount and Feature histogram ++++++
#=================================================================
sc.pp.calculate_qc_metrics(adata, inplace=True)
median_counts = adata.obs['total_counts'].median()
plt.figure(figsize=(4,3))
plt.hist(adata.obs['total_counts'], bins=100, color='#eddc89',alpha=0.5, edgecolor='#eddc89')
plt.xlim(0, 200)
plt.xlabel('Counts per cell', fontsize=12)
plt.ylabel('Frequency', fontsize=12)
plt.axvline(median_counts, color='red', linestyle='--', label=f'Median nCount: {median_counts:.0f}')
plt.legend()
plt.savefig(os.path.join(output_path, "1_1_" + sample_name + "_UMI.jpg"), bbox_inches='tight')


median_features = adata.obs['n_genes_by_counts'].median()
plt.figure(figsize=(4,3))
plt.hist(adata.obs['n_genes_by_counts'], bins=100, color='#98d4dc',alpha=0.5, edgecolor='#98d4dc')
plt.xlim(0, 150)
# plt.ylim(0, 2000)
plt.xlabel('Features per cell', fontsize=12)
plt.ylabel('Frequency', fontsize=12)
plt.axvline(median_features, color='red', linestyle='--', label=f'Median nFeature: {median_features:.0f}')
plt.legend()
plt.savefig(os.path.join(output_path, "1_2_" + sample_name + "_Feature.jpg"), bbox_inches='tight')
#%%
if Overlap == "T":
    all_counts_multiple_genes = multiple_genes.sum().sum()
    all_counts_single_genes = single_genes.sum().sum()
    print(f"Total counts from multiple genes: {all_counts_multiple_genes}")
    print(f"Total counts from single genes: {all_counts_single_genes}")
# Pie chart for counts from multiple vs single genes
    counts_labels = ['Multiple Genes', 'Single Genes']
    counts_values = [all_counts_multiple_genes, all_counts_single_genes]
    plt.figure(figsize=(4,4))
    plt.pie(counts_values, labels=counts_labels, autopct='%1.1f%%', colors=['#f7b267', '#70a9a1'], startangle=90)
    plt.title('Counts Distribution: Multiple vs Single Genes')
    plt.savefig(os.path.join(output_path, "1_3_" + sample_name + "_counts_pie.jpg"), bbox_inches='tight')

#%%
#=================================================================
#++++++++++++++++++++Step 3 Quality Control   ++++++++++++++++++++
#=================================================================
#Remove cells with umi counts < 15
sc.pp.filter_cells(adata, min_counts=15, inplace=True)
#Remove cells with umi counts  > 2000
sc.pp.filter_cells(adata, max_counts=2000, inplace=True)
#Remove genes with umi counts   < 50
sc.pp.filter_genes(adata, min_counts=50, inplace=True)
adata.shape

#%%
#=================================================================
#+++++++++++++++++++++++Step 4 Normalization +++++++++++++++++++++
#=================================================================
# Saving count data
adata.layers["counts"] = adata.X.copy()
# Normalizing to median total counts
sc.pp.normalize_total(adata)
# Logarithmize the data
sc.pp.log1p(adata)

#%%
#=================================================================
#+++++++++++++++++++++++Step 5 Feature selection +++++++++++++++++
#=================================================================
# Step 5-1 Plot the distribution of total counts and log1p total counts
sc.pp.highly_variable_genes(adata, n_top_genes=500)

sc.pl.highly_variable_genes(adata, show=False)
plt.savefig(os.path.join(output_path, "2_1_" + sample_name + "_highly_variable_genes.jpg"), bbox_inches='tight')

#%%
# Step 5-2 Plot the distribution of total counts and log1p total counts
# # Plot the top 20 highest expressed genes
sc.pl.highest_expr_genes(adata, n_top=20, show=False)
plt.savefig(os.path.join(output_path, "2_2_" + sample_name + "_highest_expressed_genes.jpg"), bbox_inches='tight')
# Get the names of the top 20 highest expressed genes
top_20_genes = adata.var['total_counts'].sort_values(ascending=False).head(20)
top_20_genes_tab = pd.DataFrame(top_20_genes).reset_index()
top_20_genes_tab.columns = ['locus_tag', 'Total Counts']
top_20_genes_tab.to_csv(os.path.join(output_path, "2_1_" + sample_name + "_top_20_genes.tsv"), sep="\t", index=False)
#%%
#=================================================================
#++++++++Step 6 Dimensionality Reduction and Clustering ++++++++++
#=================================================================
# Step 6-1 PCA
sc.tl.pca(adata)
ax = sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True, show=False)
plt.savefig(os.path.join(output_path, "2_3_" + sample_name + "_pca_variance_ratio.jpg"), bbox_inches='tight')

# Step 6-2 Computing the neighborhood graph
sc.pp.neighbors(adata, n_neighbors=10, n_pcs=30)
sc.tl.leiden(adata,resolution=0.4,random_state=0,flavor="igraph",n_iterations=2,directed=False)
sc.tl.umap(adata)

# Step 6-3 Plotting UMAP
sc.pl.umap(adata, color='leiden', legend_loc='on data', title='Leiden Clustering', show=False)
plt.savefig(os.path.join(output_path, "2_4_" + sample_name + "_umap_leiden_0.4.jpg"), bbox_inches='tight')

#%%
#=================================================================
#+++++++++++++++++++++++Step 3 Marker genes ++++++++++++++++++++++
#=================================================================
cluster_number = adata.obs['leiden'].nunique()
print(f"Number of clusters: {cluster_number}")
if cluster_number < 2:
    print("Only one cluster found, skipping marker gene identification.")
else:
    sc.tl.rank_genes_groups(adata, method='wilcoxon', groupby='leiden', key_added='rank_genes_groups', n_genes=20, use_raw=False)

    marker_df = sc.get.rank_genes_groups_df(adata, group=None, key='rank_genes_groups')
    marker_df = marker_df.rename(columns={'names': 'locus_tag'})
    marker_df.to_csv(os.path.join(output_path, "3_1_" + sample_name + "_marker_genes.tsv"), sep="\t", index=False)

    top5_markers = marker_df.groupby('group').head(6)
    top5_markers.to_csv(os.path.join(output_path, "3_2_" + sample_name + "_top5_marker_genes.tsv"), sep="\t", index=False)

    marker_genes_dict = {}
    for group in top5_markers['group'].unique():
        marker_genes_dict[group] = top5_markers[top5_markers['group'] == group]['locus_tag'].tolist()

    dotplot_fig = sc.pl.dotplot(adata, marker_genes_dict, "leiden", dendrogram=True, return_fig=True)
    dotplot_fig.add_totals().style(dot_edge_color='black', dot_edge_lw=0.5)
    dotplot_fig.savefig(os.path.join(output_path, "3_3_" + sample_name + "_dotplot_marker_genes.jpg"), bbox_inches='tight')
