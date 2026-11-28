import scanpy as sc
import os

def run_analysis():
    input_file = "OMIX022119-02.h5ad"
    output_dir = "results"
    os.makedirs(output_dir, exist_ok=True)

    adata = sc.read_h5ad(input_file)
    print(f"数据读取成功！细胞数: {adata.n_obs}, 基因数: {adata.n_vars}")

    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    adata.var['ribo'] = adata.var_names.str.startswith(('RPS', 'RPL'))
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt', 'ribo'], inplace=True, percent_top=None)
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=3000, flavor='seurat_v3')

    sc.pp.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=0.5)

    if 'spatial' in adata.uns:
        sc.pl.spatial(adata, color='leiden', save='_leiden.png')

    marker_genes = ['TGFB1', 'COL1A1', 'COL3A1', 'CXCL12', 'CXCR4', 'CD68', 'ACTA2']
    sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')
    sc.pl.rank_genes_groups_dotplot(adata, marker_genes, save='_markers.png')

    adata.write(f"{output_dir}/IgAN_processed.h5ad")
    print("分析完成，结果已保存。")

if __name__ == "__main__":
    run_analysis()
