import warnings
warnings.filterwarnings("ignore")
from openai import OpenAI
import matplotlib.pyplot as plt
import tifffile
import numpy as np
import scanpy as sc
import pandas as pd
import h5py
import anndata as ad
import matplotlib.pyplot as plt
import warnings
import os
import squidpy as sq
import spatialdata as sd
import spatialdata_io as sio
import spatialdata_plot
from spatialdata_io import xenium
from spatialdata import bounding_box_query
import math
import spatialdata
import spatialdata_io
import matplotlib.colors as mpc
import json
import re
import yaml
import argparse
#import importlib
import plot_morphology
#importlib.reload(src.plot_morphology)
from plot_morphology import crop0
#mportlib.reload(src.plot_morphology)
from plot_morphology import get_render_data
from plot_morphology import generate_composite_img
from plot_morphology import generate_stains_grid_img
import logging
from pathlib import Path
from submit_prompt import submit_prompt
#log_path = Path(config["save_dir"]) / "annotation_log_dir.log"
logging.basicConfig(level=logging.INFO)
#fh = logging.FileHandler(log_path)


def download_data(config):
	#rint(config_path)
	#xenium_path = "/Users/kateplas/Downloads/Xenium_Prime_Human_Skin_FFPE_outs"
	xenium_path = config["xenium_path"]
	logging.info(f'Downloading Xenium data from: {xenium_path}')
	sdata = sio.xenium(xenium_path)
	#The "cell_boundaries" shapes point us to the spatial locations and shape of the cells, while the "table" object points us to the gene expression. 
	#We need to link them together with the function set_table_annotates_spatialelement
	sdata.tables["table"].obs["region"] = "cell_boundaries" # cell circles to cell_boundaries.
	sdata.set_table_annotates_spatialelement("table", region="cell_boundaries")
	#print(sdata)
	#print(sdata["table"])
	return(sdata)

def preprocess_xenium_data(sdata):
	logging.info(f'Beginning preprocessing')
	# based off of this: https://spatialdata.scverse.org/en/latest/tutorials/notebooks/notebooks/examples/technology_xenium.html
	adata = sdata["table"]
	# We store the counts in the layers in case we need it for future purposes. In this analysis guide, we don't use it.
	adata.layers["counts"] = adata.X.copy()
	# Based on the histogram plot, here we choose 20 transcript counts as lower cutoff
	thres = np.quantile(adata.obs["total_counts"], 0.98)
	sc.pp.filter_cells(adata, min_counts=20)
	sc.pp.filter_cells(adata, max_counts=thres)
	# We also filter out genes that are rarely expressed
	sc.pp.filter_genes(adata, min_cells=100)
	sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=2000)
	# Log Normalization
	logging.info(f'Normalizing adata')
	sc.pp.normalize_total(adata)
	sc.pp.log1p(adata)
	adata.layers["lognorm"] = adata.X.copy()
	logging.info(f'Scaling adata')
	# Scaling of data, we don't center the data here as the data centering is done in PCA and this keeps the X sparse for memory efficiency.
	sc.pp.scale(adata, zero_center=False, max_value=10)
	sdata["table"]= adata
	return(sdata)

def add_cluster_data(sdata, config):
	xenium_path = config["xenium_path"]
	adata = sdata["table"] 
	clusters = pd.read_csv(f"{xenium_path}/analysis/clustering/gene_expression_graphclust/clusters.csv")
	clusters["Cluster"] = "cluster_" + clusters["Cluster"].astype(str)
	print(clusters.head())
	obs = adata.obs.copy()
	cols_to_drop = [c for c in adata.obs.columns if ("Barcode" in c or "Cluster" in c)]
	adata.obs = adata.obs.drop(columns=cols_to_drop)
	print("Dropped columns:", cols_to_drop)
	print(adata)
	merged = obs.merge(
	    clusters,
	    how="left",
	    left_on="cell_id",
	    right_on="Barcode"
	)
	#merged["Cluster"] = merged["Cluster"]
	merged = merged.drop(columns=["Barcode"])
	adata.obs = merged
	#print("merged:")
	#print(adata.obs)
	adata.obs["Cluster"] = adata.obs["Cluster"].astype(str).astype("category")
	sdata["table"]= adata
	#print(sdata)
	return(sdata)


def crop_data(sdata, config):
	logging.info(f'Cropping data')
	scale = 1 / 0.2125
	xenium_crop_coordinates_path=config["xenium_crop_coordinates_path"]
	with open(xenium_crop_coordinates_path) as f:
	    lines = f.readlines()
	coord_lines = [l.strip() for l in lines if l.startswith("Selection") and "," in l]
	coords = pd.DataFrame(
	    [l.split(",") for l in coord_lines],
	    columns=["label", "x", "y"]
	)
	coords["x"] = pd.to_numeric(coords["x"], errors="coerce")
	coords["y"] = pd.to_numeric(coords["y"], errors="coerce")
	coords = coords.dropna(subset=["x", "y"])
	xmin_microns = int(round(coords["x"].min()))
	xmax_microns = int(round(coords["x"].max()))
	ymin_microns = int(round(coords["y"].min()))
	ymax_microns = int(round(coords["y"].max()))

	min_x = xmin_microns * scale
	min_y = ymin_microns * scale
	max_x =xmax_microns * scale
	max_y = ymax_microns * scale

	cropped_sdata = crop0(sdata, min_x, min_y, max_x, max_y)
	cropped_sdata.tables["table"].obs["region"] = "cell_boundaries"  #originally it is all cell_circles. So convert to cell_boundaries
	cropped_sdata.set_table_annotates_spatialelement("table", region="cell_boundaries")
	cropped_sdata
	n_cells = len(cropped_sdata.tables["table"].obs)
	logging.info(f"Cropped dataset contains {n_cells} cells")

	#cropped_sdata.write("cropped_sdata2.zarr",overwrite=True)
	#list(cropped_sdata["table"].obs["cell_id"])
	logging.info(f'Finished cropping data')
	return(cropped_sdata, xmin_microns, ymin_microns)

def get_clusters_of_interest(cropped_sdata):
	clusts= list(cropped_sdata.table.obs["Cluster"])
	cluster_counts = cropped_sdata.table.obs["Cluster"].value_counts()
	clusters_of_interest = cluster_counts.head(5).index.tolist()
	logging.info(f'clusters_of_interest: {clusters_of_interest}')

	return(clusters_of_interest)


def perform_de(sdata, clusters_of_interest, config):
	logging.info(f'Performing differential expression')
	adata = sdata["table"]
	#clusters_of_interest = config["clusters_of_interest"]
	adata_de = adata[adata.obs["Cluster"].isin(clusters_of_interest)].copy()
	sc.pp.highly_variable_genes(adata_de, flavor="seurat_v3", n_top_genes=3000)
	adata_de_hvg = adata_de[:, adata_de.var["highly_variable"]].copy()
	adata_de_hvg.obs["Cluster"] = adata_de_hvg.obs["Cluster"].cat.remove_unused_categories()
	sc.tl.rank_genes_groups(
	    adata_de_hvg,
	    groupby="Cluster",
	    method="wilcoxon",
	    #layer="lognorm",
	    pts=True,
	    n_genes=2000
	)
	sc.settings.figdir = config["save_dir"]
	sc.pl.rank_genes_groups_dotplot(
	    adata_de_hvg,
	    n_genes=5,
	    dendrogram=False,
	    standard_scale="group",
	    figsize=(7.5, 1.5),
	    show=True,
	    save="rank_genes_dotplot.png"
	)
	logging.info(f'Saved dotplot for differential expression')
	return(adata_de_hvg)


def make_spatial_plots(cropped_sdata, clusters_of_interest, xmin_microns, ymin_microns, config):
	table = cropped_sdata["table"].obs
	cell_group = table.set_index("cell_id")["Cluster"]
	shapes = cropped_sdata.shapes["cell_boundaries"]
	for cluster_id in clusters_of_interest:
	    cluster_cells = cell_group[cell_group == cluster_id].index
	    cluster_segmentation_subset = shapes.loc[shapes.index.intersection(cluster_cells)]
	    if cluster_segmentation_subset.empty:
	        print(f"{cluster_id}: no boundaries in crop, skipping")
	        continue
	    cropped_sdata.shapes[f"{cluster_id}"] = cluster_segmentation_subset
	    print(
	        f"Added {cluster_id} to shapes"
	        f"({cluster_segmentation_subset.shape[0]} geometries)"
	    )
	color_scales, channel_names, norms = get_render_data(cropped_sdata)
	#importlib.reload(src.plot_morphology)

	save_dir = config["save_dir"]
	os.makedirs(save_dir, exist_ok=True)
	for cluster_id in clusters_of_interest:
	    generate_composite_img(cropped_sdata, cluster_id, xmin_microns, ymin_microns, config["save_dir"])
	    #generate_stains_grid_img(cropped_sdata, cluster_id, color_scales, channel_names, norms, save_dir)

def main():
    parser = argparse.ArgumentParser(description="mmSTLLM")
    parser.add_argument("--config_path", type=str, help="xenium outs file path")
    parser.add_argument("--open_ai_key", type=str, help="open ai key")

    args = parser.parse_args()
    print(f"config_path: {args.config_path}! ")
    with open(args.config_path, "r") as f:
    	config = yaml.safe_load(f)
    sdata = download_data(config)
    sdata = preprocess_xenium_data(sdata)
    sdata = add_cluster_data(sdata, config)
    cropped_sdata, xmin_microns, ymin_microns = crop_data(sdata, config)
    clusters_of_interest = get_clusters_of_interest(cropped_sdata)
    adata_de_hvg = perform_de(sdata, clusters_of_interest, config)
    make_spatial_plots(cropped_sdata, clusters_of_interest, xmin_microns, ymin_microns, config)
    # update yaml with cluster stats
    cluster_stats_dict = {}
    for cluster_id in clusters_of_interest:
    	cluster_stats_dict[cluster_id] = len(cropped_sdata.shapes[cluster_id])
    config["cluster_stats"] = cluster_stats_dict
    print(config)
    with open(args.config_path, "w") as f:
    	yaml.safe_dump(config, f, sort_keys=False)

    submit_prompt(adata_de_hvg, clusters_of_interest, config, args.open_ai_key)


if __name__ == "__main__":
	main()
















