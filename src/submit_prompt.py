#importlib.reload(src.plot_morphology)
from make_prompts import get_marker_sets, log_gene_list
import pandas as pd
import make_prompts
#importlib.reload(src.plot_morphology)
from make_prompts import make_prompt, log_gene_list
import logging
from pathlib import Path
from openai import OpenAI
import matplotlib.pyplot as plt
import re
import json
import numpy as np
def submit_prompt(adata_de_hvg, clusters_of_interest, config, open_ai_key):
    log_path = Path(config["save_dir"]) / "annotation_log_dir.log"
    logger = logging.getLogger("annotation")
    logger.setLevel(logging.INFO)
    logger.propagate = False  # critical in notebooks
    # Clear any existing handlers (important for reloads)
    if logger.handlers:
        logger.handlers.clear()

    fh = logging.FileHandler(log_path)
    formatter = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(message)s"
    )
    fh.setFormatter(formatter)
    logger.addHandler(fh)

    models = ["gpt-5.2", "gpt-4.1", "gpt-4o"]
    prompt_types = ["img_and_text", "text_only"]
    tissue = config["tissue"]
    OPENAI_API_KEY= open_ai_key
    client = OpenAI(api_key=OPENAI_API_KEY)

    for cluster_id in clusters_of_interest:
        logger.info(f" \n ------------------------------------------------ \n------------Annotating {cluster_id} ------------ \n  ------------------------------------------------ \n")
        # de markers for cluster and other clusters 
        cluster_markers, other_markers = get_marker_sets(adata_de_hvg, cluster_id, clusters_of_interest)
        genes_as_cell_type_hint = cluster_markers[0:9]
        hvg_sorted = (
            adata_de_hvg.var
                 .loc[adata_de_hvg.var['highly_variable']]
                 .sort_values('highly_variable_rank')
                 .index
                 .tolist()
        )
        # give gpt 990 genes to investigate 
        available_to_propose_gene_list = list(
            set(hvg_sorted[0:1000]) - set(genes_as_cell_type_hint) - set(other_markers)
        )
        log_gene_list(logger, "cluster_markers", cluster_markers)
        log_gene_list(logger, "other_markers", other_markers)
        log_gene_list(logger, "genes_as_cell_type_hint", genes_as_cell_type_hint)
        log_gene_list(logger, "hvg_sorted[:1000]", hvg_sorted[:1000])
        log_gene_list(
            logger,
            "available_to_propose_gene_list",
            available_to_propose_gene_list
        )
        de = adata_de_hvg.uns["rank_genes_groups"]
        top_de_cluster_genes = pd.DataFrame({
            "genes": de["names"][cluster_id],
            "scores": de["scores"][cluster_id],
            "pvals": de["pvals"][cluster_id],
            "pvals_adj": de["pvals_adj"][cluster_id],
            "logfc": de["logfoldchanges"][cluster_id],
        })
        
        top_de_cluster_genes = (# keep only significan genes 
            top_de_cluster_genes
            .loc[
                (top_de_cluster_genes["pvals_adj"] < 0.05) &
                (top_de_cluster_genes["logfc"] >= 1) &
                (top_de_cluster_genes["genes"].isin(available_to_propose_gene_list)) # only judge guesses by genes that we told it it could guess on 
            ]
            .sort_values("scores", ascending=False)
        )
        scoring_gene_set =top_de_cluster_genes.set_index("genes")["scores"].to_dict()
        log_gene_list(logger, "scoring_gene_set", list(scoring_gene_set))
        for prompt_type in prompt_types: 
            image_file_name = f"{config["save_dir"]}/{cluster_id}_{config["image_to_use"]}.png" #"stains_grid_img.png" #"overlay_final.png"
            if prompt_type == "img_and_text":
                uploaded_image = client.files.create(
                    file=open(image_file_name, "rb"),
                    purpose="vision"
                )
                print(f"uploaded image for {cluster_id} with id: {uploaded_image.id}")
            for model_version in models:
                prompt = make_prompt(tissue, genes_as_cell_type_hint, other_markers, available_to_propose_gene_list, prompt_type, img_id=uploaded_image.id)
                response = client.responses.create(
                    model=model_version,
                    input=[prompt]
                )
                
                raw = response.output_text
                raw = raw.strip()
                if (raw.startswith("'") and raw.endswith("'")) or (raw.startswith('"') and raw.endswith('"')):
                    raw = raw[1:-1]
                
                raw = re.sub(r"^```(?:json)?\s*", "", raw)
                raw = re.sub(r"\s*```$", "", raw)
                data = json.loads(raw)
                pretty = json.dumps(data, indent=4)
                #print(pretty)
                # grade the predictions based on if these markers are present in the cluster's differentially expressed genes
                results = []
                for rank, entry in enumerate(data["predicted_cell_types"]):
                    ct = entry["cell_type"]
                    markers = entry["markers_to_verify"]
                
                    found   = [m for m in markers if m in scoring_gene_set]
                    missing = [m for m in markers if m not in scoring_gene_set]
                
                    found_scores = [scoring_gene_set[m] for m in found]
                    mean_score = np.mean(found_scores) if found_scores else np.nan
                
                    results.append({
                        "cell_type": ct,
                        "guessed_markers_found": found,
                        "guessed_markers_missing": missing,
                        "n_guessed_markers_found": len(found),
                        "n_guessed_markers_total": len(markers),
                        "fraction_found": len(found) / len(markers) if markers else np.nan,
                        "score": mean_score,
                        "rank_weighted_score": mean_score / (rank + 1) if not np.isnan(mean_score) else np.nan,
                        "Rank": rank + 1,
                        "cluster": cluster_id,
                        "model": model_version,
                        "prompt_type": prompt_type,
                        "run_name": config["save_dir"]
                    })
                    fraction_score = len(found) / len(markers) if markers else np.nan
                    logger.info(
                        "model=%s | prompt_type=%s | fraction_score=%.4f | cluster=%s" ,
                        model_version,
                        prompt_type,
                        fraction_score,
                        cluster_id
                    )
                grading_df = pd.DataFrame(results)
                print(f"saving to {config["save_dir"]}/{cluster_id}_{model_version}_{prompt_type}_grading_results.csv")
                grading_df.to_csv(f"{config["save_dir"]}/{cluster_id}_{model_version}_{prompt_type}_grading_results.csv", index=False)
                grading_df


