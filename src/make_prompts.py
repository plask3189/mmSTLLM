import pandas as pd


def get_marker_sets(adata_de_hvg, cluster_id, clusters_of_interest):
	import pandas as pd
	de_markers = []
	for cl in clusters_of_interest:
	    genes = adata_de_hvg.uns["rank_genes_groups"]["names"][cl][:10]
	    de_markers.append({"Cluster": cl, "Top_Genes": list(genes)})
	de_markers_table = pd.DataFrame(de_markers)
	cluster_markers = de_markers_table[de_markers_table["Cluster"] == cluster_id]["Top_Genes"].explode().tolist()
	print(f"Markers to submit to gpt {cluster_id}: {cluster_markers}")

	# genes differentially expressed in otehr markers. 
	other_markers = de_markers_table[de_markers_table["Cluster"] != cluster_id]["Top_Genes"].explode().tolist()
	print(f"Markers for other markers {other_markers}")
	return(cluster_markers, other_markers)

def log_gene_list(logger, name, genes, preview_n=5):
    if genes is None:
        logger.info(f"{name}: None")
        return

    n = len(genes)
    preview = genes[:preview_n]

    logger.info(
        f"\n {name}: n={n}, preview={preview}\n"
    )


def make_prompt(tissue, genes_as_cell_type_hint, other_markers, gene_list, pompt_type, img_id=None):

	if pompt_type == "text_only":
		prompt = {
		    "role": "user",
		    "content": [
		        {
		            "type": "input_text",
		            "text": (
		                "Return ONLY valid JSON. Do not include any explanatory text outside the JSON.\n\n"

		                f"TASK:\n"
		                f"Using ONLY the differential gene expression information provided below, "
		                f"infer the 5 most likely cell types for a target cell population from {tissue} tissue.\n\n"

		                f"CONTEXT:\n"
		                f"- Differentially expressed genes for the target cell population: {genes_as_cell_type_hint}\n"
		                f"- Differentially expressed genes for the comparison/background cell populations: {other_markers}\n"
		                f"- Allowed gene universe (this list is complete and exhaustive): {gene_list}\n\n"

		                "CRITICAL CONSTRAINTS (MUST BE FOLLOWED):\n"
		                "- Treat the provided gene list as the COMPLETE universe of possible genes.\n"
		                "- Canonical markers that are NOT present in the gene list are STRICTLY FORBIDDEN, "
		                "even if they are well known in the literature.\n"
		                "- Cell type hypotheses MUST be derived solely from patterns, functions, and co-occurrence "
		                "within the provided gene list.\n\n"

		                "FOR EACH PROPOSED CELL TYPE:\n"
		                "1. Provide a concise biological rationale grounded in gene expression programs, "
		                "cellular function, lineage, and/or differentiation state supported by the provided genes.\n"
		                "2. Provide EXACTLY 10 marker genes that would uniquely verify this cell type.\n\n"

		                "MARKER SELECTION RULES:\n"
		                "- All markers MUST be selected from the provided gene list.\n"
		                "- Each gene may be used for AT MOST ONE cell type across the entire output.\n"
		                "- Do NOT introduce canonical or expected markers unless they appear in the gene list.\n"
		                "- If evidence is limited, prefer closely related subtypes or differentiation states "
		                "over unrelated cell lineages.\n\n"

		                "OUTPUT FORMAT (MUST MATCH EXACTLY):\n"
		                "{\n"
		                "  \"predicted_cell_types\": [\n"
		                "    {\n"
		                "      \"cell_type\": \"<cell type name>\",\n"
		                "      \"rationale\": \"<gene-expression-based biological justification>\",\n"
		                "      \"markers_to_verify\": [\n"
		                "        \"m1\", \"m2\", \"m3\", \"m4\", \"m5\",\n"
		                "        \"m6\", \"m7\", \"m8\", \"m9\", \"m10\"\n"
		                "      ]\n"
		                "    }\n"
		                "  ]\n"
		                "}\n\n"

		                "IMPORTANT:\n"
		                "- Do not repeat genes across cell types.\n"
		                "- Do not infer or hallucinate genes outside the provided gene list.\n"
		                "- If multiple cell types are plausible, prefer lineage-consistent or differentiation-state variants.\n"
		                "- If the output cannot be expressed as valid JSON, return {} and nothing else."
		            )
		        }
		    ]
		}
	else: 
		print(img_id)
		prompt = {
		    "role": "user",
		    "content": [
		        {
		            "type": "input_image",
		            "file_id": img_id,
		        },
		        {
		            "type": "input_text",
		            "text": (
		                "Return ONLY valid JSON. Do not include any explanatory text outside the JSON.\n\n"

		                f"TASK:\n"
		                f"For the cells outlined in white in the attached image of {tissue} cells, "
		                f"predict the 5 most likely cell types based on the image staining pattern, where each cell of interest is surrounded by a white outline"
		                f"relative to the surrounding cells not outlined in white.\n\n"

		                f"CONTEXT:\n"
		                f"- Differentially expressed genes for the white outlined cells: {genes_as_cell_type_hint}\n"
		                f"- Differentially expressed genes for the non-outlined cells: {other_markers}\n\n"

		                f"FOR EACH PROPOSED CELL TYPE:\n"
		                f"1. Provide a concise morphology and staining-based justification grounded in the image.\n"
		                f"2. Provide EXACTLY 10 marker genes that would uniquely verify this cell type.\n\n"

		                f"MARKER SELECTION RULES:\n"
		                f"- All markers MUST be selected from the following gene list: {gene_list}\n"
		                f"- Each gene may be used for AT MOST ONE cell type across the entire output\n"
		                f"- Markers should be biologically plausible and specific for the proposed cell type\n\n"

		                f"OUTPUT FORMAT (MUST MATCH EXACTLY!):\n"
		                "{\n"
		                "  \"predicted_cell_types\": [\n"
		                "    {\n"
		                "      \"cell_type\": \"<cell type name>\",\n"
		                "      \"morphology\": \"<image-based morphology and staining rationale>\",\n"
		                "      \"markers_to_verify\": [\n"
		                "        \"m1\", \"m2\", \"m3\", \"m4\", \"m5\",\n"
		                "        \"m6\", \"m7\", \"m8\", \"m9\", \"m10\",\n"
		                "      ]\n"
		                "    }\n"
		                "  ]\n"
		                "}\n\n"

		                "IMPORTANT:\n"
		                "- Do not repeat genes across cell types.\n"
		                "- Do not infer genes outside the provided gene list.\n"
		                "- If biological evidence is weak, still provide the best-supported hypothesis."
		            ),
		        },
		    ],
		}

	return(prompt)

