import os
import yaml


def load_config(dataset_name, config_base_dir="config"):
    """
    Load and resolve a YAML config file for a dataset, applying path templates.

    Args:
        dataset_name (str): Dataset name used to locate YAML file.
        config_base_dir (str): Base directory where YAML configs are stored.

    Returns:
        dict: A resolved config dictionary with dynamic paths expanded.
    """
    config_path = os.path.join(config_base_dir, f"{dataset_name}.yaml")

    if not os.path.isfile(config_path):
        raise FileNotFoundError(f"Config file not found: {config_path}")

    # Load raw config
    with open(config_path, "r") as f:
        cfg = yaml.safe_load(f)

    # ------------------------------------------------------------------
    # Basic identifiers
    # ------------------------------------------------------------------
    dataset_name = cfg["dataset_name"]
    gene_annotation_name = cfg["gene_annotation_name"]

    # ------------------------------------------------------------------
    # Expand base directories
    # ------------------------------------------------------------------
    cfg["assembly_dir"] = cfg["assembly_dir"].format(
        dataset_name=dataset_name
    )

    cfg["annotation_dir"] = cfg["annotation_dir"].format(
        dataset_name=dataset_name
    )

    cfg["output_dir"] = cfg["output_dir"].format(
        dataset_name=dataset_name,
        gene_annotation_name=gene_annotation_name
    )

    # ------------------------------------------------------------------
    # Subdirectories
    # ------------------------------------------------------------------
    gene_subdir = cfg["subdirs"]["gene"].format(
        gene_annotation_name=gene_annotation_name
    )
    rep_subdir = cfg["subdirs"]["rep"]

    gene_dir = os.path.join(cfg["annotation_dir"], gene_subdir)
    rep_dir = os.path.join(cfg["annotation_dir"], rep_subdir)

    cfg["gene_dir"] = gene_dir
    cfg["rep_dir"] = rep_dir

    # ------------------------------------------------------------------
    # Build formatting context
    # ------------------------------------------------------------------
    format_ctx = {
        **cfg,
        "dataset_name": dataset_name,
        "gene_annotation_name": gene_annotation_name,
        "gene_dir": gene_dir,
        "rep_dir": rep_dir,
    }

    # ------------------------------------------------------------------
    # Resolve relative paths
    # ------------------------------------------------------------------
    resolved_paths = {}
    for key, template in cfg["relative_paths"].items():
        resolved_paths[key] = template.format(**format_ctx)

    cfg.update(resolved_paths)

    return cfg

