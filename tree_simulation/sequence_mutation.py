"""Sequence Mutation Simulator along Phylogenetic Trees using TOML configuration.

This module provides a command-line utility to simulate nucleotide sequence evolution
along a specified phylogenetic tree using configuration parameters loaded from a TOML file.

Tip dates are process_start_date + the time at which each tip was sampled + the sequencing
delay; the sampling times are read from the trajectory file of the process that produced the tree.

Example:
    $ python sequence_mutation.py --config config_mutation.toml \\
        -r root.txt -t sim.sampled.trees -i 0 -j sim.traj -l 0.5383 -d 14
"""

import argparse
from pathlib import Path
import random
import tomllib
import sys
from Bio import SeqIO
from general_utils import log_and_save_parameters
from sequence_mutation_utils import simulate_sequences_on_tree

# The tree, the trajectory and process_length are in years; the sequencing delay is given in days.
DAYS_PER_YEAR = 365


def parse_args():
    p = argparse.ArgumentParser(
        description="Simulate sequence mutations along a given phylogeny using a TOML configuration file."
    )
    p.add_argument(
        "--config",
        "-c",
        type=str,
        default="config_mutation.toml",
        help="Path to the TOML configuration file (default: config_mutation.toml).",
    )
    p.add_argument(
        "--output-dir",
        "-o",
        type=str,
        default="data/simulated_sequences",
        help="Output directory for the generated sequences and logs (default: 'data/simulated_sequences').",
    )
    p.add_argument(
        "--root-sequence-file",
        "-r",
        type=str,
        required=True,
        help="Path to the root sequence file (default: 'data/root_sequences/test_root_sequence_500.txt').",
    )
    p.add_argument(
        "--tree-file",
        "-t",
        type=str,
        required=True,
        help="Path to the phylogenetic tree file (default: 'data/remaster_trees/logs/sim.sampled.trees').",
    )
    p.add_argument(
        "--tree-id",
        "-i",
        type=int,
        required=True,
        help="ID ([0, N-1]) of the tree in the trees file containing N trees."
    )
    p.add_argument(
        "--trajectory-file",
        "-j",
        type=str,
        default=None,
        help="Path to the trajectory file of the process (columns Sample, t, population, index, value). "
             "Its 'Sample' index must match --tree-id; it gives the time at which each tip was sampled. "
             "Not needed with --sampling-times-csv."
    )
    p.add_argument(
        "--sampling-times-csv",
        type=str,
        default=None,
        help="csv with the columns name,time giving the sampling time of every tip, as written by "
             "sample_weekly_tips.py. Use it for a tree whose tips were drawn from the full tree "
             "after the simulation: the times are then known per tip and the trajectory is not read."
    )
    p.add_argument(
        "--tree-index",
        type=int,
        default=None,
        help="index of the tree inside --tree-file, if it differs from --tree-id (default: --tree-id). "
             "The weekly sampling writes one tree per file, so that index is 0 while --tree-id "
             "still names the simulation and the output folder."
    )
    p.add_argument(
        "--process-length",
        "-l",
        type=float,
        required=True,
        help="Length of the whole process, in years (the time units of the tree). "
             "The present is process_start_date + process_length."
    )
    p.add_argument(
        "--sequencing-delay",
        "-d",
        type=float,
        default=0.0,
        help="Delay between sampling and sequencing, in days (default: 0). It is converted to years "
             f"(1 year = {DAYS_PER_YEAR} days) and added to the date of every sequence in the FASTA file."
    )
    return p.parse_args()


def load_config(config_path: Path) -> dict:
    if not config_path.exists():
        sys.exit(f"Error: Configuration file not found at '{config_path}'.")

    with open(config_path, "rb") as f:
        config = tomllib.load(f)

    if "root_date" in config:
        sys.exit(f"Error: 'root_date' in '{config_path}' has been renamed to 'process_start_date' "
                 "(the date of the origin of the process, not of the tree's root).")

    if "process_length" in config:
        sys.exit(f"Error: 'process_length' in '{config_path}' is no longer read from the configuration file; "
                 "pass it with --process-length (-l) instead.")

    # required_keys = ["tree_file", "root_sequence_file"]
    # missing = [k for k in required_keys if k not in config]
    # if missing:
    #     sys.exit(f"Error: Missing required keys in '{config_path}': {', '.join(missing)}")

    return {
        "sub_model": str(config.get("sub_model", "HKY")),
        "kappa": float(config.get("kappa", 2.0)),
        "transition_rates": config.get("transition_rates"),
        "frequencies": [float(f) for f in config.get("frequencies", [0.25, 0.25, 0.25, 0.25])],
        "clock_rate": float(config.get("clock_rate", 1.0)),
        "gamma_shape": float(config.get("gamma_shape", 0.5)),
        "gamma_categories": int(config.get("gamma_categories", 4)),
        "process_start_date": float(config.get("process_start_date", 2002.0)),
        "seed": config.get("seed"),
    }


def validate_config(cfg: dict):
    errors = []

    if cfg["sub_model"] not in ["HKY", "GTR"]:
        errors.append("'sub_model' must be either 'HKY' or 'GTR'.")

    # Use round() to avoid standard floating-point precision error (e.g. 0.30 + 0.18 + 0.20 + 0.32 == 1.0000000000000002)
    if round(sum(cfg["frequencies"]), 5) != 1.0:
        errors.append(f"'frequencies' must sum to 1.0 (currently sums to {sum(cfg['frequencies'])}).")

    if cfg["transition_rates"] is not None and len(cfg["transition_rates"]) != 6:
        errors.append("'transition_rates' must contain exactly 6 values (AC, AG, AT, CG, CT, GT).")

    if cfg["process_length"] <= 0:
        errors.append(f"'--process-length' must be a positive number (got {cfg['process_length']}).")

    if cfg["sequencing_delay"] < 0:
        errors.append(f"'--sequencing-delay' must not be negative (got {cfg['sequencing_delay']}).")

    if errors:
        sys.exit("Validation Error(s) in configuration:\n  - " + "\n  - ".join(errors))


def main():
    cli_args = parse_args()
    config_path = Path(cli_args.config)

    cfg = load_config(config_path)
    cfg["output_dir"] = cli_args.output_dir
    cfg["root_sequence_file"] = cli_args.root_sequence_file
    cfg["tree_file"] = cli_args.tree_file
    cfg["tree_id"] = cli_args.tree_id
    cfg["trajectory_file"] = cli_args.trajectory_file
    cfg["sampling_times_csv"] = cli_args.sampling_times_csv
    cfg["tree_index"] = cli_args.tree_index
    cfg["process_length"] = cli_args.process_length
    cfg["sequencing_delay"] = cli_args.sequencing_delay  # in days, as given
    validate_config(cfg)

    if cfg["sampling_times_csv"]:
        if not Path(cfg["sampling_times_csv"]).exists():
            sys.exit(f"Error: Sampling times csv not found at '{cfg['sampling_times_csv']}'.")
    elif not cfg["trajectory_file"]:
        sys.exit("Error: give either --trajectory-file or --sampling-times-csv to date the tips.")
    elif not Path(cfg["trajectory_file"]).exists():
        sys.exit(f"Error: Trajectory file not found at '{cfg['trajectory_file']}'.")

    # The simulation "now": only logged, the tip dates do not depend on it
    cfg["present_date"] = cfg["process_start_date"] + cfg["process_length"]

    # Same unit as the tree (years), so it can be added to the tip dates
    cfg["sequencing_delay_years"] = cfg["sequencing_delay"] / DAYS_PER_YEAR

    if cfg["seed"] is not None:
        random.seed(cfg["seed"])

    if cfg["transition_rates"]:
        custom_mu = {
            "AC": cfg["transition_rates"][0],
            "AG": cfg["transition_rates"][1],
            "AT": cfg["transition_rates"][2],
            "CG": cfg["transition_rates"][3],
            "CT": cfg["transition_rates"][4],
            "GT": cfg["transition_rates"][5],
        }
    else:
        custom_mu = None

    gamma_dist = {
        "alpha": cfg["gamma_shape"],
        "num_categories": cfg["gamma_categories"],
    }

    root_seq_path = Path(cfg["root_sequence_file"])
    root_file_type = root_seq_path.suffix.lstrip(".").lower()

    if root_file_type == "txt":
        with open(root_seq_path, "r") as f:
            root_sequence = f.read().replace("\n", "").replace("\r", "").strip()
    elif root_file_type in ["fasta", "fa"]:
        root_sequence = next(SeqIO.parse(root_seq_path, "fasta")).seq
        root_sequence = str(root_sequence).replace("N", "").replace("-", "")
    else:
        sys.exit(f"Error: Sequence root file extension must be '.txt' or '.fasta' (got: '.{root_file_type}')")

    output_dir = Path(cfg["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)

    log_and_save_parameters(cfg, output_dir, filename="parameters.txt")

    simulate_sequences_on_tree(
        tree_file=cfg["tree_file"],
        tree_id=cfg["tree_id"],
        trajectory_file=cfg["trajectory_file"],
        sampling_times_file=cfg["sampling_times_csv"],
        tree_index=cfg["tree_index"],
        process_length=cfg["process_length"],
        root_sequence=root_sequence,
        sub_model=cfg["sub_model"],
        clock_rate=cfg["clock_rate"],
        frequencies=cfg["frequencies"],
        kappa=cfg["kappa"],
        mutation_rates=custom_mu,
        gamma_dist=gamma_dist,
        output_dir=cfg["output_dir"],
        process_start_date=cfg["process_start_date"],
        sequencing_delay=cfg["sequencing_delay_years"]
    )


if __name__ == "__main__":
    main()