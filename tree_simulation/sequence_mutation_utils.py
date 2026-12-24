import csv
import dendropy
import pyvolve
import numpy as np
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from pathlib import Path
from typing import Optional
# def remove_coma_in_nexus_file(input_file: str, output_file: str) -> None:
#     with open(input_file, "r") as f:
#         content = f.read()

#     # Remove trailing comma before a semicolon (handles whitespace/newlines between them)
#     content_fixed = re.sub(r',(\s*;)', r'\1', content)

#     with open(output_file, "w") as f:
#         f.write(content_fixed)
        
# def convert_nexus_to_newick(nexus_file: str, newick_file: str) -> None:
#     trees = dendropy.TreeList.get(path=nexus_file, schema="nexus")
#     trees.write(path=newick_file, schema="newick")

# Largest mismatch (in time units) between the tree's root-to-tip distances and the sampling
# times of the trajectory that compute_tip_dates() accepts before it refuses to pair them up.
DATE_MATCH_TOLERANCE = 1e-5


def load_sampling_times(trajectory_file: str, tree_id: int, population: str="sampled") -> list:
    """
    Reads the times at which lineages were sampled from a trajectory file.

    The file is tab-separated with the columns Sample, t, population, index, value. For the
    simulation `tree_id` (column "Sample"), the cumulative count of `population` is followed
    over time and every increase of that count is one sampling event.

    Args:
        trajectory_file (str): Path to the trajectory file (e.g. sim.traj).
        tree_id (int): Index of the simulation, i.e. of the tree in the trees file.
        population (str): Name of the cumulative sampling counter. Defaults to "sampled".

    Returns:
        list[float]: One entry per sampled lineage, the time since the start of the process
        at which it was sampled, sorted ascending.
    """
    sampling_times = []
    previous_count = {}
    sample_found = population_found = False

    with open(trajectory_file, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if int(float(row["Sample"])) != tree_id:
                continue
            sample_found = True
            if row["population"] != population:
                continue
            population_found = True

            count = float(row["value"])
            n_new = count - previous_count.get(row["index"], 0.0)
            if n_new < 0 or abs(n_new - round(n_new)) > 1e-9:
                raise ValueError(f"'{population}' in {trajectory_file} (sample {tree_id}) changes by {n_new} "
                                 f"at t={row['t']}; expected a non-negative whole number of sampling events.")
            sampling_times.extend([float(row["t"])] * int(round(n_new)))
            previous_count[row["index"]] = count

    if not sample_found:
        raise ValueError(f"No rows for Sample {tree_id} in {trajectory_file}.")
    if not population_found:
        raise ValueError(f"Population '{population}' not found for Sample {tree_id} in {trajectory_file}.")
    return sorted(sampling_times)


def compute_tip_dates(tree, sampling_times: list, process_start_date: float,
                      process_length: float, tol: float=DATE_MATCH_TOLERANCE) -> dict:
    """
    Returns {tip name (spaces replaced by underscores): sampling date} for every tip,
    where date = process_start_date + time (since the start of the process) at which the tip
    was sampled.

    The tree only knows distances from its own root, which is the MRCA of the sampled lineages
    and lies somewhere after the start of the process. The sampling times therefore come from
    the trajectory, and are paired with the tips by order: the tip furthest from the root was
    sampled last, and so on. If tip k is sampled at time s_k, its distance from the root is
    s_k - (time of the root), so s_k - distance_k must be the same for every tip. This is checked,
    which also catches a tree and a trajectory that do not belong together.

    Args:
        tree (dendropy.Tree): The phylogenetic tree with branch lengths.
        sampling_times (list[float]): Sampling times from load_sampling_times().
        process_start_date (float): Date of the origin of the process (time 0 of the trajectory).
        process_length (float): Length of the process; the present is process_start_date + process_length.
        tol (float): Largest accepted inconsistency, in time units.

    Returns:
        dict: tip name -> sampling date.
    """
    leaves = sorted(((leaf.distance_from_root(), leaf) for leaf in tree.leaf_node_iter()),
                    key=lambda pair: pair[0])
    times = sorted(sampling_times)

    if len(leaves) != len(times):
        raise ValueError(f"The tree has {len(leaves)} tips but the trajectory has {len(times)} sampling events. "
                         "Check that tree_id matches the Sample index of the trajectory.")
    if times and times[-1] > process_length + tol:
        raise ValueError(f"A lineage is sampled at t={times[-1]}, after the end of the process "
                         f"(process_length={process_length}). Check process_length.")

    root_times = [t - dist for t, (dist, _) in zip(times, leaves)]
    if root_times and (max(root_times) - min(root_times) > tol or min(root_times) < -tol):
        raise ValueError("The root-to-tip distances of the tree do not match the sampling times of the "
                         f"trajectory (implied root time between {min(root_times)} and {max(root_times)}; it "
                         "should be one constant value >= 0). Check that the tree and trajectory belong "
                         "together and use the same time units.")

    return {"_".join(leaf.taxon.label.split(" ")): process_start_date + t
            for t, (_, leaf) in zip(times, leaves)}


def load_tip_times_csv(path: str) -> dict:
    """
    Reads the sampling time of every tip from a csv with the columns `name` and `time`
    (as written by sample_weekly_tips.py).

    Args:
        path (str): Path to the csv.

    Returns:
        dict: tip name -> time since the start of the process, in years.
    """
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        missing = {"name", "time"} - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path} is missing column(s): {', '.join(sorted(missing))}.")
        times = {row["name"]: float(row["time"]) for row in reader}
    if not times:
        raise ValueError(f"{path} has no rows.")
    return times


def tip_dates_from_times(tree, times: dict, process_start_date: float,
                         process_length: float, tol: float=DATE_MATCH_TOLERANCE) -> dict:
    """
    Returns {tip name: sampling date} from a tip -> time table, the counterpart of
    compute_tip_dates() for a tree whose tips were drawn after the simulation
    (sample_weekly_tips.py), where the times are known per tip instead of only as a list.

    The times are checked against the tree the same way as in compute_tip_dates(): every tip's
    time minus its distance from the root must give the same root time, which catches a tree
    and a time table that do not belong together.

    Args:
        tree (dendropy.Tree): The phylogenetic tree with branch lengths.
        times (dict): tip name -> time since the start of the process, from load_tip_times_csv().
        process_start_date (float): Date of the origin of the process (time 0 of the trajectory).
        process_length (float): Length of the process.
        tol (float): Largest accepted inconsistency, in time units.

    Returns:
        dict: tip name -> sampling date.
    """
    names = ["_".join(leaf.taxon.label.split(" ")) for leaf in tree.leaf_node_iter()]
    missing = [n for n in names if n not in times]
    if missing:
        raise ValueError(f"No sampling time for {len(missing)} tip(s) of the tree, "
                         f"e.g. {missing[:3]}. Check that the time table and the tree belong "
                         "to the same simulation.")
    late = [n for n in names if times[n] > process_length + tol]
    if late:
        raise ValueError(f"Tip {late[0]} is sampled at t={times[late[0]]}, after the end of the "
                         f"process (process_length={process_length}). Check process_length.")

    root_times = [times["_".join(leaf.taxon.label.split(" "))] - leaf.distance_from_root()
                  for leaf in tree.leaf_node_iter()]
    if max(root_times) - min(root_times) > tol or min(root_times) < -tol:
        raise ValueError("The root-to-tip distances of the tree do not match the given sampling "
                         f"times (implied root time between {min(root_times)} and "
                         f"{max(root_times)}; it should be one constant value >= 0).")

    return {n: process_start_date + times[n] for n in names}


def add_dates(input_fasta: str, tip_dates: dict) -> None:
    """
    Appends the tip dates to the FASTA headers.

    Args:
        input_fasta (str): Path to the FASTA file containing sequences for the tree tips.
        tip_dates (dict): tip name -> sampling date, from compute_tip_dates().

    Returns:
        None. The input FASTA file is overwritten in place with updated sequence IDs.
    """
    records = list(SeqIO.parse(input_fasta, "fasta"))
    for rec in records:
        date = tip_dates[rec.id]
        rec.id = f"{rec.id}_{date:.4f}"
        rec.description = ""

    # output_fasta = f"{input_fasta}"
    SeqIO.write(records, input_fasta, "fasta")


def save_tree_with_dates(tree, output_file: str, tip_dates: dict,
                         schema: str="newick") -> None:
    """
    Saves a copy of the tree whose tip names carry the sampling date, using exactly the
    same naming as add_dates() (e.g. "tipA_2005.1234"), so tree tips match FASTA headers.

    Args:
        tree (dendropy.Tree): The phylogenetic tree with branch lengths.
        output_file (str): Path of the tree file to write.
        tip_dates (dict): tip name -> sampling date, from compute_tip_dates().
        schema (str): Output format, e.g. "newick" or "nexus". Defaults to "newick".

    Returns:
        None. The original tree object is left unchanged.
    """
    # depth=2 also copies the taxa, so renaming them doesn't touch the original tree
    dated_tree = tree.clone(depth=2)
    for leaf in dated_tree.leaf_node_iter():
        name = "_".join(leaf.taxon.label.split(" "))
        leaf.taxon.label = f"{name}_{tip_dates[name]:.4f}"
    
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    # unquoted_underscores keeps labels identical to the FASTA IDs (no added quotes)
    dated_tree.write(path=output_file, schema=schema, unquoted_underscores=True)

def simulate_sequences_on_tree(tree_file: str,
                               tree_id: int,
                               root_sequence: str,
                               trajectory_file: Optional[str],
                               process_length: float,
                               sampling_times_file: Optional[str]=None,
                               tree_index: Optional[int]=None,
                               sub_model: str="HKY",
                               clock_rate: float=1.0,
                               frequencies: list[float]=[0.25, 0.25, 0.25, 0.25],
                               kappa: Optional[float]=2.0,
                               mutation_rates: Optional[dict]=None,
                               gamma_dist: dict={"alpha": 0.5, "num_categories": 1},
                               output_dir: str="./",
                               process_start_date: float=2002.0,
                               sequencing_delay: float=0.0,
                               output_tree_file: Optional[str]=None,
                               tree_schema: str="newick"
                               ) -> None:
    """
    Simulates nucleotide sequence evolution along trees in a Nexus file and saves the output.

    Args:
        tree_file (str): Path to the input Nexus tree file.
        tree_id (int): Index of the tree in the tree file; also the Sample index in the trajectory file.
        root_sequence (str): The ancestral nucleotide sequence to evolve.
        trajectory_file (str): Path to the trajectory file of the process that produced the tree
            (columns Sample, t, population, index, value). Gives the time at which each tip was sampled.
        process_length (float): Length of the whole process, in the same time units as the tree.
            The present is process_start_date + process_length.
        clock_rate (float): Branch length multiplier to scale the evolutionary rate. Defaults to 1.0.
        frequencies (list[float]): Equilibrium frequencies of nucleotides [A, C, G, T].
        mutation_rates (dict): Relative substitution rates for nucleotide pairs.
        gamma_dist (dict): Parameters for Gamma rate heterogeneity (alpha and number of categories).
        output_dir (str): Destination directory for the generated fasta, info, and rate files.
        process_start_date (float): Date of the origin of the process (time 0 of the trajectory).
            Tip dates are process_start_date + sampling time (+ sequencing_delay). Defaults to 2002.0.
        sequencing_delay (float): Delay between sampling and sequencing, in the same time units as the
            tree (years). Added to the date of every tip in the FASTA headers and in the dated tree,
            so the names stay identical. Defaults to 0.0.
        output_tree_file (str, optional): Path where the tree with dated tip names is saved.
            If None, it is saved as "tree_with_dates.nwk" (or ".nex" for nexus) inside the
            tree_<id> output directory.
        tree_schema (str): Format of the saved tree, "newick" or "nexus". Defaults to "newick".
        
    Returns:
        None. Generates sequence, info, and rate files, plus the dated tree, in the output directory.
    """
    n_sites = len(root_sequence)

    # Work out the tip dates first, so a tree/trajectory mismatch fails before any sequences are simulated
    dp_trees = dendropy.TreeList.get(path=tree_file, schema="nexus")
    index = tree_id if tree_index is None else tree_index
    if index >= len(dp_trees):
        raise ValueError(f"Tree index {index} but {tree_file} only has {len(dp_trees)} tree(s).")
    if sampling_times_file:
        # the tips were drawn from the full tree after the simulation, so their times are
        # known per tip and do not have to be paired up with the trajectory by order
        tip_dates = tip_dates_from_times(dp_trees[index], load_tip_times_csv(sampling_times_file),
                                         process_start_date, process_length)
    else:
        if not trajectory_file:
            raise ValueError("Either a trajectory file or a sampling times csv is needed to date the tips.")
        sampling_times = load_sampling_times(trajectory_file, tree_id)
        tip_dates = compute_tip_dates(dp_trees[index], sampling_times, process_start_date, process_length)
    # The date in the names is the sequencing date: sampling date + delay (the checks above use sampling times)
    tip_dates = {name: date + sequencing_delay for name, date in tip_dates.items()}

    if sub_model == "HKY":
        model = pyvolve.Model("nucleotide",
                              {"kappa": kappa, "state_freqs": frequencies},
                              alpha=gamma_dist["alpha"],
                              num_categories=gamma_dist["num_categories"])
    elif sub_model == "GTR":
        model = pyvolve.Model("nucleotide", 
                            {"mu": mutation_rates, "state_freqs": frequencies},
                            alpha=gamma_dist["alpha"],
                            num_categories=gamma_dist["num_categories"])
    else:
        raise ValueError("The sub_model parameter has to be either HKY or GTR")
    
    rate_factors = model.rate_factors
    rate_probs = model.rate_probs
    
    rng = np.random.default_rng(seed=42)
    site_categories = rng.choice(gamma_dist["num_categories"], size=n_sites, p=rate_probs)
    
    partitions, site_order = [], []
    for k in range(gamma_dist["num_categories"]):
        idx = np.nonzero(site_categories == k)[0]
        
        if len(idx) == 0:
            continue
        
        sub_seq = "".join(root_sequence[i] for i in idx)
        sub_model = pyvolve.Model("nucleotide", rate_factors=[rate_factors[k]])
        
        partitions.append(pyvolve.Partition(models=sub_model, root_sequence=sub_seq))
        site_order.extend(idx)   # remember where these columns belong in the original sequence
        
    # partition = pyvolve.Partition(models=model, root_sequence=root_sequence)
        
    # suppress_rooting: pyvolve's newick parser expects the string to start with "(", so the
    # leading "[&R]" comment that dendropy writes for a rooted tree has to stay out
    tree = pyvolve.read_tree(tree=dp_trees[index].as_string(schema="newick", suppress_rooting=True),
                             scale_tree=clock_rate)
    evolver = pyvolve.Evolver(partitions=partitions, tree=tree)
    
    # Output files for each tree
    tree_dir = Path(output_dir) / f"tree_{tree_id}"
    tree_dir.mkdir(parents=True, exist_ok=True)
    
    fasta_file = tree_dir / "sequences.fasta"
    info_file = tree_dir / "sequences_info.txt"
    rates_file = tree_dir / "sequences_rates.txt"

    evolver(seqfile=None, infofile=None, ratefile=None)
    raw_seqs = evolver.get_sequences()
    
    final_seqs = {}
    for taxon, seq in raw_seqs.items():
        ordered = [None] * n_sites
        for col_pos, orig_pos in enumerate(site_order):
            ordered[orig_pos] = seq[col_pos]
        final_seqs[taxon] = "".join(ordered)
        
    records = [SeqRecord(Seq(seq), id=taxon, description="") 
            for taxon, seq in final_seqs.items()]

    SeqIO.write(records, fasta_file, "fasta")
    add_dates(fasta_file, tip_dates)

    if output_tree_file is None:
        ext = "nex" if tree_schema == "nexus" else "nwk"
        output_tree_file = tree_dir / f"tree_with_dates.{ext}"
    save_tree_with_dates(dp_trees[index], output_tree_file, tip_dates, tree_schema)

    with open(rates_file, "w") as f:
        f.write("Site_Index\tPartition_Index\tRate_Category\n")
        for site_idx in range(n_sites):
            category = int(site_categories[site_idx]) + 1  # pyvolve uses 1-based indexing
            f.write(f"{site_idx + 1}\t1\t{category}\n")

    # site_rates_info.txt  — one row per rate category
    with open(info_file, "w") as f:
        f.write("Partition_Index\tModel_Name\tRate_Category\tRate_Probability\tRate_Factor\n")
        for k in range(gamma_dist["num_categories"]):
            f.write(f"1\tnucleotide\t{k + 1}\t{rate_probs[k]}\t{rate_factors[k]}\n")