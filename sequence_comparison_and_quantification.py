#!/usr/bin/env python3
"""
Sequence Comparison and Quantification Script

This script compares Sanger sequencing results against a reference sequence,
identifies nucleotide differences, and quantifies their consequences.

Usage:
    python sequence_comparison_and_quantification.py \\
        --Sequence-folder <zip_file> \\
        --metadata-file <csv_file> \\
        --reference-file <genbank_file> \\
        --reference-name <feature_label> \\
        --experiment-name <name> \\
        [--min-score <int>]

Arguments:
    --Sequence-folder       Path to zipped sequence folder (required)
    --metadata-file         Path to metadata CSV file with read/population mapping (required)
    --reference-file        Path to reference sequence in GenBank format (required)
    --reference-name        Name/label of the reference feature in GenBank file (required, default: 'GAT8-wt')
    --experiment-name       Name identifier for this experiment/analysis run (required)
    --min-score             Minimum alignment score threshold for sequence validation (default: 200)

Output:
    CSV files saved to ./results/ directory:
    - results_by_experiment_<name>.csv : All nucleotide differences with consequence classification
    - results_by_population_<name>.csv : Difference counts broken down by population
"""

import os
import sys
import argparse
import pandas as pd
#from pathlib import Path
import zipfile
import shutil

from Bio import Align
from Bio import SeqIO
from Bio.Seq import MutableSeq


def get_best_alignment(reference_seq, query):
    """
    Select the best alignment between reference_seq and query

    Args:
        reference_seq: Reference sequence
        query: Query sequence

    Returns:
        alignment: the best of all for and rev alignemnts
    """

    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 1.0
    aligner.mismatch_score = -1.0
    aligner.gap_score = -2.0
    aligner.open_gap_score = -1
    aligner.extend_gap_score = -1

    for_alignment = aligner.align(reference_seq, query)
    rev_alignment = aligner.align(reference_seq, query, strand='-')

    if for_alignment.score >= rev_alignment.score:
        alignment = for_alignment[0]
    else:
        alignment = rev_alignment[0]
    
    return alignment


def find_nucleotide_differences(ref_seq, query_seq, alignment):
    """
    Identify nucleotide differences between aligned sequences.
    
    Args:
        ref_seq: Reference sequence
        query_seq: Query sequence
        alignment: Alignment object
        
    Returns:
        list: List of difference descriptions
    """
    ref_aligned = str(alignment[0])
    query_aligned = str(alignment[1])
    
    differences = []
    ref_pos = alignment.aligned[0][0][0] - 1  # sets first aligned base
    query_pos = 0
    
    for i, (ref_base, query_base) in enumerate(zip(ref_aligned, query_aligned)):
        if ref_base != '-':
            ref_pos += 1
        if query_base != '-':
            query_pos += 1
            
        if ref_base != query_base:
            if ref_base == '-':
                differences.append(f"Ins@{ref_pos}:{query_base}")
            elif query_base == '-':
                differences.append(f"Del@{ref_pos}:{ref_base}")
            else:
                differences.append(f"{ref_base}{ref_pos}{query_base}")
    
    return differences


def get_consequence_of_difference(nt_diff, reference_seq):
    """
    Determine the consequence of a nucleotide difference on the protein sequence.
    
    Args:
        nt_diff: Nucleotide difference description
        reference_seq: Reference nucleotide sequence
        
    Returns:
        str: Consequence description
    """
    varient_seq = MutableSeq(str(reference_seq))  # Placeholder for variant sequence after applying nt_diff

    if nt_diff.startswith("Ins"):
        # Ins@860:C
        ins_pos = int(nt_diff.split('@')[1].split(':')[0])
        ins_seq = nt_diff.split(':')[1]
        varient_seq = varient_seq[:ins_pos] + ins_seq + varient_seq[ins_pos:]

    elif nt_diff.startswith("Del"):
        # Del@863:C
        del_pos = int(nt_diff.split('@')[1].split(':')[0])
        del_length = len(nt_diff.split(':')[1])  # number of bases to delete

        del_start = del_pos - 1
        del_end = del_pos - 1 + del_length

        varient_seq = varient_seq[:del_start] + varient_seq[del_end:]
    else:
        # A25T
        mutation_pos = int(nt_diff[1:-1])
        mutation_base = nt_diff[-1]
        varient_seq[mutation_pos] = mutation_base

    reference_aa_seq = reference_seq.translate()
    varient_aa_seq = varient_seq.translate()

    consequnce = None

    if reference_aa_seq == varient_aa_seq:
        consequnce = "Synonymous / Silent"
    elif len(reference_aa_seq) != len(varient_aa_seq) and "*" in varient_aa_seq:
        consequnce = "Nonsense (Early Stop) or Frameshift"
  
        for i, wt_base in enumerate(reference_aa_seq):
            mut_base = varient_aa_seq[i]

            # report first stop 
            if mut_base == '*':
                consequnce += f":({wt_base}{i+1}{mut_base})"
                break

    else:
        consequnce = "Missense / Non-synonymous"

        for i, wt_base in enumerate(reference_aa_seq):
            mut_base = varient_aa_seq[i]

            # report first difference
            if wt_base != mut_base:
                consequnce += f":({wt_base}{i+1}{mut_base})"
                break

    return consequnce


def load_metadata(meta_data_path):
    """
    Load and parse metadata file.
    
    Args:
        meta_data_path: Path to metadata CSV file
        
    Returns:
        tuple: (expected_reads dict, populations dict)
    """
    expected_reads = {}
    populations = {}
    
    for i, line in enumerate(open(meta_data_path, 'r')):

        if i == 0:
            # Skip header row (first line contains column names)
            # Eurofins ID,primer,plasmid,Strain,Colony
            continue

        # parse and get data we need
        line_data = line.rstrip().split(',')

        if len(line_data) < 5:
            print(line)
            raise RuntimeError("Unexpected number of columns in meta data file")
            
        read_id = line_data[0]
        primer = line_data[1]  # metadata not used in analysis
        plasmid = line_data[2]  # metadata not used in analysis
        population = line_data[3]  # strain population
        colony = line_data[4]

        # Create colony identifier combining population and colony number
        colony_id = f"{population}_{colony}"

        if read_id in expected_reads:
            raise RuntimeError(f"Multiple entries found for read id {read_id}")
        
        # Map read ID to its colony for lookup during sequence analysis
        expected_reads[read_id] = colony_id

        # Track unique populations for later aggregation
        if population not in populations:
            populations[population] = {}
        populations[population][read_id] = colony 

    return expected_reads, populations


def get_sequence_paths(sequence_dir, expected_reads):
    """
    Get a list of sequences to work on.
    
    Args:
        sequence_dir: Directory containing sequence files
        expected_reads: Dictionary of expected read IDs
        
    Returns:
        dict: Mapping of sequence ID to file path
    """
    sequence_paths = {}
    
    for fasta_file in os.listdir(sequence_dir):
        if not fasta_file.endswith(".seq"):
            continue
        elif "unclipped" in fasta_file:
            continue

        fasta_path = os.path.join(sequence_dir, fasta_file)

        # Extract sequence ID from filename (format: IDXXXXXXXX_IDXXXXXXXX.seq)
        sequence_id = fasta_file.split("_")[0]
        if sequence_id not in expected_reads:
            print(f"Additional read {sequence_id} found, but not in metadata, will skip for now")
            continue

        if sequence_id in sequence_paths:
            raise RuntimeError(f"found multiple versions of squence {sequence_id}")

        sequence_paths[sequence_id] = fasta_path

    return sequence_paths


def extract_reference_sequence(reference_gb, reference_name):
    """
    Read genbank file and extract desired reference sequence.
    
    Args:
        reference_gb: Path to GenBank file
        reference_name: Name of the reference feature to extract
        
    Returns:
        Seq: The reference sequence
    """
    reference_seq = None
    
    for record in SeqIO.parse(reference_gb, "genbank"):
        # Display GenBank record details for verification
        print("Record Name:", record.name)
        print("Number of Features:", len(record.features))
        print("Sequence:", record.seq)
        full_reference_seq = record.seq
        # Extract the specified feature from the GenBank record
        for feature in record.features:
            feature_name = feature.qualifiers.get("label", ["Not available"])[0]
            if feature_name == reference_name:
                reference_seq = feature.location.extract(record).seq
                # print(reference_seq)
                break

    print(f"Selected reference sequence is {len(reference_seq)} nt in length")
    return reference_seq


def analyze_sequences(sequence_paths, expected_reads, reference_seq, min_score):
    """
    Analyze sequences and identify differences.
    
    Args:
        sequence_paths: Dictionary of sequence ID to file path
        expected_reads: Dictionary mapping sequence ID to colony ID
        reference_seq: Reference sequence
        min_score: Minimum alignment score threshold
        
    Returns:
        dict: Colony data with identified differences
    """
    colony_data = {}  # hold all strain/colony data here

    for sequence_id in sequence_paths:

        fasta_path = sequence_paths[sequence_id]
        colony_id = expected_reads[sequence_id]

        for record in SeqIO.parse(fasta_path, "fasta"):
            # print("Read ID:", record.id)
            # print(f"Read Length: {len(record.seq)}")
            # print("Read Sequence:", record.seq)
            top_alignment = get_best_alignment(reference_seq, record.seq)

            if top_alignment.score < min_score:
                print(f"No good alignment found for {record.id} (max score: {top_alignment.score})")
                continue

            # print(f"Alignment score: {top_alignment.score}")
            nt_diff = find_nucleotide_differences(reference_seq, record.seq, top_alignment)

            if colony_id not in colony_data:
                colony_data[colony_id] = []

            colony_data[colony_id].extend(nt_diff)

    return colony_data


def process_differences(colony_data, reference_seq):
    """
    Process nucleotide differences and determine consequences.
    
    Args:
        colony_data: Dictionary mapping colony_id to list of nucleotide differences
        reference_seq: Reference sequence string for consequence analysis
        
    Returns:
        tuple: (nt_diff_counts, nt_diff_counts_by_population, nt_diff_consequences)
            - nt_diff_counts: All nucleotide differences across all colonies
            - nt_diff_counts_by_population: Differences grouped by population
            - nt_diff_consequences: Consequence classification for each difference
    """
    nt_diff_consequences = {}
    nt_diff_counts = {}
    nt_diff_counts_by_population = {}

    population_cnt = {}

    for colony_id in colony_data:
        nt_diffs = colony_data[colony_id]

        population, _ = colony_id.split('_')

        # Track population counts for later normalization or reporting
        if population not in population_cnt:
            population_cnt[population] = 0
        population_cnt[population] += 1

        unique_diffs = set(nt_diffs)
        # print(f"Colony {colony_id} has {len(nt_diffs)} total differences ({len(unique_diffs)} unique): {', '.join(sorted(unique_diffs))}")

        # Process each unique nucleotide difference for this colony
        for nt_diff in unique_diffs:
            # Track differences across all colonies (experiment-wide)
            if nt_diff not in nt_diff_counts:
                nt_diff_counts[nt_diff] = {}
            nt_diff_counts[nt_diff][colony_id] = 1

            # Track differences grouped by population for cross-population comparison
            if nt_diff not in nt_diff_counts_by_population:
                nt_diff_counts_by_population[nt_diff] = {}
            if population not in nt_diff_counts_by_population[nt_diff]:
                nt_diff_counts_by_population[nt_diff][population] = {}
            nt_diff_counts_by_population[nt_diff][population][colony_id] = 1

            # Determine consequence of each difference (if not already computed)
            if nt_diff not in nt_diff_consequences:
                nt_diff_consequences[nt_diff] = get_consequence_of_difference(nt_diff, reference_seq)

    return nt_diff_counts, nt_diff_counts_by_population, nt_diff_consequences, population_cnt


def generate_output_files(nt_diff_counts, nt_diff_counts_by_population, nt_diff_consequences, 
                         population_cnt, output_by_experiment, output_by_population):
    """
    Generate output CSV files with analysis results.
    
    Args:
        nt_diff_counts: Dictionary mapping each nucleotide difference to colonies containing it
        nt_diff_counts_by_population: Dictionary mapping differences to population-level occurrence counts
        nt_diff_consequences: Dictionary mapping differences to their functional consequences (synonymous/missense/nonsense)
        population_cnt: dict of populations and their counts
        output_by_experiment: Path to experiment-wide results CSV
        output_by_population: Path to population-specific results CSV
    """
    # Aggregate results across entire experiment
    all_data = []
    for nt_diff in nt_diff_counts:
        diff_count = len(nt_diff_counts[nt_diff])

        data = [nt_diff, nt_diff_consequences[nt_diff], diff_count, ";".join(nt_diff_counts[nt_diff])]

        all_data.append(data)

    df_experiment = pd.DataFrame(all_data, columns=["nt_diff", "consequence", "count", "reads"])
    df_experiment = df_experiment.sort_values(by="count", ascending=False)
    print("\nResults by Experiment:")
    print(df_experiment.head())
    df_experiment.to_csv(output_by_experiment, index=False)
    print(f"Results saved to {output_by_experiment}")

    # Aggregate results broken down by population
    all_data = []
    for nt_diff in nt_diff_counts_by_population:
        data = [nt_diff, nt_diff_consequences[nt_diff]]
        
        for population in population_cnt:

            population_count = population_cnt[population]

            if population in nt_diff_counts_by_population[nt_diff]:
                diff_count = len(nt_diff_counts_by_population[nt_diff][population])
            else:
                diff_count = 0

            diff_percent = 100 * diff_count / population_count if population_count > 0 else 0

            data.append(diff_count)
            data.append(diff_percent)

        all_data.append(data)

    column_names = ["nt_diff", "consequence"]
    for population in population_cnt:
        column_names += [f"{population} count", f"{population} percent"]


    df_population = pd.DataFrame(all_data, columns=column_names)
    df_population = df_population.sort_values(by=column_names[2:], ascending=False)
    print("\nResults by Population:")
    print(df_population.head())
    df_population.to_csv(output_by_population, index=False)
    print(f"Results saved to {output_by_population}")

# def dir_path(path):
#     if os.path.isdir(path):
#         return path
#     else:
#         raise argparse.ArgumentTypeError(f"readable_dir:{path} is not a valid path")

# def file_path(path):
#     if os.path.isfile(path):
#         return path
#     else:
#         raise argparse.ArgumentTypeError(f"readable_file:{path} is not a valid path")

def unzip_folder(zip_file, experiment_name):
    """
    Extract all files from the specified ZIP file to the destination directory.
    
    Args:
        zip_file: Path to ZIP file (expample ./20230710_seq_folder.zip)
        experiment_name: Name of the experiment (used as destination folder if no subfolder in ZIP)
        
    Returns:
        str: Path to extracted sequence directory
    """

    zipdata = zipfile.ZipFile(zip_file, 'r')
    zipinfos = zipdata.infolist()

    if '/' in zipinfos[0].filename:
        dest = zipinfos[0].filename.split('/')[0]
        zipdata.extractall()
    else:
        # if not subfolder for seqs, put it in 
        dest = experiment_name
        zipdata.extractall(dest)
    
    print(f"Extracted all files from {zip_file} to {dest}")

    return dest

def main():
    """
    Main entry point for sequence comparison analysis.
    
    Orchestrates the analysis pipeline:
    1. Extracts sequences from ZIP file
    2. Loads metadata mapping sequences to populations
    3. Aligns sequences to reference and identifies differences
    4. Classifies differences by functional consequence
    5. Generates summary statistics by experiment and population
    6. Exports results to CSV files
    """
    parser = argparse.ArgumentParser(
        description="Compare Sanger sequencing results against a reference sequence",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    
    parser.add_argument(
        "--Sequence-folder",
        help="Path to a zipped sequence folder",
        type=argparse.FileType(),
        required=True
    )

    parser.add_argument(
        "--metadata-file",
        help="Name of the metadata file",
        type=argparse.FileType(),
        required=True
    )
    
    parser.add_argument(
        "--reference-file",
        help="Name of the reference sequence genbank file",
        type=argparse.FileType(),
        required=True
    )

    parser.add_argument(
        "--reference-name",
        help="Name of the reference sequence feature",
        default='GAT8-wt',
        required=True
    )

    parser.add_argument(
        "--experiment-name",
        help="Name of the experiment",
        required=True
    )

    parser.add_argument(
        "--min-score",
        type=int,
        default=200,
        help="Minimum alignment score threshold (default: 200)"
    )
    
    args = parser.parse_args()

    # Extract file paths from command-line arguments
    reference_gb = args.reference_file.name
    sequence_dir_zip = args.Sequence_folder.name
    meta_data = args.metadata_file.name
    experiment_name = args.experiment_name
    results_folder = "./results/"

    # extract zipped sequences
    sequence_dir = unzip_folder(sequence_dir_zip, experiment_name)
    
    # create output folder
    if not os.path.exists(results_folder):
        os.mkdir(results_folder)
    
    output_by_experiment = f"{results_folder}/results_by_experiment_{experiment_name}.csv"
    output_by_population = f"{results_folder}/results_by_population_{experiment_name}.csv"

    # Parameters
    reference_name = args.reference_name
    min_score = args.min_score

    print(f"Processing experiment: {experiment_name}")
    print(f"Minimum score threshold: {min_score}")

    # Load metadata
    print(f"Loading metadata: {meta_data}")
    expected_reads, populations = load_metadata(meta_data)
    print(f"We got data for {len(expected_reads)} reads")
    print(f"We got data for {len(populations)} populations")

    # Get sequence paths
    print(f"Scanning for sequence files:{sequence_dir}")
    sequence_paths = get_sequence_paths(sequence_dir, expected_reads)
    print(f"We found {len(sequence_paths)} sequence files to work on")

    # Extract reference sequence
    print(f"Extracting reference sequence: {reference_name} from {reference_gb}")
    reference_seq = extract_reference_sequence(reference_gb, reference_name)

    # Analyze sequences
    print("Analyzing sequences...")
    colony_data = analyze_sequences(sequence_paths, expected_reads, reference_seq, min_score)
    print(f"Got sequence data for {len(colony_data)} colonys")


    # Process differences
    print("Processing differences...")
    nt_diff_counts, nt_diff_counts_by_population, nt_diff_consiquences, population_cnt \
        = process_differences( colony_data, reference_seq)

    # Generate output files
    print("Generating output files...")
    generate_output_files(
        nt_diff_counts, nt_diff_counts_by_population, nt_diff_consiquences,
        population_cnt, output_by_experiment, output_by_population
    )

    print('cleanup')
    shutil.rmtree(sequence_dir)

    print("Analysis complete!")


if __name__ == "__main__":
    main()
