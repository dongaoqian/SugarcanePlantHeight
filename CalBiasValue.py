#!/usr/bin/python
# -*-coding:utf8-*-

#Anthor: DongAoqian
#Email:dong_aoqian123@foxmail.com

import argparse
import math
import os
import re
import pandas as pd

def natural_sort_key(text):
    """
    Helper function for natural sorting.
    It splits strings into numeric and non-numeric parts for correct ordering.
    E.g., 'Cluster10' comes after 'Cluster2'.
    """
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\d+)', text)]

def main():
    # Configure command-line arguments
    parser = argparse.ArgumentParser(
        description="Process DESeq2 output to calculate Bias Value (BV), extract and consolidate sample names, then sort by GeneID.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--input", "-i", required=True,
                        help="Path to the input DESeq2 output file.")
    parser.add_argument("--output", "-o", default="processed_deseq2_output.tsv",
                        help="Path to the output processed TSV file.")
    
    args = parser.parse_args()

    # List to store processed data before creating DataFrame
    processed_records = []

    # Open input file and process data
    try:
        with open(args.input, 'r') as infile:
            print(f"Processing input file: '{args.input}'")
            for line_num, line in enumerate(infile, 1):
                line = line.strip()
                if not line: # Skip empty lines
                    continue

                parts = line.split() 

                if len(parts) < 11:
                    print(f"Warning: Skipping malformed line {line_num} in '{args.input}': Not enough columns. Line content: '{line}'")
                    continue

                # Extract required fields based on their column position (0-indexed)
                gene_id = parts[0]
                sample_a_full = parts[1] # Full sample A name, e.g., SO_35d_GT42_STM
                sample_b_full = parts[2] # Full sample B name, e.g., SS_35d_GT42_STM
                log2_fold_change_str = parts[6]
                qvalue_str = parts[10] 

                # --- New logic for extracting and validating sample name ---
                # Remove "SO_" prefix from sampleA_full
                if sample_a_full.startswith("SO_"):
                    sample_a_extracted = sample_a_full[3:] # Get substring from index 3 onwards
                else:
                    sample_a_extracted = sample_a_full # Use as is if no prefix

                # Remove "SS_" prefix from sampleB_full
                if sample_b_full.startswith("SS_"):
                    sample_b_extracted = sample_b_full[3:] # Get substring from index 3 onwards
                else:
                    sample_b_extracted = sample_b_full # Use as is if no prefix

                # Validate if the extracted parts match
                if sample_a_extracted != sample_b_extracted:
                    print(f"Error: Mismatch in extracted sample names on line {line_num}. "
                          f"Sample A extracted: '{sample_a_extracted}', Sample B extracted: '{sample_b_extracted}'. "
                          f"Skipping this line and exiting as this indicates a potential issue with the input file format or data consistency. "
                          f"Original line: '{line}'")
                    return # Exit the script if there's a mismatch

                # Use the common extracted sample name
                common_sample_name = sample_a_extracted
                # --- End new sample name logic ---

                try:
                    log2_fold_change = float(log2_fold_change_str)
                    
                    term_2_power_lfc = math.pow(2, log2_fold_change)
                    numerator = term_2_power_lfc - 1
                    denominator = term_2_power_lfc + 1
                    bv = numerator / denominator
                        
                    # Store processed data as a dictionary
                    processed_records.append({
                        "GeneID": gene_id,
                        "sample": common_sample_name, # Use the extracted common name
                        "log2FoldChange": log2_fold_change,
                        "BV": bv,
                        "qvalue": qvalue_str
                    })

                except ValueError:
                    print(f"Warning: Could not convert log2FoldChange '{log2_fold_change_str}' to float for GeneID {gene_id} in line {line_num}. Skipping row.")
                    continue
        
        if not processed_records:
            print("No valid data processed. Output file will not be created.")
            return

        # Create DataFrame from processed records
        df = pd.DataFrame(processed_records)

        # Sort data by GeneID naturally
        print("Sorting data by GeneID...")
        df['_sort_key'] = df['GeneID'].apply(natural_sort_key)
        df = df.sort_values(by='_sort_key').drop(columns='_sort_key')

        # Write the sorted DataFrame to the output file
        print(f"Saving sorted output to '{args.output}'")
        df.to_csv(args.output, sep='\t', index=False, float_format='%.6f')
        print("Script finished successfully.")

    except FileNotFoundError:
        print(f"Error: Input file '{args.input}' not found. Please check the path.")
    except Exception as e:
        print(f"An unexpected error occurred: {e}")

if __name__ == "__main__":
    main()
