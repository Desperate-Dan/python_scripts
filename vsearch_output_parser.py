#!/usr/bin/env python3
# This script is supposed to kick out any sequences in your fasta file that have an N content above N proportion (0-1)

import argparse
import os
import sys

def read_fasta(fasta_file):
    #Read a FASTA file and return a dictionary of sequences.
    sequences = {}
    header_details = {}
    current_id = None
    current_seq = []
    
    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_id:
                    sequences[current_id] = ''.join(current_seq) 
                current_id = line[1:].split()[0]  # Get ID without '>'
                header_details[current_id] = ' '.join(line[1:].split()[1:])
                current_seq = []
            else:
                current_seq.append(line)
        
        if current_id:
            sequences[current_id] = ''.join(current_seq)
    #print(sequences)
    return sequences, header_details

def size_filter(sequences, size, cutoff=False, inverse=False, no_colour=False):
    keepers = {}
    centroid_counts = {}
    for header_ID in sequences:
        header_list = header_ID.split(";")
        for section in header_list:
            if section.startswith("size"):
                no_of_reads = int(section.split("=")[1])
                centroid_counts[header_ID] = no_of_reads
                if inverse:
                    if  no_of_reads <= int(size):
                        keepers[header_ID] = no_of_reads
                        keepers = {k: v for k, v in sorted(keepers.items(), key=lambda item: item[1], reverse=True)}
                else:
                    if  no_of_reads >= int(size):
                        keepers[header_ID] = no_of_reads
                        keepers = {k: v for k, v in sorted(keepers.items(), key=lambda item: item[1], reverse=True)}


    print_histogram(centroid_counts, int(size), cutoff, inverse, no_colour)
    return keepers

def print_histogram(centroid_counts, size, cutoff=False, inverse=False, no_colour=False, width=50):
    # Print a text histogram of centroid sizes. Bins are log10 (1-9, 10-99, 100-999...)
    # because read counts are usually heavily skewed, but the size cutoff is always
    # added as a bin edge so every bin is either wholly kept or wholly removed.
    # Normal: keep size >= cutoff. Inverse: keep size <= cutoff.
    if not centroid_counts:
        print("No centroid counts to plot.")
        return
    green, red, reset = ("", "", "") if no_colour else ("\033[32m", "\033[31m", "\033[0m")

    def is_kept(count):
        return count <= size if inverse else count >= size

    # Bin edge at the first value on the "other side" of the cutoff
    cut = size + 1 if inverse else size
    max_count = max(centroid_counts.values())
    edges = {10 ** e for e in range(len(str(max(max_count, 1))) + 1)}
    edges.add(max(cut, 1))
    edges = sorted(edges)

    # Each bin is [edges[i], edges[i+1] - 1]
    bins = []
    for low, nxt in zip(edges, edges[1:]):
        n = sum(1 for c in centroid_counts.values() if low <= c < nxt)
        bins.append((low, nxt - 1, n))
    # Anything below the first edge (counts of 0) goes into the first bin
    bins[0] = (bins[0][0], bins[0][1], bins[0][2] + sum(1 for c in centroid_counts.values() if c < edges[0]))

    # Trim empty bins from either end, but always keep the bins around the cutoff
    while len(bins) > 1 and bins[0][2] == 0 and bins[0][1] < cut - 1:
        bins.pop(0)
    while len(bins) > 1 and bins[-1][2] == 0 and bins[-1][0] > cut:
        bins.pop()

    max_bin = max(n for _, _, n in bins) or 1
    kept = sum(1 for c in centroid_counts.values() if is_kept(c))
    rule = f"size <= {size}" if inverse else f"size >= {size}"
    print(f"\nCentroid size histogram (reads per centroid), size cutoff = {size}{' (inverse)' if inverse else ''}")
    for low, high, n in bins:
        bar = '#' * round(n / max_bin * width)
        if n and not bar:
            bar = '#'  # make sure non-empty bins are always visible
        if cutoff and low == cut:
            print(f"{'':>22} +{'-' * (width // 2)} cutoff: {rule} is kept")
        colour = green if is_kept(low) else red
        print(f"{low:>10}-{high:<10} | {colour}{bar}{reset} {n}")
    print(f"\nYou have kept {kept} sequences out of {len(centroid_counts)} with {rule}, happy now?\n")
        
def get_it_out(keepers, sequences_to_write, input_file, output=False):
    if output:
        output_name = output + ".fasta"
    else:
        output_name = input_file.split(".fa")[0] + ".clean.fasta"
    with open(f"{output_name}", "w") as output_file:
        for header in keepers:
            output_file.write(f'>{header}\n{sequences_to_write[header]}\n')


        
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Some sequences have lot of Ns? Get rid of 'em! The output is a flat fasta. Get over it.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -f reference.fasta -p 0.1 -o output_name
        """
    )
    parser.add_argument(
        "-f", "--fasta",
        required=True,
        help="Path to input FASTA file"
    )
    parser.add_argument(
        "-s", "--size",
        required=True,
        help="Your centroid needs at least this many reads to be included."
    )
    parser.add_argument(
        "-o", "--output",
        help="Output file name (suffix always .fasta)"
    )
    parser.add_argument(
        "--cutoff",
        action='store_true',
        help="Add cutoff bar to the histogram."
    )
    parser.add_argument(
        "--inverse",
        action='store_true',
        help="Use this if you want to KEEP the centroids with LESS than --size X reads. Get you!"
    )
    parser.add_argument(
        "--no_colour",
        action='store_true',
        help="Remove colours from the output histogram."
    )
    
    args = parser.parse_args()
    
    sequences, header_details = read_fasta(args.fasta)
    keepers = size_filter(sequences, args.size, args.cutoff, args.inverse, args.no_colour)
    get_it_out(keepers, sequences, args.fasta, args.output)