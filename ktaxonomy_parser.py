#!/usr/bin/env python3
# This script parses the Kraken2 ktaxonomy.tsv file to create a heirarchy of 

import argparse
import json
from collections import defaultdict
import sys
import os

def read_ktaxonomy(kt_in):
    """Return (taxid_to_parent, parent_to_children, name_to_taxid)."""
    taxid_to_parent = {}
    parent_to_children = defaultdict(set)
    name_to_taxid = {}
    with open(kt_in, "r") as kt_file:
        for line in kt_file:
            fields = [f.strip() for f in line.split("|")]
            if len(fields) < 5:
                continue
            taxid, parent, name = fields[0], fields[1], fields[-1]
            taxid_to_parent[taxid] = parent
            parent_to_children[parent].add(taxid)
            name_to_taxid[name] = taxid
    return taxid_to_parent, parent_to_children, name_to_taxid

def get_descendants(taxid, parent_to_children):
    """Return the set of all descendants of taxid, including taxid itself."""
    descendants = {taxid}
    stack = [taxid]
    while stack:
        for child in parent_to_children.get(stack.pop(), ()):
            # The root (1) is its own parent in ktaxonomy, so guard against cycles
            if child not in descendants:
                descendants.add(child)
                stack.append(child)
    return descendants

def get_descendants_for_targets(targets, taxid_to_parent, parent_to_children, name_to_taxid):
    """Return {target: set of descendant taxids incl. the target's own taxid}.
    Each target may be a taxid or a taxonomic name; the key is the target as given."""
    result = {}
    for target in targets:
        if target in taxid_to_parent:
            taxid = target
        elif target in name_to_taxid:
            taxid = name_to_taxid[target]
        else:
            sys.exit(f"Error: '{target}' is not a taxid or name in the ktaxonomy file")
        result[target] = get_descendants(taxid, parent_to_children)
    return result

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Get all descendant taxids (including the query) of each target taxid or name "
                    "from a Kraken2 ktaxonomy.tsv file.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -i test_data/ktaxonomy.tsv --targets 10239
  %(prog)s -i test_data/ktaxonomy.tsv --targets 10239,Viruses -o descendants.json
        """
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Path to input ktaxonomy.tsv file")
    parser.add_argument("-t", "--targets", required=True,
                        help="A comma separated list of taxids and/or names to get descendants of.")
    parser.add_argument("-o", "--output",
                        help="Output JSON file. Defaults to stdout.")
    args = parser.parse_args()

    taxid_to_parent, parent_to_children, name_to_taxid = read_ktaxonomy(args.input)
    targets = [t.strip() for t in args.targets.split(",") if t.strip()]
    descendants = get_descendants_for_targets(targets, taxid_to_parent, parent_to_children, name_to_taxid)

    # Sets aren't JSON serialisable, so write them as sorted lists
    out_dict = {k: sorted(v, key=int) for k, v in descendants.items()}
    if args.output:
        with open(args.output, "w") as out:
            json.dump(out_dict, out)
    else:
        json.dump(out_dict, sys.stdout)
        print()
