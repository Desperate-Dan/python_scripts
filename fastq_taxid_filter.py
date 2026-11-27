#!/usr/bin/env python3
# Filter a (gzipped or plain) FASTQ file by the "kraken:taxid|<taxid>" value in each read header.
#
# The taxid sets come from the JSON produced by ktaxonomy_parser.py ({target: [taxids, ...]}).
# The union of the sets for the chosen keys (all keys by default) is used to either keep only
# matching reads (--include) or drop matching reads (--exclude). Output is gzipped FASTQ.
# Reads with no kraken:taxid| tag never match, so they are dropped by --include and kept by --exclude.

import argparse
import gzip
import json
import re
import sys

TAXID_RE = re.compile(r"kraken:taxid\|(\d+)")


def open_text(path):
    """Open a plain or gzipped text file (detected by magic bytes, not the extension)."""
    with open(path, "rb") as f:
        gzipped = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gzipped else open(path)


def read_fastq(path):
    """Yield (header, seq, plus, qual) with trailing newlines stripped; header keeps its '@'."""
    with open_text(path) as f:
        while True:
            header = f.readline()
            if not header:
                return
            if not header.strip():
                continue
            seq, plus, qual = f.readline(), f.readline(), f.readline()
            if not qual:
                sys.exit(f"Error: truncated FASTQ record at '{header.strip()}'")
            if not header.startswith("@"):
                sys.exit(f"Error: expected '@' at start of header, got '{header.strip()}'")
            yield (header.rstrip("\n"), seq.rstrip("\n"), plus.rstrip("\n"), qual.rstrip("\n"))


def load_taxid_set(json_path, keys=None):
    with open(json_path) as f:
        data = json.load(f)
    if keys:
        missing = [k for k in keys if k not in data]
        if missing:
            sys.exit(f"Error: key(s) not in JSON: {', '.join(missing)}")
        data = {k: data[k] for k in keys}
    return {str(t) for taxids in data.values() for t in taxids}


def filter_fastq(fastq_in, fastq_out, taxid_set, include):
    total = kept = 0
    with gzip.open(fastq_out, "wt") as out:
        for header, seq, plus, qual in read_fastq(fastq_in):
            total += 1
            m = TAXID_RE.search(header)
            in_set = m is not None and m.group(1) in taxid_set
            if in_set == include:
                out.write(f"{header}\n{seq}\n{plus}\n{qual}\n")
                kept += 1
    return total, kept


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Keep or drop FASTQ reads by the kraken:taxid| value in their header.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -f reads.fastq.gz -j descendants.json --include -o viral.fastq.gz
  %(prog)s -f reads.fastq.gz -j descendants.json --exclude --keys Viruses -o non_viral.fastq.gz
        """
    )
    parser.add_argument("-f", "--fastq", required=True,
                        help="Input FASTQ file (gzipped or plain)")
    parser.add_argument("-j", "--json", required=True,
                        help="JSON file from ktaxonomy_parser.py")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--include", action="store_true",
                      help="Keep only reads whose taxid is in the set")
    mode.add_argument("--exclude", action="store_true",
                      help="Omit reads whose taxid is in the set")
    parser.add_argument("-k", "--keys",
                        help="Comma separated JSON keys to use (default: all keys)")
    parser.add_argument("-o", "--output",
                        help="Output file name (default: <input stem>.filtered.fastq.gz)")
    args = parser.parse_args()

    keys = [k.strip() for k in args.keys.split(",") if k.strip()] if args.keys else None
    taxid_set = load_taxid_set(args.json, keys)

    output = args.output
    if not output:
        stem = re.sub(r"\.(fastq|fq|fasta|fa)(\.gz)?$", "", args.fastq)
        output = stem + ".filtered.fastq.gz"

    total, kept = filter_fastq(args.fastq, output, taxid_set, include=args.include)
    print(f"{total} reads in, {kept} reads kept ({'included' if args.include else 'excluded'} "
          f"{len(taxid_set)} taxids) -> {output}", file=sys.stderr)
