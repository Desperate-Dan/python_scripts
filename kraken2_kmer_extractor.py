#!/usr/bin/env python3
# Extract the sequence covered by k-mers assigned to a given taxid in a Kraken2 output file.
#
# Kraken2 output column 5 looks like "0:7 155864:1 0:84 2808963:5 ...", i.e. runs of
# consecutive k-mers: taxid:number_of_kmers. A run of n k-mers starting at k-mer index i
# covers read[i : i + n + k - 1]. By default each run is written as one FASTA record;
# with --split-kmers every individual k-mer is written instead.
#
# k is inferred per read (read_length - total_kmers + 1) unless given with -k.

import argparse
import gzip
import sys


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_sequences(path):
    """Yield (id, sequence) from a FASTA or FASTQ file (optionally gzipped)."""
    with open_text(path) as f:
        first = f.readline()
        if not first:
            return
        if first.startswith('@'):  # FASTQ (4 lines per record)
            line = first
            while line:
                seq = f.readline().strip()
                f.readline()
                f.readline()
                yield line[1:].split()[0], seq
                line = f.readline()
        elif first.startswith('>'):  # FASTA (possibly multi-line)
            rid, seq = first[1:].split()[0], []
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    yield rid, ''.join(seq)
                    rid, seq = line[1:].split()[0], []
                else:
                    seq.append(line)
            yield rid, ''.join(seq)
        else:
            sys.exit(f"Error: {path} does not look like FASTA or FASTQ")


def parse_kraken(path, taxid):
    """Return {read_id: [(kmer_start, n_kmers, total_kmers)]} for runs matching taxid.

    Paired-end output ("|:|" separator) is not supported.
    """
    hits = {}
    with open(path) as f:
        for line in f:
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 5:
                continue
            if '|:|' in cols[4]:
                sys.exit("Error: paired-end Kraken2 output is not supported")
            runs = []
            for tok in cols[4].split():
                tax, n = tok.rsplit(':', 1)
                runs.append((tax, int(n)))
            total = sum(n for _, n in runs)
            pos, matched = 0, []
            for tax, n in runs:
                if tax == taxid:
                    matched.append((pos, n, total))
                pos += n
            if matched:
                hits[cols[1]] = matched
    return hits


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-k', '--kraken', required=True, help='Kraken2 output file')
    ap.add_argument('-r', '--reads', required=True, help='FASTA/FASTQ reads (.gz ok)')
    ap.add_argument('-t', '--taxid', required=True, help='Taxid to extract (exact match, no descendants)')
    ap.add_argument('-o', '--output', required=True, help='Output FASTA file')
    ap.add_argument('--kmer-size', type=int, default=None,
                    help='Kraken2 k-mer length (default: inferred per read)')
    ap.add_argument('--split-kmers', action='store_true',
                    help='Write every individual k-mer instead of merged runs')
    args = ap.parse_args()

    hits = parse_kraken(args.kraken, str(args.taxid))
    n_reads = n_records = 0
    seen = set()

    with open(args.output, 'w') as out:
        for rid, seq in read_sequences(args.reads):
            if rid not in hits:
                continue
            seen.add(rid)
            n_reads += 1
            for start, n, total in hits[rid]:
                k = args.kmer_size or (len(seq) - total + 1)
                if k < 1 or start + n + k - 1 > len(seq):
                    print(f"Warning: {rid}: k-mer data inconsistent with read length "
                          f"({len(seq)}), skipping", file=sys.stderr)
                    break
                if args.split_kmers:
                    for i in range(start, start + n):
                        out.write(f">{rid}|kmer_{i}|{i + 1}-{i + k}\n{seq[i:i + k]}\n")
                        n_records += 1
                else:
                    end = start + n + k - 1
                    out.write(f">{rid}|taxid_{args.taxid}|{start + 1}-{end}|{n}_kmers\n"
                              f"{seq[start:end]}\n")
                    n_records += 1

    missing = len(hits) - len(seen)
    if missing:
        print(f"Warning: {missing} matching reads not found in reads file", file=sys.stderr)
    print(f"{n_reads} reads matched taxid {args.taxid}; wrote {n_records} records to {args.output}",
          file=sys.stderr)


if __name__ == '__main__':
    main()
