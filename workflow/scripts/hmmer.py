#!/usr/bin/env python3
import os
import re
import sys
from collections import namedtuple
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from typing import Iterable, Union

import numpy as np
import pandas as pd
import pyhmmer
from pyhmmer import hmmsearch
from pyhmmer.easel import SequenceFile
from pyhmmer.plan7 import HMM, HMMFile

DEPENDENCY_HELL = "0.10.14"
assert (
    pyhmmer.__version__ == DEPENDENCY_HELL
), f"Use pyhmmer version: {DEPENDENCY_HELL}, newer versions break pandoomain."


# Command line arguments are parsed inside the __main__ block at the bottom.


GENOME_REGEX = re.compile(r"(GC[FA]_\d+\.\d)\.faa$")
FIELDS = (
    "genome",
    "pid",
    "query",
    "score",
    "evalue",
    "start",
    "end",
    "pid_txt",
    "query_txt",
    "coverage",
)
Results = namedtuple("Results", FIELDS)


class HMMFiles(Iterable[HMM]):
    def __init__(self, *files: Union[str, bytes, os.PathLike]):
        self.files = files

    def __iter__(self):
        for file in self.files:
            with HMMFile(file) as hmm_file:
                yield from hmm_file


def get_hmms(queries_path):
    queries_path = Path(queries_path)
    hmm_files = [f for f in queries_path.iterdir() if f.is_file() and f.suffix == ".hmm"]
    hmms_files = HMMFiles(*hmm_files)
    return hmms_files


def parse_genome(genome_path):
    genome_path = str(genome_path)
    genome = None

    if match := re.search(GENOME_REGEX, genome_path):
        genome = match.group(1)

    return genome


def parse_hit(hit, genome_id):
    # Calculate HMM profile alignment coverage
    align = hit.best_domain.alignment
    cov_val = (align.hmm_to - align.hmm_from + 1) / align.hmm_length
    coverage_pct = f"{round(cov_val * 100, 1)}%"

    out = [genome_id] + [
        (pid := hit.name.decode("utf-8")),
        (query := hit.hits.query_accession.decode("utf-8")),
        (score := hit.score),
        (evalue := hit.evalue),
        (start := hit.best_domain.env_from),
        (end := hit.best_domain.env_to),
        (pid_txt := hit.description.decode("utf-8")),
        (query_txt := hit.hits.query_name.decode("utf-8")),
        (coverage := coverage_pct),
    ]

    out = [str(i) for i in out]

    return Results(*out)


def run_genome(genome_path, hmms_files, min_cov=0.0):
    genome_id = parse_genome(genome_path)

    with SequenceFile(genome_path, digital=True) as genome_file:
        genome = genome_file.read_block()
        results = hmmsearch(hmms_files, genome, bit_cutoffs="trusted")

    hittup = []
    for top_hits in results:
        for hit in top_hits:
            if hit.included:
                # Calculate coverage fraction on the query HMM profile
                align = hit.best_domain.alignment
                coverage = (align.hmm_to - align.hmm_from + 1) / align.hmm_length
                
                if coverage >= min_cov:
                    parsed = parse_hit(hit, genome_id)
                    hittup.append(parsed)

    out = {}
    out[genome_id] = hittup

    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Run HMMER searches against genome proteomes.")
    parser.add_argument("queries_dir", type=Path, help="Path to HMM queries directory")
    parser.add_argument("genomes_file", help="Path to genomes TSV metadata file")
    parser.add_argument("out_file", type=Path, help="Path to output search results TSV")
    parser.add_argument("--min-cov", type=float, default=0.0, help="Minimum query HMM coverage (0.0 to 1.0)")
    
    args = parser.parse_args()

    genomes_paths = pd.read_table(args.genomes_file).faa_path

    hmms_files = get_hmms(args.queries_dir)
    worker = partial(run_genome, hmms_files=hmms_files, min_cov=args.min_cov)

    with Pool() as pool:
        results = pool.imap_unordered(worker, genomes_paths)
        pool.close()
        pool.join()

    merged = {}
    for result in results:
        merged |= result

    with open(args.out_file, "w") as tsv:
        w = lambda itsv: "\t".join(itsv) + "\n"

        tsv.write(w(FIELDS))

        for genome_id in merged:
            top_hits = merged[genome_id]

            for hittup in top_hits:
                tsv.write(w(hittup))
