"""
pqs_regions.py - from a gene list to the sequences to scan, with the acc2region package.
It only starts acc2region's two programs (resolve-gene and get-region) as separate processes and
reads the tables they write; genes and coordinates are worked out by acc2region itself.
"""
import csv
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

VERSION = "2026-12-30.2"
# the working folder (set by the pqsgui command): acc2region looks for data/ in the folder it runs in
HOME = Path(os.environ.get("PQSGUI_HOME") or Path.cwd())
INSTALL = "pip install https://github.com/e0zturk/acc2region/archive/refs/tags/v0.1.0.zip"
JOB = {"process": None, "cancelled": False}        # the one acc2region process that may be running


def installed():
    """Is the acc2region package in this environment?"""
    return all(importlib.util.find_spec(name) for name in ("resolve_gene", "get_region"))


def genome_ready():
    """Are the unpacked genome and the annotation in data/? (unfinished downloads end in .part)"""
    import get_region
    return all((HOME / "data" / name).is_file() for name in (
        "Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa", f"Homo_sapiens.GRCh38.{get_region.RELEASE}.gtf.gz"))


def run_program(code, arguments, on_line):
    """Run a piece of acc2region in its own process and hand every line it prints to on_line.
    Returns None when it ends well, otherwise the reason ('' if it was cancelled)."""
    lines = []
    JOB["cancelled"] = False
    process = subprocess.Popen([sys.executable, "-u", "-c", code, *map(str, arguments)], cwd=HOME,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                               text=True, encoding="utf-8", errors="replace",
                               env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    JOB["process"] = process
    try:
        for line in process.stdout:
            if line.strip():
                lines.append(line.strip())
                on_line(line.strip())
        failed = process.wait() != 0
    finally:
        JOB["process"] = None
    if JOB["cancelled"]:
        return ""
    return (lines[-1] if lines else "acc2region stopped without a message") if failed else None


def cancel():
    """Stop the running acc2region process, if there is one."""
    JOB["cancelled"] = True
    if JOB["process"]:
        JOB["process"].terminate()


def install_genome(on_line):
    """Download the genome and the annotation into data/ with acc2region's own function."""
    code = ("import argparse, get_region as g\n"
            "d = {'genome': 'data/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa',\n"
            "     'gtf': f'data/Homo_sapiens.GRCh38.{g.RELEASE}.gtf.gz'}\n"
            "g.reference_files(argparse.Namespace(**d), d)")
    return run_program(code, [], on_line)


def percent(line):
    """'58 MB of 141 MB' -> 41; None for a line that is not about a download."""
    m = re.match(r"([\d,]+) MB of ([\d,]+) MB", line)
    return round(100 * int(m[1].replace(",", "")) / max(1, int(m[2].replace(",", "")))) if m else None


def read_table(path):
    """Rows of a table written by acc2region (lines starting with '#' describe the run)."""
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")),
                                   delimiter="\t", quoting=csv.QUOTE_NONE))


def find_genes(gene_list, email, column, table, on_line):
    """Run resolve-gene on a list file; the result is written to table."""
    arguments = ["-l", Path(gene_list).resolve(), "-mail", email, "-o", table]
    if column:
        arguments += ["-col", column]
    return run_program("import sys, resolve_gene as p; sys.argv[0] = 'resolve-gene'; p.main()", arguments, on_line)


def cut_regions(table, target, options, on_line):
    """Run get-region on the table of genes; writes target.fasta, target.tsv and target.bed."""
    arguments = ["-i", table, "-o", target, "-r", options["region"], "-t", options["transcript"],
                 "-up", int(options["up"]), "-down", int(options["down"]), "--mask", options["mask"]]
    return run_program("import sys, get_region as p; sys.argv[0] = 'get-region'; p.main()", arguments, on_line)
