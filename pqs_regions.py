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
import time
from pathlib import Path

VERSION = "2026-12-31.1"
# the working folder (set by the pqsgui command): acc2region looks for data/ in the folder it runs in
HOME = Path(os.environ.get("PQSGUI_HOME") or Path.cwd())
INSTALL = "pip install https://github.com/e0zturk/acc2region/archive/refs/tags/v0.1.0.zip"
JOB = {"process": None, "cancelled": False}        # the one acc2region process that may be running


def installed():
    """Is the acc2region package in this environment?"""
    return all(importlib.util.find_spec(name) for name in ("resolve_gene", "get_region"))


def genome_ready():
    """Are the unpacked genome and the annotation in data/? (unfinished downloads end in .part)"""
    return all(path.is_file() for path in genome_files()[1:])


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


def genome_files():
    """Paths of the packed genome, the unpacked genome and the annotation."""
    import get_region
    packed = HOME / "data" / "Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz"
    return packed, packed.with_suffix(""), HOME / "data" / f"Homo_sapiens.GRCh38.{get_region.RELEASE}.gtf.gz"


def unfinished_mb():
    """MB of an interrupted genome download that can be continued (0 if there is none)."""
    packed = genome_files()[0]
    part = Path(f"{packed}.part")
    found = packed if packed.is_file() else part
    return round(found.stat().st_size / 1e6) if found.is_file() else 0


def fetch(url, path):
    """Download url to path. The unfinished file is called path.part; the next try continues it."""
    import requests
    path.parent.mkdir(parents=True, exist_ok=True)
    part = Path(f"{path}.part")
    done = part.stat().st_size if part.is_file() else 0
    try:
        with requests.get(url, stream=True, timeout=60, headers={"Accept-Encoding": "identity",
                          **({"Range": f"bytes={done}-"} if done else {})}) as r:
            size = r.headers.get("content-range", "").rpartition("/")[2]
            if r.status_code == 416 and size == str(done):      # everything was there already
                os.replace(part, path)
                return
            if r.status_code == 416:                            # longer than the real file: start again
                part.unlink()
                sys.exit("the unfinished download could not be used and was deleted: press the button again")
            r.raise_for_status()
            if r.status_code != 206:                            # the server sends the file from its start
                done = 0
            total = int(size) if r.status_code == 206 else int(r.headers.get("content-length", 0))
            shown = 0
            with open(part, "ab" if done else "wb") as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
                    done += len(chunk)
                    if total and time.time() - shown > 2:
                        shown = time.time()
                        print(f"{done / 1e6:,.0f} MB of {total / 1e6:,.0f} MB", flush=True)
    except requests.RequestException:
        sys.exit("the connection was lost. Press the button again: the download continues where it stopped")
    if total and done != total:
        sys.exit("the download was cut off. Press the button again: it continues where it stopped")
    os.replace(part, path)


def fetch_genome():
    """Runs in its own process: download what is missing, then unpack the genome."""
    import gzip
    import zlib
    import get_region
    packed, genome, annotation = genome_files()
    if not annotation.is_file():
        fetch(get_region.DEFAULT_URL["gtf"], annotation)
    if not genome.is_file():
        if not packed.is_file():
            fetch(get_region.DEFAULT_URL["genome"], packed)
        print("unpacking", flush=True)
        try:
            get_region.gunzip(str(packed), str(genome))
        except (EOFError, zlib.error, gzip.BadGzipFile):
            packed.unlink()
            sys.exit("the downloaded genome file was damaged and was deleted: press the button again")


def install_genome(on_line):
    """Download the genome and the annotation into data/ (see fetch_genome)."""
    return run_program("import sys; sys.path.insert(0, sys.argv[1]); import pqs_regions; pqs_regions.fetch_genome()",
                       [Path(__file__).resolve().parent], on_line)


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
