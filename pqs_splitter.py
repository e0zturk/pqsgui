"""
pqs_splitter.py - the splitter of pqsgui. After a run it writes chosen genes into folders of
their own (genes/<SYMBOL>/<SYMBOL>.fasta, .tsv, .bed). It works on a finished run folder and
scans nothing, so it can also be used on runs made earlier. Written one function at a time.
"""
import csv
import re
import shutil
from pathlib import Path

from pqs_runner import ucsc_name      # chromosome names as genome browsers use them (chr6, chrM)

VERSION = "2026-12-28.1"


def read_scanned_genes(run_dir):
    """Read which genes the run scanned, from the part FASTA files in run_dir/parts.

    Returns a dict: gene symbol in lower case -> list of the genes with that symbol (normally
    one), each with its record name (SYMBOL|ENSG|ENST), its symbol and its FASTA lines (header
    and sequence). Lower-case keys let ccnc, Ccnc and CCNC find the same gene. The genes keep
    the order of the input FASTA.
    """
    part_files = sorted(Path(run_dir, "parts").glob("part_*.fasta"))
    if not part_files:
        raise ValueError(f"{run_dir}: no part files in parts/ (not a pqsgui run folder?)")
    genes = {}
    for part_file in part_files:
        with open(part_file, encoding="utf-8") as f:
            for line in f:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    gene = {"name": name, "symbol": name.split("|")[0], "fasta": [line]}
                    genes.setdefault(gene["symbol"].lower(), []).append(gene)
                elif line.strip():
                    gene["fasta"].append(line)
    return genes


def match_names(wanted, scanned):
    """Find the genes the user asked for among the genes the run scanned.

    wanted is the text the user typed, e.g. "ccnc RB1, ar" (spaces, commas and semicolons
    separate the names), or None for all scanned genes. Upper or lower case does not matter,
    and a name asked twice counts once. Returns (genes found, in the order they were asked;
    names not found, as they were typed).
    """
    if wanted is None:
        return [gene for same_symbol in scanned.values() for gene in same_symbol], []
    names = [name for name in re.split(r"[\s,;]+", wanted) if name]
    if not names:
        raise ValueError("no gene names given")
    found, not_found, seen = [], [], set()
    for name in names:
        key = name.lower()
        if key in seen:
            continue
        seen.add(key)
        if key in scanned:
            found.extend(scanned[key])
        else:
            not_found.append(name)
    return found, not_found


def group_candidates(run_dir, genes):
    """Read candidates.tsv and split the chosen genes into those with and without candidates.

    Returns (the columns of candidates.tsv, {record name: candidate rows} for the genes with
    candidates, the genes without candidates). A gene "without candidates" was scanned but has
    no row in candidates.tsv: pqsfinder found nothing in its window, or it was left out when
    the run was merged.
    """
    table = Path(run_dir, "candidates.tsv")
    if not table.exists():
        raise ValueError(f"{run_dir}: no candidates.tsv (the run has not been merged yet)")
    wanted = {gene["name"] for gene in genes}
    rows_by_gene = {}
    with open(table, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        columns = reader.fieldnames
        for row in reader:
            name = row["symbol"] if row["ensg"] == "NA" else f"{row['symbol']}|{row['ensg']}|{row['enst']}"
            if name in wanted:
                rows_by_gene.setdefault(name, []).append(row)
    without = [gene for gene in genes if gene["name"] not in rows_by_gene]
    return columns, rows_by_gene, without


def write_gene(run_dir, gene, columns, rows, folder_name):
    """Write one gene into run_dir/genes/<folder_name>/: <folder_name>.fasta, .tsv and .bed.

    The FASTA is the gene's window exactly as it was scanned, the TSV holds the gene's rows of
    candidates.tsv with the same columns, and the BED holds the same candidates for a genome
    browser; its "browser position" line makes the browser open on the gene's window. The BED
    needs genome coordinates (candidates.tsv merged with the regions table); without them it is
    not written. A folder written before is replaced. Returns what was written.
    """
    folder = Path(run_dir, "genes", folder_name)
    replaced = folder.exists()
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)

    with open(folder / f"{folder_name}.fasta", "w", encoding="utf-8", newline="\n") as f:
        f.writelines(gene["fasta"])

    with open(folder / f"{folder_name}.tsv", "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writeheader()
        writer.writerows(rows)

    has_bed = "g_start" in columns
    if has_bed:
        window = gene["fasta"][0].split()[1]                # e.g. "6:99567660-99569660"
        chrom, span = window.split(":")
        with open(folder / f"{folder_name}.bed", "w", encoding="utf-8", newline="\n") as f:
            f.write(f"browser position {ucsc_name(chrom)}:{span}\n")
            f.write(f'track name="pqsgui {folder_name}" '
                    f'description="pqsfinder candidates, {folder_name}" useScore=0\n')
            for r in rows:
                f.write(f"{ucsc_name(r['chrom'])}\t{int(r['g_start']) - 1}\t{r['g_end']}\t"
                        f"{r['symbol']}_{r['score']}\t{min(int(r['score']), 1000)}\t{r['strand']}\n")
    return {"folder": folder, "candidates": len(rows), "bed": has_bed, "replaced": replaced}


def split_genes(run_dir, wanted=None):
    """Write the asked genes of a finished run into run_dir/genes/ and report what happened.

    wanted is the text the user typed ("ccnc RB1, ar") or None for every scanned gene. Genes
    with candidates get a folder; genes without candidates and names not in the run are only
    reported. A folder is named after the gene symbol; if two genes of the run share a symbol,
    their gene IDs are added (e.g. ABC_ENSG00000123456). The report is also written to run.log.
    """
    scanned = read_scanned_genes(run_dir)
    found, not_found = match_names(wanted, scanned)
    columns, rows_by_gene, without = group_candidates(run_dir, found)

    written = []
    for gene in found:
        rows = rows_by_gene.get(gene["name"])
        if not rows:
            continue
        folder = gene["symbol"]
        same_symbol = scanned[gene["symbol"].lower()]
        if len(same_symbol) > 1:
            pieces = gene["name"].split("|")
            folder += "_" + (pieces[1] if len(pieces) > 1 else str(same_symbol.index(gene) + 1))
        written.append(write_gene(run_dir, gene, columns, rows, folder))

    report = {"written": written, "without": [gene["symbol"] for gene in without],
              "not_found": not_found}
    with open(Path(run_dir, "run.log"), "a", encoding="utf-8") as log:
        log.write("\n=== split into gene folders ===\n" + summary_text(report) + "\n")
    return report


def summary_text(report):
    """The report of split_genes as a few plain lines, for the terminal and the app's message."""
    lines = [f"{len(report['written'])} gene(s) written to genes/:"]
    for w in report["written"]:
        notes = [n for n, on in (("no BED: no genome coordinates", not w["bed"]),
                                 ("written again", w["replaced"])) if on]
        lines.append(f"  {w['folder'].name}: {w['candidates']} candidates"
                     + (f"  ({'; '.join(notes)})" if notes else ""))
    if report["without"]:
        lines.append("scanned, but no candidates in candidates.tsv (pqsfinder found none, "
                     f"or the gene was left out when merging): {', '.join(report['without'])}")
    if report["not_found"]:
        lines.append(f"not in this run (check the spelling): {', '.join(report['not_found'])}")
    lines.append("done.")
    return "\n".join(lines)


if __name__ == "__main__":
    import argparse
    import sys
    ap = argparse.ArgumentParser(description="Write genes of a finished pqsgui run into folders "
                                             "of their own: genes/<SYMBOL>/<SYMBOL>.fasta, .tsv, .bed")
    ap.add_argument("--run", required=True, help="a finished pqsgui run folder")
    which = ap.add_mutually_exclusive_group(required=True)
    which.add_argument("--genes", help='gene names, upper or lower case, e.g. "ccnc RB1, ar"')
    which.add_argument("--all", action="store_true", help="every scanned gene")
    args = ap.parse_args()
    try:
        report = split_genes(args.run, None if args.all else args.genes)
    except ValueError as problem:
        sys.exit(f"stopped: {problem}")
    print(summary_text(report))
