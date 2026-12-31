"""
pqs_runner.py - the runner of pqsgui: splits the input into parts, calls the R engine
(pqs_engine.R) for every part and keeps the records (task table and log).
Written one function at a time.
"""
import csv
import datetime
import hashlib
import json
import shutil
import subprocess
import time
from pathlib import Path

VERSION = "2026-12-30.1"
ENGINE = Path(__file__).with_name("pqs_engine.R")   # the R engine lives next to this file
PQSFINDER_VERSION = "2.26.0"                        # the version pqsgui was built and checked with
BED_NOTE = ("candidates.bed is one track that holds the candidates of all genes. A genome browser "
            "opens it at the first gene of the list; to see another gene, type its name "
            "(for example CCNC) in the browser's search box.")
CANDIDATE_COLUMNS = ["symbol", "ensg", "enst", "start", "end", "width", "strand", "score",
                     "nt", "nb", "nm", "rl1", "rl2", "rl3", "ll1", "ll2", "ll3", "sequence"]
SETTINGS_KEYS = {"input_sha256": "input FASTA", "part_size": "part size",
                 "params": "pqsfinder parameters", "engine": "R / pqsfinder version"}
TASK_COLUMNS = ["part", "first", "last", "records", "candidates", "no_candidate",
                "seconds", "status", "note"]


def check_engine(any_version=False):
    """Check, before anything runs, that R starts and pqsfinder is installed.

    Returns a short line for the log, e.g. "R 4.5.3, pqsfinder 2.26.0".
    Raises RuntimeError with a plain message when Rscript cannot be started, when pqsfinder is
    not installed, or when its version is not PQSFINDER_VERSION (unless any_version is True).
    """
    ask = 'cat(R.version$major, R.version$minor, as.character(packageVersion("pqsfinder")))'
    try:
        done = subprocess.run(["Rscript", "-e", ask], capture_output=True, text=True,
                              encoding="utf-8", errors="replace", timeout=120)
    except FileNotFoundError:
        raise RuntimeError("R was not found (Rscript). Start pqsgui inside its conda environment: "
                           "conda activate pqsgui")
    except subprocess.TimeoutExpired:
        raise RuntimeError("R did not answer within 2 minutes")
    if done.returncode != 0:
        lines = [line for line in done.stderr.splitlines() if line.strip()]
        raise RuntimeError("pqsfinder could not be loaded in R. Install it with: Rscript -e "
                           "\"BiocManager::install(version='3.22'); BiocManager::install('pqsfinder')\"\n"
                           f"R said: {lines[0] if lines else 'nothing'}")
    major, minor, found = done.stdout.split()
    engine = f"R {major}.{minor}, pqsfinder {found}"
    if found != PQSFINDER_VERSION and not any_version:
        raise RuntimeError(f"{engine} found, but pqsgui was checked with pqsfinder {PQSFINDER_VERSION}; "
                           f"another version may give other candidates")
    return engine


def split_fasta(fasta, part_size, parts_dir):
    """Split a FASTA file into parts of `part_size` records each.

    Writes parts_dir/part_001.fasta, part_002.fasta, ... with the records copied unchanged,
    and returns one entry per part: its number, its file and the names of its records
    (the first word of each header line, e.g. SYMBOL|ENSG|ENST).
    """
    if part_size < 1:
        raise ValueError(f"Part size must be 1 or more, got {part_size}")

    records = []                                    # one record = [header line, sequence lines...]
    with open(fasta, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if not line[1:].strip():
                    raise ValueError(f"{fasta}: empty header line")
                records.append([line])
            elif line.strip():
                if not records:
                    raise ValueError(f"{fasta}: text found before the first '>' header line")
                records[-1].append(line)
    if not records:
        raise ValueError(f"{fasta}: no FASTA records found")

    parts_dir = Path(parts_dir)
    parts_dir.mkdir(parents=True, exist_ok=True)
    for old in parts_dir.glob("part_*.fasta"):     # parts of an earlier split must not mix in
        old.unlink()
    parts = []
    for first in range(0, len(records), part_size):
        chunk = records[first:first + part_size]
        number = len(parts) + 1
        path = parts_dir / f"part_{number:03d}.fasta"
        with open(path, "w", encoding="utf-8", newline="\n") as out:
            for record in chunk:
                out.writelines(record)
        names = [record[0][1:].split()[0] for record in chunk]
        parts.append({"part": number, "file": path, "records": names})
    return parts


def run_part(part, results_dir, params, log_file):
    """Run the R engine on one part and return the part's row for the task table.

    `part` is one entry from split_fasta, `params` a dict of pqsfinder parameters
    (e.g. {"min_score": 52}). Everything the engine prints goes to the log file;
    the returned row says how the part went.
    """
    out_file = Path(results_dir) / f"part_{part['part']:03d}.tsv"
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.unlink(missing_ok=True)                  # never read a table left from an earlier run

    command = ["Rscript", str(ENGINE), str(part["file"]), str(out_file)]
    command += [f"{name}={value}" for name, value in params.items()]

    began = time.perf_counter()
    done = subprocess.run(command, capture_output=True, text=True,
                          encoding="utf-8", errors="replace")
    seconds = round(time.perf_counter() - began, 1)

    with open(log_file, "a", encoding="utf-8") as log:
        log.write(f"\n=== part {part['part']:03d}: {len(part['records'])} records, "
                  f"{seconds} s, exit code {done.returncode} ===\n")
        log.write("command: " + " ".join(command) + "\n")
        log.write(done.stdout)
        log.write(done.stderr)

    row = {"part": part["part"], "first": part["records"][0], "last": part["records"][-1],
           "records": len(part["records"]), "candidates": "", "no_candidate": "",
           "seconds": seconds, "status": "error", "note": ""}

    if done.returncode != 0 or not out_file.exists():
        lines = [line for line in done.stderr.splitlines() if line.strip()]
        row["note"] = lines[0] if lines else "engine stopped without a message"
        return row

    with open(out_file, encoding="utf-8", newline="") as f:
        hits = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    found = {h["symbol"] if h["ensg"] == "NA" else f"{h['symbol']}|{h['ensg']}|{h['enst']}"
             for h in hits}
    row["candidates"] = len(hits)
    row["no_candidate"] = sum(1 for name in part["records"] if name not in found)
    row["status"] = "done"
    return row


def write_task(rows, task_file):
    """Write the task table: one row per part, in part order.

    The whole table is written to a temporary file first and then put in place of the old
    one, so task.tsv is never left half-written. If task.tsv is locked (for example open in
    Excel on Windows), the run goes on and the table is written again after the next part.
    Returns True when task.tsv was updated.
    """
    task_file = Path(task_file)
    temp = task_file.with_name(task_file.name + ".tmp")
    with open(temp, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=TASK_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in sorted(rows, key=lambda r: int(r["part"])):
            writer.writerow(row)
    try:
        temp.replace(task_file)
    except PermissionError:
        print(f"warning: {task_file} is open in another program; it will be updated later")
        return False
    return True


def run_settings(fasta, part_size, params, engine):
    """Collect what defines a run: the input FASTA (by its content), the part size, the
    pqsfinder parameters and the R / pqsfinder versions. The same settings give the same result.
    The input is recognised by a SHA-256 fingerprint of its content, so a moved or renamed copy
    of the same file still counts as the same input, and an edited file does not.
    """
    return {"input_fasta": str(Path(fasta).resolve()),
            "input_sha256": hashlib.sha256(Path(fasta).read_bytes()).hexdigest(),
            "part_size": int(part_size),
            "params": {name: str(value) for name, value in params.items()},
            "engine": engine}


def prepare_run(out_dir, settings, mode):
    """Get out_dir ready for a run, before anything is split or scanned.

    mode "new":       out_dir must not hold an earlier run; nothing is touched.
    mode "overwrite": everything an earlier run left in out_dir is removed (part tables,
                      task.tsv, run.log, candidates.tsv/.bed, genes folder, settings.json).
    mode "resume":    allowed only if settings.json says the earlier run used the same
                      settings (SETTINGS_KEYS); otherwise results of two settings would mix.
    For new and overwrite the settings are written to settings.json. Returns the task rows of
    the earlier run by part number (empty for new and overwrite).
    """
    out_dir = Path(out_dir)
    settings_file = out_dir / "settings.json"
    task_file = out_dir / "task.tsv"

    if mode == "new" and (settings_file.exists() or task_file.exists()):
        raise ValueError(f"{out_dir} already holds a run: use resume to continue it, "
                         f"overwrite to start over, or choose another folder")
    if mode in ("new", "overwrite"):
        for old in (out_dir / "results").glob("part_*.tsv"):
            old.unlink()
        for name in ("task.tsv", "run.log", "candidates.tsv", "candidates.bed"):
            (out_dir / name).unlink(missing_ok=True)
        shutil.rmtree(out_dir / "genes", ignore_errors=True)
        out_dir.mkdir(parents=True, exist_ok=True)
        record = dict(settings, created=f"{datetime.datetime.now():%Y-%m-%d %H:%M}")
        settings_file.write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
        return {}
    if mode != "resume":
        raise ValueError(f"Unknown mode: {mode}")

    if not settings_file.exists():
        if not task_file.exists() and not any((out_dir / "results").glob("part_*.tsv")):
            raise ValueError(f"{out_dir} holds no earlier run to resume: leave out resume "
                             f"to start a new run there")
        raise ValueError(f"{out_dir} has no settings.json, so it cannot be checked that the earlier "
                         f"run used the same settings: use overwrite or choose another folder")
    earlier = json.loads(settings_file.read_text(encoding="utf-8"))
    differ = [label for key, label in SETTINGS_KEYS.items() if earlier.get(key) != settings[key]]
    if differ:
        raise ValueError(f"{out_dir} was scanned with other settings (not the same: {', '.join(differ)}): "
                         f"use overwrite to start over with the new settings, or choose another folder")
    if not task_file.exists():
        return {}
    with open(task_file, encoding="utf-8", newline="") as f:
        return {int(r["part"]): r for r in csv.DictReader(f, delimiter="\t")}


def pending_parts(parts, earlier, out_dir):
    """Split the parts into those an earlier run already finished and those still to run.

    A part counts as finished only if its task row says "done", the row still describes the
    same genes, and its result table is still there. Returns (rows kept, parts to run).
    """
    results_dir = Path(out_dir) / "results"
    kept, to_run = [], []
    for part in parts:
        row = earlier.get(part["part"])
        finished = (row is not None
                    and row["status"] == "done"
                    and row["first"] == part["records"][0]
                    and row["last"] == part["records"][-1]
                    and int(row["records"]) == len(part["records"])
                    and (results_dir / f"part_{part['part']:03d}.tsv").exists())
        if finished:
            kept.append(row)
        else:
            to_run.append(part)
    return kept, to_run


def merge_results(out_dir, exclude_parts=(), exclude_genes=()):
    """Join the tables of the finished parts in out_dir into one table: candidates.tsv.

    Which parts are finished is read from task.tsv, so merging can be repeated at any time
    with other exclusions, without running anything again. Parts that are not "done" are
    never merged. Parts in exclude_parts (numbers) and genes in exclude_genes (ENSG ids or
    symbols) are left out. The report is returned and also written to run.log.
    """
    out_dir = Path(out_dir)
    if not (out_dir / "task.tsv").exists():
        raise ValueError(f"{out_dir} holds no run to merge (task.tsv not found)")
    with open(out_dir / "task.tsv", encoding="utf-8", newline="") as f:
        task = list(csv.DictReader(f, delimiter="\t"))
    exclude_parts = {int(p) for p in exclude_parts}
    exclude_genes = set(exclude_genes)

    report = {"merged_parts": [], "error_parts": [], "excluded_parts": [],
              "excluded_rows": 0, "genes_not_seen": [], "rows": 0}
    seen_genes = set()
    merged = []
    for row in sorted(task, key=lambda r: int(r["part"])):
        number = int(row["part"])
        if number in exclude_parts:
            report["excluded_parts"].append(number)
            continue
        if row["status"] != "done":
            report["error_parts"].append(number)
            continue
        table = out_dir / "results" / f"part_{number:03d}.tsv"
        if not table.exists():                          # deleted after the run: treat as not finished
            report["error_parts"].append(number)
            continue
        with open(table, encoding="utf-8", newline="") as f:
            for hit in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
                if hit["symbol"] in exclude_genes or hit["ensg"] in exclude_genes:
                    report["excluded_rows"] += 1
                    seen_genes.update({hit["symbol"], hit["ensg"]})
                else:
                    merged.append(hit)
        report["merged_parts"].append(number)
    report["genes_not_seen"] = sorted(exclude_genes - seen_genes)
    report["rows"] = len(merged)

    merged_file = out_dir / "candidates.tsv"
    temp = merged_file.with_name(merged_file.name + ".tmp")
    with open(temp, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=CANDIDATE_COLUMNS, delimiter="\t",
                                lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writeheader()
        writer.writerows(merged)
    temp.replace(merged_file)

    with open(out_dir / "run.log", "a", encoding="utf-8") as log:
        log.write("\n=== merge ===\n")
        log.write(f"excluded parts (asked): {sorted(exclude_parts) or 'none'}\n")
        log.write(f"excluded genes (asked): {sorted(exclude_genes) or 'none'}\n")
        for key, value in report.items():
            log.write(f"{key}: {value}\n")
    return report


def ucsc_name(chrom):
    """Chromosome name in UCSC style (chr6, chrX, chrM), as genome browsers and ENCODE use it."""
    if chrom.startswith("chr"):
        return chrom
    return "chrM" if chrom == "MT" else "chr" + chrom


def add_coordinates(out_dir, regions_file):
    """Place every candidate of candidates.tsv in the genome and write candidates.bed.

    Each gene's window is looked up in get_region's table (regions_file) by ENSG and transcript.
    Genome position = window start + position in the window - 1 (both counted from 1, ends
    included; checked by hand for CCNC in UCSC). candidates.tsv is written again with three more
    columns (chrom, g_start, g_end); candidates.bed holds the same candidates in BED form
    (start counted from 0, UCSC chromosome names) for genome browsers. Genes stay in the order
    of the input FASTA, so a browser opens the track at the first gene of the list.
    Returns (number of candidates placed, genes that could not be placed).
    """
    out_dir = Path(out_dir)
    with open(regions_file, encoding="utf-8-sig", newline="") as f:
        lines = [line for line in f if not line.startswith("#")]
    windows = {}
    for r in csv.DictReader(lines, delimiter="\t"):
        if r["status"] == "OK":
            windows[(r["ensg"], r["transcript"] or "-")] = r

    merged_file = out_dir / "candidates.tsv"
    with open(merged_file, encoding="utf-8", newline="") as f:
        hits = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))

    placed, missing = 0, set()
    for h in hits:
        w = windows.get((h["ensg"], h["enst"]))
        if w is None:
            h["chrom"] = h["g_start"] = h["g_end"] = ""
            missing.add(h["symbol"])
            continue
        if int(h["end"]) > int(w["length"]):
            raise ValueError(f"{h['symbol']}: candidate ends at {h['end']} but the window in "
                             f"{regions_file} is only {w['length']} long (wrong regions file?)")
        h["chrom"] = w["chrom"]
        h["g_start"] = int(w["start"]) + int(h["start"]) - 1
        h["g_end"] = int(w["start"]) + int(h["end"]) - 1
        placed += 1

    columns = CANDIDATE_COLUMNS[:3] + ["chrom", "g_start", "g_end"] + CANDIDATE_COLUMNS[3:]
    temp = merged_file.with_name(merged_file.name + ".tmp")
    with open(temp, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writeheader()
        writer.writerows(hits)
    temp.replace(merged_file)

    bed_file = out_dir / "candidates.bed"
    rows = [h for h in hits if h["chrom"]]     # kept in the order of the input FASTA (gene by gene)
    with open(bed_file, "w", encoding="utf-8", newline="\n") as f:
        f.write('track name="pqsgui" description="pqsfinder candidates" useScore=0\n')
        for h in rows:
            f.write(f"{ucsc_name(h['chrom'])}\t{h['g_start'] - 1}\t{h['g_end']}\t"
                    f"{h['symbol']}_{h['score']}\t{min(int(h['score']), 1000)}\t{h['strand']}\n")
    return placed, sorted(missing)


# --- command line (the same steps as the Run button of pqs_app.py) ----------------------------
if __name__ == "__main__":
    import argparse
    import sys
    ap = argparse.ArgumentParser(description="Scan a FASTA file with pqsfinder, part by part, without the screen")
    ap.add_argument("--fasta", help="input FASTA file (from get_region)")
    ap.add_argument("--part-size", type=int, default=25, help="records per part (default: 25)")
    ap.add_argument("--out-dir", default="run", help="folder for this run (default: run)")
    ap.add_argument("--param", action="append", default=[], metavar="NAME=VALUE",
                    help="pqsfinder parameter, may be given more than once")
    how = ap.add_mutually_exclusive_group()
    how.add_argument("--resume", action="store_true", help="continue an earlier run in --out-dir")
    how.add_argument("--overwrite", action="store_true", help="delete an earlier run in --out-dir")
    how.add_argument("--merge-only", action="store_true", help="only merge the finished parts again")
    ap.add_argument("--exclude-part", type=int, action="append", default=[], metavar="N",
                    help="leave part N out of the merged table, may be given more than once")
    ap.add_argument("--exclude-gene", action="append", default=[], metavar="ENSG_OR_SYMBOL",
                    help="leave a gene out of the merged table, may be given more than once")
    ap.add_argument("--any-version", action="store_true",
                    help=f"run even if pqsfinder is not version {PQSFINDER_VERSION}")
    ap.add_argument("--regions", help="get_region's table (PREFIX.tsv): adds genome coordinates and a BED file")
    args = ap.parse_args()
    out = Path(args.out_dir)

    if not args.merge_only:
        if not args.fasta:
            sys.exit("stopped: --fasta is needed (only --merge-only works without it)")
        try:
            engine = check_engine(args.any_version)
        except RuntimeError as problem:
            sys.exit(f"stopped: {problem}")
        print(engine)
        mode = "resume" if args.resume else "overwrite" if args.overwrite else "new"
        params = dict(p.split("=", 1) for p in args.param)
        settings = run_settings(args.fasta, args.part_size, params, engine)
        try:
            earlier = prepare_run(out, settings, mode)
        except ValueError as problem:
            sys.exit(f"stopped: {problem}")
        parts = split_fasta(args.fasta, args.part_size, out / "parts")
        rows, to_run = pending_parts(parts, earlier, out)
        print(f"{len(parts)} parts: {len(rows)} already done, {len(to_run)} to run")
        with open(out / "run.log", "a", encoding="utf-8") as log:
            log.write(f"\n### {mode} run, {datetime.datetime.now():%Y-%m-%d %H:%M}, {engine}\n"
                      f"### input {args.fasta}, part size {args.part_size}, "
                      f"parameters {params or 'all pqsfinder defaults'}, "
                      f"{len(rows)} parts already done, {len(to_run)} to run\n")
        try:
            for p in to_run:
                row = run_part(p, out / "results", params, out / "run.log")
                rows.append(row)
                write_task(rows, out / "task.tsv")
                if row["status"] == "done":
                    print(f"part {row['part']}/{len(parts)} done  ({row['candidates']} candidates, {row['seconds']} s)")
                else:
                    print(f"part {row['part']}/{len(parts)} ERROR  {row['note']}")
        except KeyboardInterrupt:
            with open(out / "run.log", "a", encoding="utf-8") as log:
                log.write("\n=== stopped by the user (Ctrl+C) ===\n")
            sys.exit(f"\nstopped by the user: {len(rows)} of {len(parts)} parts finished. "
                     f"Add --resume to the same command to continue.")

    try:
        r = merge_results(out, args.exclude_part, args.exclude_gene)
    except ValueError as problem:
        sys.exit(f"stopped: {problem}")
    print(f"merged: {r['rows']} candidates from {len(r['merged_parts'])} parts -> {out / 'candidates.tsv'}")
    if r["error_parts"]:
        print(f"  not merged, finished with an error: parts {r['error_parts']}")
    if r["excluded_parts"] or r["excluded_rows"]:
        print(f"  left out: parts {r['excluded_parts'] or 'none'}, {r['excluded_rows']} rows of excluded genes")
    if r["genes_not_seen"]:
        print(f"  warning: excluded genes not seen in the tables (typo, or no candidates): {r['genes_not_seen']}")
    if args.regions:
        try:
            placed, missing = add_coordinates(out, args.regions)
        except ValueError as problem:
            sys.exit(f"stopped: {problem}")
        print(f"genome coordinates: {placed} candidates placed -> {out / 'candidates.tsv'}, {out / 'candidates.bed'}")
        print(f"  note: {BED_NOTE}")
        with open(out / "run.log", "a", encoding="utf-8") as log:
            log.write(f"\n=== genome coordinates ===\nregions table: {args.regions}\n"
                      f"placed: {placed}; not found: {missing or 'none'}\nnote: {BED_NOTE}\n")
        if missing:
            print(f"  warning: genes not found in {args.regions}: {missing}")
