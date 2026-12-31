"""
pqs_app.py - the screen of pqsgui (NiceGUI). Step 6: sequences from a gene list (acc2region).
It calls the functions of pqs_runner.py, pqs_splitter.py and pqs_regions.py; nothing is computed here.

    conda activate pqsgui
    python pqs_app.py            -> opens http://localhost:8080 in the browser
    python pqs_app.py --window   -> opens in its own window (needs: pip install pywebview)
"""
import csv
import datetime
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from nicegui import app, background_tasks, run, ui

import pqs_regions as regions_maker
import pqs_runner as runner
import pqs_splitter as splitter

VERSION = "2026-12-31.1"      # shown on screen: tells which file is running
OWN_WINDOW = "--window" in sys.argv   # the choosers are the system's own dialogs: only the window has them

# pqsfinder 2.26.0 default values (from the function's own signature)
DEFAULTS = {
    "strand": "*", "overlapping": False, "max_len": 50, "min_score": 47,
    "run_min_len": 2, "run_max_len": 11, "loop_min_len": 0, "loop_max_len": 30,
    "max_bulges": 3, "max_mismatches": 3, "max_defects": 3,
    "tetrad_bonus": 40, "mismatch_penalty": 28, "bulge_penalty": 20,
    "bulge_len_factor": 0.2, "bulge_len_exponent": 1.0,
    "loop_mean_factor": 6.6, "loop_mean_exponent": 0.8,
}

# Every text on the screen, in both languages. A text is looked up by its key: T("run").
TEXTS = {
    "en": {
        "title": "pqsfinder – G4 scan",
        "tab_scan": "Scan", "tab_split": "Split",
        "choose": "Choose", "f_fasta": "FASTA files", "f_table": "Tables", "f_all": "All files",
        "regions_too": "The regions table next to it was filled in too: {x}",
        "inputs": "Input", "fasta": "FASTA file (from get_region)",
        "regions": "Regions table (.tsv, from get_region)",
        "project": "Project folder", "part_size": "Genes per part",
        "params": "pqsfinder parameters", "fine": "Fine settings of the score (usually left as they are)",
        "strand": "Strand (* = both)", "min_score": "Minimum score (min_score)",
        "max_len": "Longest candidate (max_len)", "overlapping": "Report all overlapping candidates (overlapping)",
        "run_min_len": "G-run, shortest (run_min_len)", "run_max_len": "G-run, longest (run_max_len)",
        "loop_min_len": "Loop, shortest (loop_min_len)", "loop_max_len": "Loop, longest (loop_max_len)",
        "max_bulges": "Most bulges (max_bulges)", "max_mismatches": "Most mismatches (max_mismatches)",
        "max_defects": "Most defects in total (max_defects)",
        "changed": "Parameters changed from the pqsfinder defaults: {n}", "none": "none",
        "stop": "Stop", "stopping": "Stopping: part {n} is finished first, then the scan stops…",
        "stopped": "Stopped by you: {done} of {total} parts are finished.",
        "stopped_how": "To go on: same files, same folder and same settings, press Run and choose Continue. "
                       "The results are joined when all parts are finished.",
        "run": "Run", "close": "Exit",
        "no_fasta": "FASTA file not found: {x}", "not_fasta": "This is not a FASTA file (it must start with '>'): {x}",
        "no_regions": "Regions table not found: {x}",
        "not_regions": "This is not get_region's table (.tsv): {x}",
        "no_project": "Give a project folder, for example proje1",
        "empty_number": "This parameter is empty: {x}",
        "again_title": "This folder already holds a run",
        "again_text": "{x}\n\nContinue: only the parts that are not finished are scanned (same settings needed).\n"
                      "Overwrite: the earlier results in this folder are deleted and the scan starts over.",
        "continue": "Continue", "overwrite": "Overwrite", "cancel": "Cancel",
        "checking": "Checking R and pqsfinder…", "scanning": "Scanning part {n} of {total} ({genes} genes)…",
        "merging": "Joining the results…", "failed": "Stopped: {x}",
        "finished": "Finished: {genes} genes scanned, {n} candidates found.", "saved": "Saved in: {x}",
        "part_errors": "These parts ended with an error and are not in the results: {x}",
        "not_placed": "Not found in the regions table, so without genome position: {x}",
        "no_coord": "No regions table was given: the results have no genome positions and there is no BED file.",
        "parts": "Parts", "genes": "Genes",
        "c_part": "part", "c_records": "genes", "c_candidates": "candidates", "c_no_candidate": "genes without candidate",
        "c_seconds": "seconds", "c_status": "status", "c_note": "note", "c_gene": "gene",
        "own_files": "I have my FASTA file", "genome": "Genome files", "genome_size": "about 1 GB (4 GB on disk)", "genome_there": "GRCh38, Ensembl 116",
        "genome_part": "unfinished: {x} MB downloaded",
        "exit_question": "The genome download is still running. If you exit now it stops; next time it continues where it stopped.", "exit_anyway": "Exit anyway",
        "list": "Gene list", "list_sub": "sequences by acc2region", "install": "Install", "installed": "Installed",
        "prepare": "Prepare", "ready": "Ready", "need_genome": "Install the genome files first",
        "no_acc2region": "acc2region is not installed. In the terminal:", "unpacking": "unpacking…", "starting": "starting…",
        "genome_done": "The genome files are installed.", "cancelled": "Cancelled.",
        "list_title": "Sequences from a gene list", "gene_list": "Gene list (.txt, .csv, .tsv)", "f_list": "Gene lists",
        "email": "E-mail (NCBI asks for one; it is not saved)", "region": "Region",
        "r_tss": "Around the start site (TSS)", "r_transcript": "Whole transcript", "r_gene": "Whole gene",
        "up": "Bases before (up)", "down": "Bases after (down)", "advanced": "Advanced settings",
        "transcript": "Transcript", "t_mane": "MANE Select", "t_canonical": "Ensembl canonical",
        "mask": "Replace with N", "m_none": "nothing", "m_repeats": "repeats", "m_exons": "exons",
        "column": "Column with the accession numbers (empty: found by itself)",
        "find": "Find genes", "save_as": "Save as…", "target": "Save as (folder and name)",
        "no_list": "Gene list not found: {x}", "bad_mail": "Write an e-mail address", "bad_number": "Bases before and after must be 0 or more",
        "genes_ok": "Genes found: {n}. Rows left out: {m}", "none_ok": "No gene was found in this list",
        "c_source": "row", "c_input": "written", "c_symbol": "gene", "c_ensg": "Ensembl",
        "seq_done": "{n} sequences saved: {x}", "seq_left": "Not cut: {x}",
        "split_title": "Write genes into folders of their own",
        "split_help": "For a finished scan. Each gene gets a folder genes/GENE in the project folder, with its "
                      "sequence (.fasta), its candidates (.tsv) and a track for a genome browser (.bed).",
        "split_names": "Gene names (e.g. ccnc RB1, ar)", "split_all": "All genes", "split_run": "Split",
        "split_hint": "Separate with a space, comma or new line. Upper or lower case does not matter.",
        "no_run_here": "This folder does not hold a scan: {x}",
        "not_joined": "The scan in this folder is not finished yet: press Run in the Scan tab and choose Continue.",
        "no_names": "Write at least one gene name, or switch on All genes",
        "file_open": "A gene folder could not be written. If one of its files is open in another program "
                     "(e.g. Excel), close it and press Split again. ({x})",
        "splitting": "Splitting…", "split_done": "Finished: {n} genes written into their folders.",
        "split_none": "Finished: no gene was written.", "open_folder": "Open folder",
        "no_folder": "Folder not found: {x}",
        "split_missing": "Not in this scan (check the spelling): {x}",
        "split_empty": "Scanned, but no candidates were found: {x}",
        "c_bed": "BED", "yes": "yes", "no": "no", "replaced": "replaced", "ok": "OK",
        "dark": "Dark",
    },
    "tr": {
        "title": "pqsfinder – G4 taraması",
        "tab_scan": "Tarama", "tab_split": "Ayır",
        "choose": "Seç", "f_fasta": "FASTA dosyaları", "f_table": "Tablolar", "f_all": "Bütün dosyalar",
        "regions_too": "Yanındaki bölge tablosu da yazıldı: {x}",
        "inputs": "Girdi", "fasta": "FASTA dosyası (get_region'dan)",
        "regions": "Bölge tablosu (.tsv, get_region'dan)",
        "project": "Proje klasörü", "part_size": "Parça başına gen",
        "params": "pqsfinder parametreleri", "fine": "Skor hesabının ince ayarları (genelde değiştirilmez)",
        "strand": "Zincir (* = iki zincir)", "min_score": "En düşük skor (min_score)",
        "max_len": "En uzun aday (max_len)", "overlapping": "Örtüşen adayların hepsi (overlapping)",
        "run_min_len": "G dizisi en kısa (run_min_len)", "run_max_len": "G dizisi en uzun (run_max_len)",
        "loop_min_len": "Halka en kısa (loop_min_len)", "loop_max_len": "Halka en uzun (loop_max_len)",
        "max_bulges": "En fazla çıkıntı (max_bulges)", "max_mismatches": "En fazla eşleşmeme (max_mismatches)",
        "max_defects": "En fazla kusur toplamı (max_defects)",
        "changed": "pqsfinder varsayılanından farklı parametreler: {n}", "none": "yok",
        "stop": "Durdur", "stopping": "Durduruluyor: {n}. parça bitince tarama duracak…",
        "stopped": "Siz durdurdunuz: {total} parçadan {done} tanesi bitti.",
        "stopped_how": "Sürdürmek için: aynı dosyalar, aynı klasör ve aynı ayarlarla Çalıştır'a basıp Devam et'i seçin. "
                       "Sonuçlar bütün parçalar bitince birleştirilir.",
        "run": "Çalıştır", "close": "Çıkış",
        "no_fasta": "FASTA dosyası bulunamadı: {x}", "not_fasta": "Bu bir FASTA dosyası değil ('>' ile başlamalı): {x}",
        "no_regions": "Bölge tablosu bulunamadı: {x}",
        "not_regions": "Bu, get_region'ın tablosu (.tsv) değil: {x}",
        "no_project": "Bir proje klasörü yazın, örneğin proje1",
        "empty_number": "Bu parametre boş: {x}",
        "again_title": "Bu klasörde önceden yapılmış bir tarama var",
        "again_text": "{x}\n\nDevam et: yalnızca bitmemiş parçalar taranır (ayarlar aynı olmalı).\n"
                      "Üzerine yaz: bu klasördeki önceki sonuçlar silinir, tarama baştan başlar.",
        "continue": "Devam et", "overwrite": "Üzerine yaz", "cancel": "Vazgeç",
        "checking": "R ve pqsfinder denetleniyor…", "scanning": "{total} parçadan {n}. parça taranıyor ({genes} gen)…",
        "merging": "Sonuçlar birleştiriliyor…", "failed": "Durdu: {x}",
        "finished": "Bitti: {genes} gen tarandı, {n} aday bulundu.", "saved": "Kaydedilen yer: {x}",
        "part_errors": "Şu parçalar hatayla bitti, sonuçlarda yok: {x}",
        "not_placed": "Bölge tablosunda bulunamadı, genom konumu yazılmadı: {x}",
        "no_coord": "Bölge tablosu verilmedi: sonuçlarda genom konumu ve BED dosyası yok.",
        "parts": "Parçalar", "genes": "Genler",
        "c_part": "parça", "c_records": "gen", "c_candidates": "aday", "c_no_candidate": "adayı olmayan gen",
        "c_seconds": "saniye", "c_status": "durum", "c_note": "not", "c_gene": "gen",
        "own_files": "FASTA dosyam var", "genome": "Genom dosyaları", "genome_size": "yaklaşık 1 GB (diskte 4 GB)", "genome_there": "GRCh38, Ensembl 116",
        "genome_part": "yarım kaldı: {x} MB indi",
        "exit_question": "Genom dosyaları hâlâ iniyor. Şimdi çıkarsanız indirme durur; bir dahaki sefere kaldığı yerden sürer.", "exit_anyway": "Yine de çık",
        "list": "Gen listesi", "list_sub": "dizileri acc2region hazırlar", "install": "Kur", "installed": "Kurulu",
        "prepare": "Hazırla", "ready": "Hazır", "need_genome": "Önce genom dosyalarını kurun",
        "no_acc2region": "acc2region kurulu değil. Terminalde:", "unpacking": "açılıyor…", "starting": "başlıyor…",
        "genome_done": "Genom dosyaları kuruldu.", "cancelled": "Vazgeçildi.",
        "list_title": "Gen listesinden dizi hazırla", "gene_list": "Gen listesi (.txt, .csv, .tsv)", "f_list": "Gen listeleri",
        "email": "E-posta (NCBI istiyor; kaydedilmez)", "region": "Bölge",
        "r_tss": "Başlangıç yerinin çevresi (TSS)", "r_transcript": "Transkriptin tamamı", "r_gene": "Genin tamamı",
        "up": "Öncesinden baz (up)", "down": "Sonrasından baz (down)", "advanced": "Gelişmiş ayarlar",
        "transcript": "Transkript", "t_mane": "MANE Select", "t_canonical": "Ensembl canonical",
        "mask": "N ile değiştir", "m_none": "hiçbiri", "m_repeats": "tekrarlar", "m_exons": "ekzonlar",
        "column": "Numaraların olduğu sütun (boşsa kendisi bulur)",
        "find": "Genleri bul", "save_as": "Farklı kaydet…", "target": "Kaydedilecek yer (klasör ve ad)",
        "no_list": "Gen listesi bulunamadı: {x}", "bad_mail": "Bir e-posta adresi yazın", "bad_number": "Baz sayıları 0 ya da daha büyük olmalı",
        "genes_ok": "{n} gen bulundu, {m} satır dışarıda kaldı", "none_ok": "Bu listede hiçbir gen bulunamadı",
        "c_source": "satır", "c_input": "yazılan", "c_symbol": "gen", "c_ensg": "Ensembl",
        "seq_done": "{n} dizi kaydedildi: {x}", "seq_left": "Kesilemeyen: {x}",
        "split_title": "Genleri kendi klasörlerine ayır",
        "split_help": "Bitmiş bir tarama için. Her gen, proje klasöründe genes/GEN adlı bir klasör alır; içinde "
                      "dizisi (.fasta), adayları (.tsv) ve genom tarayıcısı için izi (.bed) bulunur.",
        "split_names": "Gen adları (örneğin ccnc RB1, ar)", "split_all": "Bütün genler", "split_run": "Ayır",
        "split_hint": "Boşluk, virgül ya da yeni satırla ayırın. Büyük-küçük harf fark etmez.",
        "no_run_here": "Bu klasörde bir tarama yok: {x}",
        "not_joined": "Bu klasördeki tarama henüz bitmemiş: Tarama sekmesinde Çalıştır'a basıp Devam et'i seçin.",
        "no_names": "En az bir gen adı yazın ya da Bütün genler'i açın",
        "file_open": "Bir gen klasörü yazılamadı. İçindeki bir dosya başka bir programda (örneğin Excel) açıksa "
                     "kapatıp yeniden Ayır'a basın. ({x})",
        "splitting": "Ayrılıyor…", "split_done": "Bitti: {n} gen klasörlerine ayrıldı.",
        "split_none": "Bitti: hiçbir gen ayrılmadı.", "open_folder": "Klasörü aç",
        "no_folder": "Klasör bulunamadı: {x}",
        "split_missing": "Bu taramada bulunamadı (yazımı denetleyin): {x}",
        "split_empty": "Tarandı ama adayı bulunamadı: {x}",
        "c_bed": "BED", "yes": "var", "no": "yok", "replaced": "yenilendi", "ok": "Tamam",
        "dark": "Koyu",
    },
}


# The one scan of this program: what the screen shows about it. It is kept outside the page, so
# reloading the page or changing the language does not lose a running scan.
# Messages are kept as (text key, values) and turned into words when they are shown.
SCAN = {"running": False, "stop": False, "changes": 0, "message": None, "level": "info", "notes": [],
        "done": 0, "total": 0, "parts": [], "genes": [], "folder": ""}


COLORS = {"info": "bg-blue-100 text-blue-900", "good": "bg-green-100 text-green-900",
          "warning": "bg-amber-100 text-amber-900", "error": "bg-red-100 text-red-900"}


def open_folder(path):
    """Show a folder in the system's file manager (Explorer, Finder, ...)."""
    if sys.platform == "win32":
        os.startfile(path)
    else:
        subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(path)])


# acc2region's work, kept outside the page like SCAN. busy: "", "genome", "find" or "cut".
MAKER = {"busy": "", "line": "", "changes": 0}


def maker(**news):
    """Change what the screen shows about acc2region."""
    MAKER.update(news)
    MAKER["changes"] += 1


def maker_line(line):
    """One line printed by acc2region: downloads become a percentage."""
    part = regions_maker.percent(line)
    if part is not None:
        maker(line=f"{part}%" if part < 100 else "")
    elif line.startswith("unpacking"):
        maker(line="unpacking")
    elif MAKER["busy"] != "genome":
        maker(line=line[:90])


def show(**news):
    """Change what the screen shows about the scan; the page notices it by the counter."""
    SCAN.update(news)
    SCAN["changes"] += 1


def clean_path(text):
    """A path as typed or pasted (Windows 'Copy as path' puts it in quotes)."""
    return (text or "").strip().strip('"').strip()


def check_inputs(fasta, regions, project):
    """Look at the three paths before anything is run or deleted.
    Returns None, or the message to show as (text key, values)."""
    if not fasta or not Path(fasta).is_file():
        return "no_fasta", {"x": fasta or "-"}
    with open(fasta, encoding="utf-8", errors="replace") as f:
        if not f.read(1000).lstrip("\ufeff").lstrip().startswith(">"):
            return "not_fasta", {"x": fasta}
    if regions:
        if not Path(regions).is_file():
            return "no_regions", {"x": regions}
        with open(regions, encoding="utf-8-sig", errors="replace") as f:
            header = next((line for line in f if not line.startswith("#")), "")
        if not {"status", "ensg", "transcript", "chrom", "start", "length"} <= set(header.rstrip("\n").split("\t")):
            return "not_regions", {"x": regions}
    if not project:
        return "no_project", {}
    return None


def count_genes(out_dir, parts):
    """Candidates per gene, for every scanned gene in the order of the FASTA file (0 included)."""
    with open(out_dir / "candidates.tsv", encoding="utf-8", newline="") as f:
        hits = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    counts = {name: 0 for part in parts for name in part["records"]}
    for h in hits:
        name = h["symbol"] if h["ensg"] == "NA" else f"{h['symbol']}|{h['ensg']}|{h['enst']}"
        counts[name] = counts.get(name, 0) + 1
    return [{"gene": name.split("|")[0], "candidates": n} for name, n in counts.items()]


async def scan(fasta, regions, project, part_size, params, mode):
    """The whole scan, with the functions of pqs_runner.py in the same order as on the command
    line. The slow steps run in the background (io_bound), so the screen does not freeze."""
    out = Path(project)
    log_file = out / "run.log"
    try:
        engine = await run.io_bound(runner.check_engine)
        settings = runner.run_settings(fasta, part_size, params, engine)
        earlier = runner.prepare_run(out, settings, mode)
        parts = runner.split_fasta(fasta, part_size, out / "parts")
        rows, to_run = runner.pending_parts(parts, earlier, out)
        with open(log_file, "a", encoding="utf-8") as log:
            log.write(f"\n### {mode} run (pqs_app {VERSION}), {datetime.datetime.now():%Y-%m-%d %H:%M}, {engine}\n"
                      f"### input {fasta}, part size {part_size}, "
                      f"parameters {params or 'all pqsfinder defaults'}, "
                      f"{len(rows)} parts already done, {len(to_run)} to run\n")
        for part in to_run:
            if SCAN["stop"]:                      # looked at between two parts, so no part is cut in half
                with open(log_file, "a", encoding="utf-8") as log:
                    log.write("\n=== stopped by the user (Stop button) ===\n")
                show(done=len(rows), total=len(parts), parts=list(rows), level="warning",
                     notes=[("stopped_how", {})],
                     message=("stopped", {"done": len(rows), "total": len(parts)}))
                return
            show(done=len(rows), total=len(parts), parts=list(rows),
                 message=("scanning", {"n": part["part"], "total": len(parts), "genes": len(part["records"])}))
            rows.append(await run.io_bound(runner.run_part, part, out / "results", params, log_file))
            runner.write_task(rows, out / "task.tsv")
        show(done=len(rows), total=len(parts), parts=list(rows), message=("merging", {}))

        report = runner.merge_results(out)
        notes = []
        if report["error_parts"]:
            notes.append(("part_errors", {"x": ", ".join(map(str, report["error_parts"]))}))
        if regions:
            placed, missing = runner.add_coordinates(out, regions)
            with open(log_file, "a", encoding="utf-8") as log:
                log.write(f"\n=== genome coordinates ===\nregions table: {regions}\n"
                          f"placed: {placed}; not found: {missing or 'none'}\n")
            if missing:
                notes.append(("not_placed", {"x": ", ".join(missing)}))
        else:
            notes.append(("no_coord", {}))
        genes = count_genes(out, [p for p in parts if p["part"] in report["merged_parts"]])
        show(genes=genes, folder=str(out.resolve()), notes=[("saved", {"x": str(out.resolve())})] + notes,
             level="warning" if report["error_parts"] else "good",
             message=("finished", {"n": report["rows"], "genes": len(genes)}))
    except Exception as problem:                  # every problem is shown on the screen, none is hidden
        show(level="error", message=("failed", {"x": str(problem) or type(problem).__name__}))
    finally:
        show(running=False)


@ui.page("/")
def main_page():
    state = {"tab": "scan", "lang": "en", "split": None, "made": None}
    values = {"fasta": "", "regions": "", "project": "", "part_size": 25, "genes": "", "all": False,
              "own": True, "list": "", "email": "", "column": "", "region": "tss", "up": 1000, "down": 1000,
              "transcript": "mane", "mask": "none", "target": "results_list/regions", **DEFAULTS}
    dark = ui.dark_mode()

    def T(key):
        return TEXTS[state["lang"]][key]

    def changed_params():
        """Parameters whose value differs from the pqsfinder default (numbers compared as numbers)."""
        out = {}
        for name, default in DEFAULTS.items():
            value = values[name]
            if isinstance(default, (int, float)) and not isinstance(default, bool) and value is not None:
                value = type(default)(value)
            if value != default:
                out[name] = value
        return out

    async def start_scan():
        """The Run button: check the inputs, ask if the folder is in use, start the scan."""
        if SCAN["running"]:
            return
        fasta, regions, project = (clean_path(values[k]) for k in ("fasta", "regions", "project"))
        empty = [name for name in ("part_size", *DEFAULTS) if values[name] is None]
        problem = check_inputs(fasta, regions, project) or (("empty_number", {"x": ", ".join(empty)}) if empty else None)
        if problem:
            ui.notify(T(problem[0]).format(**problem[1]), type="negative", timeout=8000)
            return
        mode = "new"
        if (Path(project) / "settings.json").exists() or (Path(project) / "task.tsv").exists():
            mode = await ask_mode(project)
            if mode is None or SCAN["running"]:
                return
        show(running=True, stop=False, message=("checking", {}), level="info", notes=[], done=0, total=0, parts=[], genes=[])
        background_tasks.create(scan(fasta, regions, project, int(values["part_size"]), changed_params(), mode))

    def stop_scan():
        """The Stop button: ask the scan to stop; it does so after the part it is working on."""
        SCAN["stop"] = True
        key, given = SCAN["message"]
        if key == "scanning":
            show(message=("stopping", {"n": given["n"]}))

    async def ask_mode(project):
        """The folder holds an earlier run: continue it, overwrite it, or do nothing (None)."""
        with ui.dialog() as dialog, ui.card():
            ui.label(T("again_title")).classes("text-lg font-semibold")
            ui.label(T("again_text").format(x=Path(project).resolve())).classes("whitespace-pre-line")
            with ui.row():
                ui.button(T("continue"), on_click=lambda: dialog.submit("resume"))
                ui.button(T("overwrite"), on_click=lambda: dialog.submit("overwrite")).props("color=negative")
                ui.button(T("cancel"), on_click=lambda: dialog.submit(None)).props("flat")
        answer = await dialog
        dialog.delete()
        return answer

    async def leave():
        """Exit; ask first while the genome files are being downloaded."""
        if MAKER["busy"] == "genome":
            with ui.dialog() as dialog, ui.card():
                ui.label(T("exit_question"))
                with ui.row():
                    ui.button(T("exit_anyway"), on_click=lambda: dialog.submit(True)).props("no-caps")
                    ui.button(T("cancel"), on_click=lambda: dialog.submit(False)).props("flat no-caps")
            if not await dialog:
                return
        app.shutdown()

    # --- top bar: title, language and theme (they stay when the page below is redrawn) -------
    with ui.header().classes("items-center justify-between"):
        with ui.row().classes("items-baseline gap-3"):
            title = ui.label().classes("text-xl font-bold")
            ui.label(VERSION).classes("text-xs opacity-70")
        with ui.row().classes("items-center gap-4"):
            ui.toggle({"en": "EN", "tr": "TR"}, value="en",
                      on_change=lambda e: (state.update(lang=e.value), redraw())) \
                .props("toggle-color=white toggle-text-color=primary text-color=white unelevated")
            theme = ui.switch(value=False, on_change=lambda e: dark.set_value(e.value)) \
                .props("color=white keep-color")
            close = ui.button(on_click=lambda: leave(), color=None).props("dense unelevated no-caps") \
                .style("background-color:#a8485a; color:white; padding:3px 12px") \
                .classes("text-xs")      # color=None above: otherwise NiceGUI paints every button blue

    @ui.refreshable
    def body():
        title.set_text(T("title"))
        theme.set_text(T("dark"))
        close.set_text(T("close"))
        with ui.tabs().classes("w-full") as tabs:
            ui.tab("scan", label=T("tab_scan"))
            ui.tab("split", label=T("tab_split"))
        with ui.tab_panels(tabs).bind_value(state, "tab").classes("w-full bg-transparent"):
            with ui.tab_panel("scan"):
                scan_page()
            with ui.tab_panel("split"):
                split_page()

    def number(name, lo, hi, step=1):
        ui.number(T(name), min=lo, max=hi, step=step,
                  on_change=lambda: summary.refresh()).bind_value(values, name).classes("w-full")

    def path_input(field):
        """A path that can be typed or, in the program's own window, chosen in a dialog."""
        with ui.row().classes("grow w-full items-end gap-2 no-wrap"):
            ui.input(T("gene_list" if field == "list" else field)).bind_value(values, field).classes("grow")
            if OWN_WINDOW:
                ui.button(T("choose"), icon="folder_open", on_click=lambda: choose(field)).props("outline")

    async def choose(field):
        """Open the system's file dialog (folder dialog for the project) and write the answer into
        the field. Cancel leaves the field as it was."""
        if state.get("choosing"):                    # one dialog at a time
            return
        import webview                               # pywebview: there whenever the own window is
        kinds = getattr(webview, "FileDialog", None)
        open_file, open_folder = ((kinds.OPEN, kinds.FOLDER) if kinds
                                  else (webview.OPEN_DIALOG, webview.FOLDER_DIALOG))
        everything = f"{T('f_all')} (*.*)"
        types = {"fasta": (f"{T('f_fasta')} (*.fasta;*.fa;*.fna)", everything),
                 "regions": (f"{T('f_table')} (*.tsv)", everything), "project": (),
                 "list": (f"{T('f_list')} (*.txt;*.csv;*.tsv)", everything)}[field]
        now = Path(clean_path(values[field]) or ".").resolve()
        start = now if now.is_dir() else now.parent if now.parent.is_dir() else Path.cwd()
        state["choosing"] = True
        try:
            answer = await app.native.main_window.create_file_dialog(
                open_folder if field == "project" else open_file, directory=str(start), file_types=types)
        finally:
            state["choosing"] = False
        if not answer:
            return
        values[field] = answer if isinstance(answer, str) else answer[0]
        table = Path(values[field]).with_suffix(".tsv")
        if field == "fasta" and not clean_path(values["regions"]) and table.is_file():
            values["regions"] = str(table)           # get_region writes both under the same name
            ui.notify(T("regions_too").format(x=table.name), type="info")

    @ui.refreshable
    def maker_panel():
        """Right of the inputs: genome files and gene list. Faded while the user has a FASTA file."""
        with ui.column().classes("w-full gap-4" + (" opacity-40" if values["own"] else "")):
            if not regions_maker.installed():
                ui.label(T("no_acc2region"))
                ui.label(regions_maker.INSTALL).classes("text-xs break-all font-mono")
                return
            busy, genome = MAKER["busy"], regions_maker.genome_ready()
            made = state["made"] and clean_path(values["fasta"]) == state["made"]
            line = MAKER["line"]
            progress_text = T("unpacking") if line == "unpacking" else line or T("starting")
            part = 0 if genome else regions_maker.unfinished_mb()
            small = T("genome_there") if genome else T("genome_part").format(x=part) if part else T("genome_size")
            maker_row(T("genome"), progress_text if busy == "genome" else small,
                      T("cancel") if busy == "genome" else T("installed" if genome else "continue" if part else "install"),
                      regions_maker.cancel if busy == "genome" else start_install,
                      done=genome, off=values["own"] or busy in ("find", "cut"))
            maker_row(T("list"), T("list_sub") if genome else T("need_genome"), T("ready" if made else "prepare"),
                      open_maker, done=made, off=values["own"] or bool(busy) or not genome)

    def maker_row(name, small, button, action, done, off):
        """name (small text under it) ... button; a finished row has a faded button with a tick."""
        with ui.row().classes("w-full items-center justify-between no-wrap"):
            with ui.column().classes("gap-0"):
                ui.label(name).classes("font-semibold")
                ui.label(small).classes("text-xs text-gray-500")
            b = ui.button(button, icon="check" if done else None,
                          on_click=lambda: on_stage(action)).props("outline dense no-caps no-wrap").classes("px-3 shrink-0")
            if done or off:
                b.disable()

    async def on_stage(action):
        """Run a panel button's action outside the panel: the panel is redrawn meanwhile, and that
        would delete a window or message that belongs to it."""
        with stage:
            answer = action()
            if answer is not None:
                await answer

    async def start_install():
        """Install: download the genome files in the background; the button turns into Cancel."""
        if MAKER["busy"]:
            return
        maker(busy="genome", line="")
        try:
            problem = await run.io_bound(regions_maker.install_genome, maker_line)
        except Exception as error:
            problem = str(error)
        finally:
            maker(busy="", line="")
        tell(problem, T("genome_done"))

    def tell(problem, good):
        """Short message at the end of an acc2region step."""
        if problem is None:
            ui.notify(good, type="positive")
        else:
            ui.notify(T("failed").format(x=problem) if problem else T("cancelled"),
                      type="negative" if problem else "info", timeout=10000, multi_line=True)

    async def open_maker():
        """The window for a gene list: 1) find the genes, 2) save their sequences."""
        folder = Path(tempfile.mkdtemp(prefix="pqsgui_"))
        table = folder / "genes.tsv"
        found = {"rows": None}

        @ui.refreshable
        def result():
            if MAKER["busy"] in ("find", "cut"):
                with ui.row().classes(f"w-full items-center p-3 rounded no-wrap {COLORS['info']}"):
                    ui.spinner()
                    ui.label(MAKER["line"] or T("starting")).classes("text-sm break-all")
            elif found["rows"] is not None:
                good = usable()
                ui.label(T("genes_ok").format(n=len(good), m=len(found["rows"]) - len(good)) if good else T("none_ok")) \
                    .classes(f"w-full p-3 rounded font-semibold {COLORS['good' if good else 'warning']}")
                ui.table(rows=found["rows"], row_key="source", pagination=8,
                         columns=[{"name": n, "field": n, "label": T("c_" + n), "align": "left"}
                                  for n in ("source", "input", "status", "symbol", "ensg", "note")]) \
                    .classes("w-full").props("dense flat bordered")
            save.set_enabled(not MAKER["busy"] and bool(found["rows"]) and bool(usable()))
            find.set_enabled(not MAKER["busy"])

        def usable():
            return [row for row in found["rows"] if row["status"] in ("OK", "MULTI_GENE")]

        def forget():
            """The list or the column changed: the genes found before no longer belong to it."""
            if found["rows"] is not None and not MAKER["busy"]:
                found["rows"] = None
                result.refresh()

        async def work(kind, function, *arguments):
            maker(busy=kind, line="")
            result.refresh()
            try:
                return await run.io_bound(function, *arguments, maker_line)
            except Exception as error:
                return str(error) or type(error).__name__
            finally:
                maker(busy="", line="")

        async def find_click():
            gene_list, email = clean_path(values["list"]), (values["email"] or "").strip()
            if not Path(gene_list).is_file():
                ui.notify(T("no_list").format(x=gene_list or "-"), type="negative")
            elif "@" not in email:
                ui.notify(T("bad_mail"), type="negative")
            else:
                found["rows"] = None
                problem = await work("find", regions_maker.find_genes, gene_list, email,
                                     (values["column"] or "").strip(), table)
                if problem is None:
                    found["rows"] = regions_maker.read_table(table)
                    for row in found["rows"]:
                        if row["status"] == "NOT_HUMAN":
                            row["note"] = "; ".join(x for x in (row["organism"], row["note"]) if x)
                else:
                    tell(problem, "")
                result.refresh()

        async def save_click():
            if any(values[k] is None or values[k] < 0 for k in ("up", "down")):
                ui.notify(T("bad_number"), type="negative")
                return
            try:
                target = await ask_target()
            except OSError as error:                 # e.g. a folder that may not be written
                tell(str(error), "")
                return
            if not target:
                return
            problem = await work("cut", regions_maker.cut_regions, table, target, values)
            result.refresh()
            if problem is not None:
                tell(problem, "")
                return
            shutil.copy(table, f"{target}_genes.tsv")        # which number became which gene
            rows = regions_maker.read_table(f"{target}.tsv")
            left = [f"{row['input']} ({row['status']})" for row in rows if row["status"] != "OK"]
            values["fasta"], values["regions"] = f"{target}.fasta", f"{target}.tsv"
            state["made"] = values["fasta"]
            ui.notify(T("seq_done").format(n=len(rows) - len(left), x=values["fasta"])
                      + ("\n" + T("seq_left").format(x=", ".join(left[:10]) + (" …" if len(left) > 10 else "")) if left else ""),
                      type="positive", timeout=12000, multi_line=True, classes="whitespace-pre-line")
            dialog.close()

        with ui.dialog().props("persistent") as dialog, ui.card().classes("w-[44rem] max-w-full"):
            ui.label(T("list_title")).classes("text-lg font-semibold")
            path_input("list")
            ui.input(T("email")).bind_value(values, "email").classes("w-full")
            with ui.row().classes("w-full gap-4 no-wrap"):
                ui.select({k: T("r_" + k) for k in ("tss", "transcript", "gene")}, label=T("region")) \
                    .bind_value(values, "region").classes("grow")
                ui.number(T("up"), min=0, step=1).bind_value(values, "up").classes("w-36")
                ui.number(T("down"), min=0, step=1).bind_value(values, "down").classes("w-36")
            with ui.expansion(T("advanced")).classes("w-full"):
                with ui.row().classes("w-full gap-4 no-wrap"):
                    ui.select({k: T("t_" + k) for k in ("mane", "canonical")}, label=T("transcript")) \
                        .bind_value(values, "transcript").classes("grow")
                    ui.select({k: T("m_" + k) for k in ("none", "repeats", "exons")}, label=T("mask")) \
                        .bind_value(values, "mask").classes("grow")
                ui.input(T("column"), on_change=forget).bind_value(values, "column").classes("w-full")
            if not OWN_WINDOW:
                ui.input(T("target")).bind_value(values, "target").classes("w-full")
            with ui.row():
                find = ui.button(T("find"), on_click=find_click).props("no-caps")
                save = ui.button(T("save_as"), on_click=save_click).props("no-caps")
                ui.button(T("cancel"), on_click=lambda: (regions_maker.cancel(), dialog.close())).props("flat no-caps")
            result()
        last = {"changes": MAKER["changes"], "list": values["list"]}

        def watch():
            if last["list"] != values["list"]:
                last["list"] = values["list"]
                values["target"] = str(results_folder() / "regions")
                forget()
            if last["changes"] != MAKER["changes"]:
                last["changes"] = MAKER["changes"]
                result.refresh()

        timer = ui.timer(0.4, watch)
        await dialog
        timer.cancel()
        dialog.delete()
        maker_panel.refresh()
        shutil.rmtree(folder, ignore_errors=True)

    def results_folder():
        """Folder offered for a gene list: genes_list.csv -> results-for-genes_list, next to the
        program. (Windows does not allow < > : " / \\ | ? * in names.)"""
        return regions_maker.HOME / f"results-for-{Path(clean_path(values['list'])).stem}"

    async def ask_target():
        """Where to save: the system's 'Save as' window, or the typed path in a browser.
        Returns the path without its ending, because three files with this name are written."""
        if OWN_WINDOW:
            import webview
            kinds = getattr(webview, "FileDialog", None)
            folder = results_folder()
            folder.mkdir(exist_ok=True)              # made first, so that the window opens in it
            try:
                answer = await app.native.main_window.create_file_dialog(
                    kinds.SAVE if kinds else webview.SAVE_DIALOG, directory=str(folder),
                    save_filename="regions.fasta", file_types=(f"{T('f_fasta')} (*.fasta)",))
            finally:
                if not any(folder.iterdir()):        # cancelled, or saved elsewhere: leave no empty folder
                    folder.rmdir()                   # (get-region makes the chosen folder again)
            path = answer if isinstance(answer, str) or not answer else answer[0]
        else:
            path = clean_path(values["target"])
        if not path:
            return None
        path = Path(path).resolve()
        return str(path.with_suffix("") if path.suffix.lower() in (".fasta", ".fa", ".tsv", ".bed") else path)

    def split_page():
        """The Split tab. The project folder is the same field as in the Scan tab."""
        with ui.card().classes("w-full"):
            ui.label(T("split_title")).classes("text-lg font-semibold")
            ui.label(T("split_help")).classes("text-gray-500")
            path_input("project")
            ui.switch(T("split_all")).bind_value(values, "all")
            ui.textarea(T("split_names")).props(f'autogrow hint="{T("split_hint")}"').bind_value(values, "genes") \
                .bind_enabled_from(values, "all", backward=lambda everything: not everything).classes("w-full")
        ui.button(T("split_run"), on_click=start_split).classes("mt-2") \
            .bind_enabled_from(SCAN, "running", backward=lambda running: not running)
        split_result()

    def folder_button(path):
        """'Open folder' for the results; a folder moved or deleted meanwhile is reported."""
        def click():
            if Path(path).is_dir():
                open_folder(path)
            else:
                ui.notify(T("no_folder").format(x=path), type="negative")
        ui.button(T("open_folder"), icon="folder_open", on_click=click).props("outline")

    @ui.refreshable
    def split_result():
        """Under the Split button: that it is working, then the result, which stays on the page."""
        if state["split"] == "working":
            with ui.row().classes(f"w-full items-center p-3 rounded {COLORS['info']}"):
                ui.spinner()
                ui.label(T("splitting")).classes("font-semibold")
        elif state["split"]:
            split_message(*state["split"])

    def split_message(report, folder):
        """The result of the splitting in one box: finished or not, where, and what was missing."""
        n, missing = len(report["written"]), report["not_found"] or report["without"]
        with ui.row().classes(f"w-full items-center p-3 rounded no-wrap {COLORS['good' if n else 'warning']}"):
            ui.icon("check_circle" if n else "warning", size="sm")
            with ui.column().classes("gap-0"):
                ui.label(T("split_done").format(n=n) if n else T("split_none")).classes("font-semibold")
                if n:
                    ui.label(T("saved").format(x=folder)).classes("break-all")
            if n:
                ui.space()
                folder_button(folder)
        if missing:
            with ui.column().classes(f"w-full p-3 rounded gap-0 {COLORS['warning']}"):
                for key, text in (("not_found", "split_missing"), ("without", "split_empty")):
                    if report[key]:
                        ui.label(T(text).format(x=", ".join(report[key])))

    async def start_split():
        """The Split button: check the folder, write the genes, show the result in a window."""
        project = clean_path(values["project"])
        if state.get("splitting"):
            return
        if not project:
            problem = "no_project", {}
        elif not list(Path(project, "parts").glob("part_*.fasta")):
            problem = "no_run_here", {"x": project}
        elif not Path(project, "candidates.tsv").exists():
            problem = "not_joined", {}
        elif not values["all"] and not (values["genes"] or "").strip(" ,;\n\t"):
            problem = "no_names", {}
        else:
            problem = None
        if problem is None:
            state["splitting"], state["split"] = True, "working"
            split_result.refresh()
            try:
                report = await run.io_bound(splitter.split_genes, project, None if values["all"] else values["genes"])
            except OSError as error:
                problem = "file_open", {"x": str(error)}
            except Exception as error:            # shown, not hidden
                problem = "failed", {"x": str(error) or type(error).__name__}
            finally:
                state["splitting"], state["split"] = False, None
        if problem:
            split_result.refresh()
            ui.notify(T(problem[0]).format(**problem[1]), type="negative", timeout=10000, multi_line=True)
            return
        folder = str(Path(project, "genes").resolve())
        state["split"] = (report, folder)
        split_result.refresh()
        await show_split(report, folder)

    async def show_split(report, folder):
        """The window after splitting: the same message, and the table of the genes written."""
        rows = [{"gene": w["folder"].name, "candidates": w["candidates"], "bed": T("yes" if w["bed"] else "no"),
                 "note": T("replaced") if w["replaced"] else ""} for w in report["written"]]
        with ui.dialog() as dialog, ui.card().classes("w-[42rem] max-w-full"):
            split_message(report, folder)
            if rows:
                ui.table(rows=rows, row_key="gene", pagination=10,
                         columns=[{"name": n, "field": n, "label": T("c_" + n), "align": "left"}
                                  for n in ("gene", "candidates", "bed", "note")]) \
                    .classes("w-full").props("dense flat bordered")
            ui.button(T("ok"), on_click=dialog.close)
        await dialog
        dialog.delete()

    def scan_page():
        with ui.row().classes("w-full items-stretch gap-4 no-wrap"):
            with ui.card().classes("grow"):
                ui.label(T("inputs")).classes("text-lg font-semibold")
                path_input("fasta")
                path_input("regions")
                with ui.row().classes("w-full items-end gap-4 no-wrap"):
                    path_input("project")
                    ui.number(T("part_size"), min=1, step=1).bind_value(values, "part_size").classes("w-32")
            with ui.card().classes("w-80 shrink-0"):
                ui.checkbox(T("own_files"), on_change=lambda: maker_panel.refresh()).bind_value(values, "own")
                maker_panel()

        ui.label(T("params")).classes("text-lg font-semibold mt-2")
        with ui.grid(columns=3).classes("w-full gap-6"):
            with ui.column().classes("w-full"):
                ui.select(["*", "+", "-"], label=T("strand"), on_change=lambda: summary.refresh()) \
                    .bind_value(values, "strand").classes("w-full")
                number("min_score", 0, 500)
                number("max_len", 10, 500)
                ui.checkbox(T("overlapping"), on_change=lambda: summary.refresh()) \
                    .bind_value(values, "overlapping")
            with ui.column().classes("w-full"):
                number("run_min_len", 1, 50)
                number("run_max_len", 1, 50)
                number("loop_min_len", 0, 100)
                number("loop_max_len", 0, 200)
            with ui.column().classes("w-full"):
                number("max_bulges", 0, 3)
                number("max_mismatches", 0, 3)
                number("max_defects", 0, 3)
        with ui.expansion(T("fine")).classes("w-full"):
            with ui.grid(columns=2).classes("w-full gap-6"):
                with ui.column().classes("w-full"):
                    for name in ("tetrad_bonus", "mismatch_penalty", "bulge_penalty"):
                        ui.number(name, min=0, max=200, on_change=lambda: summary.refresh()) \
                            .bind_value(values, name).classes("w-full")
                with ui.column().classes("w-full"):
                    for name in ("bulge_len_factor", "bulge_len_exponent",
                                 "loop_mean_factor", "loop_mean_exponent"):
                        ui.number(name, min=0, max=50, step=0.1, on_change=lambda: summary.refresh()) \
                            .bind_value(values, name).classes("w-full")
        summary()
        with ui.row().classes("mt-2"):
            ui.button(T("run"), on_click=start_scan) \
                .bind_enabled_from(SCAN, "running", backward=lambda running: not running)
            ui.button(T("stop"), on_click=stop_scan).props("outline") \
                .bind_enabled_from(SCAN, "running")
        progress()

    @ui.refreshable
    def progress():
        """What the scan is doing: message, progress bar, table of parts, candidates per gene."""
        if SCAN["message"] is None:
            return
        with ui.row().classes(f"w-full items-center p-3 rounded {COLORS[SCAN['level']]}"):
            if SCAN["running"]:
                ui.spinner()
            with ui.column().classes("gap-0"):
                for i, (key, given) in enumerate([SCAN["message"]] + SCAN["notes"]):
                    ui.label(T(key).format(**given)).classes("font-semibold" if i == 0 else "").classes("whitespace-pre-line")
            if SCAN["message"][0] == "finished":
                ui.space()
                folder_button(SCAN["folder"])
        if SCAN["total"]:
            ui.linear_progress(SCAN["done"] / SCAN["total"], show_value=False).classes("w-full")
            ui.label(f"{SCAN['done']} / {SCAN['total']}").classes("text-sm text-gray-500")
        if SCAN["parts"]:
            ui.label(T("parts")).classes("font-semibold")
            names = ["part", "records", "candidates", "no_candidate", "seconds", "status", "note"]
            ui.table(rows=sorted(SCAN["parts"], key=lambda row: int(row["part"])), row_key="part",
                     columns=[{"name": n, "field": n, "label": T("c_" + n), "align": "left"} for n in names]) \
                .classes("w-full").props("dense flat bordered")
        if SCAN["genes"]:
            ui.label(T("genes")).classes("font-semibold")
            ui.table(rows=SCAN["genes"], row_key="gene", pagination=25,
                     columns=[{"name": "gene", "field": "gene", "label": T("c_gene"), "align": "left"},
                              {"name": "candidates", "field": "candidates", "label": T("c_candidates"), "align": "left"}]) \
                .classes("w-full").props("dense flat bordered")

    @ui.refreshable
    def summary():
        changed = changed_params()
        text = ", ".join(f"{k} = {v}" for k, v in changed.items()) or T("none")
        ui.label(T("changed").format(n=text)).classes("w-full p-3 rounded bg-blue-100 text-blue-900")

    def redraw():
        body.refresh()

    with ui.column().classes("w-full max-w-6xl mx-auto p-4 gap-2"):
        body()
    stage = ui.element()                              # stays when the page above is redrawn

    seen = {"changes": SCAN["changes"], "maker": MAKER["changes"], "fasta": values["fasta"]}

    def look():
        """Redraw the progress part only when the scan has something new to show."""
        if seen["changes"] != SCAN["changes"]:
            seen["changes"] = SCAN["changes"]
            progress.refresh()
        if seen["maker"] != MAKER["changes"] or seen["fasta"] != values["fasta"]:
            seen["maker"], seen["fasta"] = MAKER["changes"], values["fasta"]
            maker_panel.refresh()

    ui.timer(0.3, look)


if __name__ in {"__main__", "__mp_main__"}:
    icon = Path(__file__).with_name("pqs.ico")
    app.on_shutdown(regions_maker.cancel)             # no download is left running behind
    ui.run(title="pqsgui", host="127.0.0.1", port=8080,   # this computer only
           reload=False, dark=False,
           favicon=icon if icon.exists() else None,
           native=OWN_WINDOW, window_size=(1100, 640) if OWN_WINDOW else None)
