"""Make the reduced copies of the input files that are too large for GitHub (100 MB per file) or that may only be redistributed in part.

Usage:  python3 make_subsets.py FULL_INPUTS_DIR [OUTPUT_DIR] [--submission SUBMISSION_FILES_DIR]

FULL_INPUTS_DIR is a folder holding the original downloads under the names listed in SOURCES.md (for example inputs/hpa_rna_celline.tsv.zip).
OUTPUT_DIR defaults to the folder of this script (revision_R1/inputs). Every reduced file keeps the name and format that the analysis scripts open,
and contains every row and column that the scripts read, so that the scripts give the same results with the reduced file as with the original.
Lines that are kept are copied byte for byte. The rule applied to each file is given in its docstring below and in SOURCES.md.
"""
import sys, gzip, re, zipfile, hashlib
from pathlib import Path


def _gzip_out(path):
    # mtime=0 so that the compressed file is the same on every run
    return gzip.GzipFile(filename="", mode="wb", compresslevel=9, fileobj=open(path, "wb"), mtime=0)


def hpa_rna_celline(src, dst):
    """HPA v23 RNA cell-line table: keep the columns 'Gene name', 'Cell line' and 'nTPM' (all rows, original order).
    The scripts read only these columns (steps 05, 06b, 15, 18, 19, 29, 30, 32, 36 and 46; step 05 uses nTPM whenever that column is present).
    The zip member keeps its original name (rna_celline.tsv); the member is LZMA-compressed so that the file stays below 95 MB
    (Python's zipfile module reads it directly)."""
    with zipfile.ZipFile(src) as zin:
        info = zin.infolist()[0]
        with zin.open(info) as fin, zipfile.ZipFile(dst, "w", compression=zipfile.ZIP_LZMA) as zout:
            zi = zipfile.ZipInfo(info.filename, date_time=info.date_time); zi.compress_type = zipfile.ZIP_LZMA
            with zout.open(zi, "w", force_zip64=True) as fout:
                head = fin.readline().rstrip(b"\r\n").split(b"\t"); keep = [head.index(c) for c in (b"Gene name", b"Cell line", b"nTPM")]
                fout.write(b"\t".join(head[i] for i in keep) + b"\n")
                for line in fin:
                    f = line.rstrip(b"\r\n").split(b"\t"); fout.write(b"\t".join(f[i] for i in keep) + b"\n")


def gene2pubmed(src, dst):
    """NCBI gene2pubmed: keep the header and the rows with tax_id 9606 (human), all three columns. Step 16 counts PubMed records per human GeneID."""
    with gzip.open(src, "rb") as fin, _gzip_out(dst) as fout:
        fout.write(fin.readline())
        for line in fin:
            if line.split(b"\t", 1)[0] == b"9606": fout.write(line)


def cellosaurus(src, dst):
    """Cellosaurus flat file: keep the header block, and in every record the lines that steps 30 and 46 parse:
    ID, AC, SY, OX, CA and HI lines, the '//' record terminators, DR lines of Cell_Model_Passport, and CC lines starting 'Problematic cell line:'
    or 'Sequence variation:' (the genetic check of step 73).
    All records (all species) are kept, because step 30 also uses the parent-child links between records."""
    TAGS = {b"ID", b"AC", b"SY", b"OX", b"CA", b"HI"}
    with open(src, "rb") as fin, open(dst, "wb") as fout:
        in_header = True
        for line in fin:
            t = line[:2]
            if in_header and t != b"ID": fout.write(line); continue
            in_header = False
            if (t in TAGS or line.startswith(b"//") or (t == b"DR" and line[5:].startswith(b"Cell_Model_Passport; "))
                    or (t == b"CC" and (line[5:].startswith(b"Problematic cell line:") or line[5:].startswith(b"Sequence variation:")))):
                fout.write(line)


_DATE = re.compile(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$")
_ISO = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]-\d+$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]-\d+$")


def peptideatlas(src_dir, dst_dir):
    """PeptideAtlas human build 607: step 48 uses only biosequences named as UniProt isoforms (P12345-2) and their protein identifications.
    biosequence.tsv: header and the rows whose name is a UniProt isoform accession (complete rows; biosequence_id is unique in the file).
    protein_identification.tsv: the four columns read by step 48 (presence_level_id, biosequence_id, n_distinct_peptides, sequence_coverage)
    for the rows whose biosequence_id belongs to one of these isoforms."""
    ids = set()
    with open(src_dir / "biosequence.tsv", "rb") as fin, open(dst_dir / "biosequence.tsv", "wb") as fout:
        fout.write(fin.readline())
        for line in fin:
            F = line.decode("utf-8", errors="replace").rstrip("\n").split("\t")
            if not _ISO.match(F[0]): continue
            fout.write(line)
            k = next((i for i in range(3, min(len(F), 12)) if _DATE.match(F[i])), None)
            if k is not None and len(F) > k + 7: ids.add(F[k + 1])
    with open(src_dir / "protein_identification.tsv", "rb") as fin, open(dst_dir / "protein_identification.tsv", "wb") as fout:
        head = fin.readline().rstrip(b"\r\n").split(b"\t")
        cols = [i for i, c in enumerate(head) if c in (b"biosequence_id", b"presence_level_id", b"n_distinct_peptides", b"sequence_coverage")]
        ib = head.index(b"biosequence_id"); fout.write(b"\t".join(head[i] for i in cols) + b"\n")
        for line in fin:
            f = line.rstrip(b"\r\n").split(b"\t")
            if f[ib].decode() in ids: fout.write(b"\t".join(f[i] for i in cols) + b"\n")


def observed_mw_merged(src, dst):
    """Merged observed-mass table: all rows except those from SWISS-2DPAGE, whose licence does not allow redistribution of modified copies.
    Step 67 uses only the ESBL rows of this table; step 53b also uses the SWISS-2DPAGE rows (see SOURCES.md)."""
    with open(src, "rb") as fin, open(dst, "wb") as fout:
        head = fin.readline(); fout.write(head); js = head.rstrip(b"\r\n").split(b"\t").index(b"source")
        for line in fin:
            if not line.split(b"\t")[js].startswith(b"SWISS"): fout.write(line)


def submitted_files(sub_dir, dst_dir):
    """Additional file 1 of the submitted manuscript (human protein-level atlas), gzip-compressed. Additional file 2 is not copied: it is identical
    to human_wb_atlas/mw_bin_summary.csv in the repository."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    with open(sub_dir / "Additional_file_1.tsv", "rb") as fin, _gzip_out(dst_dir / "Additional_file_1.tsv.gz") as fout:
        fout.write(fin.read())


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


if __name__ == "__main__":
    args = [a for a in sys.argv[1:]]
    sub = None
    if "--submission" in args:
        i = args.index("--submission"); sub = Path(args[i + 1]); del args[i:i + 2]
    if not args: sys.exit(__doc__)
    S = Path(args[0]); O = Path(args[1]) if len(args) > 1 else Path(__file__).resolve().parent
    for d in ("ncbi_gene", "cellosaurus", "peptideatlas", "observed_mw"): (O / d).mkdir(parents=True, exist_ok=True)
    jobs = [(hpa_rna_celline, S / "hpa_rna_celline.tsv.zip", O / "hpa_rna_celline.tsv.zip"),
            (gene2pubmed, S / "ncbi_gene/gene2pubmed.gz", O / "ncbi_gene/gene2pubmed.gz"),
            (cellosaurus, S / "cellosaurus/cellosaurus.txt", O / "cellosaurus/cellosaurus.txt"),
            (peptideatlas, S / "peptideatlas", O / "peptideatlas"),
            (observed_mw_merged, S / "observed_mw/observed_mw_merged.tsv", O / "observed_mw/observed_mw_merged.tsv")]
    for fn, a, b in jobs:
        fn(a, b); print(fn.__name__, "done", flush=True)
    if sub is not None:
        submitted_files(sub, O / "submitted_additional_files"); print("submitted_files done")
    for p in sorted(O.rglob("*")):
        if p.is_file() and p.stat().st_size > 95e6: print("WARNING: larger than 95 MB:", p)
