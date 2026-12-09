"""Parse SWISS-2DPAGE flat file -> per (accession, master gel, spot) apparent Mw rows.
Usage: python -I parse_swiss2dpage.py <ch2d.dat> <out_spots.tsv>
"""
import re
import sys

dat, out = sys.argv[1], sys.argv[2]
SPOT_RE = re.compile(r"(?:SPOT|BAND)\s+([\w-]+)=(?:([\d.]+)/)?(\d+)")

rows = []
entry = None


def flush(e):
    if not e:
        return
    for master, spots_txt, kind in e["spots"]:
        for spot, pi, mw in SPOT_RE.findall(spots_txt):
            rows.append((e["ac"], e["gene"], e["taxid"], e["species"], master, kind,
                         spot, pi, int(mw)))


cur_master = None
buf_kind = None
buf = ""
with open(dat, encoding="latin-1") as fh:
    for line in fh:
        tag = line[:2]
        body = line[5:].rstrip("\n")
        if tag == "ID":
            entry = {"ac": None, "gene": "", "taxid": "", "species": "", "spots": []}
        elif entry is None:
            continue
        elif tag == "AC" and entry["ac"] is None:
            entry["ac"] = body.split(";")[0].strip()
        elif tag == "GN" and not entry["gene"]:
            m = re.search(r"Name=([^;{]+)", body)
            if m:
                entry["gene"] = m.group(1).strip()
        elif tag == "OS" and not entry["species"]:
            entry["species"] = body.strip().rstrip(".")
        elif tag == "OX":
            m = re.search(r"NCBI_TaxID=(\d+)", body)
            if m:
                entry["taxid"] = m.group(1)
        elif tag in ("2D", "1D"):
            m = re.match(r"-!- MASTER: ([^;]+);", body.strip())
            if m:
                cur_master = m.group(1)
                continue
            m = re.match(r"-!-\s+(PI/MW|MW):\s*(.*)", body.strip())
            if m:
                if buf_kind:
                    entry["spots"].append((cur_master, buf, buf_kind))
                buf_kind = "2D" if m.group(1) == "PI/MW" else "1D"
                buf = m.group(2)
                continue
            if body.startswith("      ") and buf_kind:
                buf += " " + body.strip()
                continue
            if buf_kind:
                entry["spots"].append((cur_master, buf, buf_kind))
                buf_kind, buf = None, ""
        elif tag == "//":
            if buf_kind:
                entry["spots"].append((cur_master, buf, buf_kind))
                buf_kind, buf = None, ""
            flush(entry)
            entry = None
        else:
            if buf_kind:
                entry["spots"].append((cur_master, buf, buf_kind))
                buf_kind, buf = None, ""

with open(out, "w") as fo:
    fo.write("accession\tgene\ttaxid\tspecies\tmaster\tgel_type\tspot\tpI\tapparent_mw_da\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
print(len(rows), "spot rows;", len({r[0] for r in rows}), "accessions")
