"""Extract ANS-6.4.3 tables from the OCR text of NUREG/CR-5740 (ORNL/RSIC-49/R1).

Input : text from `pdftotext -layout ref/5441669.pdf ref/ans643.txt` (the PDF is
        the OSTI scan, OSTI ID 5441669; not redistributed in this repository).
Output: data/ans643/gp_{exposure,energy_absorption}.csv   (Table 5.1)
        data/ans643/buildup_{exposure,energy_absorption}.csv (Tables 3 and 4)
Pages (1-based in the PDF): Table 3: Fe 61, Pb 68, water 70, air 71, concrete 72;
Table 4: 87, 94, 96, 97, 98; Table 5.1: 113, 120, 122, 123, 124.
The OCR is checked afterwards: the G-P form must reproduce Tables 3/4 within
the maximum deviation printed beside each row (tests/test_ans643.py).
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MATS = {"iron": (61, 87, 113), "lead": (68, 94, 120), "water": (70, 96, 122),
        "air": (71, 97, 123), "concrete": (72, 98, 124)}


def num(tok):
    tok = tok.replace("—", "-").replace("–", "-").replace("E + ", "E+").replace(" ", "")
    tok = tok.replace("O", "0") if re.fullmatch(r"[0-9.EO+-]+", tok) else tok
    return float(tok)


def gp_rows(page_text):
    blocks = re.split(r"G-P Exposure Buildup Factor Coefficients", page_text)
    out = {}
    for q, blk in zip(("energy_absorption", "exposure"), blocks):
        rows = []
        for ln in blk.splitlines():
            parts = ln.split()
            if len(parts) >= 6 and re.fullmatch(r"\d+\.\d+|\d+", parts[0]):
                try:
                    vals = [num(p) for p in parts[:6]]
                    dev = float(parts[6].rstrip("%")) if len(parts) > 6 else float("nan")
                except ValueError:
                    continue
                rows.append(vals + [dev])
        out[q] = rows
    return out


WARN = []


def buildup_table(page_text):
    """Return {energy: {depth: B}} from a Table 3/4 page."""
    res = {}
    energies = None
    for ln in page_text.splitlines():
        s = ln.split()
        if not s:
            continue
        if s[0].startswith("R(mfp)"):
            energies = [float(x) for x in s[1:]]
            continue
        if energies and re.fullmatch(r"\d+\.\d", s[0]) and len(s) == len(energies) + 1:
            d = float(s[0])
            for e, v in zip(energies, s[1:]):
                try:
                    res.setdefault(e, {})[d] = num(v.rstrip("."))
                except ValueError:
                    WARN.append((e, d, v))  # unreadable OCR cell: left out, reported
    return res


# Cells the OCR lost or garbled, read by eye from the page images (pdftoppm, 110-160 dpi).
# key: (table, material, E, depth) -> value
MANUAL = {
    ("Table 3", "concrete", 1.0, 20.0): 57.1, ("Table 3", "concrete", 0.8, 20.0): 75.7,
    ("Table 3", "concrete", 0.6, 20.0): 107.0, ("Table 3", "concrete", 0.5, 20.0): 131.0,
    ("Table 3", "concrete", 0.4, 20.0): 162.0, ("Table 3", "concrete", 0.3, 20.0): 198.0,
    ("Table 3", "concrete", 0.2, 20.0): 201.0, ("Table 3", "concrete", 0.15, 20.0): 153.0,
    ("Table 3", "concrete", 0.1, 20.0): 69.1,
    ("Table 4", "air", 1.0, 30.0): 136.0, ("Table 4", "air", 0.8, 30.0): 210.0,
    ("Table 4", "air", 0.6, 30.0): 379.0, ("Table 4", "air", 0.5, 30.0): 567.0,
    ("Table 4", "air", 0.4, 30.0): 938.0, ("Table 4", "air", 0.3, 30.0): 1820.0,
    ("Table 4", "air", 0.2, 30.0): 4150.0, ("Table 4", "air", 0.15, 30.0): 6210.0,
    ("Table 4", "air", 0.1, 30.0): 6430.0,
    ("Table 3", "lead", 3.0, 20.0): 12.9, ("Table 3", "lead", 3.0, 25.0): 17.5,
    ("Table 4", "lead", 6.0, 25.0): 42.6,
}
# Still unreadable on the scan, left out: Table 4 lead (5 MeV, 30 mfp) and (0.089 MeV, 10 mfp).


def main(txt):
    pages = open(txt, encoding="utf-8", errors="replace").read().split("\f")
    hdr = ("# ANSI/ANS-6.4.3-1991 data as published in D.K. Trubey, NUREG/CR-5740 (ORNL/RSIC-49/R1), 1991,\n"
           "# OSTI ID 5441669. Extracted from the OCR text by scripts/extract_ans643.py.\n")
    for q in ("exposure", "energy_absorption"):
        with open(os.path.join(ROOT, "data", "ans643", f"gp_{q}.csv"), "w", encoding="utf-8") as fh:
            fh.write(hdr + "# Table 5.1, G-P coefficients; max_dev in % as printed.\n")
            fh.write("material,E_MeV,b,c,a,Xk,d,max_dev_pct\n")
            for m, (_, _, p) in MATS.items():
                # the air page has only the energy-absorption table (for air the two coincide)
                for r in gp_rows(pages[p - 1]).get(q, []):
                    fh.write(m + "," + ",".join(f"{v:g}" for v in r) + "\n")
    for q, idx, tab in (("exposure", 0, "Table 3"), ("energy_absorption", 1, "Table 4")):
        with open(os.path.join(ROOT, "data", "ans643", f"buildup_{q}.csv"), "w", encoding="utf-8") as fh:
            fh.write(hdr + f"# {tab}, point isotropic buildup factors, infinite medium.\n")
            fh.write("material,E_MeV,depth_mfp,B\n")
            for m, pg in MATS.items():
                WARN.clear()
                t = buildup_table(pages[pg[idx] - 1])
                for (tb, mm, e, d), v in MANUAL.items():
                    if tb == tab and mm == m:
                        t.setdefault(e, {})[d] = v
                for w in WARN:
                    if (tab, m, w[0], w[1]) not in MANUAL:
                        print(f"{tab} {m}: unreadable cell E={w[0]} x={w[1]}: {w[2]!r} (left out)")
                if not t:
                    print(f"warning: no {tab} rows parsed for {m}")
                for e in sorted(t):
                    for d in sorted(t[e]):
                        fh.write(f"{m},{e:g},{d:g},{t[e][d]:g}\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "ref", "ans643.txt"))
