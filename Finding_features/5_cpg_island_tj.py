#!/usr/bin/env python3
"""
CpG islands with the Takai & Jones (2002) two-stage procedure.

Stage 1  Sliding-window extraction with the lenient Gardiner-Garden & Frommer (GGF) criteria
         (default: 200 bp window, GC >= 50%, Obs/Exp >= 0.60, >= 7 CpGs):
           1. slide a window 1 bp at a time until it passes (seed window)
           2. jump 200 bp while windows keep passing
           3. slide the first failing window back 1 bp at a time toward the 5' end until it passes
           4. test the whole island; if it fails, trim 1 bp from each side until it passes
           5. join islands separated by < 100 bp
           6. re-test the joined island, trimming again if needed
Stage 2  Re-apply the strict criteria (default: length >= 500 bp, GC >= 55%, Obs/Exp >= 0.65)
           7. islands that fail are trimmed 1 bp per side until they pass; dropped if < 500 bp

Outputs: only the islands that pass the final criteria (no failed windows), each with its
genomic location, plus counts of how many windows/islands failed at each step.

  python cpg_islands_tj.py --fasta genome.fa --gff genes.gff3 --out results/ --procs 8
"""
import argparse
import bisect
import gzip
import os
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np

CHUNK = 4_000_000
REASON = {1: "GC", 2: "ObsExp", 3: "min CpG"}

S1 = "1 seed search (1-bp shifts)"
S2 = "2 jump (200-bp steps)"
S3 = "3 slide back toward 5' (1-bp shifts)"
S4 = "4 whole-island check"
S5 = "5 merge (gap < merge-gap)"
S6 = "6 merged-island re-check"
S7 = "7 strict criteria (stage 2)"


# ------------------------------------------------------------------- input
def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def fasta_names(paths):
    names = []
    for path in paths:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            names += [l[1:].split()[0] for l in fh if l.startswith(">")]
    return names


def norm(x):
    """Ignore a leading 'chr' so 'chr1' matches '1'."""
    return x[3:] if x.lower().startswith("chr") else x


# -------------------------------------------------------------- annotation
class Index:
    """Interval index (0-based half-open) with optional labels."""

    def __init__(self, items):
        items = sorted(items, key=lambda x: x[0])
        self.s = [i[0] for i in items]
        self.e = [i[1] for i in items]
        self.l = [i[2] if len(i) > 2 else None for i in items]
        self.maxlen = max((e - s for s, e, *_ in items), default=0)

    def _range(self, s, e):
        return range(bisect.bisect_left(self.s, s - self.maxlen), bisect.bisect_left(self.s, e))

    def query(self, s, e):
        return [self.l[k] for k in self._range(s, e) if self.e[k] > s]

    def overlaps(self, s, e):
        return any(self.e[k] > s for k in self._range(s, e))


def parse_attrs(text):
    return dict(kv.split("=", 1) for kv in text.strip().split(";") if "=" in kv)


def load_annotation(path, cmap, up, down):
    gene, exon, cds_feat = defaultdict(list), defaultdict(list), defaultdict(list)
    prom = defaultdict(list)
    cds_by_parent = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom = norm(cmap.get(f[0], f[0]))
            ftype, s, e, strand = f[2], int(f[3]) - 1, int(f[4]), f[6]
            at = parse_attrs(f[8])
            if ftype in ("gene", "pseudogene", "ncRNA_gene"):
                name = at.get("gene") or at.get("Name") or at.get("ID") or "gene"
                gene[chrom].append((s, e, name))
                if strand == "-":
                    prom[chrom].append((max(0, e - down), e + up, name))
                else:
                    prom[chrom].append((max(0, s - up), s + down, name))
            elif ftype == "exon":
                exon[chrom].append((s, e))
            elif ftype == "CDS":
                cds_feat[chrom].append((s, e))
                cds_by_parent[at.get("Parent", "")].append((chrom, s, e, strand))
    first = defaultdict(list)
    for lst in cds_by_parent.values():
        chrom, s, e, _ = (min(lst, key=lambda x: x[1]) if lst[0][3] == "+" else max(lst, key=lambda x: x[2]))
        first[chrom].append((s, e))
    ann = {}
    for chrom in set(gene) | set(exon) | set(cds_feat):
        ann[chrom] = dict(gene=Index(gene[chrom]), prom=Index(prom[chrom]), exon=Index(exon[chrom]),
                          cds=Index(cds_feat[chrom]), first=Index(first[chrom]))
    return ann


def locate(a, s, e):
    """Return (location, TJ category, overlaps_promoter, overlaps_exon, overlaps_CDS, overlaps_gene_body, genes)."""
    if a is None:
        return "no_annotation", "Unknown", "NA", "NA", "NA", "NA", ""
    prom, body = a["prom"].query(s, e), a["gene"].query(s, e)
    ex, cds, first = a["exon"].overlaps(s, e), a["cds"].overlaps(s, e), a["first"].overlaps(s, e)
    loc = "promoter" if prom else "exon" if ex else "intron" if body else "intergenic"
    tj = "5_region" if first else "Exon" if ex else "Unknown"
    genes = ",".join(sorted(set(prom + body))[:5])
    return loc, tj, int(bool(prom)), int(ex), int(cds), int(bool(body)), genes


# -------------------------------------------------------------- statistics
class Prefix:
    """Prefix sums of C, G, CpG and the length denominator (A/C/G/T only, or full length)."""

    def __init__(self, seq, full_length=False):
        a = np.frombuffer(seq.encode(), dtype=np.uint8)
        c, g = a == ord("C"), a == ord("G")
        acgt = c | g | (a == ord("A")) | (a == ord("T"))
        cg = np.zeros(len(a), dtype=bool)
        cg[:-1] = c[:-1] & g[1:]

        def cs(x):
            out = np.zeros(len(x) + 1, dtype=np.int32)
            np.cumsum(x, dtype=np.int32, out=out[1:])
            return out

        self.C, self.G, self.CG = cs(c), cs(g), cs(cg)
        self.N = np.arange(len(a) + 1, dtype=np.int32) if full_length else cs(acgt)
        self.n = len(a)

    def stats(self, s, e):
        C = int(self.C[e] - self.C[s]); G = int(self.G[e] - self.G[s])
        CG = int(self.CG[e - 1] - self.CG[s]); N = int(self.N[e] - self.N[s])
        gc = (C + G) / N if N else 0.0
        oe = CG * N / (C * G) if C and G else 0.0
        return gc, oe, CG, N

    def region_reason(self, s, e, prm):
        """0 = pass, else 1 GC / 2 ObsExp / 3 min CpG (checked in that order)."""
        gc, oe, cg, _ = self.stats(s, e)
        if not gc >= prm["gc"]:
            return 1
        if not oe >= prm["oe"]:
            return 2
        if cg < prm["min_cpg"]:
            return 3
        return 0

    def window_reasons(self, L, prm, nstart):
        r = np.zeros(nstart, dtype=np.int8)
        for a in range(0, nstart, CHUNK):
            b = min(nstart, a + CHUNK)
            st = np.arange(a, b); e = st + L
            C = (self.C[e] - self.C[st]).astype(np.float64)
            G = (self.G[e] - self.G[st]).astype(np.float64)
            CG = (self.CG[e - 1] - self.CG[st]).astype(np.float64)
            N = (self.N[e] - self.N[st]).astype(np.float64)
            with np.errstate(divide="ignore", invalid="ignore"):
                gc = (C + G) / N
                oe = CG * N / (C * G)
            x = np.zeros(b - a, dtype=np.int8)
            x[~(CG >= prm["min_cpg"])] = 3
            x[~(oe >= prm["oe"])] = 2
            x[~(gc >= prm["gc"])] = 1
            r[a:b] = x
        return r


# --------------------------------------------------------------- algorithm
def addfail(cnt, step, codes):
    bc = np.bincount(codes, minlength=4)
    for k, name in REASON.items():
        if bc[k]:
            cnt[(step, f"windows failed: {name}")] += int(bc[k])


def trim(P, s, e, prm, floor):
    while e - s >= floor and P.region_reason(s, e, prm):
        s += 1
        e -= 1
    return (s, e) if e - s >= floor else None


def recheck(P, items, prm, floor, step, cnt):
    """Test whole islands; trim failures. Counts what happened at `step`."""
    out = []
    for s, e in items:
        cnt[(step, "islands tested")] += 1
        code = P.region_reason(s, e, prm)
        if code == 0:
            cnt[(step, "passed without trimming")] += 1
            out.append((s, e))
            continue
        cnt[(step, f"failed whole region: {REASON[code]} (untrimmed)")] += 1
        t = trim(P, s, e, prm, floor)
        if t:
            cnt[(step, "rescued by trimming")] += 1
            cnt[(step, "bp trimmed")] += (e - s) - (t[1] - t[0])
            out.append(t)
        else:
            cnt[(step, f"dropped: shorter than {floor} bp after trimming")] += 1
    return out


def stage1(P, prm, cnt):
    W, n = prm["window"], P.n
    if n < W:
        return []
    last = n - W
    reason = P.window_reasons(W, prm, last + 1)
    ok = reason == 0
    idx = np.flatnonzero(ok)
    raw, pos = [], 0
    while True:
        k = np.searchsorted(idx, pos)
        if k == len(idx):
            if pos <= last:
                addfail(cnt, S1, reason[pos:last + 1])
            break
        start = int(idx[k])
        if start > pos:
            addfail(cnt, S1, reason[pos:start])
        cnt[(S1, "seed windows found")] += 1
        end = start + W
        while True:
            s2 = end
            if s2 <= last:
                if ok[s2]:
                    cnt[(S2, "windows passed")] += 1
                    end = s2 + W
                    continue
                cnt[(S2, f"windows failed: {REASON[int(reason[s2])]}")] += 1
            else:
                cnt[(S2, "stopped at sequence end")] += 1
            hi, lo = min(s2 - 1, last), s2 - W + 1
            if hi >= lo:
                seg = np.flatnonzero(ok[lo:hi + 1])
                if len(seg):
                    t = lo + int(seg[-1])
                    end = max(end, t + W)
                    addfail(cnt, S3, reason[t + 1:hi + 1])
                    cnt[(S3, "passing window recovered")] += 1
                else:
                    addfail(cnt, S3, reason[lo:hi + 1])
            break
        raw.append((start, end))
        pos = end
    first = recheck(P, raw, prm, W, S4, cnt)
    merged = []
    for s, e in first:
        if merged and s - merged[-1][1] < prm["merge_gap"]:
            merged[-1] = (merged[-1][0], e)
            cnt[(S5, "islands joined")] += 1
        else:
            merged.append((s, e))
    return recheck(P, merged, prm, W, S6, cnt)


def stage2(P, islands, prm, cnt):
    out = []
    for s, e in islands:
        cnt[(S7, "islands tested")] += 1
        if e - s < prm["min_length"]:
            cnt[(S7, f"dropped: shorter than {prm['min_length']} bp")] += 1
            continue
        code = P.region_reason(s, e, prm)
        if code == 0:
            cnt[(S7, "passed without trimming")] += 1
            out.append((s, e))
            continue
        cnt[(S7, f"failed whole region: {REASON[code]} (untrimmed)")] += 1
        t = trim(P, s, e, prm, prm["min_length"])
        if t:
            cnt[(S7, "rescued by trimming")] += 1
            cnt[(S7, "bp trimmed")] += (e - s) - (t[1] - t[0])
            out.append(t)
        else:
            cnt[(S7, f"dropped: shorter than {prm['min_length']} bp after trimming")] += 1
    cnt[(S7, "FINAL islands")] += len(out)
    return out


def process_contig(args):
    name, seq, ann, prm1, prm2, full = args
    P = Prefix(seq, full)
    cnt = Counter()
    final = stage2(P, stage1(P, prm1, cnt), prm2, cnt)
    rows = []
    for s, e in final:
        gc, oe, cg, _ = P.stats(s, e)
        rows.append((name, s, e, e - s, round(100 * gc, 2), round(oe, 3), cg) + locate(ann, s, e))
    return dict(name=name, length=P.n, acgt=int(P.N[P.n]), C=int(P.C[P.n]), G=int(P.G[P.n]),
                CG=int(P.CG[P.n]), rows=rows, cnt=cnt)


# -------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", nargs="+", required=True)
    ap.add_argument("--gff", help="GFF3 (gene, exon, CDS with Parent=) for genomic location")
    ap.add_argument("--chrom-map", help="TSV: annotation_name<TAB>fasta_name")
    ap.add_argument("--out", default="results")
    ap.add_argument("--procs", type=int, default=2, help="parallel processes (~16 bytes/bp of the largest sequence each)")
    ap.add_argument("--window", type=int, default=200)
    ap.add_argument("--scan-gc", type=float, default=50.0, help="stage 1 minimum %%GC (default 50)")
    ap.add_argument("--scan-oe", type=float, default=0.60, help="stage 1 minimum Obs/Exp (default 0.60)")
    ap.add_argument("--gc", type=float, default=55.0, help="final minimum %%GC (default 55)")
    ap.add_argument("--oe", type=float, default=0.65, help="final minimum Obs/Exp (default 0.65)")
    ap.add_argument("--min-length", type=int, default=500, help="final minimum island length (default 500)")
    ap.add_argument("--min-cpg", type=int, default=7, help="minimum CpGs per window/island, 0 disables (default 7)")
    ap.add_argument("--merge-gap", type=int, default=100)
    ap.add_argument("--full-length", action="store_true", help="count Ns in window length (default: A/C/G/T only)")
    ap.add_argument("--promoter-up", type=int, default=2000, help="bp upstream of TSS counted as promoter (default 2000)")
    ap.add_argument("--promoter-down", type=int, default=500, help="bp downstream of TSS counted as promoter (default 500)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    prm1 = dict(window=a.window, gc=a.scan_gc / 100, oe=a.scan_oe, min_cpg=a.min_cpg, merge_gap=a.merge_gap)
    prm2 = dict(gc=a.gc / 100, oe=a.oe, min_cpg=a.min_cpg, min_length=a.min_length)

    ann = {}
    if a.gff:
        cmap = {}
        if a.chrom_map:
            with open(a.chrom_map) as fh:
                cmap = dict(l.rstrip("\n").split("\t")[:2] for l in fh if l.strip())
        ann = load_annotation(a.gff, cmap, a.promoter_up, a.promoter_down)
        fa = {norm(n) for n in fasta_names(a.fasta)}
        shared = fa & set(ann)
        print(f"{len(shared)} of {len(fa)} FASTA sequences have matching GFF annotation")
        if not shared:
            print("WARNING: no sequence names match. FASTA:", sorted(fa)[:3], "GFF:", sorted(ann)[:3],
                  "- use --chrom-map")

    def jobs():
        for f in a.fasta:
            for name, seq in read_fasta(f):
                yield name, seq, ann.get(norm(name)), prm1, prm2, a.full_length

    with Pool(a.procs) as pool:
        results = sorted(pool.imap_unordered(process_contig, jobs()), key=lambda r: r["name"])

    cols = ["contig", "start0", "end", "length", "GC_pct", "ObsExp", "CpG_count",
            "location", "tj_category", "overlaps_promoter", "overlaps_exon", "overlaps_CDS", "overlaps_gene_body", "genes"]
    loc, flags = Counter(), Counter()
    with open(os.path.join(a.out, "cpg_islands.tsv"), "w") as fh, \
            open(os.path.join(a.out, "cpg_islands.bed"), "w") as bed:
        fh.write("\t".join(cols) + "\n")
        i = 0
        for r in results:
            for row in r["rows"]:
                i += 1
                fh.write("\t".join(map(str, row)) + "\n")
                bed.write(f"{row[0]}\t{row[1]}\t{row[2]}\tCGI_{i}\t0\t.\n")
                loc[row[7]] += 1
                if row[9] != "NA":
                    flags["annotated"] += 1
                    flags["promoter"] += row[9]
                    flags["exon"] += row[10]
                    flags["CDS"] += row[11]
                    flags["gene_body (incl. exons and introns)"] += row[12]
                    flags["no gene, exon or promoter overlap (intergenic)"] += int(row[9] + row[10] + row[12] == 0)
    total = sum(loc.values())
    with open(os.path.join(a.out, "feature_overlap_summary.tsv"), "w") as fh:
        fh.write("feature\tislands_overlapping\tpercent_of_all_islands\tpercent_of_annotated_islands\n")
        ann_n = flags["annotated"]
        for k, v in flags.items():
            if k != "annotated":
                fh.write(f"{k}\t{v}\t{100 * v / total:.2f}\t{100 * v / ann_n:.2f}\n")
        fh.write(f"ALL islands (annotated: {ann_n})\t{total}\t100.00\t-\n")
    with open(os.path.join(a.out, "location_summary.tsv"), "w") as fh:
        fh.write("location\tcount\tpercent\n")
        for k, v in loc.most_common():
            fh.write(f"{k}\t{v}\t{100 * v / total:.2f}\n")

    tot = Counter()
    with open(os.path.join(a.out, "step_counts_per_contig.tsv"), "w") as fh:
        fh.write("contig\tstep\tevent\tcount\n")
        for r in results:
            tot.update(r["cnt"])
            for (step, ev), v in sorted(r["cnt"].items(), key=lambda kv: kv[0][0]):
                fh.write(f"{r['name']}\t{step}\t{ev}\t{v}\n")
    steps = sorted(tot.items(), key=lambda kv: kv[0][0])   # stable: keeps event order within a step
    with open(os.path.join(a.out, "step_counts_total.tsv"), "w") as fh:
        fh.write("step\tevent\tcount\n")
        for (step, ev), v in steps:
            fh.write(f"{step}\t{ev}\t{v}\n")

    L = sum(r["length"] for r in results); N = sum(r["acgt"] for r in results)
    C = sum(r["C"] for r in results); G = sum(r["G"] for r in results); CG = sum(r["CG"] for r in results)
    with open(os.path.join(a.out, "summary.tsv"), "w") as fh:
        for k, v in [("genome_length_Mb", L / 1e6), ("acgt_length_Mb", N / 1e6),
                     ("GC_pct_(ACGT_only)", 100 * (C + G) / N), ("ObsExp", CG * N / (C * G)),
                     ("n_islands", total), ("islands_per_Mb_(total_length)", total / (L / 1e6))]:
            fh.write(f"{k}\t{v:.4f}\n")
    print(open(os.path.join(a.out, "summary.tsv")).read())
    print(open(os.path.join(a.out, "location_summary.tsv")).read())
    print(open(os.path.join(a.out, "feature_overlap_summary.tsv")).read())
    last = None
    for (step, ev), v in steps:
        if step != last:
            print(f"\n{step}"); last = step
        print(f"   {ev:55s} {v:>12,}")
    print("\nWrote cpg_islands.tsv/.bed, location_summary.tsv, step_counts_total.tsv, "
          "step_counts_per_contig.tsv, summary.tsv to", a.out)


if __name__ == "__main__":
    main()
