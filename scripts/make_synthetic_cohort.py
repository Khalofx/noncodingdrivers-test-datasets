#!/usr/bin/env python3
"""Synthetic SNV cohort with planted non-coding drivers, written as a MAF.

Background: random SNVs across chr1-22/X with a fixed substitution spectrum.
Planted: six regulatory elements with known burden, position choice and spectrum.
Everything is reproducible from --seed. The truth file is the answer key.

--catalogue-style regulatory_build (default) is the SYNTH-NC v1 generator, unchanged: elements are
single catalogue rows of the Regulatory Build catalogue. --catalogue-style pcawg_style (SYNTH-NC v2)
reads the PCAWG-style catalogue: an element is all rows sharing an id; E1 is the TERT promoter core
(promCore__TERT__*); E2-E6 are enhancers on chr1-22 of 600-1600 bp in total that overlap no other
catalogue element; planted positions are drawn inside the element's fragments, and the background is
kept 50 kb away from each element's span.

--indels (with --catalogue-style pcawg_style; SYNTH-NC v3) adds insertions and deletions to the v2
cohort without changing any v2 row: the SNVs come from the v2 random stream, the indels from a second
generator (random.Random(seed + 1)).
  * Background: per donor round(0.05 x its background SNVs) indels at uniform positions on chr1-22/X,
    not within 50 kb of a planted element. Type and length class are drawn with INDEL_CLASSES (the
    shares of the indels of 20 bases or less in Liver-HCC-public), the length uniformly in the class. A
    deletion removes the reference bases; an insertion duplicates the bases after its anchor.
  * E7, an indel-only driver: the next eligible enhancer of the v2 pool that holds no background SNV;
    12 donors, one indel each (8 deletions of 1-5 bases, 4 insertions of 1-3 bases) at top-CADD
    positions, inside the element's fragments.
Every indel is written left-aligned, in MAF notation (DEL: Start..End = deleted bases, Allele2 '-';
INS: Start = base before, End = Start + 1, Reference_Allele '-').
"""
import argparse
import bisect
import csv
import gzip
import json
import random

import pysam

COMP = str.maketrans("ACGT", "TGCA")
# Pyrimidine-context spectrum: C>T dominant, T>C next, as in many cancer genomes.
C_ALTS = [("A", 0.25), ("G", 0.15), ("T", 0.60)]
T_ALTS = [("A", 0.30), ("C", 0.45), ("G", 0.25)]
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
TERT_HOTSPOTS = [(1295113, "G", "A"), (1295135, "G", "A")]  # C228T, C250T on the minus strand
# (type, shortest, longest, share): indels of 20 bases or less in Liver-HCC-public (60,900 / 16,169 / 13,329 deletions and
# 46,208 / 4,245 / 1,712 insertions of 1, 2-5 and 6-20 bases; 142,563 in all)
INDEL_CLASSES = [("DEL", 1, 1, 0.427), ("DEL", 2, 5, 0.113), ("DEL", 6, 20, 0.093),
                 ("INS", 1, 1, 0.324), ("INS", 2, 5, 0.030), ("INS", 6, 20, 0.012)]   # pick() gives the rounding remainder (0.001) to the last class
INDEL_FRACTION = 0.05   # background indels per background SNV (Liver-HCC-public: 148,488 / 2,934,595 = 0.0506)


def pick(rng, weighted):
    r, acc = rng.random(), 0.0
    for value, w in weighted:
        acc += w
        if r < acc:
            return value
    return weighted[-1][0]


def mutate(rng, ref):
    ref = ref.upper()
    if ref in "CT":
        return pick(rng, C_ALTS if ref == "C" else T_ALTS)
    # purine: draw in pyrimidine context, then complement
    alt = pick(rng, C_ALTS if ref == "G" else T_ALTS)
    return alt.translate(COMP)


def load_elements(path):
    out = []
    with open(path) as fh:
        for line in fh:
            c, s, e, name = line.rstrip("\n").split("\t")[:4]
            out.append((c, int(s), int(e), name))
    return out


def cadd_best(tbx, chrom, start, end, ref_of):
    """All (pos, alt, phred) within [start, end), 1-based pos."""
    rows = []
    for r in tbx.fetch(chrom.removeprefix("chr"), start, end):
        f = r.split("\t")
        pos, ref, alt, phred = int(f[1]), f[2], f[3], float(f[5])
        if ref_of(pos) == ref:
            rows.append((pos, alt, phred))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--elements", required=True)
    ap.add_argument("--cadd", required=True)
    ap.add_argument("--out-maf", required=True)
    ap.add_argument("--out-truth", required=True)
    ap.add_argument("--donors", type=int, default=60)
    ap.add_argument("--seed", type=int, default=20260923)
    ap.add_argument("--catalogue-style", choices=["regulatory_build", "pcawg_style"], default="regulatory_build")
    ap.add_argument("--indels", action="store_true", help="SYNTH-NC v3: background indels and the indel-only driver E7 (pcawg_style only)")
    a = ap.parse_args()
    if a.indels and a.catalogue_style != "pcawg_style":
        ap.error("--indels needs --catalogue-style pcawg_style")
    if a.catalogue_style == "pcawg_style":
        return main_pcawg_style(a)

    rng = random.Random(a.seed)
    fa = pysam.FastaFile(a.fasta)
    tbx = pysam.TabixFile(a.cadd)
    base = lambda c, p: fa.fetch(c, p - 1, p).upper()
    donors = [f"SYN{i:03d}" for i in range(1, a.donors + 1)]
    muts = []  # (donor, chrom, pos, ref, alt, source)
    used = set()

    def add(d, c, p, ref, alt, src):
        if (d, c, p) in used:
            return False
        used.add((d, c, p))
        muts.append((d, c, p, ref, alt, src))
        return True

    # ---- planted elements -------------------------------------------------
    elements = load_elements(a.elements)
    tert = [e for e in elements if e[0] == "chr5" and e[1] < 1295113 <= e[2] and e[3].startswith("promoter")]
    assert tert, "No promoter element covers the TERT hotspot"
    chosen = {"E1": tert[0]}
    pool = [e for e in elements if e[3].startswith("enhancer_") and e[0] in CHROMS[:22] and 600 <= e[2] - e[1] <= 1600]
    rng.shuffle(pool)
    taken = [tert[0]]

    def far(e):
        return all(e[0] != t[0] or abs(e[1] - t[1]) > 5_000_000 for t in taken)

    def at_frac(e):
        s = fa.fetch(e[0], e[1], e[2]).upper()
        return (s.count("A") + s.count("T")) / max(1, len(s) - s.count("N")), s.count("N")

    for key in ["E2", "E3", "E4", "E5", "E6"]:
        for e in pool:
            if not far(e):
                continue
            atf, n = at_frac(e)
            if n:
                continue
            if key == "E6" and not atf <= 0.42:
                continue
            chosen[key] = e
            taken.append(e)
            break

    truth = []
    order = donors[:]
    rng.shuffle(order)
    # E1: TERT hotspots in 18 donors (12 at C228T, 6 at C250T)
    for i, d in enumerate(order[:18]):
        p, ref, alt = TERT_HOTSPOTS[0 if i < 12 else 1]
        assert base("chr5", p) == ref, "TERT reference base mismatch"
        add(d, "chr5", p, ref, alt, "E1")
    plan = {"E2": (14, "high_cadd"), "E3": (10, "random"), "E4": (4, "high_cadd"),
            "E5": (3, "random"), "E6": (12, "at_only")}
    for key, (n, mode) in plan.items():
        c, s, e, name = chosen[key]
        ds = rng.sample(donors, n)
        if mode == "high_cadd":
            cands = sorted(cadd_best(tbx, c, s, e, lambda p: base(c, p)), key=lambda x: -x[2])
            top = cands[: max(n * 3, 30)]
            picks = rng.sample(top, n)
        else:
            positions = [p for p in range(s + 1, e + 1) if base(c, p) in ("AT" if mode == "at_only" else "ACGT")]
            picks = [(p, None, None) for p in rng.sample(positions, n)]
        for d, (p, alt, _) in zip(ds, picks):
            ref = base(c, p)
            add(d, c, p, ref, alt or mutate(rng, ref), key)
    for key, (c, s, e, name) in chosen.items():
        rows = [m for m in muts if m[5] == key]
        atf, _ = at_frac((c, s, e, name))
        phred = {(p, alt): ph for p, alt, ph in cadd_best(tbx, c, s, e, lambda p: base(c, p))}
        truth.append({
            "planted_id": key, "element_id": name, "chrom": c, "start0": s, "end": e,
            "length_bp": e - s, "donors_mutated": len({m[0] for m in rows}), "mutations": len(rows),
            "element_at_fraction": round(atf, 3),
            "mutation_at_fraction": round(sum(m[3] in "AT" for m in rows) / len(rows), 3),
            "median_cadd_phred": sorted(phred.get((m[2], m[4]), float("nan")) for m in rows)[len(rows) // 2],
            "design": {"E1": "TERT promoter hotspots C228T (12 donors) + C250T (6 donors)",
                       "E2": "14 donors, positions drawn from the top-CADD SNVs in the element",
                       "E3": "10 donors, random positions and spectrum-drawn alleles",
                       "E4": "4 donors, top-CADD SNVs (impact without much burden)",
                       "E5": "3 donors, random positions (at or below detection limit)",
                       "E6": "12 donors, A/T reference bases only in a GC-rich element (spectrum decoy)"}[key],
        })

    # ---- background --------------------------------------------------------
    lens = [fa.get_reference_length(c) for c in CHROMS]
    cum = [0]
    for L in lens:
        cum.append(cum[-1] + L)
    planted_spans = [(t["chrom"], t["start0"] - 50_000, t["end"] + 50_000) for t in truth]
    per_donor = {d: max(1500, int(rng.lognormvariate(8.25, 0.35))) for d in donors}
    for d in donors:
        k = 0
        while k < per_donor[d]:
            g = rng.randrange(cum[-1])
            i = bisect.bisect_right(cum, g) - 1
            c, p = CHROMS[i], g - cum[i] + 1
            if any(c == pc and ps <= p <= pe for pc, ps, pe in planted_spans):
                continue  # keep planted windows clean so the truth is exact
            ref = base(c, p)
            if ref not in "ACGT":
                continue
            if add(d, c, p, ref, mutate(rng, ref), "background"):
                k += 1

    muts.sort(key=lambda m: (CHROMS.index(m[1]), m[2], m[0]))
    with gzip.open(a.out_maf, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Variant_Classification",
                    "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
                    "Tumor_Sample_Barcode", "Project_Code"])
        for d, c, p, ref, alt, _ in muts:
            w.writerow(["Unknown", c, p, p, "IGR", "SNP", ref, ref, alt, d, "SYNTH-NC"])
    json.dump({"seed": a.seed, "donors": a.donors, "total_mutations": len(muts),
               "background_mutations": sum(m[5] == "background" for m in muts),
               "background_per_donor_range": [min(per_donor.values()), max(per_donor.values())],
               "planted": truth}, open(a.out_truth, "w"), indent=2)
    print(json.dumps({"total": len(muts), "planted": {t["planted_id"]: (t["element_id"], t["mutations"]) for t in truth}}, indent=1))


def load_grouped(path):
    """PCAWG-style catalogue: id -> sorted fragments [(chrom, start0, end)]; also per-chromosome sorted rows."""
    groups, rows = {}, {}
    with open(path) as fh:
        for line in fh:
            c, s, e, name = line.rstrip("\n").split("\t")[:4]
            s, e = int(s), int(e)
            groups.setdefault(name, []).append((c, s, e))
            rows.setdefault(c, []).append((s, e, name))
    for v in groups.values():
        v.sort()
    for v in rows.values():
        v.sort()
    return groups, rows


def overlaps_other(rows, frags, name):
    """True if any fragment of `name` overlaps a row of another element (rows sorted by start)."""
    for c, s, e in frags:
        lst = rows.get(c, [])
        i = bisect.bisect_left(lst, (s - 1_000_000, 0, ""))
        while i < len(lst) and lst[i][0] < e:
            rs, re_, rn = lst[i]
            if rn != name and rs < e and s < re_:
                return True
            i += 1
    return False


def main_pcawg_style(a):
    rng = random.Random(a.seed)
    fa = pysam.FastaFile(a.fasta)
    tbx = pysam.TabixFile(a.cadd)
    base = lambda c, p: fa.fetch(c, p - 1, p).upper()
    donors = [f"SYN{i:03d}" for i in range(1, a.donors + 1)]
    muts = []
    used = set()

    def add(d, c, p, ref, alt, src):
        if (d, c, p) in used:
            return False
        used.add((d, c, p))
        muts.append((d, c, p, ref, alt, src))
        return True

    groups, rows = load_grouped(a.elements)
    tert = sorted(n for n, fr in groups.items() if n.startswith("promCore__TERT__")
                  and any(c == "chr5" and s < 1295113 <= e and s < 1295135 <= e for c, s, e in fr))
    assert tert, "No promCore__TERT element covers both TERT hotspots"
    chosen = {"E1": tert[0]}
    pool = []
    for n in sorted(groups):
        fr = groups[n]
        if not n.startswith("enhancer_") or len({f[0] for f in fr}) != 1 or fr[0][0] not in CHROMS[:22]:
            continue
        if not 600 <= sum(e - s for _, s, e in fr) <= 1600:
            continue
        pool.append(n)
    rng.shuffle(pool)
    span = lambda n: (groups[n][0][0], min(s for _, s, _ in groups[n]), max(e for _, _, e in groups[n]))
    taken = [span(tert[0])]

    def far(n):
        c, s, _ = span(n)
        return all(c != t[0] or abs(s - t[1]) > 5_000_000 for t in taken)

    def seq(n):
        return "".join(fa.fetch(c, s, e).upper() for c, s, e in groups[n])

    def at_frac(n):
        s = seq(n)
        return (s.count("A") + s.count("T")) / max(1, len(s) - s.count("N")), s.count("N")

    for key in ["E2", "E3", "E4", "E5", "E6"]:
        for n in pool:
            if not far(n) or overlaps_other(rows, groups[n], n):
                continue
            atf, nn = at_frac(n)
            if nn:
                continue
            if key == "E6" and not atf <= 0.42:
                continue
            chosen[key] = n
            taken.append(span(n))
            break

    def cadd_all(n):
        out = []
        for c, s, e in groups[n]:
            out += cadd_best(tbx, c, s, e, lambda p, c=c: base(c, p))
        return out

    truth = []
    order = donors[:]
    rng.shuffle(order)
    for i, d in enumerate(order[:18]):
        p, ref, alt = TERT_HOTSPOTS[0 if i < 12 else 1]
        assert base("chr5", p) == ref, "TERT reference base mismatch"
        add(d, "chr5", p, ref, alt, "E1")
    plan = {"E2": (14, "high_cadd"), "E3": (10, "random"), "E4": (4, "high_cadd"),
            "E5": (3, "random"), "E6": (12, "at_only")}
    for key, (k, mode) in plan.items():
        n = chosen[key]
        c = groups[n][0][0]
        ds = rng.sample(donors, k)
        if mode == "high_cadd":
            cands = sorted(cadd_all(n), key=lambda x: -x[2])
            top = cands[: max(k * 3, 30)]
            picks = rng.sample(top, k)
        else:
            positions = [p for _, s, e in groups[n] for p in range(s + 1, e + 1)
                         if base(c, p) in ("AT" if mode == "at_only" else "ACGT")]
            picks = [(p, None, None) for p in rng.sample(positions, k)]
        for d, (p, alt, _) in zip(ds, picks):
            ref = base(c, p)
            add(d, c, p, ref, alt or mutate(rng, ref), key)
    designs = {"E1": "TERT promoter hotspots C228T (12 donors) + C250T (6 donors)",
               "E2": "14 donors, positions drawn from the top-CADD SNVs in the element",
               "E3": "10 donors, random positions and spectrum-drawn alleles",
               "E4": "4 donors, top-CADD SNVs (impact without much burden)",
               "E5": "3 donors, random positions (at or below detection limit)",
               "E6": "12 donors, A/T reference bases only in a GC-rich element (spectrum decoy)"}
    for key, n in chosen.items():
        rows_k = [m for m in muts if m[5] == key]
        c, s0, e0 = span(n)
        atf, _ = at_frac(n)
        phred = {(p, alt): ph for p, alt, ph in cadd_all(n)}
        truth.append({
            "planted_id": key, "element_id": n, "chrom": c, "start0": s0, "end": e0,
            "length_bp": sum(e - s for _, s, e in groups[n]), "fragments": [[s, e] for _, s, e in groups[n]],
            "donors_mutated": len({m[0] for m in rows_k}), "mutations": len(rows_k),
            "element_at_fraction": round(atf, 3),
            "mutation_at_fraction": round(sum(m[3] in "AT" for m in rows_k) / len(rows_k), 3),
            "median_cadd_phred": sorted(phred.get((m[2], m[4]), float("nan")) for m in rows_k)[len(rows_k) // 2],
            "design": designs[key],
        })

    lens = [fa.get_reference_length(c) for c in CHROMS]
    cum = [0]
    for L in lens:
        cum.append(cum[-1] + L)
    planted_spans = [(t["chrom"], t["start0"] - 50_000, t["end"] + 50_000) for t in truth]
    per_donor = {d: max(1500, int(rng.lognormvariate(8.25, 0.35))) for d in donors}
    for d in donors:
        k = 0
        while k < per_donor[d]:
            g = rng.randrange(cum[-1])
            i = bisect.bisect_right(cum, g) - 1
            c, p = CHROMS[i], g - cum[i] + 1
            if any(c == pc and ps <= p <= pe for pc, ps, pe in planted_spans):
                continue
            ref = base(c, p)
            if ref not in "ACGT":
                continue
            if add(d, c, p, ref, mutate(rng, ref), "background"):
                k += 1

    # ---- SYNTH-NC v3: indels (second random stream; nothing above is changed by it) -----------------
    indels = []   # (donor, chrom, start, end, vtype, ref, alt, source)
    if a.indels:
        irng = random.Random(a.seed + 1)
        acgt = set("ACGT")

        def left_del(c, p, n):
            """Left-aligned 1-based start of the deletion of n bases at p, or None next to a non-ACGT base."""
            while True:
                s_ = fa.fetch(c, p - 2, p - 1 + n).upper()      # base before + deleted bases
                if len(s_) != n + 1 or set(s_) - acgt:
                    return None
                if s_[0] != s_[-1]:
                    return p
                p -= 1

        def left_ins(c, p, motif):
            """Left-aligned (anchor, motif) of the insertion of motif after base p, or None next to a non-ACGT base."""
            while True:
                b = base(c, p)
                if b not in acgt:
                    return None
                if motif[-1] != b:
                    return p, motif
                p, motif = p - 1, b + motif[:-1]

        def copies(c, start0, unit):
            k = 0
            while k < 8 and fa.fetch(c, start0 + k * len(unit), start0 + (k + 1) * len(unit)).upper() == unit:
                k += 1
            return k

        def make(c, p, vtype, n):
            """Left-aligned indel (start, end, ref, alt) of n bases drawn at p: a deletion starting at p, or a duplication after anchor p."""
            if vtype == "DEL":
                q = left_del(c, p, n)
                if q is None or base(c, q + n) not in acgt:
                    return None
                return q, q + n - 1, fa.fetch(c, q - 1, q - 1 + n).upper(), "-"
            motif = fa.fetch(c, p, p + n).upper()                # the n bases after the anchor
            if len(motif) != n or set(motif) - acgt:
                return None
            got = left_ins(c, p, motif)
            if got is None:
                return None
            return got[0], got[0] + 1, "-", got[1]

        iused = set()

        def add_indel(d, c, rec, vtype, src):
            if rec is None or (d, c, rec[0], vtype) in iused:
                return False
            iused.add((d, c, rec[0], vtype))
            indels.append((d, c, rec[0], rec[1], vtype, rec[2], rec[3], src))
            return True

        # E7: the next eligible enhancer of the v2 pool that holds no SNV of the cohort
        snv_pos = {}
        for _, c, p, _, _, _ in muts:
            snv_pos.setdefault(c, []).append(p)
        for v in snv_pos.values():
            v.sort()

        def has_snv(n):
            for c, s0, e0 in groups[n]:
                lst = snv_pos.get(c, [])
                i = bisect.bisect_right(lst, s0)
                if i < len(lst) and lst[i] <= e0:
                    return True
            return False

        e7 = None
        for n in pool:
            if n in chosen.values() or not far(n) or overlaps_other(rows, groups[n], n) or at_frac(n)[1] or has_snv(n):
                continue
            e7 = n
            break
        assert e7, "No eligible element for E7"
        c7 = groups[e7][0][0]
        inside = lambda p: any(s0 < p <= e0 for _, s0, e0 in groups[e7])
        top, seen_pos = [], set()
        for p, _, _ in sorted(cadd_all(e7), key=lambda x: (-x[2], x[0], x[1])):
            if p not in seen_pos:
                seen_pos.add(p)
                top.append(p)
            if len(top) == 60:
                break
        irng.shuffle(top)
        ds7 = irng.sample(donors, 12)
        placed = 0
        for p in top:
            if placed == 12:
                break
            vtype = "DEL" if placed < 8 else "INS"
            n = irng.randint(1, 5) if vtype == "DEL" else irng.randint(1, 3)
            rec = make(c7, p, vtype, n)
            if rec is None:
                continue
            unit = rec[2] if vtype == "DEL" else rec[3]
            run = copies(c7, rec[0] - 1 if vtype == "DEL" else rec[0], unit)
            ok = all(inside(x) for x in range(rec[0], rec[1] + 1)) if vtype == "DEL" else inside(rec[0])
            if not ok or run >= 7:
                continue
            if add_indel(ds7[placed], c7, rec, vtype, "E7"):
                placed += 1
        assert placed == 12, "E7: fewer than 12 indels could be placed"
        rows7 = [m for m in indels if m[7] == "E7"]
        s7 = span(e7)
        truth.append({
            "planted_id": "E7", "element_id": e7, "chrom": c7, "start0": s7[1], "end": s7[2],
            "length_bp": sum(e0 - s0 for _, s0, e0 in groups[e7]), "fragments": [[s0, e0] for _, s0, e0 in groups[e7]],
            "donors_mutated": len({m[0] for m in rows7}), "mutations": len(rows7),
            "element_at_fraction": round(at_frac(e7)[0], 3), "mutation_at_fraction": None, "median_cadd_phred": None,
            "mutation_types": {"DEL": sum(m[4] == "DEL" for m in rows7), "INS": sum(m[4] == "INS" for m in rows7)},
            "design": "12 donors, indels only: 8 deletions of 1-5 bases and 4 insertions of 1-3 bases at top-CADD positions",
        })
        planted_spans.append((c7, s7[1] - 50_000, s7[2] + 50_000))

        # background indels
        n_bg = {d: 0 for d in donors}
        for m in muts:
            if m[5] == "background":
                n_bg[m[0]] += 1
        classes = [((t, lo_, hi_), w_) for t, lo_, hi_, w_ in INDEL_CLASSES]
        for d in donors:
            k, want = 0, round(INDEL_FRACTION * n_bg[d])
            while k < want:
                vtype, lo_, hi_ = pick(irng, classes)
                n = irng.randint(lo_, hi_)
                g = irng.randrange(cum[-1])
                i = bisect.bisect_right(cum, g) - 1
                c, p = CHROMS[i], g - cum[i] + 1
                if p < 50 or p > lens[i] - 50:
                    continue
                rec = make(c, p, vtype, n)
                if rec is None or any(c == pc and ps <= rec[0] <= pe for pc, ps, pe in planted_spans):
                    continue
                if add_indel(d, c, rec, vtype, "background"):
                    k += 1

    muts.sort(key=lambda m: (CHROMS.index(m[1]), m[2], m[0]))
    out_rows = [(CHROMS.index(c), p, d, 0, ["Unknown", c, p, p, "IGR", "SNP", ref, ref, alt, d, "SYNTH-NC"]) for d, c, p, ref, alt, _ in muts]
    out_rows += [(CHROMS.index(c), p, d, 1, ["Unknown", c, p, e, "IGR", vt, ref, ref, alt, d, "SYNTH-NC"]) for d, c, p, e, vt, ref, alt, _ in indels]
    out_rows.sort(key=lambda r: r[:4])      # stable; without --indels this is the v2 order
    with gzip.open(a.out_maf, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["Hugo_Symbol", "Chromosome", "Start_Position", "End_Position", "Variant_Classification",
                    "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2",
                    "Tumor_Sample_Barcode", "Project_Code"])
        for r in out_rows:
            w.writerow(r[4])
    key = {"version": 2, "catalogue_style": "pcawg_style", "seed": a.seed, "donors": a.donors,
           "total_mutations": len(muts),
           "background_mutations": sum(m[5] == "background" for m in muts),
           "background_per_donor_range": [min(per_donor.values()), max(per_donor.values())],
           "planted": truth}
    if a.indels:
        key.update({"version": 3, "total_mutations": len(muts) + len(indels),
                    "indels": {"seed": a.seed + 1, "total": len(indels),
                               "background": sum(m[7] == "background" for m in indels),
                               "background_per_snv": INDEL_FRACTION,
                               "classes": [{"type": t, "min_bases": lo_, "max_bases": hi_, "share": w_} for t, lo_, hi_, w_ in INDEL_CLASSES]}})
    json.dump(key, open(a.out_truth, "w"), indent=2)
    print(json.dumps({"total": len(muts) + len(indels), "planted": {t["planted_id"]: (t["element_id"], t["mutations"]) for t in truth}}, indent=1))


if __name__ == "__main__":
    main()
