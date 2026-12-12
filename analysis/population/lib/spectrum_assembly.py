"""Assembly adjudication of CxSV calls from contig-to-reference alignments.

Model. Each haplotype assembly is aligned to hs1 (T2T-CHM13v2); a contig
that carries a rearrangement is split into several alignment records
(primary + supplementary, linked by the SA tag) and long indels appear in
the CIGAR. We cut every alignment into *blocks* at CIGAR D/I/N of at least
``min_indel_bp`` and order a contig's blocks along the contig (forward
contig coordinates). Two consecutive blocks A -> B define an *adjacency*:

    exit(A)  = A.ref_end   if A is on + else A.ref_start
    entry(B) = B.ref_start if B is on + else B.ref_end
    gap      = B.q_start - A.q_end   (< 0: overlap / microhomology,
                                      > 0: unaligned inserted sequence)

A called junction (chrom1, pos1, chrom2, pos2) is *matched* when an
adjacency joins the two positions within ``tol`` bp (either order; for
junctions shorter than 2 x tol the adjacency's reference jump must also be
within the ins_len_ratio of the junction length), which
covers deletions (CIGAR D), inversions (strand flips), duplications
(backward jumps) and translocations alike. Representation-aware addition
(as lib/sites.TruthIndex): a DUP/INS junction is also matched by a contig
insertion (adjacency with |exit - entry| <= tol and gap = inserted length)
within tol of either end and of comparable length (ratio >= ins_len_ratio).

A breakend p is *collinearly spanned* on a haplotype when one block covers
[p - flank, p + flank] (no breakpoint and no indel >= min_indel_bp there).

Call status (per haplotype first, then per call):
  SUPPORTED     some haplotype matches >= support_fraction of core junctions
  CONTRADICTED  not supported, and every expected haplotype (2; 1 for male
                chrX/chrY calls) spans every core breakend collinearly with
                zero matched junctions
  UNRESOLVED    otherwise (sub-status: no_span | one_haplotype_only | partial)

Local realignment. Published contig alignments sometimes leave the
rearranged segment unaligned (e.g. an inversion between inverted repeats
appears as two flanking blocks with a contig gap of the inverted length).
``GapRealigner`` takes every contig gap >= ``min_gap_bp`` between
consecutive blocks next to a call window, extracts that contig sequence
from the haplotype FASTA and maps it with minimap2 (mappy, preset asm20)
to the call's reference windows; hits become additional blocks before
adjacencies are built.

Breakend-level support (secondary metric): fraction of core breakends lying
within tol of any adjacency end (alignment breakpoint), regardless of partner.

Only primary and supplementary records are used (secondary alignments are
ignored). Pure Python apart from the optional pysam / mappy readers.
"""
from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass, field

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
# pysam op codes
_M, _I, _D, _N, _S, _H, _P, _EQ, _X = range(9)
_OPS = {"M": _M, "I": _I, "D": _D, "N": _N, "S": _S, "H": _H, "P": _P, "=": _EQ, "X": _X}


@dataclass(frozen=True)
class Block:
    qname: str
    qs: int          # forward contig coordinates, half-open
    qe: int
    chrom: str
    rs: int          # reference coordinates, half-open, 0-based
    re: int
    strand: str      # '+' or '-'
    rec: str = field(default="", compare=False)   # source alignment record (or realignment hit)

    @property
    def exit(self):
        return self.chrom, (self.re if self.strand == "+" else self.rs)

    @property
    def entry(self):
        return self.chrom, (self.rs if self.strand == "+" else self.re)


@dataclass(frozen=True)
class Adjacency:
    qname: str
    c1: str
    p1: int          # exit of the upstream block
    c2: str
    p2: int          # entry of the downstream block
    gap: int         # contig bp between the blocks (negative = overlap)
    a: Block = field(compare=False)
    b: Block = field(compare=False)


def cigar_tuples(cigar: str):
    return [(_OPS[o], int(n)) for n, o in CIGAR_RE.findall(cigar)]


def split_alignment(qname, chrom, pos0, strand, cigartuples, min_indel_bp=50, detail=True):
    """Blocks of one alignment record (forward contig coordinates).

    With detail=False the alignment is returned as a single block (used for
    SA-only alignments outside the region of interest)."""
    ops = cigartuples
    lead = 0
    i = 0
    while i < len(ops) and ops[i][0] in (_S, _H):
        lead += ops[i][1]; i += 1
    rp, qp = pos0, lead
    out = []                       # (qa, qb, ra, rb) in aligned-strand query coords
    qa, ra = qp, rp
    trail = 0
    for op, n in ops[i:]:
        if op in (_M, _EQ, _X):
            rp += n; qp += n
        elif op in (_D, _N):
            if detail and n >= min_indel_bp:
                out.append((qa, qp, ra, rp)); rp += n; qa, ra = qp, rp
            else:
                rp += n
        elif op == _I:
            if detail and n >= min_indel_bp:
                out.append((qa, qp, ra, rp)); qp += n; qa, ra = qp, rp
            else:
                qp += n
        elif op in (_S, _H):
            trail += n
    out.append((qa, qp, ra, rp))
    qlen = qp + trail
    blocks = []
    for qa, qb, ra, rb in out:
        if qb <= qa or rb <= ra:
            continue
        if strand == "-":
            qa, qb = qlen - qb, qlen - qa
        blocks.append(Block(qname, qa, qb, chrom, ra, rb, strand, f"{chrom}:{pos0}:{strand}"))
    return blocks, qlen


def parse_sa(sa: str):
    """SA tag -> list of (chrom, pos0, strand, cigar string)."""
    out = []
    for ent in sa.rstrip(";").split(";"):
        if not ent:
            continue
        rname, pos, strand, cigar, _mapq, _nm = ent.split(",")
        out.append((rname, int(pos) - 1, strand, cigar))
    return out


def ref_len(cigar: str) -> int:
    return sum(int(n) for n, o in CIGAR_RE.findall(cigar) if o in "MDN=X")


def contig_adjacencies(blocks: list[Block]) -> list[Adjacency]:
    """Consecutive-block adjacencies of one contig after dropping blocks whose
    contig interval is contained in another block's (redundant alignments)."""
    bs = sorted(set(blocks), key=lambda b: (b.qs, -(b.qe - b.qs)))
    keep, max_qe = [], -1
    for b in bs:                   # sorted by qs, longest first: contained <=> qe <= running max
        if b.qe <= max_qe:
            continue
        keep.append(b)
        max_qe = b.qe
    keep.sort(key=lambda b: (b.qs, b.qe))
    adj = []
    for a, b in zip(keep[:-1], keep[1:]):
        (c1, p1), (c2, p2) = a.exit, b.entry
        adj.append(Adjacency(a.qname, c1, p1, c2, p2, b.qs - a.qe, a, b))
    return adj


class HaplotypeView:
    """Blocks and adjacencies of one haplotype around a set of windows."""

    def __init__(self, blocks: list[Block]):
        self.blocks = blocks
        by = defaultdict(list)
        for b in blocks:
            by[b.qname].append(b)
        self.adj = [a for bl in by.values() for a in contig_adjacencies(bl)]

    def match(self, j: dict, tol: int, ins_len_ratio: float, min_indel_bp: int, shift: int = 0):
        """Best adjacency matching junction j (or None)."""
        c1, p1, c2, p2 = j["chrom1"], int(j["pos1"]) + shift, j["chrom2"], int(j["pos2"]) + shift
        best = None
        for a in self.adj:
            fwd = a.c1 == c1 and a.c2 == c2 and abs(a.p1 - p1) <= tol and abs(a.p2 - p2) <= tol
            rev = a.c1 == c2 and a.c2 == c1 and abs(a.p1 - p2) <= tol and abs(a.p2 - p1) <= tol
            if (fwd or rev) and c1 == c2 and abs(p2 - p1) < 2 * tol:
                # short junction: both ends sit inside the tolerance of one
                # point, so also require a comparable reference jump
                js, aspan = abs(p2 - p1), abs(a.p2 - a.p1)
                if max(js, aspan) > 0 and min(js, aspan) / max(js, aspan) < ins_len_ratio:
                    fwd = rev = False
            if fwd or rev:
                d = (abs(a.p1 - p1) + abs(a.p2 - p2)) if fwd else (abs(a.p1 - p2) + abs(a.p2 - p1))
                if best is None or d < best[1]:
                    best = (a, d, "adjacency")
        if best is None and j["svtype"] in ("DUP", "INS") and c1 == c2:
            L = abs(int(float(j.get("svlen") or 0))) if j["svtype"] == "INS" else abs(p2 - p1)
            for a in self.adj:
                if a.c1 != c1 or a.c2 != c1 or abs(a.p1 - a.p2) > tol or a.gap < min_indel_bp or not L:
                    continue
                if min(abs(a.p1 - p1), abs(a.p1 - p2)) <= tol and min(L, a.gap) / max(L, a.gap) >= ins_len_ratio:
                    best = (a, 0, "insertion")
                    break
        return best

    def breakend_near(self, chrom: str, p: int, tol: int) -> bool:
        return any((a.c1 == chrom and abs(a.p1 - p) <= tol) or (a.c2 == chrom and abs(a.p2 - p) <= tol)
                   for a in self.adj)

    def spans(self, chrom: str, p: int, flank: int) -> bool:
        return any(b.chrom == chrom and b.rs <= p - flank and b.re >= p + flank for b in self.blocks)

    def covers(self, chrom: str, p: int, window: int) -> bool:
        return any(b.chrom == chrom and b.rs < p + window and b.re > p - window for b in self.blocks)


def haplotype_result(view: HaplotypeView, junctions: list[dict], p: dict, shift: int = 0) -> dict:
    if not junctions:
        raise ValueError("haplotype_result needs >= 1 junction (CN-only calls are not junction-testable)")
    matches = [view.match(j, p["tol_bp"], p["ins_len_ratio"], p["min_indel_bp"], shift) for j in junctions]
    bes = {(j["chrom1"], int(j["pos1"]) + shift) for j in junctions} | {(j["chrom2"], int(j["pos2"]) + shift) for j in junctions}
    spanned = all(view.spans(c, q, p["span_flank_bp"]) for c, q in bes)
    covered = any(view.covers(c, q, p["span_flank_bp"]) for c, q in bes)
    be_frac = sum(view.breakend_near(c, q, p["tol_bp"]) for c, q in bes) / len(bes)
    n = len(junctions)
    k = sum(m is not None for m in matches)
    return {"n_junctions": n, "n_matched": k, "frac": k / n if n else 0.0, "all_spanned": spanned,
            "covered": covered, "breakend_frac": be_frac, "matches": matches}


def classify_call(hap_results: list[dict], expected_haplotypes: int, support_fraction: float):
    """(status, substatus) from per-haplotype results."""
    if any(h["frac"] >= support_fraction for h in hap_results):
        return "SUPPORTED", ""
    clean = [h for h in hap_results if h["all_spanned"] and h["n_matched"] == 0]
    if len(clean) >= expected_haplotypes:
        return "CONTRADICTED", ""
    if any(h["n_matched"] > 0 for h in hap_results):
        return "UNRESOLVED", "partial"
    if clean:
        return "UNRESOLVED", "one_haplotype_only"
    return "UNRESOLVED", "no_span"


def expected_haplotypes(sex: str, chroms: set[str]) -> int:
    """2, or 1 when a male individual's call lies wholly on chrX/chrY (PAR ignored)."""
    if str(sex).lower().startswith("m") and chroms and chroms <= {"chrX", "chrY"}:
        return 1
    return 2


def junction_mechanism(gap: int, kind: str, same_record: bool = False) -> str:
    """Breakpoint junction class from the contig gap/overlap between blocks
    (approximate: alignment ends can shift by a few bp). Adjacencies made by
    a CIGAR deletion inside one alignment record carry no breakpoint-homology
    information (the aligner places the gap) and get their own class."""
    if kind == "insertion":
        return "insertion (dup as INS)"
    if same_record:
        return "within-alignment indel"
    if gap < -200:
        return "long homology (>200 bp)"
    if gap < -20:
        return "homology 21-200 bp"
    if gap < 0:
        return "microhomology 1-20 bp"
    if gap == 0:
        return "blunt"
    if gap <= 20:
        return "small insertion 1-20 bp"
    return "insertion >20 bp"


# --------------------------------------------------------------- BAM reader
class BamHaplotype:
    """Blocks of one haplotype BAM around reference windows (pysam)."""

    def __init__(self, path: str, min_indel_bp: int = 50):
        import pysam
        self.bam = pysam.AlignmentFile(path, "rb")
        self.min_indel_bp = min_indel_bp
        refs = self.bam.references
        self.alias = {}
        for r in refs:
            short = r.split("#")[-1]
            self.alias.setdefault(short, r)
        self.back = {v: k for k, v in self.alias.items()}

    def blocks(self, windows: list[tuple[str, int, int]]) -> list[Block]:
        seen, out, sa_of = set(), [], {}
        for chrom, s, e in windows:
            ref = self.alias.get(chrom)
            if ref is None:
                continue
            for rec in self.bam.fetch(ref, max(0, s), e):
                if rec.is_unmapped or rec.is_secondary:
                    continue
                key = (rec.query_name, rec.reference_name, rec.reference_start, rec.is_reverse)
                if key in seen:
                    continue
                seen.add(key)
                bl, _ = split_alignment(rec.query_name, self.back.get(rec.reference_name, rec.reference_name),
                                        rec.reference_start, "-" if rec.is_reverse else "+", rec.cigartuples,
                                        self.min_indel_bp, detail=True)
                out += bl
                if rec.has_tag("SA") and rec.query_name not in sa_of:
                    sa_of[rec.query_name] = rec.get_tag("SA")
        for qname, sa in sa_of.items():
            for rname, pos0, strand, cig in parse_sa(sa):
                key = (qname, rname, pos0, strand == "-")
                if key in seen:
                    continue
                seen.add(key)
                bl, _ = split_alignment(qname, self.back.get(rname, rname), pos0, strand, cigar_tuples(cig),
                                        self.min_indel_bp, detail=False)
                out += bl
        return out


def call_windows(junctions: list[dict], window: int):
    """Merged (chrom, start, end) windows of +/- window around every breakend."""
    by = defaultdict(list)
    for j in junctions:
        for c, p in ((j["chrom1"], int(j["pos1"])), (j["chrom2"], int(j["pos2"]))):
            by[c].append((max(0, p - window), p + window))
    out = []
    for c, iv in by.items():
        iv.sort()
        cur = list(iv[0])
        for s, e in iv[1:]:
            if s <= cur[1]:
                cur[1] = max(cur[1], e)
            else:
                out.append((c, cur[0], cur[1])); cur = [s, e]
        out.append((c, cur[0], cur[1]))
    return out


class GapRealigner:
    """Map unaligned contig gaps next to call windows back to those windows."""

    def __init__(self, asm_fasta: str, ref_fasta: str, min_gap_bp: int = 200, max_gap_bp: int = 1_000_000,
                 preset: str = "asm20", min_block_bp: int = 100):
        import pysam
        self.asm = pysam.FastaFile(asm_fasta)
        self.ref = pysam.FastaFile(ref_fasta)
        self.names = set(self.asm.references)
        self.min_gap, self.max_gap, self.preset, self.min_block = min_gap_bp, max_gap_bp, preset, min_block_bp

    def _name(self, qname):
        if qname in self.names:
            return qname
        for n in self.names:                       # PanSN / prefix differences
            if n.endswith(qname) or qname.endswith(n):
                return n
        return None

    def extra_blocks(self, blocks: list[Block], windows: list[tuple[str, int, int]]) -> list[Block]:
        import mappy
        def in_win(c, p):
            return any(c == wc and ws <= p <= we for wc, ws, we in windows)
        aligners = []
        rlen = dict(zip(self.ref.references, self.ref.lengths))
        for c, ws, we in windows:
            if c not in rlen:              # junction partner on a contig absent from hs1 (e.g. 'chrN')
                continue
            seq = self.ref.fetch(c, ws, min(we, rlen[c]))
            aligners.append((c, ws, mappy.Aligner(seq=seq, preset=self.preset)))
        by = defaultdict(list)
        for b in blocks:
            by[b.qname].append(b)
        out = []
        for qname, bl in by.items():
            adj = contig_adjacencies(bl)
            name = None
            for a in adj:
                if not (self.min_gap <= a.gap <= self.max_gap):
                    continue
                if not (in_win(a.c1, a.p1) or in_win(a.c2, a.p2)):
                    continue
                name = name or self._name(qname)
                if name is None:
                    break
                q0, q1 = a.a.qe, a.b.qs
                seg = self.asm.fetch(name, q0, q1)
                for c, ws, al in aligners:
                    for h in al.map(seg):
                        if h.q_en - h.q_st < self.min_block:
                            continue
                        out.append(Block(qname, q0 + h.q_st, q0 + h.q_en, c, ws + h.r_st, ws + h.r_en,
                                         "+" if h.strand > 0 else "-", f"realign:{c}:{ws + h.r_st}"))
        return out
