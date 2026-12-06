"""Synthetic data for tests and for a quick end-to-end demonstration.

Creates a small reference, a set of true variants and three call sets that
encode the same evidence with the tag schemas of GATK, FreeBayes and BCFtools.
False calls are generated with the evidence patterns of real false calls (low
allele fraction, strand bias, low mapping quality, read-end bias) and are
enriched in homopolymers, so that both harmonised and context features carry
signal. Calls are annotated as vcfeval would (INFO/CALL = TP/FP/OUT), and a
baseline file (INFO/BASE = TP/FN) is written per caller.

Run directly to write a demo dataset:  python tests/simulate.py OUTDIR
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pysam

CHROMS = {"chr1": 400_000, "chr2": 300_000, "chr3": 300_000, "chr4": 250_000,
          "chr5": 250_000, "chr20": 300_000}


def write_reference(path: Path, rng: np.random.Generator) -> dict:
    seqs = {}
    with open(path, "w") as fh:
        for chrom, length in CHROMS.items():
            seq = rng.choice(list("ACGT"), size=length)
            # Insert homopolymer runs every ~2 kb.
            for start in range(1000, length - 50, 2000):
                seq[start : start + rng.integers(6, 15)] = rng.choice(list("ACGT"))
            s = "".join(seq)
            seqs[chrom] = s
            fh.write(f">{chrom}\n")
            for i in range(0, length, 60):
                fh.write(s[i : i + 60] + "\n")
    pysam.faidx(str(path))
    return seqs


def _alt_base(ref: str, rng) -> str:
    return rng.choice([b for b in "ACGT" if b != ref])


def make_sites(seqs: dict, rng: np.random.Generator, n_true: int, n_false: int):
    sites = []
    for label, n in ((1, n_true), (0, n_false)):
        for _ in range(n):
            chrom = rng.choice(list(seqs))
            seq = seqs[chrom]
            if label == 0 and rng.random() < 0.5:
                # False calls concentrate next to homopolymers.
                run_start = 1000 + 2000 * rng.integers(0, (len(seq) - 1100) // 2000)
                pos0 = int(run_start + rng.integers(-2, 3))
            else:
                pos0 = int(rng.integers(100, len(seq) - 100))
            ref = seq[pos0]
            if rng.random() < 0.8:
                alt = _alt_base(ref, rng)
                r, a = ref, alt
            elif rng.random() < 0.5:
                r, a = ref, ref + "".join(rng.choice(list("ACGT"), size=rng.integers(1, 4)))
            else:
                k = int(rng.integers(1, 4))
                r, a = seq[pos0 : pos0 + 1 + k], ref
            sites.append((chrom, pos0 + 1, r, a, label))
    # Unique positions only.
    seen, out = set(), []
    for s in sorted(sites, key=lambda x: (x[0], x[1])):
        if (s[0], s[1]) not in seen:
            seen.add((s[0], s[1]))
            out.append(s)
    return out


def evidence(label: int, rng: np.random.Generator) -> dict:
    dp = int(rng.poisson(35)) + 5
    if label == 1:
        het = rng.random() < 0.6
        vaf = rng.beta(20, 20) if het else rng.beta(40, 2)
        mq_alt, mq_ref = rng.normal(59, 1.5), rng.normal(59, 1.5)
        strand_p = 0.5
        pos_z = rng.normal(0, 1)
        bq_z = rng.normal(0, 1)
        qual = rng.gamma(3, 25 * vaf + 10)
    else:
        het = True
        vaf = rng.beta(3, 7)
        mq_alt, mq_ref = rng.normal(52, 8), rng.normal(57, 4)
        strand_p = rng.choice([0.5, 0.5, 0.15, 0.85])
        pos_z = rng.normal(-1, 1.5)
        bq_z = rng.normal(-1, 1.5)
        qual = rng.gamma(2.5, 25 * vaf + 10)
    ao = int(rng.binomial(dp, min(max(vaf, 0.01), 0.99)))
    ro = dp - ao
    saf = int(rng.binomial(ao, strand_p))
    srf = int(rng.binomial(ro, 0.5))
    gt = (1, 1) if (label == 1 and not het) else (0, 1)
    return dict(dp=dp, ao=ao, ro=ro, saf=saf, sar=ao - saf, srf=srf, srr=ro - srf,
                mq_alt=float(np.clip(mq_alt, 0, 60)), mq_ref=float(np.clip(mq_ref, 0, 60)),
                pos_z=float(pos_z), bq_z=float(bq_z), qual=float(qual), gt=gt)


HEADERS = {
    "gatk": [
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##INFO=<ID=QD,Number=1,Type=Float,Description="QD">',
        '##INFO=<ID=FS,Number=1,Type=Float,Description="FS">',
        '##INFO=<ID=SOR,Number=1,Type=Float,Description="SOR">',
        '##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">',
        '##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="MQRankSum">',
        '##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="ReadPosRankSum">',
        '##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description="BaseQRankSum">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">',
    ],
    "freebayes": [
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##INFO=<ID=RO,Number=1,Type=Integer,Description="RO">',
        '##INFO=<ID=AO,Number=A,Type=Integer,Description="AO">',
        '##INFO=<ID=SRF,Number=1,Type=Integer,Description="SRF">',
        '##INFO=<ID=SRR,Number=1,Type=Integer,Description="SRR">',
        '##INFO=<ID=SAF,Number=A,Type=Integer,Description="SAF">',
        '##INFO=<ID=SAR,Number=A,Type=Integer,Description="SAR">',
        '##INFO=<ID=MQM,Number=A,Type=Float,Description="MQM">',
        '##INFO=<ID=MQMR,Number=1,Type=Float,Description="MQMR">',
        '##INFO=<ID=EPP,Number=A,Type=Float,Description="EPP">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
        '##FORMAT=<ID=RO,Number=1,Type=Integer,Description="RO">',
        '##FORMAT=<ID=AO,Number=A,Type=Integer,Description="AO">',
        '##FORMAT=<ID=GL,Number=G,Type=Float,Description="GL">',
    ],
    "bcftools": [
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##INFO=<ID=DP4,Number=4,Type=Integer,Description="DP4">',
        '##INFO=<ID=MQ,Number=1,Type=Integer,Description="MQ">',
        '##INFO=<ID=MQBZ,Number=1,Type=Float,Description="MQBZ">',
        '##INFO=<ID=RPBZ,Number=1,Type=Float,Description="RPBZ">',
        '##INFO=<ID=BQBZ,Number=1,Type=Float,Description="BQBZ">',
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">',
    ],
}


def _pl(gt, qual):
    best = 0 if gt == (0, 0) else (1 if gt == (0, 1) else 2)
    pl = [int(qual), int(qual / 2), int(qual)]
    pl[best] = 0
    return pl


def record_line(caller: str, chrom, pos, ref, alt, ev, call: str, rng) -> str:
    q = ev["qual"]
    gt = "/".join(map(str, ev["gt"]))
    if caller == "gatk":
        mq = (ev["mq_alt"] * ev["ao"] + ev["mq_ref"] * ev["ro"]) / max(ev["dp"], 1)
        from capf.harmonize import fisher_strand, strand_odds_ratio

        counts = (ev["srf"], ev["srr"], ev["saf"], ev["sar"])
        info = (f"DP={ev['dp']};QD={q / ev['dp']:.2f};FS={fisher_strand(*counts):.3f};"
                f"SOR={strand_odds_ratio(*counts):.3f};MQ={mq:.2f};"
                f"MQRankSum={(ev['mq_alt'] - ev['mq_ref']) / 3:.3f};ReadPosRankSum={ev['pos_z']:.3f};"
                f"BaseQRankSum={ev['bq_z']:.3f}")
        if rng.random() < 0.2:  # rank sums absent at hom-alt sites in real data
            info = ";".join(x for x in info.split(";") if "RankSum" not in x)
        pl = ",".join(map(str, _pl(ev["gt"], q)))
        fmt, sample = "GT:AD:DP:GQ:PL", f"{gt}:{ev['ro']},{ev['ao']}:{ev['dp']}:{min(int(q / 3), 99)}:{pl}"
    elif caller == "freebayes":
        epp = -10 * np.log10(max(2 * (1 - __import__('scipy').stats.norm.cdf(abs(ev['pos_z']))), 1e-30))
        info = (f"DP={ev['dp']};RO={ev['ro']};AO={ev['ao']};SRF={ev['srf']};SRR={ev['srr']};"
                f"SAF={ev['saf']};SAR={ev['sar']};MQM={ev['mq_alt']:.2f};MQMR={ev['mq_ref']:.2f};EPP={epp:.3f}")
        gl = ",".join(f"{-v / 10:.2f}" for v in _pl(ev["gt"], q))
        fmt, sample = "GT:DP:RO:AO:GL", f"{gt}:{ev['dp']}:{ev['ro']}:{ev['ao']}:{gl}"
    else:
        dp4 = f"{ev['srf']},{ev['srr']},{ev['saf']},{ev['sar']}"
        mq = int((ev["mq_alt"] * ev["ao"] + ev["mq_ref"] * ev["ro"]) / max(ev["dp"], 1))
        info = (f"DP={ev['dp']};DP4={dp4};MQ={mq};MQBZ={(ev['mq_alt'] - ev['mq_ref']) / 3:.3f};"
                f"RPBZ={ev['pos_z']:.3f};BQBZ={ev['bq_z']:.3f}")
        pl = ",".join(map(str, _pl(ev["gt"], q)))
        fmt, sample = "GT:PL", f"{gt}:{pl}"
    info += f";CALL={call}"
    return "\t".join([chrom, str(pos), ".", ref, alt, f"{q:.2f}", ".", info, fmt, sample])


def write_dataset(outdir: Path, seed: int = 7, n_true: int = 1500, n_false: int = 900) -> dict:
    rng = np.random.default_rng(seed)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_path = outdir / "ref.fa"
    seqs = write_reference(ref_path, rng)
    sites = make_sites(seqs, rng, n_true, n_false)
    contigs = "".join(f"##contig=<ID={c},length={l}>\n" for c, l in CHROMS.items())
    callset_paths = {}
    for caller, header in HEADERS.items():
        crng = np.random.default_rng(seed + {"gatk": 1, "freebayes": 2, "bcftools": 3}[caller])
        lines, base_lines = [], []
        missed = 0
        for chrom, pos, r, a, label in sites:
            # Each caller misses some true variants and emits a different
            # subset of false calls.
            if label == 1 and crng.random() < 0.03:
                missed += 1
                base_lines.append("\t".join([chrom, str(pos), ".", r, a, ".", ".", "BASE=FN"]))
                continue
            if label == 0 and crng.random() < 0.3:
                continue
            ev = evidence(label, crng)
            call = "TP" if label == 1 else "FP"
            if crng.random() < 0.02:
                call = "OUT"
            elif label == 0 and crng.random() < 0.05:
                call = "FP_CA"
            lines.append(record_line(caller, chrom, pos, r, a, ev, call, crng))
            if label == 1:
                base_lines.append("\t".join([chrom, str(pos), ".", r, a, ".", ".", "BASE=TP"]))
        head = ("##fileformat=VCFv4.2\n" + contigs + "\n".join(header) + "\n"
                '##INFO=<ID=CALL,Number=1,Type=String,Description="vcfeval">\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        d = outdir / caller
        d.mkdir(exist_ok=True)
        raw = d / "calls.vcf"
        raw.write_text(head + "\n".join(lines) + "\n")
        pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
        pysam.tabix_index(str(raw) + ".gz", preset="vcf", force=True)
        bhead = ("##fileformat=VCFv4.2\n" + contigs +
                 '##INFO=<ID=BASE,Number=1,Type=String,Description="vcfeval">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        braw = d / "baseline.vcf"
        braw.write_text(bhead + "\n".join(sorted(base_lines, key=lambda l: (l.split()[0], int(l.split()[1])))) + "\n")
        pysam.tabix_compress(str(braw), str(braw) + ".gz", force=True)
        callset_paths[caller] = {"calls": str(raw) + ".gz", "baseline": str(braw) + ".gz", "missed": missed}
    # A stratification BED: homopolymer runs.
    with open(outdir / "homopolymers.bed", "w") as fh:
        for chrom, length in CHROMS.items():
            for start in range(1000, length - 50, 2000):
                fh.write(f"{chrom}\t{start - 5}\t{start + 20}\n")
    return {"reference": str(ref_path), "callsets": callset_paths,
            "strat": str(outdir / "homopolymers.bed")}


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "demo_data")
    info = write_dataset(out)
    print(info)
