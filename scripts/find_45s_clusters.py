from __future__ import annotations

import argparse
import csv
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


BASE = Path(os.environ.get("RDNA_WORKDIR", "."))
TMP = BASE / "tmp"
TARGET_NAMES = {"18S_rRNA", "5_8S_rRNA", "28S_rRNA"}


@dataclass(frozen=True)
class Feature:
    chrom: str
    start: int
    end: int
    strand: str
    name: str
    partial: bool = False


@dataclass(frozen=True)
class Unit45S:
    chrom: str
    strand: str
    start: int
    end: int
    r18_start: int
    r18_end: int
    r58_start: int
    r58_end: int
    r28_start: int
    r28_end: int
    has_partial: bool = False


def parse_gff(path: Path) -> list[Feature]:
    feats: list[Feature] = []
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            if len(parts) < 9:
                continue
            attrs = parts[8]
            if "Name=" not in attrs:
                continue
            name = attrs.split("Name=")[1].split(";")[0]
            if name not in TARGET_NAMES:
                continue
            feats.append(
                Feature(
                    chrom=parts[0],
                    start=int(parts[3]),
                    end=int(parts[4]),
                    strand=parts[6],
                    name=name,
                    partial="partial" in attrs.lower(),
                )
            )
    feats.sort(key=lambda x: (x.chrom, x.strand, x.start, x.end, x.name))
    return feats


def _compatible_triplet(
    r18: Feature, r58: Feature, r28: Feature, max_span: int
) -> bool:
    """Validate strand-aware 5'->3' order for eukaryotic 45S (18S-5.8S-26S/28S) triplets.

    On the '+' strand, transcription proceeds left-to-right (18S < 5.8S <= 28S).
    On the '-' strand, transcription proceeds right-to-left (28S <= 5.8S < 18S).
    In both orientations, 5.8S is permitted to sit either between 18S and 28S
    or nested/overlapping within the 5' boundary of Barrnap's eukaryotic 28S call.
    """
    if len({r18.chrom, r58.chrom, r28.chrom}) != 1:
        return False
    if len({r18.strand, r58.strand, r28.strand}) != 1:
        return False
    left = min(r18.start, r58.start, r28.start)
    right = max(r18.end, r58.end, r28.end)
    if right - left + 1 > max_span:
        return False
    strand = r18.strand
    if strand == "+":
        if not (r18.end < r28.start):
            return False
        if not (r18.end < r58.start and r58.end <= r28.end):
            return False
        return True
    if strand == "-":
        if not (r28.end < r18.start):
            return False
        if not (r28.start <= r58.start and r58.end < r18.start):
            return False
        return True
    return False


def find_45s_units(features: Iterable[Feature], max_span: int = 10000) -> list[Unit45S]:
    grouped: dict[tuple[str, str], list[Feature]] = {}
    for feat in features:
        grouped.setdefault((feat.chrom, feat.strand), []).append(feat)

    units: list[Unit45S] = []
    for (chrom, strand), feats in grouped.items():
        if strand == "+":
            r18s = sorted((x for x in feats if x.name == "18S_rRNA"), key=lambda x: (x.start, x.end))
            r58s = sorted((x for x in feats if x.name == "5_8S_rRNA"), key=lambda x: (x.start, x.end))
            r28s = sorted((x for x in feats if x.name == "28S_rRNA"), key=lambda x: (x.start, x.end))
        elif strand == "-":
            # Mirror-symmetric ordering along the 5'->3' transcription direction
            r18s = sorted((x for x in feats if x.name == "18S_rRNA"), key=lambda x: (-x.end, -x.start))
            r58s = sorted((x for x in feats if x.name == "5_8S_rRNA"), key=lambda x: (-x.end, -x.start))
            r28s = sorted((x for x in feats if x.name == "28S_rRNA"), key=lambda x: (-x.end, -x.start))
        else:
            continue

        used18: set[int] = set()
        used58: set[int] = set()
        used28: set[int] = set()

        for i18, r18 in enumerate(r18s):
            best: tuple[int, int, int, int, int] | None = None
            for i58, r58 in enumerate(r58s):
                if i58 in used58:
                    continue
                for i28, r28 in enumerate(r28s):
                    if i28 in used28:
                        continue
                    if not _compatible_triplet(r18, r58, r28, max_span=max_span):
                        continue
                    span = max(r18.end, r58.end, r28.end) - min(r18.start, r58.start, r28.start) + 1
                    if strand == "+":
                        d_58_28 = abs(r58.start - r28.start)
                        d_18_58 = abs(r58.start - r18.end)
                    else:
                        d_58_28 = abs(r28.end - r58.end)
                        d_18_58 = abs(r18.start - r58.end)
                    score = (span, d_58_28, d_18_58, i58, i28)
                    if best is None or score < best:
                        best = score
            if best is None:
                continue
            _, _, _, i58, i28 = best
            if i18 in used18 or i58 in used58 or i28 in used28:
                continue
            r58 = r58s[i58]
            r28 = r28s[i28]
            used18.add(i18)
            used58.add(i58)
            used28.add(i28)
            units.append(
                Unit45S(
                    chrom=chrom,
                    strand=strand,
                    start=min(r18.start, r58.start, r28.start),
                    end=max(r18.end, r58.end, r28.end),
                    r18_start=r18.start,
                    r18_end=r18.end,
                    r58_start=r58.start,
                    r58_end=r58.end,
                    r28_start=r28.start,
                    r28_end=r28.end,
                    has_partial=(r18.partial or r58.partial or r28.partial),
                )
            )
    units.sort(key=lambda x: (x.chrom, x.start, x.end, x.strand))
    return units


def summarize_units(units: list[Unit45S]) -> list[tuple[str, int, int, int, str]]:
    out: list[tuple[str, int, int, int, str]] = []
    by_chrom: dict[str, list[Unit45S]] = {}
    for unit in units:
        by_chrom.setdefault(unit.chrom, []).append(unit)
    for chrom in sorted(by_chrom):
        arr = sorted(by_chrom[chrom], key=lambda x: x.start)
        strands = "".join(sorted(set(x.strand for x in arr)))
        out.append((chrom, len(arr), arr[0].start, arr[-1].end, strands))
    return out


def write_summary(out: Path, summaries: dict[str, dict]) -> None:
    lines = [
        "45S (18S-5.8S-26S) rDNA summary",
        "Operational definition: strand-aware, same-sequence 18S_rRNA + 5_8S_rRNA + 28S_rRNA triplets within <=10 kb.",
        "Forward ('+'): 18S < 5.8S <= 28S; Reverse ('-'): 28S <= 5.8S < 18S (5'->3' transcription order).",
        "Note: barrnap reports 28S_rRNA as the 26S-equivalent LSU annotation in these eukaryotic assemblies.",
        "The 5.8S call may sit between 18S and 28S or overlap the annotated 28S boundary, matching Barrnap v0.9 output.",
        "",
    ]
    for genome in ("hap1", "hap2"):
        info = summaries[genome]
        lines.append(f"{genome}\ttotal_45S_units\t{info['total_units']}")
        lines.append(f"{genome}\tchromosomal_45S_units\t{info['chr_units']}")
        lines.append(f"{genome}\tpartial_component_total\t{info['partial_total']}")
        lines.append(f"{genome}\tpartial_component_chromosomal\t{info['partial_chr']}")
        for chrom, count, start, end, strands in info["chromosomes"]:
            lines.append(f"{genome}\t{chrom}\t{count}\t{start}\t{end}\t{strands}")
        lines.append("")
    out.write_text("\n".join(lines), encoding="utf-8")


def run(
    hap1_gff: Path | None = None,
    hap2_gff: Path | None = None,
    out_dir: Path | None = None,
    max_span: int = 10000,
) -> None:
    gffs = (
        ("hap1", hap1_gff or (BASE / "Sedum_lineare_hap1.rRNA.barrnap.gff")),
        ("hap2", hap2_gff or (BASE / "Sedum_lineare_hap2.rRNA.barrnap.gff")),
    )
    dest = out_dir or TMP
    dest.mkdir(parents=True, exist_ok=True)
    summaries: dict[str, dict] = {}
    for genome, gff in gffs:
        feats = parse_gff(gff)
        units = find_45s_units(feats, max_span=max_span)
        detail_path = dest / f"{genome}_45S_units.tsv"
        with detail_path.open("w", newline="", encoding="utf-8") as fo:
            w = csv.writer(fo, delimiter="\t")
            w.writerow(
                [
                    "seqid",
                    "strand",
                    "unit_start_1based",
                    "unit_end_1based",
                    "span_bp",
                    "18S_start",
                    "18S_end",
                    "5.8S_start",
                    "5.8S_end",
                    "26S_start",
                    "26S_end",
                ]
            )
            for u in units:
                w.writerow(
                    [
                        u.chrom,
                        u.strand,
                        u.start,
                        u.end,
                        u.end - u.start + 1,
                        u.r18_start,
                        u.r18_end,
                        u.r58_start,
                        u.r58_end,
                        u.r28_start,
                        u.r28_end,
                    ]
                )
        chrom_summary = summarize_units(units)
        sum_path = dest / f"{genome}_45S_summary.tsv"
        with sum_path.open("w", newline="", encoding="utf-8") as fo:
            w = csv.writer(fo, delimiter="\t")
            w.writerow(["seqid", "unit_count", "first_unit_start", "last_unit_end", "strands"])
            w.writerows(chrom_summary)
        chr_units = [u for u in units if u.chrom.startswith("chr")]
        summaries[genome] = {
            "total_units": len(units),
            "chr_units": len(chr_units),
            "partial_total": sum(1 for u in units if u.has_partial),
            "partial_chr": sum(1 for u in chr_units if u.has_partial),
            "chromosomes": chrom_summary,
        }

    write_summary(dest / "45S_summary.txt", summaries)
    print(dest / "45S_summary.txt")


def main() -> None:
    ap = argparse.ArgumentParser(
        description="Group strand-aware co-oriented Barrnap v0.9 18S, 5.8S, and 26S/28S predictions into candidate 45S rDNA clusters."
    )
    ap.add_argument("--hap1-gff", type=Path, default=None, help="Path to Sedum_lineare_hap1.rRNA.barrnap.gff")
    ap.add_argument("--hap2-gff", type=Path, default=None, help="Path to Sedum_lineare_hap2.rRNA.barrnap.gff")
    ap.add_argument("--out-dir", type=Path, default=None, help="Output directory for 45S unit TSVs and summaries")
    ap.add_argument("--max-span", type=int, default=10000, help="Maximum candidate 45S unit span in bp (default: 10000)")
    args = ap.parse_args()
    run(hap1_gff=args.hap1_gff, hap2_gff=args.hap2_gff, out_dir=args.out_dir, max_span=args.max_span)


if __name__ == "__main__":
    main()
