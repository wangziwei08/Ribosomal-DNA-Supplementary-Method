from pathlib import Path
import py_compile
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import find_45s_clusters as f45


def test_scripts_compile_and_no_local_paths():
    scripts = sorted((ROOT / "scripts").glob("*.py"))
    assert len(scripts) >= 5
    for sp in scripts:
        py_compile.compile(str(sp), doraise=True)
        txt = sp.read_text(encoding="utf-8")
        assert "/home/dell" not in txt, f"Local path leaked in {sp.name}"
        assert "17739215" not in txt, f"Legacy hardcoded chr length in {sp.name}"


def test_strand_aware_45s_pairing_plus_and_minus():
    # Two tandem units on '-' strand modeled directly on chr14_1:1389-16098
    feats_minus = [
        f45.Feature("chr14_1", 1389, 3768, "-", "28S_rRNA"),
        f45.Feature("chr14_1", 3608, 3761, "-", "5_8S_rRNA"),
        f45.Feature("chr14_1", 3998, 5804, "-", "18S_rRNA"),
        f45.Feature("chr14_1", 10301, 14062, "-", "28S_rRNA"),
        f45.Feature("chr14_1", 13902, 14055, "-", "5_8S_rRNA"),
        f45.Feature("chr14_1", 14292, 16098, "-", "18S_rRNA"),
    ]
    u_minus = f45.find_45s_units(feats_minus)
    assert len(u_minus) == 2
    assert (u_minus[0].start, u_minus[0].end, u_minus[0].r18_start, u_minus[0].r28_start) == (1389, 5804, 3998, 1389)
    assert (u_minus[1].start, u_minus[1].end, u_minus[1].r18_start, u_minus[1].r28_start) == (10301, 16098, 14292, 10301)

    # Mirror-image transformation onto '+' strand must produce identical unit spans
    L = 20000
    feats_plus = [
        f45.Feature(f.chrom, L + 1 - f.end, L + 1 - f.start, "+", f.name)
        for f in feats_minus
    ]
    u_plus = f45.find_45s_units(feats_plus)
    assert len(u_plus) == 2
    assert sorted(u.end - u.start + 1 for u in u_plus) == sorted(u.end - u.start + 1 for u in u_minus)


def test_45s_tables_match_curated_counts():
    h1 = pd.read_csv(ROOT / "tables/hap1_45S_units.tsv", sep="\t")
    h2 = pd.read_csv(ROOT / "tables/hap2_45S_units.tsv", sep="\t")
    assert len(h1) == 966
    assert len(h2) == 1326
    h1_chr = h1[h1.iloc[:, 0].str.startswith("chr")]
    h2_chr = h2[h2.iloc[:, 0].str.startswith("chr")]
    assert len(h1_chr) == 196
    assert len(h2_chr) == 238
    assert int((h1_chr["seqid"] == "chr14_1").sum()) == 25
    assert int((h2_chr["seqid"] == "chr14_2").sum()) == 48


def test_5s_main_table_matches_exact_lengths_and_counts():
    df = pd.read_csv(ROOT / "tables/main_table_5S_98id100cov.tsv", sep="\t")
    got = dict(zip(df["chromosome"], zip(df["chromosome_length_bp"], df["qcovs100_5S_hits"])))
    assert got == {
        "chr2_1": (14130241, 584),
        "chr12_1": (9330097, 1683),
        "chr2_2": (13418534, 1865),
        "chr12_2": (9181357, 1271),
    }


def test_figures_present():
    for fn in ["Figure_5_5S_rDNA.png", "Figure_5_5S_rDNA.pdf", "Figure_6_45S_rDNA.png", "Figure_6_45S_rDNA.pdf"]:
        assert (ROOT / "figures" / fn).stat().st_size > 10000
