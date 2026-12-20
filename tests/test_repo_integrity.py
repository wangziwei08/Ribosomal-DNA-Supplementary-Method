from pathlib import Path
import py_compile
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

def test_scripts_compile_and_no_local_paths():
    scripts = sorted((ROOT / "scripts").glob("*.py"))
    assert len(scripts) >= 5
    for sp in scripts:
        py_compile.compile(str(sp), doraise=True)
        txt = sp.read_text(encoding="utf-8")
        assert "/home/dell" not in txt, f"Local path leaked in {sp.name}"
        assert "17739215" not in txt, f"Legacy hardcoded chr length in {sp.name}"

def test_45s_tables_match_curated_counts():
    h1 = pd.read_csv(ROOT / "tables/hap1_45S_units.tsv", sep="\t")
    h2 = pd.read_csv(ROOT / "tables/hap2_45S_units.tsv", sep="\t")
    assert len(h1) == 851
    assert len(h2) == 1090
    h1_chr = h1[h1.iloc[:, 0].str.startswith("chr")]
    h2_chr = h2[h2.iloc[:, 0].str.startswith("chr")]
    assert len(h1_chr) == 172
    assert len(h2_chr) == 207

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
