"""The command line, end to end: files in, reports out."""
import gzip
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from negscope import compare
from negscope.cli import main
from negscope.table import read_columns

HEAD = ["gene", "split", "y", "eligible", "a", "b", "tier"]
ARGS = ["--label", "y", "--score-a", "a", "--score-b", "b", "--eligible", "eligible", "--tier", "tier",
        "--cluster", "gene", "--bootstrap", "150", "--seed", "3"]


def rows(seed=0, n_genes=40):
    rng = np.random.default_rng(seed)
    out = []
    for g in range(n_genes):
        split = str(g % 2)
        for _ in range(rng.integers(3, 8)):
            out.append([f"G{g}", split, "1", "", rng.normal(1, 1), rng.normal(.9, 1), ""])
        for _ in range(rng.integers(2, 5)):
            out.append([f"G{g}", split, "0", "1", rng.normal(0, 1), rng.normal(.2, 1), "deep" if g % 3 else "shallow"])
        for _ in range(rng.integers(3, 9)):
            out.append([f"G{g}", split, "0", "0", rng.normal(.6, 1), rng.normal(.2, 1), ""])
    return out


def write(path, data, sep="\t"):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as fh:
        fh.write(sep.join(HEAD) + "\n")
        for r in data:
            fh.write(sep.join(repr(v) if isinstance(v, float) else v for v in r) + "\n")
    return path


def run(tmp_path, table, *extra, name="out"):
    prefix = str(tmp_path / name)
    assert main(["compare", table, *ARGS, *extra, "--out", prefix]) == 0
    with open(prefix + ".json", encoding="utf-8") as fh:
        return json.load(fh), prefix


def test_report_files_and_python_api_agree(tmp_path):
    table = write(str(tmp_path / "t.tsv"), rows())
    rep, prefix = run(tmp_path, table)
    for ext in (".md", ".tsv", ".json"):
        assert os.path.getsize(prefix + ext) > 0
    data, _ = read_columns(table, HEAD)
    api = compare(data, label="y", score_a="a", score_b="b", eligible="eligible", tier="tier", cluster="gene",
                  bootstrap=150, seed=3).to_dict()
    assert rep["groups"][0]["point"] == api["groups"][0]["point"]
    assert rep["groups"][0]["ci95"] == api["groups"][0]["ci95"]
    md = open(prefix + ".md", encoding="utf-8").read()
    for text in ("## Denominators", "W used", "Identification interval", "Outcome under the paper's four-way rule"):
        assert text in md
    tsv = open(prefix + ".tsv", encoding="utf-8").read().splitlines()
    head, first = tsv[0].split("\t"), tsv[1].split("\t")
    assert float(first[head.index("D_target")]) == rep["groups"][0]["point"]["D_target"]  # full precision


def test_tsv_csv_gz_and_parquet_give_one_answer(tmp_path):
    data = rows(seed=1)
    ref, _ = run(tmp_path, write(str(tmp_path / "t.tsv"), data), name="tsv")
    gz, _ = run(tmp_path, write(str(tmp_path / "t.csv.gz"), data, sep=","), name="gz")
    assert gz["groups"][0]["point"] == ref["groups"][0]["point"]
    assert gz["groups"][0]["ci95"] == ref["groups"][0]["ci95"]
    pd = pytest.importorskip("pandas")
    pytest.importorskip("pyarrow")
    frame = pd.DataFrame(data, columns=HEAD)
    frame.to_parquet(tmp_path / "t.parquet")
    pq, _ = run(tmp_path, str(tmp_path / "t.parquet"), name="pq")
    assert pq["groups"][0]["point"] == ref["groups"][0]["point"]


def test_groups_add_a_mean_row(tmp_path):
    table = write(str(tmp_path / "t.tsv"), rows())
    rep, prefix = run(tmp_path, table, "--by", "split")
    assert [g["group"] for g in rep["groups"]] == ["0", "1"]
    assert rep["mean_over_groups"]["sign_persists"].endswith("/2")
    lines = open(prefix + ".tsv", encoding="utf-8").read().splitlines()
    assert [ln.split("\t")[0] for ln in lines[1:]] == ["0", "1", "mean"]


def test_target_counts_and_the_denominator_warning(tmp_path):
    table = write(str(tmp_path / "t.tsv"), rows())
    rep, prefix = run(tmp_path, table, "--target-counts", "1000", "9000", "--ap-share", "0.5")
    g = rep["groups"][0]
    assert g["point"]["W"] == 0.9 and g["denominators"]["W_used_source"] == "target counts"
    assert g["ap_share"] == 0.5 and "G_AP" in g["point"]
    assert "differs from the target's" in open(prefix + ".md", encoding="utf-8").read()


def test_endpoints(tmp_path):
    rng = np.random.default_rng(5)
    path = str(tmp_path / "pairs.tsv")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("p1\tp2\ty\teligible\ta\tb\n")
        for y, e, mu in (("1", "", 1.0), ("0", "1", 0.0), ("0", "0", 0.5)):
            for _ in range(150):
                fh.write(f"P{rng.integers(60)}\tP{rng.integers(60)}\t{y}\t{e}\t{rng.normal(mu, 1)!r}\t"
                         f"{rng.normal(mu / 2, 1)!r}\n")
    prefix = str(tmp_path / "e")
    assert main(["compare", path, "--label", "y", "--score-a", "a", "--score-b", "b", "--eligible", "eligible",
                 "--endpoints", "p1", "p2", "--target-w", "0.92", "--bootstrap", "100", "--out", prefix]) == 0
    g = json.load(open(prefix + ".json", encoding="utf-8"))["groups"][0]
    assert g["bootstrap"]["scheme"] == "endpoints" and g["denominators"]["units_in_input"] <= 60


def boundary_report(tmp_path, rows_, *w_args):
    """Run the command line on rows (y, eligible, a, b); return the JSON point values and the report."""
    path = tmp_path / "b.tsv"
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("y\teligible\ta\tb\n" + "".join(f"{y}\t{e}\t{a!r}\t{b!r}\n" for y, e, a, b in rows_))
    prefix = str(tmp_path / "b")
    assert main(["compare", str(path), "--label", "y", "--score-a", "a", "--score-b", "b", "--eligible",
                 "eligible", *w_args, "--out", prefix]) == 0
    with open(prefix + ".json", encoding="utf-8") as fh:
        point = json.load(fh)["groups"][0]["point"]
    with open(prefix + ".md", encoding="utf-8") as fh:
        return point, fh.read()


HALF = [("1", "", 1.0, 0.5), ("0", "1", 0.1, 0.1), ("0", "1", 0.2, 0.9)]  # Delta_O = 0.5
ONE = [("1", "", 1.0, 0.0), ("0", "1", 0.1, 0.1), ("0", "1", 0.2, 0.2)]   # Delta_O = 1


@pytest.mark.parametrize("data,w_args,swap,line", [
    (HALF, ["--target-counts", "2", "1"], False, "is equal to that"),
    (HALF, ["--target-counts", "2", "1"], True, "is equal to that"),
    (HALF, ["--target-w", "0.3333333333333333"], False, "is equal to that"),
    (ONE, ["--target-counts", "1", "1"], False, "W = 0.5: even |Δ_O| = 1 would leave a tie possible"),
    (ONE, ["--target-w", "0.5"], True, "W = 0.5: even |Δ_O| = 1 would leave a tie possible")])
def test_report_at_the_boundary_allows_a_tie(tmp_path, data, w_args, swap, line):
    rows_ = [(y, e, b, a) if swap else (y, e, a, b) for y, e, a, b in data]
    p, md = boundary_report(tmp_path, rows_, *w_args)
    assert (p["id_hi"] == 0.0 and p["id_lo"] < 0) if swap else (p["id_lo"] == 0.0 and p["id_hi"] > 0)
    assert "It excludes zero" not in md and "leads on the target" not in md
    assert f"One endpoint is zero: {'b' if swap else 'a'} cannot trail on the target, but a tie is allowed" in md
    assert line in md


def test_report_just_above_the_boundary_names_the_leader(tmp_path):
    rows_ = [("1", "", 1.0, 0.4925)] + [("0", "1", 0.0, k / 200) for k in range(200)]  # Delta_O = 0.505
    p, md = boundary_report(tmp_path, rows_, "--target-counts", "2", "1")
    assert p["id_lo"] > 0
    assert "It excludes zero: a leads on the target" in md and "is above that" in md


@pytest.mark.parametrize("extra,message", [
    (["--label", "label"], "not in"),
    (["--target-counts", "1", "2", "--target-w", "0.5"], "not both"),
    (["--cluster", "", "--bootstrap", "10"], "--bootstrap needs"),
])
def test_errors_exit_with_code_2(tmp_path, capsys, extra, message):
    table = write(str(tmp_path / "t.tsv"), rows())
    args = ["compare", table, "--label", "y", "--score-a", "a", "--score-b", "b", "--eligible", "eligible"]
    assert main(args + extra) == 2
    assert message in capsys.readouterr().err


def test_missing_file(tmp_path, capsys):
    assert main(["compare", str(tmp_path / "none.tsv"), "--label", "y", "--score-a", "a", "--score-b", "b",
                 "--eligible", "e"]) == 2
    assert "negscope:" in capsys.readouterr().err


def test_report_to_stdout(tmp_path, capsys):
    table = write(str(tmp_path / "t.tsv"), rows())
    assert main(["compare", table, "--label", "y", "--score-a", "a", "--score-b", "b", "--eligible", "eligible"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("# negscope: a vs b") and "Outcome labels need bootstrap intervals" in out


def test_selftest_command(capsys):
    assert main(["selftest"]) == 0
    assert "7 groups of checks passed" in capsys.readouterr().out


def test_selftest_prints_on_a_legacy_console(tmp_path):
    import negscope
    src = os.path.dirname(os.path.dirname(os.path.abspath(negscope.__file__)))
    env = dict(os.environ, PYTHONPATH=src, PYTHONIOENCODING="cp1252")
    out = subprocess.run([sys.executable, "-m", "negscope", "selftest"], capture_output=True, env=env)
    assert out.returncode == 0, out.stderr.decode("utf-8", "replace")


def test_python_dash_m(tmp_path):
    import negscope
    src = os.path.dirname(os.path.dirname(os.path.abspath(negscope.__file__)))
    env = dict(os.environ, PYTHONPATH=src + os.pathsep + os.environ.get("PYTHONPATH", ""))
    out = subprocess.run([sys.executable, "-m", "negscope", "--help"], capture_output=True, text=True, env=env)
    assert out.returncode == 0 and "compare" in out.stdout
