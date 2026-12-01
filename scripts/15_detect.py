"""Does the built-in geometric pocket detector hold up? Same harness as R6.

    python scripts/15_detect.py [--workers 16] [--top-k 3]

`flexflag batch` over a bare accession has to find a pocket. Its first choice is a
ligand-bound PDB entry of the same protein, which is the definition everything in this
repo was measured with. When the protein has never been solved with anything bound, it
falls back to `flexflag/pockets.py`: the most buried cavity on the AlphaFold model, by
a LIGSITE-style grid scan, with no ligand information at all.

That fallback had no number attached to it, so this script measures it exactly as
scripts/10_p2rank.py measures P2Rank, against the same true pockets and the same
labels, so the two ligand-free modes can be read side by side:

* how often the detector's cavity recovers the real ligand pocket, and
* what the frozen pocket-pLDDT rule scores when fed the detected pocket instead.

Nothing is tuned here and nothing is refitted. The true pockets are read from
results/robustness/pockets.json when it exists (AlphaFold residue numbers of each 5 A
pocket), which saves downloading any PDB entry; otherwise they are computed from the
apo-holo pair exactly as scripts/10_p2rank.py computes them. Writes
results/robustness/detect.{csv,md}.
"""

import argparse
import importlib.util
import json

import numpy as np
import pandas as pd

from flexflag.config import LARGE_CHANGE_A, ROOT
from flexflag.data import alphafold
from flexflag.data.apoholo import structure_path
from flexflag.evaluate import RESULTS, SEED
from flexflag.labels import align_indices, one_letter, protein_residues, read_model, site_rmsd
from flexflag.pockets import geometric_pocket

OUT = RESULTS / "robustness"
POCKETS = OUT / "pockets.json"
MIN_COVERAGE = 0.5  # the same "recovered" bar R6 uses


def true_pocket(row) -> set[int]:
    """The 5 A ligand pocket on AlphaFold residue numbers. Same code path as R6.

    Only reached when pockets.json has no entry for this protein, because it needs the
    apo and holo entries themselves.
    """
    lab = site_rmsd(
        structure_path(row.holo_id), [row.holo_chain], structure_path(row.apo_id), [row.apo_chain]
    )
    holo_res = protein_residues(read_model(structure_path(row.holo_id)).find_chain(row.holo_chain))
    af_res = protein_residues(read_model(alphafold.model_path(row.uniprot))[0])
    to_af = align_indices(one_letter(holo_res), one_letter(af_res))
    return {af_res[to_af[i]].seqid.num for i in lab.site_indices if i in to_af}


def _robustness():
    """scripts/08_robustness.py, for its cluster-bootstrap AUROC."""
    spec = importlib.util.spec_from_file_location("rob", ROOT / "scripts" / "08_robustness.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--top-k", type=int, default=3, help="cavities ranked by volume to try")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    truth_all = json.loads(POCKETS.read_text(encoding="utf-8")) if POCKETS.exists() else {}
    if not truth_all:
        print(f"{POCKETS.name} not found; computing true pockets from the apo-holo pairs")
    sets = {
        "apobind": (RESULTS / "dataset.csv", RESULTS / "clusters.csv"),
        "external": (RESULTS / "external" / "dataset.csv", RESULTS / "external" / "clusters.csv"),
    }
    top_k = args.top_k

    def per_protein(name: str, row) -> dict:
        out = {"uniprot": row.uniprot, "site_rmsd": row.site_rmsd}
        truth = set(truth_all.get(f"{name}|{row.uniprot}", []))
        if not truth:
            try:
                truth = true_pocket(row)
            except Exception as e:
                return {**out, "n_true": 0, "error": f"true pocket: {type(e).__name__}: {e}"[:120]}
        out["n_true"] = len(truth)
        if len(truth) < 3:
            return {**out, "error": "fewer than 3 true pocket residues"}
        try:
            model = alphafold.model_path(row.uniprot)
            plddt = alphafold.plddt(row.uniprot)
            cavities = []
            for rank in range(top_k):
                try:
                    cavities.append(set(geometric_pocket(model, rank=rank)))
                except Exception:  # fewer cavities than top_k on this model
                    break
        except Exception as e:
            return {**out, "error": f"{type(e).__name__}: {e}"[:120]}
        if not cavities:
            return {**out, "error": "no buried cavity found"}

        def mean_plddt(residues) -> float:
            inside = [n for n in residues if 1 <= n <= len(plddt)]
            return float(np.mean([plddt[n - 1] for n in inside])) if inside else np.nan

        cover = [len(c & truth) / len(truth) for c in cavities]
        best = int(np.argmax(cover))
        return {
            **out,
            "n_cavities": len(cavities),
            "n_top1": len(cavities[0]),
            "top1_coverage": cover[0],
            "best_topk_coverage": max(cover),
            "true_pocket_plddt": mean_plddt(truth),
            "top1_pocket_plddt": mean_plddt(cavities[0]),
            "best_topk_pocket_plddt": mean_plddt(cavities[best]),
        }

    rob = _robustness()
    rng = np.random.default_rng(SEED)
    lines = [
        "Ligand-free mode, built-in detector: the most buried cavity on the AlphaFold DB "
        "model (LIGSITE-style grid scan, `flexflag/pockets.py`), then the frozen "
        "pocket-pLDDT rule. Same true pockets, labels, splits and bootstrap as R6.",
        "",
    ]
    frames = []
    for name, (data_path, cl_path) in sets.items():
        data = pd.read_csv(data_path)
        from concurrent.futures import ThreadPoolExecutor

        with ThreadPoolExecutor(args.workers) as pool:
            df = pd.DataFrame(
                list(pool.map(lambda row, n=name: per_protein(n, row), data.itertuples()))
            )
        df["dataset"] = name
        frames.append(df)
        ok = df.dropna(subset=["true_pocket_plddt"])
        groups = pd.read_csv(cl_path, index_col="uniprot").cluster.loc[ok.uniprot].to_numpy()
        y = (ok.site_rmsd.to_numpy() > LARGE_CHANGE_A).astype(int)

        def row(label: str, col: str, ok=ok, y=y, groups=groups) -> str:
            r = rob.auroc_ci(y, -ok[col].to_numpy(), groups, rng)
            return (
                f"| {label} | {r['auroc']:.3f} [{r['ci95'][0]:.3f}, {r['ci95'][1]:.3f}] "
                f"| {r['n_positive']}/{r['n']} |"
            )

        failed = int(df.get("error", pd.Series(dtype=object)).notna().sum())
        lines += [
            f"### {name}: {len(ok)} proteins ({failed} failed)",
            "",
            f"- True pocket recovered (>= {MIN_COVERAGE:.0%} of its residues) by a top-{top_k} "
            f"cavity: {(ok.best_topk_coverage >= MIN_COVERAGE).mean():.1%}; by the largest "
            f"cavity: {(ok.top1_coverage >= MIN_COVERAGE).mean():.1%}",
            f"- Median cavity size: {ok.n_top1.median():.0f} residues "
            f"(median true pocket: {ok.n_true.median():.0f})",
            "",
            f"| Pocket used for the rule | AUROC (> {LARGE_CHANGE_A:g} A) | positives |",
            "|---|---|---|",
            row("True pocket (ligand-derived), reference", "true_pocket_plddt"),
            row(f"Best-overlapping top-{top_k} cavity", "best_topk_pocket_plddt"),
            row("Largest cavity, no ligand information at all", "top1_pocket_plddt"),
            "",
        ]
    pd.concat(frames).to_csv(
        OUT / "detect.csv", index=False, float_format="%.4f", lineterminator="\n"
    )
    (OUT / "detect.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
