"""Batch output: one self-contained HTML file, plus the tabular formats pipelines read.

The HTML is deliberately one file with no external requests, no fonts and no scripts,
so it can be forwarded to whoever holds the compute budget and still work. The CSV/TSV
and JSON writers exist so a screening pipeline can keep its own target table and gain
columns, rather than being asked to adopt anything new.
"""

from __future__ import annotations

import csv
import html
import json
from datetime import UTC, datetime
from pathlib import Path

from flexflag import __version__
from flexflag.batch import CHECK_NAME, Budget, Row, summary_lines
from flexflag.check import RULE

POSITION = "Runs after structure retrieval, before docking."

LIMITS = [
    "flexflag flags risk. It does not predict the other conformation, does not run "
    "docking, and makes no claim about any compound.",
    f"The bands are empirical. Each rate is the fraction of pockets in that band that "
    f"reshaped by more than {RULE['threshold_A']:g} Å between an empty and a bound "
    f"crystal structure: {RULE['n_apobind']} APObind pockets (discovery) and "
    f"{RULE['n_external']} PDB-2019+ pockets released after AlphaFold2's training "
    "cutoff (external, frozen rule). They are not probabilities for a target unlike those.",
    f"Discrimination is moderate: AUROC {RULE['external_auroc_site_plddt']['value']:.2f} "
    f"[{RULE['external_auroc_site_plddt']['ci95'][0]:.2f}, "
    f"{RULE['external_auroc_site_plddt']['ci95'][1]:.2f}] on the external set. Even in the "
    "riskiest band about three in four pockets do not move more than "
    f"{RULE['threshold_A']:g} Å.",
    "The pocket definition drives the answer. Rows marked 'detected' had no pocket "
    "supplied, and a different pocket gives a different verdict.",
    "Known blind spot: a rigid, well-predicted domain closing over a pocket. Adenylate "
    "kinase moves 6 Å and scores 'moderate'.",
    "The rule is frozen (flexflag/rule.json) and was not retuned for this run.",
]

CSV_FIELDS = [
    "rank",
    "target",
    "uniprot",
    "structure",
    "check",
    "verdict",
    "band",
    "band_range",
    "pocket_plddt",
    "protein_plddt",
    "n_pocket_residues",
    "pocket_source",
    "pocket_detected",
    "band_rate_external",
    "band_rate_discovery",
    "smoothed_estimate",
    "recommended_action",
    "flagged_for_ensemble",
    "error",
]


def row_record(row: Row, rank: int) -> dict:
    """One flat record per target: what the CSV, the JSON and `annotate` all share."""
    rep, check = row.report, row.checks[0]
    band = row.band
    external = RULE["bands"]["external"][band] if band is not None else {}
    discovery = RULE["bands"]["apobind"][band] if band is not None else {}
    return {
        "rank": rank,
        "target": row.target.key,
        "uniprot": row.target.uniprot or "",
        "structure": row.target.structure or "",
        "check": check.name,
        "verdict": check.verdict,
        "band": "" if band is None else band + 1,
        "band_range": external.get("band", ""),
        "pocket_plddt": "" if not rep or rep.pocket_plddt is None else round(rep.pocket_plddt, 1),
        "protein_plddt": "" if not rep else round(rep.protein_plddt, 1),
        "n_pocket_residues": len(row.residues_shown) or "",
        "pocket_source": row.pocket.provenance if row.pocket else "",
        "pocket_detected": "" if not row.pocket else str(row.pocket.detected).lower(),
        "band_rate_external": round(external["frac_gt_2A"], 3) if external else "",
        "band_rate_discovery": round(discovery["frac_gt_2A"], 3) if discovery else "",
        "smoothed_estimate": (
            "" if not rep or rep.probability is None else round(rep.probability, 3)
        ),
        "recommended_action": check.action,
        "flagged_for_ensemble": str(row.flagged).lower(),
        "error": row.error or "",
    }


def records(rows: list[Row]) -> list[dict]:
    return [row_record(row, i + 1) for i, row in enumerate(rows)]


def write_csv(rows: list[Row], path: Path, delimiter: str = ",") -> Path:
    with Path(path).open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_FIELDS, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(records(rows))
    return Path(path)


def meta(bud: Budget, ensemble_bands: int) -> dict:
    return {
        "tool": "flexflag",
        "version": __version__,
        "position": POSITION,
        "generated_utc": datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC"),
        "label": RULE["description"],
        "threshold_A": RULE["threshold_A"],
        "rule_frozen": True,
        "ensemble_bands": ensemble_bands,
        "ensemble_bands_note": "a budget policy chosen by the caller, not part of the rule",
        "cost_per_ensemble": bud.cost_per_ensemble,
        "cost_unit": bud.unit,
        "cost_assumption": bud.assumption,
        "limits": LIMITS,
    }


def write_json(rows: list[Row], bud: Budget, ensemble_bands: int, path: Path) -> Path:
    payload = {
        "meta": meta(bud, ensemble_bands),
        "summary": summary_lines(rows, bud, ensemble_bands),
        "targets": [
            dict(rec, pocket_residues=row.residues_shown)
            for rec, row in zip(records(rows), rows, strict=True)
        ],
    }
    Path(path).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return Path(path)


def write_annotated(rows: list[Row], path: Path, header: list[str], delimiter: str = ",") -> Path:
    """The caller's own table, with flexflag columns appended. Nothing is removed.

    Rows come back in the order they were given, because a pipeline may line this file
    up against another one. The ranking is kept as the `flexflag_rank` column.
    """
    added = [
        "flexflag_rank",
        "flexflag_verdict",
        "flexflag_band",
        "flexflag_action",
        "flexflag_pocket_plddt",
        "flexflag_pocket_source",
        "flexflag_band_rate_external",
        "flexflag_note",
    ]
    fields = list(header) + [c for c in added if c not in header]
    with Path(path).open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter=delimiter, extrasaction="ignore")
        writer.writeheader()
        pairs = sorted(zip(records(rows), rows, strict=True), key=lambda pr: pr[1].target.order)
        for rec, row in pairs:
            out = dict(row.target.extra)
            out.update(
                {
                    "flexflag_rank": rec["rank"],
                    "flexflag_verdict": rec["verdict"],
                    "flexflag_band": rec["band"],
                    "flexflag_action": rec["recommended_action"],
                    "flexflag_pocket_plddt": rec["pocket_plddt"],
                    "flexflag_pocket_source": rec["pocket_source"],
                    "flexflag_band_rate_external": rec["band_rate_external"],
                    "flexflag_note": rec["error"] or "risk flag only; not a conformation",
                }
            )
            writer.writerow(out)
    return Path(path)


# ----------------------------------------------------------------------- HTML

CSS = """
:root { --ink:#15202b; --muted:#5b6b7a; --line:#dde3e9; --bg:#ffffff; --panel:#f6f8fa; }
* { box-sizing:border-box; }
body { margin:0; padding:28px 20px 60px; background:var(--bg); color:var(--ink);
  font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
main { max-width:1080px; margin:0 auto; }
h1 { font-size:21px; margin:0 0 2px; }
h2 { font-size:15px; margin:30px 0 8px; text-transform:uppercase; letter-spacing:.06em;
  color:var(--muted); }
p { margin:6px 0; }
.sub { color:var(--muted); font-size:13px; }
.panel { background:var(--panel); border:1px solid var(--line); border-radius:8px;
  padding:14px 16px; margin:16px 0; }
.headline { font-size:16px; font-weight:600; margin:0 0 8px; }
table { width:100%; border-collapse:collapse; font-size:13.5px; }
th, td { text-align:left; padding:8px 9px; border-bottom:1px solid var(--line);
  vertical-align:top; }
th { font-size:11.5px; text-transform:uppercase; letter-spacing:.05em; color:var(--muted);
  border-bottom:1.5px solid #c6cfd8; white-space:nowrap; }
td.num { text-align:right; font-variant-numeric:tabular-nums; white-space:nowrap; }
.tag { display:inline-block; padding:2px 8px; border-radius:999px; font-size:11.5px;
  font-weight:600; white-space:nowrap; }
.b1 { background:#7a1f12; color:#fff; } .b2 { background:#d1603d; color:#fff; }
.b3 { background:#f0d9a8; color:#4a3b14; } .b4 { background:#d7e6d2; color:#2b4a24; }
.b5 { background:#eef2f5; color:#44525f; } .bx { background:#eef2f5; color:#8a97a3; }
.act { font-weight:600; } .act.go { color:#7a1f12; } .act.no { color:#2b4a24; }
.act.na { color:var(--muted); font-weight:400; }
.src { color:var(--muted); font-size:12px; }
.det { color:#8a4b00; }
ul { margin:6px 0; padding-left:20px; } li { margin:4px 0; }
footer { margin-top:28px; color:var(--muted); font-size:12.5px; }
code { font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; font-size:12.5px; }
"""

BAND_CLASS = {0: "b1", 1: "b2", 2: "b3", 3: "b4", 4: "b5"}


def _esc(value) -> str:
    return html.escape(str(value), quote=True)


def _action_class(row: Row) -> str:
    if row.report is None or row.band is None:
        return "na"
    return "go" if row.flagged else "no"


def _table(rows: list[Row]) -> list[str]:
    out = [
        "<table><thead><tr>",
        "<th>#</th><th>Target</th><th>Check</th><th>Verdict</th>",
        "<th>Pocket pLDDT</th><th>Pocket</th>",
        "<th>Observed in this band</th><th>Recommended action</th>",
        "</tr></thead><tbody>",
    ]
    for i, row in enumerate(rows, 1):
        rep = row.report
        span = f' rowspan="{len(row.checks)}"' if len(row.checks) > 1 else ""
        name = _esc(row.target.key)
        if row.target.uniprot and row.target.uniprot != row.target.key:
            name += f'<div class="src">{_esc(row.target.uniprot)}</div>'
        if rep and rep.description:
            name += f'<div class="src">{_esc(rep.description)}</div>'
        pocket = "—"
        if row.pocket:
            kind = "detected" if row.pocket.detected else "supplied"
            cls = ' class="det"' if row.pocket.detected else ""
            pocket = (
                f"{len(row.residues_shown)} residues, <span{cls}>{kind}</span>"
                f'<div class="src">{_esc(row.pocket.provenance)}</div>'
            )
        for j, check in enumerate(row.checks):
            cls = BAND_CLASS.get(check.band, "bx")
            plddt = f"{rep.pocket_plddt:.1f}" if rep and rep.pocket_plddt is not None else "—"
            whole = f'<div class="src">{rep.protein_plddt:.1f} whole</div>' if rep else ""
            out += [
                "<tr>",
                f'<td class="num"{span}>{i}</td>' if j == 0 else "",
                f"<td{span}>{name}</td>" if j == 0 else "",
                f"<td>{_esc(check.name)}</td>",
                f'<td><span class="tag {cls}">{_esc(check.verdict)}</span>'
                f'<div class="src">{_esc(check.detail)}</div></td>',
                f'<td class="num">{plddt}{whole}</td>',
                f"<td{span}>{pocket}</td>" if j == 0 else "",
                f'<td class="src">{_esc(check.evidence) or "—"}</td>',
                f'<td class="act {_action_class(row)}">{_esc(check.action)}</td>',
                "</tr>",
            ]
    out.append("</tbody></table>")
    return out


def render_html(rows: list[Row], bud: Budget, ensemble_bands: int, title: str) -> str:
    info = meta(bud, ensemble_bands)
    summary = summary_lines(rows, bud, ensemble_bands)
    parts = [
        "<!doctype html>",
        '<html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        f"<title>{_esc(title)}</title><style>{CSS}</style></head><body><main>",
        f"<h1>{_esc(title)}</h1>",
        f'<p class="sub">{_esc(POSITION)} '
        f"flexflag {_esc(info['version'])} · {_esc(info['generated_utc'])} · "
        f"check: {_esc(CHECK_NAME)}</p>",
        '<div class="panel">',
        f'<p class="headline">{_esc(summary[0])}</p>',
    ]
    parts += [f"<p>{_esc(line)}</p>" for line in summary[1:] if line]
    parts += ["</div>", "<h2>Targets, riskiest first</h2>"]
    parts += _table(rows)
    parts += [
        "<h2>What this is, and what it is not</h2>",
        "<ul>",
        *[f"<li>{_esc(item)}</li>" for item in LIMITS],
        "</ul>",
        "<footer>",
        f"<p>Label: {_esc(info['label'])}</p>",
        "<p>Reproduce a row with "
        "<code>flexflag check &lt;accession&gt; --from-pdb &lt;entry&gt;</code>. "
        "Method, datasets and stress tests: the flexflag README.</p>",
        "</footer></main></body></html>",
    ]
    return "\n".join(p for p in parts if p) + "\n"


def write_html(rows: list[Row], bud: Budget, ensemble_bands: int, path: Path, title: str) -> Path:
    Path(path).write_text(render_html(rows, bud, ensemble_bands, title), encoding="utf-8")
    return Path(path)


# ------------------------------------------------- stamping a receptor structure

REMARK = "REMARK 999 FLEXFLAG "

# A PDB file is read by tools that assume plain ASCII, so the typography the terminal and
# the HTML use is spelled out here instead.
ASCII = {"–": "-", "—": "-", "·": "-", "Å": "A", "→": "->"}


def _ascii(text: str) -> str:
    for char, plain in ASCII.items():
        text = text.replace(char, plain)
    return text.encode("ascii", "replace").decode("ascii")


def remark_lines(row: Row) -> list[str]:
    """The verdict as PDB REMARK 999 records, so it travels with the receptor file."""
    check = row.checks[0]
    rec = row_record(row, 0)
    text = [
        f"VERSION {__version__}; RUNS AFTER STRUCTURE RETRIEVAL, BEFORE DOCKING",
        f"CHECK: {check.name.upper()}",
        f"VERDICT: {check.verdict.upper()}"
        + (f" (BAND {rec['band']} OF 5, {rec['band_range']} POCKET PLDDT)" if rec["band"] else ""),
        f"POCKET: {rec['n_pocket_residues'] or 0} RESIDUES, "
        f"{(row.pocket.provenance if row.pocket else 'none').upper()}",
        f"POCKET PLDDT {rec['pocket_plddt'] or '-'}, WHOLE PROTEIN {rec['protein_plddt'] or '-'}",
        f"ACTION: {check.action.upper()}",
        "RISK FLAG ONLY: NOT A PREDICTION OF THE OTHER CONFORMATION",
    ]
    if rec["band"]:
        text.insert(
            3,
            f"OBSERVED IN THIS BAND: {float(rec['band_rate_external']) * 100:.0f}% OF UNSEEN "
            f"PDB-2019+ POCKETS MOVED > {RULE['threshold_A']:g} A",
        )
    if row.error:
        text.append(f"NOT FLAGGED: {row.error.upper()}")
    out = []
    for raw in text:
        line = _ascii(raw)
        while len(line) > 80 - len(REMARK):
            cut = line.rfind(" ", 0, 80 - len(REMARK))
            out.append(REMARK + line[:cut])
            line = line[cut + 1 :]
        out.append(REMARK + line)
    out += _residue_records(row.residues_shown)
    return out


def _residue_records(residues: list[int]) -> list[str]:
    """POCKET RESIDUES records, broken between residue numbers and never inside one."""
    prefix = REMARK + "POCKET RESIDUES "
    width, out, line = 80 - len(prefix), [], ""
    for number in residues:
        piece = str(number) if not line else f",{number}"
        if len(line) + len(piece) > width:
            out.append(prefix + line)
            line = str(number)
        else:
            line += piece
    if line:
        out.append(prefix + line)
    return out


def stamp_structure(row: Row, out_dir: Path) -> Path:
    """Write a copy of the receptor carrying the verdict in REMARK 999 records.

    A PDB input is copied verbatim with the records inserted, so the coordinate lines
    are byte-for-byte the originals. An mmCIF input is converted to PDB by gemmi
    (coordinates to the PDB format's three decimal places).
    """
    src = Path(row.target.structure)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / (src.name.split(".")[0] + ".flexflag.pdb")
    marks = remark_lines(row)
    if src.suffix.lower() in (".pdb", ".ent"):
        lines = src.read_text(encoding="utf-8", errors="replace").splitlines()
        after = ("HEADER", "TITLE", "REMARK")
        head = max((i + 1 for i, ln in enumerate(lines) if ln[:6].strip() in after), default=0)
        out.write_text("\n".join(lines[:head] + marks + lines[head:]) + "\n", encoding="utf-8")
        return out
    import gemmi

    st = gemmi.read_structure(str(src))
    st.setup_entities()
    st.raw_remarks = marks + list(st.raw_remarks)
    st.write_pdb(str(out))
    return out
