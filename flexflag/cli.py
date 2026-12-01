"""Command-line entry points.

flexflag check <UniProt> --residues ... | --from-pdb ...   one target, a verdict
flexflag batch <list or accessions> -o report.html          a screen, ranked
flexflag annotate targets.csv -o targets.flexflag.csv       a pipeline step
"""

from pathlib import Path

import typer

from flexflag import __version__
from flexflag.batch import (
    DEFAULT_COST_UNIT,
    DEFAULT_ENSEMBLE_BANDS,
    Target,
    assess_all,
    budget,
    number_targets,
    read_targets,
    summary_lines,
    target_from_token,
)
from flexflag.check import check, format_report, parse_residues, pocket_from_pdb
from flexflag.pockets import POCKET_MODES

app = typer.Typer(help="Flag protein pockets likely to change shape between apo and holo states.")

LIST_SUFFIXES = (".csv", ".tsv", ".txt", ".json", ".tab", ".list")


@app.callback()
def main() -> None:
    """Keep subcommands explicit."""


@app.command("check")
def check_cmd(
    uniprot: str = typer.Argument(..., help="UniProt accession, e.g. P69441"),
    residues: str = typer.Option(
        None, "--residues", "-r", help="Pocket residues, UniProt numbering: '13,31,35-38'"
    ),
    from_pdb: str = typer.Option(
        None, "--from-pdb", help="PDB ID or local mmCIF/PDB file with a bound ligand"
    ),
) -> None:
    """Risk that the pocket changes shape between empty and bound, from AlphaFold DB."""
    if residues and from_pdb:
        raise typer.BadParameter("give --residues or --from-pdb, not both")
    uniprot = uniprot.strip().upper()
    pocket, source = None, None
    try:
        if residues:
            pocket = parse_residues(residues)
        elif from_pdb:
            pocket, source = pocket_from_pdb(uniprot, from_pdb)
        report = check(uniprot, pocket, source)
    except (ValueError, LookupError) as e:
        typer.echo(f"error: {e}", err=True)
        raise typer.Exit(1) from e
    typer.echo(format_report(report))


# ---------------------------------------------------------------- shared options

HELP_POCKET_MODE = (
    "When no pocket is given: 'auto' (default) and 'ligand' borrow it from a "
    "ligand-bound PDB entry of the same protein, which is the validated definition, "
    "and decline if there is none; 'geometric' guesses at the largest buried cavity on "
    "the AlphaFold model, which is measured at AUROC 0.605 against 0.762 for a real "
    "ligand pocket, so use it knowing that; 'none' never detects a pocket."
)
HELP_BANDS = (
    "Flag this many of the five pocket-pLDDT bands, riskiest first, for ensemble "
    "sampling. A budget policy, not part of the validated rule."
)
HELP_COST = (
    "Cost of one ensemble run, in whatever unit you set with --cost-unit. The default "
    "of 1 makes the cost line read in ensemble runs, so nothing is invented."
)


def _collect(tokens: list[str]) -> tuple[list[Target], str | None, list[str]]:
    """Targets from a list file, or straight from the command line."""
    if len(tokens) == 1 and Path(tokens[0]).suffix.lower() in LIST_SUFFIXES:
        path = Path(tokens[0])
        if not path.exists():
            raise typer.BadParameter(f"{path} does not exist")
        return read_targets(path)
    return number_targets([target_from_token(t) for t in tokens]), None, []


def _assess(tokens, pocket_mode, ensemble_bands, workers, quiet):
    if pocket_mode not in POCKET_MODES:
        raise typer.BadParameter(f"--pocket-mode must be one of {', '.join(POCKET_MODES)}")
    if not 0 <= ensemble_bands <= 5:
        raise typer.BadParameter("--ensemble-bands must be between 0 and 5")
    try:
        targets, delimiter, header = _collect(tokens)
    except (ValueError, OSError) as e:
        raise typer.BadParameter(str(e)) from e
    if not targets:
        raise typer.BadParameter("no targets given")
    done = [0]

    def progress(row) -> None:
        done[0] += 1
        state = row.checks[0].verdict if not row.error else f"not flagged ({row.error[:60]})"
        typer.echo(f"[{done[0]}/{len(targets)}] {row.target.key}  {state}", err=True)

    rows = assess_all(
        targets,
        pocket_mode=pocket_mode,
        ensemble_bands=ensemble_bands,
        workers=workers,
        progress=None if quiet else progress,
    )
    return rows, delimiter, header


def _stamp(rows, stamp_dir, quiet) -> None:
    from flexflag.report import stamp_structure

    stamped, failed = 0, 0
    for row in rows:
        if not (row.target.structure and Path(row.target.structure).exists()):
            continue
        try:
            stamp_structure(row, stamp_dir)
            stamped += 1
        except Exception as e:  # a copy failing must not lose the report
            failed += 1
            if not quiet:
                typer.echo(f"  could not stamp {row.target.structure}: {e}", err=True)
    if not stamped and not failed:
        typer.echo("Nothing to stamp: no target in this list is a local structure file.")
        return
    typer.echo(
        f"Stamped {stamped} receptor copies in {stamp_dir}/ as REMARK 999 records"
        + (f" ({failed} failed)" if failed else "")
    )


@app.command("batch")
def batch_cmd(
    targets: list[str] = typer.Argument(
        ..., help="A target list (.csv/.tsv/.txt/.json), or accessions and structure paths"
    ),
    out: Path = typer.Option(
        Path("flexflag-batch.html"), "--out", "-o", help="Self-contained HTML report"
    ),
    csv_out: Path = typer.Option(None, "--csv", help="Also write the table as CSV"),
    json_out: Path = typer.Option(None, "--json", help="Also write the table as JSON"),
    pocket_mode: str = typer.Option("auto", "--pocket-mode", help=HELP_POCKET_MODE),
    ensemble_bands: int = typer.Option(DEFAULT_ENSEMBLE_BANDS, "--ensemble-bands", help=HELP_BANDS),
    cost_per_ensemble: float = typer.Option(1.0, "--cost-per-ensemble", help=HELP_COST),
    cost_unit: str = typer.Option(DEFAULT_COST_UNIT, "--cost-unit", help="Name of that unit"),
    stamp_dir: Path = typer.Option(
        None, "--stamp-dir", help="Write receptor copies carrying the verdict as REMARK 999"
    ),
    workers: int = typer.Option(8, "--workers", help="Parallel downloads"),
    title: str = typer.Option("flexflag pre-flight", "--title", help="Title of the HTML report"),
    quiet: bool = typer.Option(False, "--quiet", "-q", help="No per-target progress"),
) -> None:
    """Rank a whole target list and say where to spend ensemble compute."""
    from flexflag.report import write_csv, write_html, write_json

    rows, _, _ = _assess(targets, pocket_mode, ensemble_bands, workers, quiet)
    bud = budget(rows, cost_per_ensemble, cost_unit)
    typer.echo("")
    typer.echo("\n".join(summary_lines(rows, bud, ensemble_bands)))
    typer.echo("")
    typer.echo(f"Report: {write_html(rows, bud, ensemble_bands, out, title)}")
    if csv_out:
        typer.echo(f"Table:  {write_csv(rows, csv_out)}")
    if json_out:
        typer.echo(f"JSON:   {write_json(rows, bud, ensemble_bands, json_out)}")
    if stamp_dir:
        _stamp(rows, stamp_dir, quiet)


@app.command("annotate")
def annotate_cmd(
    targets: Path = typer.Argument(..., help="The target table your pipeline already uses"),
    out: Path = typer.Option(
        None, "--out", "-o", help="Default: <input>.flexflag.<same extension>"
    ),
    pocket_mode: str = typer.Option("auto", "--pocket-mode", help=HELP_POCKET_MODE),
    ensemble_bands: int = typer.Option(DEFAULT_ENSEMBLE_BANDS, "--ensemble-bands", help=HELP_BANDS),
    stamp_dir: Path = typer.Option(
        None, "--stamp-dir", help="Write receptor copies carrying the verdict as REMARK 999"
    ),
    html_out: Path = typer.Option(None, "--html", help="Also write the HTML report"),
    workers: int = typer.Option(8, "--workers", help="Parallel downloads"),
    quiet: bool = typer.Option(False, "--quiet", "-q", help="No per-target progress"),
) -> None:
    """One preprocessing step: your target table back, with flexflag columns added."""
    from flexflag.report import write_annotated, write_csv, write_html

    rows, delimiter, header = _assess([str(targets)], pocket_mode, ensemble_bands, workers, quiet)
    suffix = targets.suffix if targets.suffix.lower() in (".csv", ".tsv") else ".csv"
    out = out or targets.with_suffix(f".flexflag{suffix}")
    if header:
        path = write_annotated(rows, out, header, delimiter or ",")
    else:  # a plain list has no columns to carry through
        path = write_csv(rows, out, delimiter or ",")
    typer.echo(f"Annotated {len(rows)} targets -> {path}")
    if html_out:
        bud = budget(rows)
        typer.echo(
            f"Report: {write_html(rows, bud, ensemble_bands, html_out, 'flexflag pre-flight')}"
        )
    if stamp_dir:
        _stamp(rows, stamp_dir, quiet)


@app.command()
def version() -> None:
    """Print the installed version."""
    typer.echo(__version__)


if __name__ == "__main__":
    app()
