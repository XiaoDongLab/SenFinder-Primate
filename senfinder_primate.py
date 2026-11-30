"""Score one bulk RNA-seq library with the frozen SenFinder-Primate model."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median
import sys


SPECIES = ("Hu", "Ch", "Bo", "Go", "Ba", "Rh", "Ma")
MODEL_DIR = Path(__file__).resolve().parent / "model"


def table_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def load_model(species):
    metadata = json.loads((MODEL_DIR / "model.json").read_text(encoding="utf-8"))
    mapping = {row["gene_id"]: row[species] for row in table_rows(MODEL_DIR / "required-gene-map.tsv")}
    reference = {
        mapping[row["gene"]]: float(row["log_geometric_mean"])
        for row in table_rows(MODEL_DIR / "normalization-reference.tsv")
    }
    predictors = [
        (mapping[row["gene"]], float(row["coefficient"]), float(row["center"]), float(row["scale"]))
        for row in table_rows(MODEL_DIR / "coefficients.tsv")
    ]
    return metadata, reference, predictors


def read_counts(path, required):
    counts = {}
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if len(header) != len(set(header)) or not {"gene_id", "expected_count"}.issubset(header):
            raise ValueError("expected a TSV header with unique gene_id and expected_count columns")
        gene_col = header.index("gene_id")
        count_col = header.index("expected_count")
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"line {reader.line_num}: expected {len(header)} columns, got {len(row)}")
            gene = row[gene_col]
            if not gene.strip():
                raise ValueError(f"line {reader.line_num}: empty gene_id")
            if gene in seen:
                raise ValueError(f"line {reader.line_num}: duplicate gene_id {gene!r}")
            seen.add(gene)
            try:
                count = float(row[count_col])
            except ValueError:
                count = math.nan
            if not math.isfinite(count) or count < 0:
                raise ValueError(f"line {reader.line_num}: expected a finite nonnegative count for {gene!r}")
            if gene in required:
                counts[gene] = count
    missing = required - counts.keys()
    if missing:
        preview = ", ".join(sorted(missing)[:8])
        raise ValueError(f"missing {len(missing)} required gene IDs (first IDs: {preview}); "
                         "check the selected species and reference annotation")
    return counts


def score_counts(counts, reference, predictors, intercept):
    log_factor = median(
        math.log(counts[gene]) - mean if counts[gene] > 0 else -math.inf
        for gene, mean in reference.items()
    )
    try:
        factor = math.exp(log_factor)
    except OverflowError as error:
        raise ValueError("invalid normalization size factor (must be finite and positive)") from error
    if not math.isfinite(factor) or factor <= 0:
        raise ValueError("invalid normalization size factor (must be finite and positive)")

    terms = []
    for gene, coefficient, center, scale in predictors:
        count = counts[gene]
        normalized = count / factor
        log_count = math.log1p(normalized) if math.isfinite(normalized) else math.log(count) - math.log(factor)
        terms.append(coefficient * (log_count - center) / scale)
    logit = intercept + math.fsum(terms)
    if logit >= 0:
        return 1 / (1 + math.exp(-logit))
    odds = math.exp(logit)
    return odds / (1 + odds)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", required=True, choices=SPECIES, help="Species of the RSEM reference")
    parser.add_argument("--input", required=True, type=Path, help="One RSEM gene-level TSV file")
    args = parser.parse_args()

    try:
        model, reference, predictors = load_model(args.species)
        required = reference.keys() | {gene for gene, *_ in predictors}
        counts = read_counts(args.input, required)
        score = score_counts(counts, reference, predictors, model["intercept"])
    except (OSError, ValueError, csv.Error, KeyError) as error:
        parser.exit(1, f"error: {error}\n")

    call = "Yes" if score >= model["decision_threshold"] else "No"
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(("sample_id", "species", "senescence_score", "senescence_call"))
    writer.writerow((args.input.name, args.species, score, call))


if __name__ == "__main__":
    main()
