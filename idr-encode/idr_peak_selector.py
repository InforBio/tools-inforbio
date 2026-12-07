#!/usr/bin/env python3

import argparse
import csv
import math
import re
from fractions import Fraction
from pathlib import Path


REPORTED_PEAKS = re.compile(
    r"^Number of reported peaks\s*-\s*(\d+)/(\d+)\b",
    re.MULTILINE,
)


def validate_thresholds(global_threshold, single_threshold):
    if not 0 < single_threshold <= global_threshold <= 1:
        raise ValueError(
            "Expected 0 < single-replicate IDR threshold "
            "<= global IDR threshold <= 1."
        )
    # IDR 2.0.4.2 caps the exported -log10(global IDR) at 5.
    if single_threshold < global_threshold and single_threshold < 1e-5:
        raise ValueError(
            "IDR 2.0.4.2 caps its exported score at 5. To select peaks below "
            "1e-5, run IDR with that cutoff as the global threshold and set "
            "the single-replicate threshold to the same value."
        )


def read_summary(output_dir):
    with (output_dir / "idr_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1:
        raise ValueError("Expected exactly one row in idr_summary.tsv.")
    return rows[0]


def ratio_passes(first, second, limit):
    return min(first, second) > 0 and Fraction(
        max(first, second), min(first, second)
    ) < limit


def retained_fraction(log_path, expected_count):
    match = REPORTED_PEAKS.search(log_path.read_text())
    if match is None:
        raise ValueError(f"Missing reported peak counts in {log_path}.")

    reported, compared = map(int, match.groups())
    if reported != expected_count or not 0 <= reported <= compared:
        raise ValueError(f"Inconsistent IDR peak counts in {log_path}.")

    return Fraction(reported, compared) if compared > 0 else None


def write_peaks(source, destination, idr_cutoff=None):
    min_score = -math.log10(idr_cutoff) if idr_cutoff is not None else None
    written = 0

    with source.open() as source_handle, destination.open("w") as output_handle:
        for line_number, line in enumerate(source_handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 12:
                raise ValueError(
                    f"{source}:{line_number}: expected at least 12 IDR columns."
                )

            if min_score is not None:
                # Column 12 is -log10(global IDR) in narrowPeak IDR output.
                score = float(fields[11])
                if not math.isfinite(score):
                    raise ValueError(
                        f"{source}:{line_number}: invalid global IDR score."
                    )
                if score < min_score:
                    continue

            output_handle.write("\t".join(fields[:10]) + "\n")
            written += 1

    return written


def select_peaks(args):
    summary = read_summary(args.output_dir)
    global_threshold = float(summary["idr_threshold"])
    validate_thresholds(global_threshold, args.single_replicate_threshold)

    sample = summary["sample"]
    rep1 = summary["replicate_1"]
    rep2 = summary["replicate_2"]
    nt, np, n1, n2 = (int(summary[key]) for key in ("Nt", "Np", "N1", "N2"))

    pair_passes = (
        ratio_passes(nt, np, args.max_qc_ratio)
        and ratio_passes(n1, n2, args.max_qc_ratio)
    )
    fractions = {}
    selected_replicate = "NA"

    if pair_passes:
        comparison = "true_replicates"
        reason = "both_qc_ratios_pass"
        source = (
            args.output_dir / comparison / "idr" / f"{sample}_tr_idr.txt"
        )
        final_threshold = global_threshold
        written = write_peaks(source, args.peaks)
    else:
        comparison = "self_consistency"
        self_dir = args.output_dir / comparison

        for replicate, count in ((rep1, n1), (rep2, n2)):
            log_path = (
                self_dir / replicate / "idr" / f"{sample}_{replicate}_sp_idr.log"
            )
            fractions[replicate] = retained_fraction(log_path, count)

        candidates = [
            replicate for replicate in (rep1, rep2)
            if fractions[replicate] is not None
        ]
        if not candidates:
            raise ValueError("Neither self comparison has any compared peaks.")

        selected_replicate = max(candidates, key=fractions.__getitem__)
        reason = (
            "equal_fractions_first_replicate_selected"
            if len(candidates) == 2 and fractions[rep1] == fractions[rep2]
            else "highest_available_retained_fraction"
        )
        source = (
            self_dir / selected_replicate / "idr"
            / f"{sample}_{selected_replicate}_sp_idr.txt"
        )
        final_threshold = args.single_replicate_threshold

        # A file already filtered at this exact threshold can be copied to BED.
        cutoff = final_threshold if final_threshold < global_threshold else None
        written = write_peaks(source, args.peaks, cutoff)

    report = {
        "sample": sample,
        "pair_qc": "pass" if pair_passes else "fail",
        "comparison": comparison,
        "selected_replicate": selected_replicate,
        "selection_reason": reason,
        "max_qc_ratio": float(args.max_qc_ratio),
        "rescue_ratio": summary["rescue_ratio"],
        "self_consistency_ratio": summary["self_consistency_ratio"],
        "global_idr_threshold": global_threshold,
    }
    for column, replicate in (("rep1_retained_fraction", rep1),
                              ("rep2_retained_fraction", rep2)):
        fraction = fractions.get(replicate)
        report[column] = "NA" if fraction is None else f"{float(fraction):.8f}"

    report["final_idr_threshold"] = final_threshold
    report["final_peak_count"] = written
    report["result"] = "peaks_selected" if written else "no_peaks_at_final_threshold"

    with args.report.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(report), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerow(report)


def main():
    parser = argparse.ArgumentParser(description="Select final ChIP-seq IDR peaks.")
    parser.add_argument("--validate-thresholds", action="store_true")
    parser.add_argument("--global-threshold", type=float)
    parser.add_argument("--single-replicate-threshold", type=float, required=True)
    parser.add_argument("--max-qc-ratio", type=Fraction)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--peaks", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()

    try:
        if args.validate_thresholds:
            if args.global_threshold is None:
                parser.error("--validate-thresholds requires --global-threshold.")
            validate_thresholds(args.global_threshold, args.single_replicate_threshold)
            return

        if any(value is None for value in (
            args.max_qc_ratio, args.output_dir, args.peaks, args.report
        )):
            parser.error("Selection requires --max-qc-ratio, --output-dir, "
                         "--peaks and --report.")
        if args.max_qc_ratio < 1:
            parser.error("--max-qc-ratio must be at least 1.")

        select_peaks(args)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Peak selection failed: {error}\n")


if __name__ == "__main__":
    main()
