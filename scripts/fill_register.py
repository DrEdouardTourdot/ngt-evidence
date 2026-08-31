#!/usr/bin/env python3
"""Fill the Annex I modification register from toy molecular inputs.

v0.5 of ngt-evidence. Standard library only.

The script assembles a register. It does not decide Category 1 status.
Qualification under Annex I point 1 versus point 2 is a written judgement
(technical note §3.9); the columns only record the judgement.

Annex I counts genetic modifications *introduced by NGTs* (chapeau).
A present allele therefore has an attribution, not only a presence flag:

  NGT          present and attributed to the nuclease / cisgenesis step
  somaclonal   present also in the tissue-culture regenerant control
  preexisting  present in the isogenic parent (should not reach this VCF)
  unassigned   present, neither intended/nominated nor shared with regenerant

Only present == yes AND attribution == NGT consume the Annex I budget.

Toy attribution rule (explicit, not a legal test):
  1. intended site            -> NGT
  2. allele in --regenerant   -> somaclonal
  3. nominated off-target     -> NGT
  4. otherwise                -> unassigned

A private-to-event allele is not automatically an off-target. The regenerant
excludes what it shares. It does not prove that every leftover is NGT-induced.

Counting rules encoded here (conservative defaults):
  - The three-per-CDS ceiling is Annex I point 1 only, and only for
    feature_class=exon. Introns, UTRs, regulatory and intergenic sequence
    are exempt from that ceiling. Point 2 (cisgenesis) has no CDS ceiling.
  - Points 1 and 2 both count against the monoploid ceiling of 20.
  - imputation_rule=literal is the default: each NGT row counts as 1
    against the 20. ST15275_homeolog (Council document ST 15275/23 ADD 4)
    must be justified case by case; the script then collapses a filled
    homeolog_group to one unit against the 20.
  - A complex NHEJ outcome may occupy two rows that share repair_event_id.
    The per-row sum is the conservative count; the unique-event sum is
    reported beside it (technical note §3.4).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


REGISTER_COLUMNS = [
    "mod_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant_class",
    "nt_change_length",
    "feature_class",
    "annex_I_basis",
    "repair_event_id",
    "intended",
    "nominated_ot",
    "present",
    "zygosity",
    "evidence_method",
    "evidence_ref",
    "attribution",
    "attribution_evidence",
    "technique_class",
    "entry_route",
    "cds_id",
    "counts_against_cds",
    "counts_against_20",
    "homeolog_group",
    "imputation_rule",
    "gene_pool_ok",
    "interrupts_endogenous",
    "chimeric_protein",
    "residual_insert",
    "chimerism",
    "notes",
]

ANNEX_VALUES = {"1a", "1b", "2a(i)", "2a(ii)", "2a(iii)", "."}
FEATURE_VALUES = {"exon", "intron", "regulatory", "intergenic", "UTR", "."}
POINT1 = {"1a", "1b"}
POINT2 = {"2a(i)", "2a(ii)", "2a(iii)"}

PACK_FILES = {
    "vcf": "variants_vs_isogenic_parent.vcf",
    "intended": "intended_sites.bed",
    "offtargets": "nominated_offtargets.bed",
    "assayed": "assayed_sites.tsv",
    "regenerant": "regenerant_control.vcf",
    "breeding": "breeding_log.tsv",
    "metadata": "sample_metadata.yaml",
    "flags": "event_flags.yaml",
    "out": "annex_I_register.tsv",
}

SCHEMA_PATH = Path(__file__).resolve().parent.parent / "spec" / "register_schema.json"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Populate an Annex I register from a testdata pack or explicit files."
    )
    p.add_argument(
        "--pack",
        type=Path,
        help="Directory with the conventional testdata filenames (see testdata/README.md).",
    )
    p.add_argument("--vcf", type=Path)
    p.add_argument("--intended", type=Path, help="Intended sites BED")
    p.add_argument("--offtargets", type=Path, help="Nominated OT BED")
    p.add_argument("--assayed", type=Path, help="Nominated sites assayed (TSV)")
    p.add_argument("--regenerant", type=Path, help="No-nuclease regenerant VCF")
    p.add_argument("--breeding", type=Path)
    p.add_argument("--metadata", type=Path)
    p.add_argument("--flags", type=Path, help="Event-level flags YAML")
    p.add_argument("--out", type=Path)
    p.add_argument(
        "--imputation-rule",
        default="literal",
        choices=("literal", "ST15275_homeolog"),
        help=(
            "Written into every row. Default literal = each NGT allele counts "
            "(conservative). ST15275_homeolog = Council document ST 15275/23 "
            "ADD 4; justify case by case."
        ),
    )
    args = p.parse_args()
    if args.pack:
        pack = args.pack
        for key, name in PACK_FILES.items():
            if getattr(args, key) is None:
                setattr(args, key, pack / name)
    missing = [k for k in PACK_FILES if getattr(args, k) is None]
    if missing:
        p.error("provide --pack or all of: " + ", ".join("--" + k for k in missing))
    return args


def assert_schema_alignment() -> None:
    """Fail loudly if fill_register.py and spec/register_schema.json diverge."""
    if not SCHEMA_PATH.is_file():
        return
    spec = json.loads(SCHEMA_PATH.read_text())
    props = list(spec["items"]["properties"].keys())
    if props != REGISTER_COLUMNS:
        raise RuntimeError(
            f"{SCHEMA_PATH} properties {props} != REGISTER_COLUMNS {REGISTER_COLUMNS}"
        )


def read_flat_yaml(path: Path) -> dict[str, str]:
    meta: dict[str, str] = {}
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or ":" not in line:
            continue
        key, value = line.split(":", 1)
        meta[key.strip()] = value.strip().strip('"')
    return meta


def read_bed(path: Path) -> list[dict]:
    rows = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            raise ValueError(f"{path}: need at least chrom/start/end: {raw!r}")
        rows.append(
            {
                "chrom": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
                "name": parts[3] if len(parts) > 3 else ".",
            }
        )
    return rows


def read_assayed(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for row in rows:
        missing = [k for k in ("chrom", "start", "end", "name", "method", "call") if k not in row]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        rec = {
            "chrom": row["chrom"],
            "start": int(row["start"]),
            "end": int(row["end"]),
            "name": row["name"],
            "method": row["method"],
            "call": row["call"].strip().lower(),
            "evidence_ref": row.get("evidence_ref", ".").strip() or ".",
        }
        if rec["call"] not in {"absent", "present"}:
            raise ValueError(f"{path}: call must be absent or present, got {row['call']!r}")
        out.append(rec)
    return out


def point_in_intervals(chrom: str, pos_1based: int, intervals: list[dict]) -> dict | None:
    for iv in intervals:
        if iv["chrom"] == chrom and iv["start"] < pos_1based <= iv["end"]:
            return iv
    return None


def interval_match(iv: dict, assayed: list[dict]) -> dict | None:
    for rec in assayed:
        if (
            rec["chrom"] == iv["chrom"]
            and rec["start"] == iv["start"]
            and rec["end"] == iv["end"]
        ):
            return rec
    return None


def parse_vcf_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if info == ".":
        return out
    for token in info.split(";"):
        if not token:
            continue
        if "=" in token:
            k, v = token.split("=", 1)
            out[k] = v
        else:
            out[token] = "true"
    return out


def parse_gt(parts: list[str]) -> str:
    if len(parts) < 10:
        return "."
    fmt = parts[8].split(":")
    sample = parts[9].split(":")
    if "GT" not in fmt:
        return "."
    gt = sample[fmt.index("GT")]
    return gt.replace("|", "/")


def read_vcf_records(path: Path) -> list[dict]:
    records = []
    for raw in path.read_text().splitlines():
        if not raw or raw.startswith("#"):
            continue
        parts = raw.split("\t")
        if len(parts) < 8:
            raise ValueError(f"{path}: malformed VCF line: {raw!r}")
        info = parse_vcf_info(parts[7])
        records.append(
            {
                "chrom": parts[0],
                "pos": int(parts[1]),
                "id": parts[2],
                "ref": parts[3],
                "alt": parts[4],
                "info": info,
                "zygosity": parse_gt(parts),
                "source": path.name,
            }
        )
    return records


def allele_key(rec: dict) -> tuple[str, int, str, str]:
    return rec["chrom"], rec["pos"], rec["ref"], rec["alt"]


def read_breeding_log(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def infer_entry_from_breeding(log: list[dict]) -> tuple[str, str]:
    ngt_steps = [row for row in log if row.get("ngt_step", "").lower() == "yes"]
    if not ngt_steps:
        return "unknown", "unknown"
    last = ngt_steps[-1]
    method = last.get("method", "")
    if "SDN1" in method:
        technique = "SDN1"
    elif "SDN2" in method:
        technique = "SDN2"
    elif "SDN3" in method:
        technique = "SDN3"
    elif "cisgen" in method.lower():
        technique = "cisgenesis"
    else:
        technique = "unknown"
    if method.startswith("transformation"):
        route = "transformation"
    elif method.startswith("crossing"):
        route = "crossing"
    else:
        route = "unknown"
    return technique, route


def classify_variant(ref: str, alt: str, info: dict) -> tuple[str, int]:
    """Return (variant_class, nt_change_length). Symbolic ALTs use SVLEN."""
    forced = info.get("VARCLASS", "")
    if forced:
        if "SVLEN" in info:
            return forced, abs(int(info["SVLEN"]))
        if "END" in info:
            return forced, abs(int(info.get("SVLEN", "0") or "0"))
    if alt.startswith("<"):
        svlen = abs(int(info["SVLEN"])) if "SVLEN" in info else 0
        tag = alt.strip("<>").lower()
        mapping = {
            "inv": "inversion",
            "ins": "insertion",
            "del": "deletion",
            "bnd": "translocation",
            "tra": "translocation",
        }
        return mapping.get(tag, forced or "inversion"), svlen

    if ref in {".", "N"} or alt in {".", "N"}:
        return forced or ".", 0

    lr, la = len(ref), len(alt)
    if lr == 1 and la == 1:
        return "SNV", 1
    if lr == la:
        return "substitution", lr
    if lr < la and alt.startswith(ref):
        return "insertion", la - lr
    if lr > la and ref.startswith(alt):
        return "deletion", lr - la
    return "complex_indel", abs(lr - la) if lr != la else max(lr, la)


def infer_annex(variant_class: str, nt_len: int, info: dict) -> str:
    forced = info.get("ANNEX", "")
    if forced:
        if forced not in ANNEX_VALUES:
            raise ValueError(f"ANNEX INFO tag must be one of {sorted(ANNEX_VALUES)}, got {forced!r}")
        return forced
    if variant_class in {"inversion", "translocation"}:
        return "2a(iii)"
    if variant_class == "deletion":
        return "1b"
    if variant_class in {"SNV", "substitution", "insertion"} and nt_len <= 20:
        return "1a"
    if variant_class == "complex_indel":
        return "1a" if nt_len <= 20 else "."
    return "."


def infer_feature(info: dict, cds_id: str) -> str:
    forced = info.get("FEATURE", "")
    if forced:
        if forced not in FEATURE_VALUES:
            raise ValueError(
                f"FEATURE INFO tag must be one of {sorted(FEATURE_VALUES)}, got {forced!r}"
            )
        return forced
    if cds_id not in {".", "", "true"}:
        return "exon"
    return "intergenic"


def empty_row() -> dict[str, str]:
    return {col: "." for col in REGISTER_COLUMNS}


def counts_for(
    present: str,
    attribution: str,
    annex_basis: str,
    feature_class: str,
    cds_id: str,
) -> tuple[str, str]:
    """Budget only for present alleles attributed to the NGT step.

    counts_against_cds implements Annex I point 1: ceiling of three per
    protein-coding sequence, with explicit exemption of introns and
    regulatory sequences. Point 2 has no CDS ceiling.
    """
    if present != "yes" or attribution != "NGT":
        return "0", "0"
    against_20 = "1"
    coding = feature_class == "exon" and cds_id not in {".", ""}
    against_cds = "1" if annex_basis in POINT1 and coding else "0"
    return against_cds, against_20


def apply_event_flags(row: dict, flags: dict[str, str]) -> None:
    row["residual_insert"] = flags.get("residual_insert", ".")
    row["chimerism"] = flags.get("chimerism", ".")


def attribute_present(
    intended_flag: str,
    nominated_flag: str,
    in_regenerant: bool,
) -> tuple[str, str, str]:
    """Return attribution, evidence tag, note fragment."""
    if intended_flag == "yes":
        return "NGT", "intended_site", "present intended allele; attributed to NGT"
    if in_regenerant:
        return (
            "somaclonal",
            "regenerant_VCF",
            "present in no-nuclease regenerant; excluded from Annex I budget",
        )
    if nominated_flag == "yes":
        return (
            "NGT",
            "nominated_ot_present",
            "present nominated off-target; attributed to NGT; consumes Annex I budget",
        )
    return (
        "unassigned",
        "private_to_event",
        "present only in the event, not intended/nominated; not attributed; does not consume budget",
    )


def collapse_homeologs(rows: list[dict], rule: str) -> None:
    """Under ST15275_homeolog, equivalent homeologues of one gene count as one
    against the monoploid ceiling of 20 (Council document ST 15275/23 ADD 4).
    CDS counting is unchanged: each homeologue is a distinct coding sequence.
    """
    if rule != "ST15275_homeolog":
        return
    seen: set[str] = set()
    for row in rows:
        group = row["homeolog_group"]
        if group in {".", ""}:
            continue
        if row["counts_against_20"] != "1":
            continue
        if group in seen:
            row["counts_against_20"] = "0"
            extra = "ST15275_homeolog: additional homeologue of this group not added to the 20"
            row["notes"] = f"{row['notes']}; {extra}" if row["notes"] not in {".", ""} else extra
        else:
            seen.add(group)


def size_note(annex_basis: str, variant_class: str, nt_len: int) -> str:
    if annex_basis == "1a" and variant_class in {"SNV", "substitution", "insertion", "complex_indel"} and nt_len > 20:
        return (
            "point 1(a) size ceiling (20 nt) exceeded on this row; "
            "alternative qualification under point 2 may be available (technical note §3.9)"
        )
    return ""


def build_rows(
    vcf: list[dict],
    intended: list[dict],
    offtargets: list[dict],
    assayed: list[dict],
    regenerant_keys: set[tuple[str, int, str, str]],
    technique: str,
    route: str,
    imputation_rule: str,
    flags: dict[str, str],
    vcf_path: Path,
    assayed_path: Path,
) -> list[dict]:
    rows: list[dict] = []
    seen_ot_keys: set[tuple[str, int]] = set()

    for rec in vcf:
        hit_int = point_in_intervals(rec["chrom"], rec["pos"], intended)
        hit_ot = point_in_intervals(rec["chrom"], rec["pos"], offtargets)
        if hit_ot:
            seen_ot_keys.add((hit_ot["chrom"], hit_ot["start"]))

        intended_flag = "yes" if hit_int or "INTENDED" in rec["info"] else "no"
        nominated_flag = "yes" if hit_ot or "NOMINATED_OT" in rec["info"] else "no"
        cds_id = rec["info"].get("CDS", ".")
        if cds_id == "true":
            cds_id = "."

        variant_class, nt_len = classify_variant(rec["ref"], rec["alt"], rec["info"])
        annex_basis = infer_annex(variant_class, nt_len, rec["info"])
        feature_class = infer_feature(rec["info"], cds_id)
        homeolog = rec["info"].get("HOMELOG", ".")
        repair_id = rec["info"].get("REPAIR", rec["id"] if rec["id"] != "." else f"{rec['chrom']}:{rec['pos']}")

        present = "yes"
        in_regenerant = allele_key(rec) in regenerant_keys
        attribution, attr_ev, attr_note = attribute_present(
            intended_flag, nominated_flag, in_regenerant
        )
        against_cds, against_20 = counts_for(
            present, attribution, annex_basis, feature_class, cds_id
        )

        extra = size_note(annex_basis, variant_class, nt_len)
        notes = attr_note if not extra else f"{attr_note}; {extra}"

        row_technique = rec["info"].get("TECH", technique)

        row = empty_row()
        row.update(
            {
                "mod_id": rec["id"] if rec["id"] != "." else f"{rec['chrom']}:{rec['pos']}",
                "chrom": rec["chrom"],
                "pos": str(rec["pos"]),
                "ref": rec["ref"],
                "alt": rec["alt"],
                "variant_class": variant_class,
                "nt_change_length": str(nt_len),
                "feature_class": feature_class,
                "annex_I_basis": annex_basis,
                "repair_event_id": repair_id,
                "intended": intended_flag,
                "nominated_ot": nominated_flag,
                "present": present,
                "zygosity": rec["zygosity"],
                "evidence_method": "toy_VCF",
                "evidence_ref": f"{vcf_path.name}:{rec['id']}",
                "attribution": attribution,
                "attribution_evidence": attr_ev,
                "technique_class": row_technique,
                "entry_route": route,
                "cds_id": cds_id,
                "counts_against_cds": against_cds,
                "counts_against_20": against_20,
                "homeolog_group": homeolog,
                "imputation_rule": imputation_rule,
                "gene_pool_ok": rec["info"].get("GENEPOOL", "."),
                "interrupts_endogenous": rec["info"].get("INTERRUPT", "no"),
                "chimeric_protein": rec["info"].get("CHIMERIC", "no"),
                "notes": notes,
            }
        )
        apply_event_flags(row, flags)
        rows.append(row)

    for iv in offtargets:
        key = (iv["chrom"], iv["start"])
        if key in seen_ot_keys:
            continue

        assay = interval_match(iv, assayed)
        pos = iv["end"]
        row = empty_row()

        if assay and assay["call"] == "absent":
            present = "no"
            evidence_method = assay["method"]
            evidence_ref = assay["evidence_ref"]
            if evidence_ref == ".":
                evidence_ref = f"{assayed_path.name}:{iv['name']}"
            notes = (
                "nominated off-target assayed and absent; "
                "does not consume the Annex I budget"
            )
        elif assay and assay["call"] == "present":
            present = "untested"
            evidence_method = assay["method"]
            evidence_ref = assay["evidence_ref"]
            notes = (
                "assayed_sites says present but no VCF record; "
                "left untested rather than inventing REF/ALT"
            )
        else:
            present = "untested"
            evidence_method = "none"
            evidence_ref = "."
            notes = (
                "nominated off-target with no assay and no variant call; "
                "does not consume the Annex I budget until presence is shown"
            )

        attribution = "."
        against_cds, against_20 = counts_for(present, "NGT", ".", ".", ".")
        row.update(
            {
                "mod_id": iv["name"],
                "chrom": iv["chrom"],
                "pos": str(pos),
                "ref": ".",
                "alt": ".",
                "variant_class": ".",
                "nt_change_length": ".",
                "feature_class": ".",
                "annex_I_basis": ".",
                "repair_event_id": iv["name"],
                "intended": "no",
                "nominated_ot": "yes",
                "present": present,
                "zygosity": ".",
                "evidence_method": evidence_method,
                "evidence_ref": evidence_ref,
                "attribution": attribution,
                "attribution_evidence": ".",
                "technique_class": technique,
                "entry_route": route,
                "cds_id": ".",
                "counts_against_cds": against_cds,
                "counts_against_20": against_20,
                "homeolog_group": ".",
                "imputation_rule": imputation_rule,
                "gene_pool_ok": ".",
                "interrupts_endogenous": ".",
                "chimeric_protein": ".",
                "notes": notes,
            }
        )
        apply_event_flags(row, flags)
        rows.append(row)

    collapse_homeologs(rows, imputation_rule)
    return rows


def write_register(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=REGISTER_COLUMNS,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, ".") for k in REGISTER_COLUMNS})


def summarise(rows: list[dict]) -> str:
    n = len(rows)
    n_present = sum(1 for r in rows if r["present"] == "yes")
    n_absent = sum(1 for r in rows if r["present"] == "no")
    n_untested = sum(1 for r in rows if r["present"] == "untested")
    n_ngt = sum(1 for r in rows if r["attribution"] == "NGT")
    n_soma = sum(1 for r in rows if r["attribution"] == "somaclonal")
    n_unassigned = sum(1 for r in rows if r["attribution"] == "unassigned")
    n_ot_present = sum(
        1 for r in rows if r["nominated_ot"] == "yes" and r["present"] == "yes"
    )
    budget_20 = sum(int(r["counts_against_20"]) for r in rows)
    budget_cds = sum(int(r["counts_against_cds"]) for r in rows)
    billed = [r for r in rows if r["counts_against_20"] == "1"]
    unique_events = {r["repair_event_id"] for r in billed}
    return (
        f"rows={n} present={n_present} absent={n_absent} untested={n_untested} "
        f"attribution_NGT={n_ngt} somaclonal={n_soma} unassigned={n_unassigned} "
        f"present_nominated_ot={n_ot_present} "
        f"sum(counts_against_20)={budget_20} "
        f"unique_repair_events_in_budget={len(unique_events)} "
        f"sum(counts_against_cds)={budget_cds}"
    )


def main() -> int:
    args = parse_args()
    assert_schema_alignment()
    meta = read_flat_yaml(args.metadata)
    flags = read_flat_yaml(args.flags)
    vcf = read_vcf_records(args.vcf)
    intended = read_bed(args.intended)
    offtargets = read_bed(args.offtargets)
    assayed = read_assayed(args.assayed)
    regenerant = read_vcf_records(args.regenerant)
    regenerant_keys = {allele_key(r) for r in regenerant}
    breeding = read_breeding_log(args.breeding)
    technique, route = infer_entry_from_breeding(breeding)

    rows = build_rows(
        vcf=vcf,
        intended=intended,
        offtargets=offtargets,
        assayed=assayed,
        regenerant_keys=regenerant_keys,
        technique=technique,
        route=route,
        imputation_rule=args.imputation_rule,
        flags=flags,
        vcf_path=args.vcf,
        assayed_path=args.assayed,
    )
    write_register(args.out, rows)

    sample = meta.get("sample_id", "?")
    print(f"sample={sample} technique={technique} entry_route={route}", file=sys.stderr)
    print(
        "residual_insert={0} chimerism={1} regenerant_alleles={2} imputation={3}".format(
            flags.get("residual_insert", "."),
            flags.get("chimerism", "."),
            len(regenerant_keys),
            args.imputation_rule,
        ),
        file=sys.stderr,
    )
    print(summarise(rows), file=sys.stderr)
    print(f"wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
