#!/usr/bin/env python3
"""
fetch_genbank.py
================
Two-stage GenBank workflow so the NCBI download happens ONCE, no matter how
many genes are extracted from it.

  download   Accession list  ->  one (optionally gzipped) multi-record GenBank file
  extract    GenBank file    ->  FASTA + metadata TSV (+ rejected TSV) for ONE gene

Examples
--------
    # Stage 1 (run once): download every record, with retries and resume
    python fetch_genbank.py download \
        --input accessions.txt --out-genbank genbank_records.gb.gz

    # Stage 2 (run once per gene): extract the CDS of one gene
    python fetch_genbank.py extract \
        --genbank genbank_records.gb.gz \
        --out-fasta F.fasta --out-tsv F_metadata.tsv --out-rejected F_rejected.tsv \
        --keywords F fusion fusion-glycoprotein \
        --country-regions country_regions.tsv \
        --max-ambig 0.01 --min-len 1 --max-len 15000 \
        --include-accessions NC_039199 NC_039231

NCBI etiquette: set NCBI_EMAIL (or pass --email) and, ideally, NCBI_API_KEY in
the environment. An API key raises the rate limit from 3 to 10 requests/second.

Requirements: biopython
"""

import argparse
import csv
import gzip
import io
import os
import re
import sys
import textwrap
import time
import zlib
from collections import Counter
from datetime import datetime
from pathlib import Path

try:
    from Bio import Entrez, SeqIO
    from Bio.SeqFeature import AfterPosition, BeforePosition
except ImportError:
    sys.exit("Biopython is not installed. Run:  pip install biopython")


# ── Configuration ─────────────────────────────────────────────────────────────

DEFAULT_BATCH_SIZE = 100       # accessions per efetch request
FASTA_LINE_WIDTH = 70

# Columns of the metadata TSV (passing records only)
METADATA_FIELDS = [
    "strain",             # <accession>_<collection_date>; FASTA header and tree tip name
    "accession",
    "version",
    "definition",
    "organism",
    "taxonomy",
    "record_length",      # length of the full GenBank record
    "sequence_length",    # length of the extracted CDS
    "molecule_type",
    "topology",
    "date_modified",      # GenBank last-modified date (LOCUS line)
    "isolate",
    "host",
    "db_xref",
    "geo_loc_name",
    "country",
    "region",
    "date",               # collection date, ISO with XX for unknown parts
    "matched_qualifier",  # "gene" or "product"
    "matched_value",      # the qualifier value that matched
    "feature_start",      # 1-based
    "feature_end",
    "feature_strand",
    "cds_partial",        # "yes" if the CDS has a '<' or '>' boundary
    "codon_start",
    "authors",
    "journal",
    "pubmed_id",
    "keywords",
    "comment",
    "ambiguity_fraction",
    "filter_status",
]

# Rejected records use a smaller set of columns plus the CDS labels seen
REJECTED_FIELDS = [
    "accession", "version", "strain", "definition", "organism", "country",
    "date", "record_length", "sequence_length", "ambiguity_fraction",
    "filter_status", "cds_labels",
]


# ── Shared helpers ────────────────────────────────────────────────────────────

def open_text(path, mode="r"):
    """Open a plain or .gz text file transparently."""
    if str(path).endswith(".gz"):
        return gzip.open(path, mode + "t", encoding="utf-8")
    return open(path, mode, encoding="utf-8", newline="" if "w" in mode else None)


def read_accessions(path):
    """Deduplicated, non-empty accession list; '#' starts a comment line."""
    seen, accessions = set(), []
    with open(path) as fh:
        for line in fh:
            acc = line.strip()
            if acc and not acc.startswith("#") and acc not in seen:
                seen.add(acc)
                accessions.append(acc)
    return accessions


def safe_text(value, missing="?"):
    """Collapse whitespace; return `missing` for None/empty."""
    if value is None:
        return missing
    result = " ".join(str(value).split())
    return result if result else missing


def norm_label(text):
    """Normalise a gene/product label for exact comparison.

    Lower-case and collapse runs of whitespace, '_' and '-' to one space, so
    'FUSION-GLYCOPROTEIN', 'fusion glycoprotein' and 'Fusion_glycoprotein' are equal.
    """
    return re.sub(r"[\s_\-]+", " ", str(text).lower()).strip()


def accession_of(record):
    """Unversioned accession (e.g. NC_039199)."""
    return record.name


# ── Stage 1: download ─────────────────────────────────────────────────────────

def salvage_partial(path):
    """Recover every COMPLETE GenBank record from a partial download.

    A process that is killed mid-write leaves a truncated final record (and, for
    .gz files, a gzip member without its end marker). Keep everything up to the
    last record terminator ('//'), rewrite the file cleanly, and return the text.
    """
    raw = Path(path).read_bytes()
    if str(path).endswith(".gz"):
        chunks, data = [], raw
        while data:
            decompressor = zlib.decompressobj(31)       # 31 = gzip container
            try:
                chunks.append(decompressor.decompress(data))
            except zlib.error:
                break
            if not decompressor.eof:                    # truncated member: keep what we got
                break
            data = decompressor.unused_data
        text = b"".join(chunks).decode("utf-8", errors="ignore")
    else:
        text = raw.decode("utf-8", errors="ignore")
    end = text.rfind("//\n")
    text = text[:end + 3] + "\n" if end != -1 else ""
    tmp = Path(path).with_name("salvage_" + Path(path).name)   # keeps the .gz suffix
    with open_text(tmp, "w") as fh:
        fh.write(text)
    os.replace(tmp, path)
    return text


def configure_entrez(email):
    email = email or os.environ.get("NCBI_EMAIL")
    if email:
        Entrez.email = email
    else:
        print("Warning: no e-mail given (--email or NCBI_EMAIL). NCBI asks that "
              "requests be identifiable and may throttle anonymous ones.",
              file=sys.stderr)
    api_key = os.environ.get("NCBI_API_KEY")
    if api_key:
        Entrez.api_key = api_key
    Entrez.max_tries = 3
    Entrez.sleep_between_tries = 5
    # NCBI allows 3 requests/s without a key and 10/s with one
    return 0.11 if api_key else 0.35


def efetch_records(ids, retries=3):
    """Fetch `ids` in one request. Returns (raw_text, [SeqRecord]) or (None, [])."""
    for attempt in range(1, retries + 1):
        handle = None
        try:
            handle = Entrez.efetch(db="nucleotide", id=",".join(ids),
                                   rettype="gb", retmode="text")
            text = handle.read()
            records = list(SeqIO.parse(io.StringIO(text), "genbank"))
            return text, records
        except Exception as exc:  # network error, HTTP error, malformed record
            wait = min(60, 2 ** attempt)
            print(f"    request for {len(ids)} id(s) failed (attempt {attempt}/{retries}): "
                  f"{exc}; retrying in {wait}s", file=sys.stderr)
            time.sleep(wait)
        finally:
            if handle is not None:
                handle.close()
    return None, []


def fetch_with_bisect(ids, delay):
    """Fetch ids; if a multi-id request keeps failing, split it so one bad
    accession cannot take its neighbours down with it."""
    text, records = efetch_records(ids)
    time.sleep(delay)
    if text is not None:
        return [(text, records)]
    if len(ids) == 1:
        return []
    mid = len(ids) // 2
    return fetch_with_bisect(ids[:mid], delay) + fetch_with_bisect(ids[mid:], delay)


def cmd_download(args):
    delay = configure_entrez(args.email)
    accessions = read_accessions(args.input)
    if not accessions:
        sys.exit("No accessions found in the input file.")
    print(f"Found {len(accessions)} unique accession(s) in {args.input}")

    out = Path(args.out_genbank)
    out.parent.mkdir(parents=True, exist_ok=True)
    # Keep the .gz suffix on the partial file so it is compressed the same way
    partial = (out.with_name(out.name[:-3] + ".partial.gz") if out.name.endswith(".gz")
               else out.with_name(out.name + ".partial"))

    def covered_by(records):
        keys = set()
        for r in records:
            keys.add(r.id)       # with version
            keys.add(r.name)     # without version
        return keys

    # Resume support: keep every complete record from an interrupted earlier run
    have = set()
    if partial.exists():
        text = salvage_partial(partial)
        have = covered_by(SeqIO.parse(io.StringIO(text), "genbank")) if text else set()
        print(f"Resuming: {partial.name} holds {len(have) // 2} complete record(s)")

    todo = [a for a in accessions if a not in have]
    print(f"{len(todo)} accession(s) still to download")

    got = set(have)
    for pass_number in (1, 2):
        if pass_number == 2:
            todo = [a for a in todo if a not in got]
            if not todo:
                break
            print(f"Second pass for {len(todo)} accession(s) missing after pass 1")
        batch_size = args.batch_size if pass_number == 1 else 20
        for start in range(0, len(todo), batch_size):
            batch = [a for a in todo[start:start + batch_size] if a not in got]
            if not batch:
                continue
            print(f"  pass {pass_number}: {start + 1}-"
                  f"{min(start + batch_size, len(todo))} of {len(todo)}")
            for text, records in fetch_with_bisect(batch, delay):
                # Open/close per batch: each batch becomes its own complete gzip member
                with open_text(partial, "a") as sink:
                    sink.write(text if text.endswith("\n") else text + "\n")
                got |= covered_by(records)

    missing = [a for a in accessions if a not in got]
    missing_path = out.with_name(out.name + ".missing.txt")
    if missing:
        missing_path.write_text("\n".join(missing) + "\n")
        msg = (f"{len(missing)} accession(s) could not be downloaded "
               f"(listed in {missing_path})")
        if not args.allow_missing:
            sys.exit(f"ERROR: {msg}. Re-run to resume, or pass --allow-missing.")
        print(f"Warning: {msg}", file=sys.stderr)
    elif missing_path.exists():
        missing_path.unlink()

    os.replace(partial, out)
    print(f"Done. {len(accessions) - len(missing)} record(s) written to {out}")


# ── Stage 2: extract ──────────────────────────────────────────────────────────

MONTHS = {name: n for n, name in enumerate(
    ("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"), start=1)}
MISSING_DATE_WORDS = {"missing", "not collected", "not applicable", "not available", "unknown", "na", "n/a"}


def _iso_date(year, month=None, day=None):
    """YYYY[-MM[-DD]] with XX for the missing parts, or None if the date does not exist."""
    try:
        datetime(int(year), int(month or 1), int(day or 1))
    except ValueError:
        return None
    if day:
        return f"{int(year):04d}-{int(month):02d}-{int(day):02d}"
    if month:
        return f"{int(year):04d}-{int(month):02d}-XX"
    return f"{int(year):04d}-XX-XX"


def standardize_collection_date(raw):
    """Normalise a GenBank collection_date to YYYY-MM-DD with XX for unknown parts.

    Accepts YYYY, YYYY-MM, YYYY-MM-DD (optionally followed by a time, e.g. 2020-01-05T10:00),
    DD-Mon-YYYY and Mon-YYYY. Month names are matched against a fixed English list, so the
    result does not depend on the system locale. Anything else (ranges such as 2019/2020,
    impossible dates, free text) returns XXXX-XX-XX; cmd_extract counts and reports those.
    """
    if not raw or not raw.strip():
        return "XXXX-XX-XX"
    s = raw.strip()
    m = re.fullmatch(r"(\d{4})(?:-(\d{1,2})(?:-(\d{1,2}))?)?(?:T.*)?", s)
    if m:
        return _iso_date(*m.groups()) or "XXXX-XX-XX"
    m = re.fullmatch(r"(?:(\d{1,2})-)?([A-Za-z]{3})-(\d{4})", s)
    if m and m.group(2).lower() in MONTHS:
        return _iso_date(m.group(3), MONTHS[m.group(2).lower()], m.group(1)) or "XXXX-XX-XX"
    return "XXXX-XX-XX"


def parse_country(geo_loc_name):
    """'USA: California' -> 'USA' (text before the first colon)."""
    if not geo_loc_name or geo_loc_name.strip() in ("", "?"):
        return "?"
    country = geo_loc_name.split(":")[0].strip()
    return country or "?"


def load_country_regions(path):
    """Read a 2-column TSV (country<TAB>region); '#' lines are comments."""
    mapping = {}
    if not path:
        return mapping
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                mapping[parts[0].strip().lower()] = parts[1].strip()
    return mapping


def source_qualifiers(record):
    """Qualifiers of the first 'source' feature (single values, '?' if absent)."""
    out = {"isolate": "?", "host": "?", "db_xref": "?", "geo_loc_name": "?",
           "collection_date": "XXXX-XX-XX", "collection_date_raw": ""}
    for feature in record.features:
        if feature.type == "source":
            q = feature.qualifiers
            out["isolate"] = " | ".join(q.get("isolate", [])) or "?"
            out["host"] = " | ".join(q.get("host", [])) or "?"
            out["db_xref"] = " | ".join(q.get("db_xref", [])) or "?"
            geo = q.get("geo_loc_name", q.get("country", []))
            out["geo_loc_name"] = geo[0] if geo else "?"
            dates = q.get("collection_date", [])
            out["collection_date_raw"] = dates[0] if dates else ""
            out["collection_date"] = standardize_collection_date(out["collection_date_raw"])
            break
    return out


def find_cds_matches(record, label_set):
    """Return (matching CDS features, every gene/product label on the record).

    A CDS matches when the normalised /gene or /product equals a normalised keyword
    EXACTLY (no substring matching).
    """
    matches, labels = [], []
    for feature in record.features:
        if feature.type != "CDS":
            continue
        pairs = [("gene", v) for v in feature.qualifiers.get("gene", [])] + \
                [("product", v) for v in feature.qualifiers.get("product", [])]
        labels.extend(v for _, v in pairs)
        for qualifier, value in pairs:
            if norm_label(value) in label_set:
                matches.append((feature, qualifier, value))
                break
    return matches, labels


def ambiguity_fraction(seq):
    """Fraction of characters that are not A, C, G or T."""
    if not seq:
        return 1.0
    return sum(1 for ch in seq if ch not in "ACGT") / len(seq)


def write_fasta_record(fh, name, seq):
    fh.write(f">{name}\n")
    for chunk in textwrap.wrap(seq, width=FASTA_LINE_WIDTH):
        fh.write(chunk + "\n")


def cmd_extract(args):
    label_set = {norm_label(k) for k in args.keywords}
    include = set(args.include_accessions)
    exclude = set(args.exclude_accessions)
    country_regions = load_country_regions(args.country_regions)

    if not Path(args.genbank).exists():
        sys.exit(f"GenBank file not found: {args.genbank}")
    if args.min_len < 1 or args.max_len < args.min_len:
        sys.exit("Need 1 <= --min-len <= --max-len")
    if not 0.0 <= args.max_ambig <= 1.0:
        sys.exit("--max-ambig must be between 0 and 1")

    for p in (args.out_fasta, args.out_tsv, args.out_rejected):
        Path(p).parent.mkdir(parents=True, exist_ok=True)

    print(f"Keywords (normalised): {sorted(label_set)}")
    print(f"Filters: ambiguity <= {args.max_ambig}, length {args.min_len}-{args.max_len}")
    if include:
        print(f"Always-include accessions (skip ambiguity/length filters): {sorted(include)}")

    status_counts = Counter()
    unmatched_labels = Counter()
    unmapped_countries = Counter()
    unparsed_dates = Counter()
    multi_match = {}          # accession -> the CDS features that matched more than once
    seen_strains = set()
    extracted_includes = set()

    with open_text(args.genbank) as gb_fh, \
            open(args.out_fasta, "w", encoding="utf-8") as fasta_fh, \
            open(args.out_tsv, "w", encoding="utf-8", newline="") as tsv_fh, \
            open(args.out_rejected, "w", encoding="utf-8", newline="") as rej_fh:

        meta_writer = csv.DictWriter(tsv_fh, fieldnames=METADATA_FIELDS,
                                     delimiter="\t", extrasaction="ignore")
        rej_writer = csv.DictWriter(rej_fh, fieldnames=REJECTED_FIELDS,
                                    delimiter="\t", extrasaction="ignore")
        meta_writer.writeheader()
        rej_writer.writeheader()

        for record in SeqIO.parse(gb_fh, "genbank"):
            acc = accession_of(record)
            ann = record.annotations
            src = source_qualifiers(record)
            country = parse_country(src["geo_loc_name"])
            strain = re.sub(r"[^A-Za-z0-9._-]+", "_", f"{acc}_{src['collection_date']}")

            row = {
                "strain": strain, "accession": acc, "version": record.id,
                "definition": safe_text(record.description),
                "organism": safe_text(ann.get("organism", "")),
                "taxonomy": "; ".join(ann.get("taxonomy", [])),
                "record_length": len(record),
                "molecule_type": ann.get("molecule_type", ""),
                "topology": ann.get("topology", ""),
                "date_modified": safe_text(ann.get("date", "")),
                "isolate": src["isolate"], "host": src["host"],
                "db_xref": src["db_xref"], "geo_loc_name": src["geo_loc_name"],
                "country": country,
                "region": country_regions.get(country.lower(), "?") if country_regions else "?",
                "date": src["collection_date"],
                "keywords": "; ".join(ann.get("keywords", [])),
                "comment": safe_text(ann.get("comment", "")),
            }
            if ann.get("references"):
                ref = ann["references"][0]
                row.update(authors=safe_text(ref.authors), journal=safe_text(ref.journal),
                           pubmed_id=safe_text(ref.pubmed_id))

            def reject(reason, labels=()):
                row["filter_status"] = reason
                row["cds_labels"] = "; ".join(sorted(set(labels)))
                rej_writer.writerow(row)
                status_counts[reason.split("=")[0].split("(")[0]] += 1

            if acc in exclude or record.id in exclude:
                reject("fail:excluded")
                continue

            matches, labels = find_cds_matches(record, label_set)
            if not matches:
                unmatched_labels.update(norm_label(v) for v in set(labels))
                reject("fail:no_cds_match", labels)
                continue
            if len(matches) > 1:
                # The same CDS annotated twice (e.g. /gene and /product on separate features)
                # gives identical sequences: keep one. Different sequences are ambiguous: reject.
                extracted = set()
                for f, _, _ in matches:
                    try:
                        extracted.add(str(f.extract(record.seq)).upper())
                    except Exception:
                        extracted.add(None)
                if len(extracted) == 1 and None not in extracted:
                    matches = matches[:1]
                else:
                    multi_match[acc] = [f"{q}={v} ({int(f.location.start) + 1}..{int(f.location.end)})"
                                        for f, q, v in matches]
                    reject(f"fail:multiple_cds_match({len(matches)})", labels)
                    continue

            feature, qualifier, value = matches[0]
            try:
                seq = str(feature.extract(record.seq)).upper()
            except Exception as exc:
                reject(f"fail:cannot_extract({exc})", labels)
                continue

            # /codon_start gives the first base of the first COMPLETE codon (1, 2 or 3);
            # partial CDSs can start mid-codon, so drop the leading bases.
            codon_start = feature.qualifiers.get("codon_start", ["1"])[0]
            if codon_start in ("2", "3"):
                seq = seq[int(codon_start) - 1:]

            loc = feature.location
            row.update({
                "matched_qualifier": qualifier, "matched_value": value,
                "feature_start": int(loc.start) + 1, "feature_end": int(loc.end),
                "feature_strand": loc.strand if loc.strand is not None else 0,
                "cds_partial": "yes" if isinstance(loc.start, BeforePosition)
                               or isinstance(loc.end, AfterPosition) else "no",
                "codon_start": codon_start,
                "sequence_length": len(seq),   # after codon_start trimming
            })

            forced = acc in include
            frac = ambiguity_fraction(seq)
            row["ambiguity_fraction"] = f"{frac:.6f}"
            if not forced:
                if frac > args.max_ambig:
                    reject(f"fail:ambiguity={frac:.4f}>max={args.max_ambig}", labels)
                    continue
                if len(seq) < args.min_len:
                    reject(f"fail:too_short={len(seq)}<min={args.min_len}", labels)
                    continue
                if len(seq) > args.max_len:
                    reject(f"fail:too_long={len(seq)}>max={args.max_len}", labels)
                    continue

            if strain in seen_strains:
                reject("fail:duplicate_strain_name", labels)
                continue
            seen_strains.add(strain)

            if country_regions and row["region"] == "?" and country != "?":
                unmapped_countries[country] += 1

            raw_date = src["collection_date_raw"].strip()
            if (raw_date and src["collection_date"] == "XXXX-XX-XX"
                    and raw_date.lower() not in MISSING_DATE_WORDS):
                unparsed_dates[raw_date] += 1

            row["filter_status"] = "pass"
            meta_writer.writerow(row)
            write_fasta_record(fasta_fh, strain, seq)
            status_counts["pass"] += 1
            if forced:
                extracted_includes.add(acc)

    # ── Summary ──
    print("\nSummary")
    for status, n in status_counts.most_common():
        print(f"  {status:35s} {n}")
    if unmatched_labels:
        print("\nMost common CDS labels on records with NO match "
              "(add real synonyms of your gene to the config if you see them):")
        for label, n in unmatched_labels.most_common(15):
            print(f"  {n:6d}  {label}")
    if unmapped_countries:
        print("\nCountries without a region (add to the country-regions TSV):")
        for c, n in unmapped_countries.most_common():
            print(f"  {n:6d}  {c}")
    if unparsed_dates:
        print(f"\nCollection dates that could not be parsed and were set to XXXX-XX-XX "
              f"({sum(unparsed_dates.values())} passing records; add the format to "
              "standardize_collection_date if these should be kept):")
        for d, n in unparsed_dates.most_common(15):
            print(f"  {n:6d}  {d}")
    if multi_match:
        print(f"\n{len(multi_match)} record(s) rejected because several CDS features with DIFFERENT "
              "sequences matched the gene (see rejected TSV; first 15 shown). If one of them is the "
              "right one, narrow the gene_names or exclude the others:")
        for acc, found in list(multi_match.items())[:15]:
            print(f"  {acc}: " + "; ".join(found))

    missing_required = include - extracted_includes
    if missing_required:
        sys.exit(f"\nERROR: required accession(s) not extracted: {sorted(missing_required)}. "
                 "Check the keywords/filters (see Results of the rejected TSV).")


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    d = sub.add_parser("download", help="Download all accessions once into one GenBank file")
    d.add_argument("--input", "-i", required=True, help="Text file, one accession per line")
    d.add_argument("--out-genbank", required=True,
                   help="Output multi-record GenBank file (use .gb.gz to compress)")
    d.add_argument("--email", "-e", default=None, help="E-mail for NCBI (or set NCBI_EMAIL)")
    d.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE)
    d.add_argument("--allow-missing", action="store_true",
                   help="Do not fail if some accessions cannot be downloaded")
    d.set_defaults(func=cmd_download)

    e = sub.add_parser("extract", help="Extract one gene's CDS from the downloaded file")
    e.add_argument("--genbank", required=True, help="File produced by 'download'")
    e.add_argument("--out-fasta", required=True)
    e.add_argument("--out-tsv", required=True, help="Metadata for records that PASSED")
    e.add_argument("--out-rejected", required=True, help="Records that failed, with reasons")
    e.add_argument("--keywords", "-k", nargs="+", required=True,
                   help="Gene/product labels to match EXACTLY (case, '-', '_' and spaces ignored)")
    e.add_argument("--country-regions", default=None,
                   help="TSV of country<TAB>region used to fill the 'region' column")
    e.add_argument("--max-ambig", "-a", type=float, default=0.05)
    e.add_argument("--min-len", type=int, default=1)
    e.add_argument("--max-len", type=int, default=10 ** 9)
    e.add_argument("--include-accessions", nargs="*", default=[],
                   help="Must be extracted (e.g. reference, outgroup); skip ambiguity/length filters")
    e.add_argument("--exclude-accessions", nargs="*", default=[],
                   help="Accessions to drop (recorded in the rejected TSV)")
    e.set_defaults(func=cmd_extract)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
