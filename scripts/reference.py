#!/usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import hashlib
import json
import logging as log
import os
import re
import shutil
import subprocess
import sys
import tarfile
import warnings
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from textwrap import wrap

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from scipy import stats

from arcas_utilities import check_path, get_gene, hline, process_allele
from ref_paths import CORE_REFERENCE_FILES, REFERENCE_SCHEMA

__version__ = "0.4.0"
__date__ = "2022-01-27"

ROOT_DIR = Path(__file__).resolve().parent.parent
LEGACY_IMGT_DIR = ROOT_DIR / "dat" / "IMGTHLA"
LEGACY_REF_DIR = ROOT_DIR / "dat"
IMGTHLA_GIT = "https://github.com/ANHIG/IMGTHLA.git"
REQUIRED_IMGT_FILES = ("hla.dat", "wmda/hla_nom_g.txt", "wmda/hla_nom_p.txt")
CUSTOM_FASTAS = (
    "GRCh38.all.noHLA.fasta",
    "GRCh38.chr6.noHLA.fasta",
    "GRCh38.chr6.HLA.fasta",
)


@dataclass(frozen=True)
class ReferencePaths:
    imgt_dir: Path
    out_dir: Path
    hla_dat: Path
    hla_nom_g: Path
    hla_nom_p: Path
    hla_convert_json: Path
    hla_fa: Path
    partial_fa: Path
    hla_json: Path
    partial_json: Path
    hla_idx: Path
    partial_idx: Path
    parameters_json: Path
    manifest_json: Path


def paths_for(imgt_dir, out_dir):
    """Return all source and output paths for a reference build."""
    imgt_dir = Path(imgt_dir).expanduser().resolve()
    out_dir = Path(out_dir).expanduser().resolve()
    return ReferencePaths(
        imgt_dir=imgt_dir,
        out_dir=out_dir,
        hla_dat=imgt_dir / "hla.dat",
        hla_nom_g=imgt_dir / "wmda" / "hla_nom_g.txt",
        hla_nom_p=imgt_dir / "wmda" / "hla_nom_p.txt",
        hla_convert_json=out_dir / "ref" / "hla.convert.json",
        hla_fa=out_dir / "ref" / "hla.fasta",
        partial_fa=out_dir / "ref" / "hla_partial.fasta",
        hla_json=out_dir / "ref" / "hla.p.json",
        partial_json=out_dir / "ref" / "hla_partial.p.json",
        hla_idx=out_dir / "ref" / "hla.idx",
        partial_idx=out_dir / "ref" / "hla_partial.idx",
        parameters_json=out_dir / "info" / "parameters.json",
        manifest_json=out_dir / "manifest.json",
    )


LEGACY_PATHS = paths_for(LEGACY_IMGT_DIR, LEGACY_REF_DIR)


def get_mode(lengths):
    return stats.mode(lengths)[0]


def validate_imgt_source(imgt_dir):
    """Validate a read-only IMGT/HLA source tree."""
    source = Path(imgt_dir).expanduser().resolve()
    if not source.is_dir():
        sys.exit(f"[reference] Error: IMGT/HLA source is not a directory: {source}")
    missing = [
        relative
        for relative in REQUIRED_IMGT_FILES
        if not (source / relative).is_file()
    ]
    if missing:
        sys.exit(
            "[reference] Error: IMGT/HLA source is missing required files: "
            + ", ".join(missing)
        )
    return source


def _load_versions(parameters_path=ROOT_DIR / "dat" / "info" / "parameters.json"):
    with Path(parameters_path).open("r", encoding="UTF-8") as file:
        _, _, versions = json.load(file)
    return versions


def _read_git_commit(imgt_dir):
    if not (Path(imgt_dir) / ".git").exists():
        return None
    result = subprocess.run(
        ["git", "-C", str(imgt_dir), "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=False,
    )
    return result.stdout.strip() if result.returncode == 0 else None


def _detect_release_from_files(imgt_dir):
    candidates = (
        Path(imgt_dir) / "release_version.txt",
        Path(imgt_dir) / "Allelelist.txt",
        Path(imgt_dir) / "wmda" / "hla_nom_g.txt",
    )
    pattern = re.compile(r"(?<!\d)(\d+\.\d+\.\d+)(?!\d)")
    for candidate in candidates:
        if not candidate.is_file():
            continue
        with candidate.open("r", encoding="UTF-8", errors="replace") as file:
            for _, line in zip(range(100), file):
                match = pattern.search(line)
                if match:
                    return match.group(1)
    return None


def detect_imgt_version(imgt_dir, version_override=None):
    """Detect the IMGT release label and optional git commit read-only."""
    commit = _read_git_commit(imgt_dir)
    detected = None
    if commit:
        detected = next(
            (
                version
                for version, known_commit in _load_versions().items()
                if known_commit == commit
            ),
            None,
        )
    if not detected:
        detected = _detect_release_from_files(imgt_dir)
    version = version_override or detected
    if not version:
        sys.exit(
            "[reference] Error: unable to detect the IMGT/HLA release; "
            "pass `--version X.Y.Z`."
        )
    return version, commit


def process_hla_dat(hla_dat_path=LEGACY_PATHS.hla_dat):
    """Parse hla.dat into sequences, exons, and complete/partial allele sets."""
    sequences = {}
    utrs = defaultdict(dict)
    exons = defaultdict(dict)
    gene_exons = defaultdict(set)
    sequence = partial = exon = False
    gene_set = set()
    complete_alleles = set()
    complete_2fields = set()
    partial_alleles = set()

    with Path(hla_dat_path).open("r", encoding="UTF-8") as file:
        lines = file.read().splitlines()
    if len(lines) < 10:
        sys.exit(f"[reference] Error: {hla_dat_path} is empty or corrupted.")

    for line in lines:
        if line.startswith("//"):
            if sequence and allele in exons:
                sequences[allele] = seq
                gene_exons[gene].add(number)
                gene_set.add(gene)
                if not partial:
                    complete_alleles.add(allele)
                    complete_2fields.add(process_allele(allele, 2))
                else:
                    partial_alleles.add(allele)
            partial = False
        elif line.startswith("FT") and "partial" in line:
            partial = True
        elif line.startswith("FT") and re.search(r'allele="HLA-', line):
            allele = re.split("HLA-", re.sub(r'["\n]', "", line))[1]
            gene = get_gene(allele)
            exon = sequence = False
            seq = ""
        elif line.startswith("FT") and re.search("exon", line):
            info = re.split(r"\s+", line)
            start = int(info[2].split("..")[0]) - 1
            stop = int(info[2].split("..")[1])
            exon_coord = [start, stop]
            exon = True
        elif exon:
            number = re.split('"', line)[1]
            exons[allele][number] = exon_coord
            exon = False
        elif line.startswith("FT") and re.search(r"\sUTR\s", line):
            info = re.split(r"\s+", line)
            start = int(info[2].split("..")[0]) - 1
            stop = int(info[2].split("..")[1])
            utr_coord = [start, stop]
            if allele not in exons:
                utrs[allele]["utr5"] = utr_coord
            else:
                utrs[allele]["utr3"] = utr_coord
        elif line.startswith("SQ"):
            sequence = True
        elif sequence and line.startswith(" "):
            seq += "".join(line.split()[:-1]).upper()

    partial_alleles = {
        allele
        for allele in partial_alleles
        if process_allele(allele, 2) not in complete_2fields
    }

    final_exon_length = defaultdict(list)
    for allele in sorted(complete_alleles):
        gene = get_gene(allele)
        final_exon = sorted(gene_exons[gene])[-1]
        if final_exon not in exons[allele]:
            continue
        start, stop = exons[allele][final_exon]
        final_exon_length[gene].append(stop - start)

    for gene, lengths in final_exon_length.items():
        final_exon = sorted(gene_exons[gene])[-1]
        final_exon_length[gene] = [final_exon, get_mode(lengths)]

    return (
        complete_alleles,
        partial_alleles,
        gene_set,
        sequences,
        utrs,
        exons,
        final_exon_length,
    )


def process_hla_nom(hla_nom):
    """Process a nomenclature file for arcasHLA convert."""
    allele_to_group = defaultdict(dict)
    single_alleles = set()
    grouped_alleles = set()

    with Path(hla_nom).open("r", encoding="UTF-8") as file:
        for line in file:
            if line.startswith("#"):
                continue
            gene, alleles, group = line.split(";")
            alleles = [gene + allele for allele in alleles.split("/")]
            if len(group) == 1:
                single_alleles.add(alleles[0])
                continue
            group = gene + group[:-1]
            for allele in alleles:
                grouped_alleles.add(process_allele(allele, 2))
                for fields in range(2, 5):
                    allele_to_group[fields][process_allele(allele, fields)] = group

    for allele in single_alleles:
        if process_allele(allele, 2) not in grouped_alleles:
            for fields in range(2, 5):
                allele_to_group[fields][process_allele(allele, fields)] = (
                    process_allele(allele, 2)
                )
        else:
            allele_to_group[2][allele] = process_allele(allele, 3)
            allele_to_group[3][allele] = process_allele(allele, 3)
            allele_to_group[4][allele] = allele
    return allele_to_group


def build_allele_groups(hla_nom_g, allele_keys):
    """Build 2-field allele equivalence sets used by customize --grouping."""
    groups = {allele: {allele} for allele in allele_keys}
    with Path(hla_nom_g).open("r", encoding="UTF-8") as file:
        for line in file:
            if line.startswith("#"):
                continue
            gene, alleles, group = line.rstrip("\n").split(";")
            if not group:
                continue
            members = {
                process_allele(gene + allele, 2) for allele in alleles.split("/")
            }
            for allele in members:
                groups.setdefault(allele, {allele}).update(members)
    return {key: sorted(value) for key, value in sorted(groups.items())}


class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        return json.JSONEncoder.default(self, obj)


def _run_kallisto_index(fasta, index, reference_type, jobs=1):
    command = ["kallisto", "index", "-i", str(index)]
    if jobs and int(jobs) > 1:
        command.extend(["-t", str(jobs)])
    command.append(str(fasta))
    log.info(
        "[reference] indexing %s reference with Kallisto:\n\n\t%s\n",
        reference_type,
        " ".join(command),
    )
    return subprocess.run(command, capture_output=True, text=True, check=False)


def write_reference(
    sequences,
    info,
    fasta,
    idx,
    database,
    reference_type,
    version_token,
    jobs=1,
):
    """Write and index one HLA reference."""
    with Path(fasta).open("w", encoding="UTF-8") as file:
        SeqIO.write(sequences, file, "fasta")

    serialized = [list(info[0])] + [
        (
            json.dumps(value, cls=NumpyEncoder, sort_keys=True)
            if index < len(info) - 1 or len(info) == 4
            else list(value)
        )
        for index, value in enumerate(info[1:], start=1)
    ]
    if len(info) == 6:
        serialized[-1] = list(info[-1])
    with Path(database).open("w", encoding="UTF-8") as file:
        json.dump([version_token, serialized], file)

    result = _run_kallisto_index(fasta, idx, reference_type, jobs)
    if result.returncode != 0:
        raise RuntimeError(
            f"kallisto failed to index {reference_type} reference: "
            f"{result.stderr.strip()}"
        )


def get_exon_combinations():
    """Generate exon combinations used in partial allele typing."""
    exon_combinations = []
    exon_set = set()
    for index in range(2, 8):
        exon_set |= {str(index)}
        exon_combinations.append(sorted(exon_set))
        if index > 2:
            exon_combinations.append(sorted(exon_set | {"1"}))
    return exon_combinations


def build_fasta(paths=LEGACY_PATHS, version_token=None, jobs=1, keep_going=False):
    """Construct complete and partial HLA references."""
    version_token = version_token or hla_dat_version(paths.imgt_dir)
    log.info("[reference] IMGT/HLA database version:\n\n%s", version_token)
    log.info("[reference] Processing IMGT/HLA database")

    (
        complete_alleles,
        partial_alleles,
        gene_set,
        sequences,
        utrs,
        exons,
        final_exon_length,
    ) = process_hla_dat(paths.hla_dat)

    exon_combinations = get_exon_combinations()
    gene_length = defaultdict(list)
    cdna_sequences = defaultdict(set)
    cdna_by_allele = defaultdict(set)
    combo = {str(value): defaultdict(set) for value in exon_combinations}
    other = set()

    def build_complete(allele):
        gene = get_gene(allele)
        coords = [coords for _, coords in sorted(exons[allele].items())]
        sequence = "".join(sequences[allele][start:stop] for start, stop in coords)
        final_exon, exon_length = final_exon_length[gene]
        if final_exon in exons[allele]:
            start, stop = exons[allele][final_exon]
            if stop - start > exon_length:
                sequence = sequence[: exon_length - (stop - start) + 1]
        cdna_sequences[sequence].add(allele)
        cdna_by_allele[process_allele(allele, 2)].add(sequence)
        gene_length[gene].append(len(sequence))
        for start, stop in utrs.get(allele, {}).values():
            other.add(sequences[allele][start:stop])

    def build_combination(allele):
        for exon_group in exon_combinations:
            if set(exon_group) & set(exons[allele]) != set(exon_group):
                continue
            sequence = "".join(
                sequences[allele][start:stop]
                for start, stop in (exons[allele][n] for n in exon_group)
            )
            combo[str(exon_group)][sequence].add(allele)

    for allele in sorted(complete_alleles):
        build_complete(allele)
        build_combination(allele)
    for allele in sorted(partial_alleles):
        build_combination(allele)

    cdna_sequences = {
        sequence: sorted(alleles) for sequence, alleles in cdna_sequences.items()
    }
    other = sorted(other, key=lambda sequence: (len(sequence), sequence))
    gene_length = {gene: get_mode(lengths) for gene, lengths in gene_length.items()}

    def complete_records():
        records = []
        allele_idx = {}
        lengths = {}
        ordered = sorted(
            cdna_sequences.items(),
            key=lambda item: (item[1], len(item[0]), item[0]),
        )
        for index, (sequence, alleles) in enumerate(ordered):
            idx = str(index)
            records.append(SeqRecord(Seq(sequence), id=idx, description=""))
            allele_idx[idx] = alleles
            lengths[idx] = len(sequence)
        offset = len(records)
        for index, sequence in enumerate(other, start=offset):
            idx = str(index)
            records.append(SeqRecord(Seq(sequence), id=idx, description=""))
            allele_idx[idx] = None
        return records, allele_idx, lengths

    def partial_records():
        records = []
        exon_idx = {}
        allele_idx = {}
        lengths = {}
        for exon_group in sorted(combo):
            ordered = sorted(
                combo[exon_group].items(),
                key=lambda item: (sorted(item[1]), len(item[0]), item[0]),
            )
            for sequence, alleles in ordered:
                idx = str(len(records))
                records.append(SeqRecord(Seq(sequence), id=idx, description=""))
                allele_idx[idx] = sorted(alleles)
                lengths[idx] = len(sequence)
                exon_idx[idx] = exon_group
        for sequence in other:
            idx = str(len(records))
            records.append(SeqRecord(Seq(sequence), id=idx, description=""))
            allele_idx[idx] = None
        return records, allele_idx, lengths, exon_idx

    errors = []
    log.info("[reference] Building HLA database")
    records, allele_idx, lengths = complete_records()
    try:
        write_reference(
            records,
            [sorted(gene_set), allele_idx, lengths, gene_length],
            paths.hla_fa,
            paths.hla_idx,
            paths.hla_json,
            "complete",
            version_token,
            jobs,
        )
    except RuntimeError as error:
        if not keep_going:
            raise
        errors.append(str(error))

    log.info("[reference] Building partial HLA database")
    records, allele_idx, lengths, exon_idx = partial_records()
    partial_exons = {allele: exons[allele] for allele in sorted(partial_alleles)}
    try:
        write_reference(
            records,
            [
                sorted(gene_set),
                allele_idx,
                exon_idx,
                lengths,
                partial_exons,
                sorted(partial_alleles),
            ],
            paths.partial_fa,
            paths.partial_idx,
            paths.partial_json,
            "partial",
            version_token,
            jobs,
        )
    except RuntimeError as error:
        if not keep_going:
            raise
        errors.append(str(error))

    cdna = {
        allele: sorted(values, key=lambda sequence: (len(sequence), sequence))
        for allele, values in sorted(cdna_by_allele.items())
    }
    cdna_single = {allele: values[0] for allele, values in cdna.items()}
    return cdna, cdna_single, build_allele_groups(paths.hla_nom_g, cdna), errors


def build_convert(paths=LEGACY_PATHS):
    """Create nomenclature conversion tables."""
    log.info("[reference] Building nomenclature conversion tables.")
    p_group = process_hla_nom(paths.hla_nom_p)
    g_group = process_hla_nom(paths.hla_nom_g)
    with paths.hla_convert_json.open("w", encoding="UTF-8") as file:
        json.dump([p_group, g_group], file, sort_keys=True)


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _copy_or_link(source, destination):
    source = Path(source)
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if source.resolve() == destination.resolve():
        return
    if destination.exists():
        destination.unlink()
    try:
        os.link(source, destination)
    except OSError:
        shutil.copy2(source, destination)


def _stage_custom_fastas(static_ref_dir, output_ref_dir):
    archive_path = static_ref_dir / "customization_reference_fastas.tar.gz"
    missing = []
    for name in CUSTOM_FASTAS:
        source = static_ref_dir / name
        destination = output_ref_dir / name
        if source.is_file():
            _copy_or_link(source, destination)
        else:
            missing.append(name)
    if not missing:
        return
    if not archive_path.is_file():
        raise RuntimeError(
            "missing customization FASTAs and archive: " + ", ".join(missing)
        )
    with tarfile.open(archive_path, "r:*") as archive:
        names = set(archive.getnames())
        absent = [name for name in missing if name not in names]
        if absent:
            raise RuntimeError("customization archive is missing: " + ", ".join(absent))
        for name in missing:
            source = archive.extractfile(archive.getmember(name))
            if source is None:
                raise RuntimeError(f"unable to read {name} from customization archive")
            destination = output_ref_dir / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            with destination.open("wb") as file:
                shutil.copyfileobj(source, file)


def _kallisto_version():
    for command in (["kallisto", "version"], ["kallisto", "--version"]):
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode == 0:
            output = (result.stdout or result.stderr).strip()
            if output:
                return output
    return None


class ReferenceBuilder:
    def __init__(
        self,
        imgt_dir,
        out_dir,
        version=None,
        force=False,
        jobs=1,
        keep_going=False,
        skip_customize=False,
        static_data_dir=ROOT_DIR / "dat",
    ):
        self.paths = paths_for(imgt_dir, out_dir)
        self.version_override = version
        self.force = force
        self.jobs = jobs
        self.keep_going = keep_going
        self.skip_customize = skip_customize
        self.static_data_dir = Path(static_data_dir)

    def build(self):
        validate_imgt_source(self.paths.imgt_dir)
        if self.paths.manifest_json.exists() and not self.force:
            sys.exit(
                f"[reference] Error: {self.paths.out_dir} already contains "
                "manifest.json; use --force or choose another --outdir."
            )

        self.paths.out_dir.mkdir(parents=True, exist_ok=True)
        (self.paths.out_dir / "ref").mkdir(exist_ok=True)
        (self.paths.out_dir / "info").mkdir(exist_ok=True)
        if self.paths.manifest_json.exists():
            self.paths.manifest_json.unlink()

        version, commit = detect_imgt_version(
            self.paths.imgt_dir, self.version_override
        )
        version_token = commit or version

        for name in ("parameters.json", "hla_freq.tsv", "decoys_alts.json"):
            source = self.static_data_dir / "info" / name
            if not source.is_file():
                raise RuntimeError(f"missing static arcasHLA asset: {source}")
            _copy_or_link(source, self.paths.out_dir / "info" / name)

        cdna, cdna_single, allele_groups, errors = build_fasta(
            self.paths,
            version_token=version_token,
            jobs=self.jobs,
            keep_going=self.keep_going,
        )
        build_convert(self.paths)

        tables = {
            "cDNA.json": cdna,
            "cDNA.single.json": cdna_single,
            "allele_groups.json": allele_groups,
        }
        for name, table in tables.items():
            with (self.paths.out_dir / "ref" / name).open(
                "w", encoding="UTF-8"
            ) as file:
                json.dump(table, file, sort_keys=True)

        transcript_source = self.static_data_dir / "ref" / "hla_transcripts.json"
        if not transcript_source.is_file():
            raise RuntimeError(f"missing static arcasHLA asset: {transcript_source}")
        _copy_or_link(
            transcript_source, self.paths.out_dir / "ref" / "hla_transcripts.json"
        )

        if self.skip_customize:
            for name in CUSTOM_FASTAS:
                destination = self.paths.out_dir / "ref" / name
                if destination.exists():
                    destination.unlink()
        else:
            _stage_custom_fastas(
                self.static_data_dir / "ref", self.paths.out_dir / "ref"
            )

        if errors:
            raise RuntimeError("\n".join(errors))

        missing = [
            relative
            for relative in CORE_REFERENCE_FILES
            if not (self.paths.out_dir / relative).is_file()
        ]
        if missing:
            raise RuntimeError(
                "reference build did not produce required files: " + ", ".join(missing)
            )

        produced_files = set(CORE_REFERENCE_FILES)
        produced_files.update(
            {
                "ref/allele_groups.json",
                "ref/cDNA.json",
                "ref/cDNA.single.json",
                "ref/hla_transcripts.json",
            }
        )
        if not self.skip_customize:
            produced_files.update(f"ref/{name}" for name in CUSTOM_FASTAS)
        files = {
            relative: {"sha256": _sha256(self.paths.out_dir / relative)}
            for relative in sorted(produced_files)
        }

        manifest = {
            "arcashla_version": __version__,
            "arcashla_ref_schema": REFERENCE_SCHEMA,
            "built_at": datetime.now(timezone.utc)
            .replace(microsecond=0)
            .isoformat()
            .replace("+00:00", "Z"),
            "imgt_source": str(self.paths.imgt_dir),
            "imgt_version": version,
            "imgt_commit": commit,
            "kallisto_version": _kallisto_version(),
            "customization_assets": (
                "omitted"
                if self.skip_customize
                else "staged from arcasHLA static assets"
            ),
            "files": files,
        }
        with self.paths.manifest_json.open("w", encoding="UTF-8") as file:
            json.dump(manifest, file, indent=2, sort_keys=True)
            file.write("\n")
        log.info("[reference] Built reference at %s", self.paths.out_dir)
        return manifest


def fetch_hla_dat():
    """Clone IMGTHLA for the deprecated in-repository workflow."""
    if LEGACY_IMGT_DIR.is_dir():
        shutil.rmtree(LEGACY_IMGT_DIR)
    subprocess.run(["git", "clone", IMGTHLA_GIT, str(LEGACY_IMGT_DIR)], check=True)


def checkout_version(commithash, verbose=True):
    """Checkout an IMGTHLA commit for the deprecated workflow."""
    if not LEGACY_PATHS.hla_dat.is_file():
        fetch_hla_dat()
    if verbose:
        log.info("[reference] Checking out IMGT/HLA:\n\n\t%s", commithash)
    subprocess.run(
        ["git", "-C", str(LEGACY_IMGT_DIR), "checkout", "-f", commithash],
        check=True,
    )


def hla_dat_version(imgt_dir=LEGACY_IMGT_DIR, print_version=False):
    """Return the git commit of an IMGTHLA checkout."""
    commit = _read_git_commit(imgt_dir)
    if not commit:
        sys.exit(f"[reference] Error: unable to read git version from {imgt_dir}.")
    if print_version:
        log.info(commit)
    return commit


def _legacy_build():
    check_path(str(LEGACY_REF_DIR / "ref"))
    build_convert(LEGACY_PATHS)
    build_fasta(LEGACY_PATHS, version_token=hla_dat_version())


def check_ref():
    """Deprecated mutating reference check retained for reference CLI only."""
    if not LEGACY_PATHS.hla_dat.is_file():
        fetch_hla_dat()
        _legacy_build()


def _configure_logging(verbose):
    if verbose:
        log.basicConfig(level=log.DEBUG, format="%(message)s")
    else:
        log.basicConfig(format="%(message)s")


def _build_parser():
    parser = argparse.ArgumentParser(prog="arcasHLA reference build")
    parser.add_argument("--imgt", required=True, help="read-only IMGT/HLA source")
    parser.add_argument("--outdir", required=True, help="reference output directory")
    parser.add_argument("--version", help="override the detected release label")
    parser.add_argument(
        "--force", action="store_true", help="overwrite a built reference"
    )
    parser.add_argument("--jobs", type=int, default=1, help="Kallisto indexing jobs")
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="attempt both indexes before reporting failures",
    )
    parser.add_argument(
        "--skip-customize",
        action="store_true",
        help="omit large GRCh38 assets used by customize",
    )
    parser.add_argument("-v", "--verbose", action="count", default=0)
    return parser


def _legacy_parser():
    versions = _load_versions()
    parser = argparse.ArgumentParser(prog="arcasHLA reference")
    parser.add_argument("--update", action="count", help="update to latest IMGT/HLA")
    parser.add_argument("--rebuild", action="count", help="rebuild HLA database")
    parser.add_argument(
        "--version",
        help="checkout IMGT/HLA version\n"
        + "\n".join(wrap("options: " + ", ".join(sorted(versions)), 60)),
    )
    parser.add_argument("--commit", help="checkout IMGT/HLA commit")
    parser.add_argument("-v", "--verbose", action="count", default=0)
    return parser, versions


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "build":
        args = _build_parser().parse_args(argv[1:])
        if args.jobs < 1:
            sys.exit("[reference] Error: --jobs must be at least 1.")
        _configure_logging(args.verbose)
        try:
            ReferenceBuilder(
                args.imgt,
                args.outdir,
                version=args.version,
                force=args.force,
                jobs=args.jobs,
                keep_going=args.keep_going,
                skip_customize=args.skip_customize,
            ).build()
        except (OSError, RuntimeError, subprocess.SubprocessError) as error:
            sys.exit(f"[reference] Error: {error}")
        return

    parser, versions = _legacy_parser()
    args = parser.parse_args(argv)
    _configure_logging(args.verbose)
    warnings.simplefilter("default", DeprecationWarning)
    warnings.warn(
        "reference --update/--version/--commit/--rebuild are deprecated; "
        "use `arcasHLA reference build --help`.",
        DeprecationWarning,
        stacklevel=2,
    )

    log.info("")
    hline()
    try:
        if args.update:
            checkout_version("origin")
            _legacy_build()
        elif args.rebuild:
            _legacy_build()
        elif args.version:
            if args.version not in versions:
                sys.exit("[reference] Error: invalid version.")
            checkout_version(versions[args.version])
            _legacy_build()
        elif args.commit:
            checkout_version(args.commit)
            _legacy_build()
        else:
            check_ref()
            hla_dat_version(print_version=True)
    except (OSError, RuntimeError, subprocess.SubprocessError) as error:
        sys.exit(f"[reference] Error: {error}")
    hline()
    log.info("")


if __name__ == "__main__":
    main()
