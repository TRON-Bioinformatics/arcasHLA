import hashlib
import json
import warnings
from pathlib import Path
from types import SimpleNamespace

import pytest

import reference
from ref_paths import CORE_REFERENCE_FILES

HLA_DAT = """\
ID   HLA00001
FT   allele="HLA-A*01:01:01"
FT   exon            1..3
FT                   /number="1"
FT   exon            4..6
FT                   /number="2"
SQ   Sequence 6 BP;
     atgaaa 6
//
ID   HLA00002
FT   allele="HLA-B*07:02:01"
FT   exon            1..3
FT                   /number="1"
FT   exon            4..6
FT                   /number="2"
SQ   Sequence 6 BP;
     atgccc 6
//
"""


def make_imgt_source(path):
    path = Path(path)
    (path / "wmda").mkdir(parents=True)
    (path / "hla.dat").write_text(HLA_DAT, encoding="UTF-8")
    nomenclature = (
        "# version: IPD-IMGT/HLA 9.9.9\n" "A*;01:01:01;01:01P\n" "B*;07:02:01;07:02P\n"
    )
    (path / "wmda" / "hla_nom_g.txt").write_text(
        nomenclature.replace("P", "G"), encoding="UTF-8"
    )
    (path / "wmda" / "hla_nom_p.txt").write_text(nomenclature, encoding="UTF-8")
    return path


def make_static_data(path):
    path = Path(path)
    (path / "info").mkdir(parents=True)
    (path / "ref").mkdir()
    (path / "info" / "parameters.json").write_text(
        json.dumps([["A", "B"], ["prior"], {}]), encoding="UTF-8"
    )
    (path / "info" / "hla_freq.tsv").write_text(
        "allele\tprior\nA*01:01\t1\n", encoding="UTF-8"
    )
    (path / "info" / "decoys_alts.json").write_text("[]", encoding="UTF-8")
    (path / "ref" / "hla_transcripts.json").write_text("{}", encoding="UTF-8")
    return path


@pytest.fixture
def fake_kallisto(monkeypatch):
    def index(fasta, index, reference_type, jobs=1):
        Path(index).write_bytes(
            b"index:" + reference_type.encode() + b":" + Path(fasta).read_bytes()
        )
        return SimpleNamespace(returncode=0, stderr="")

    monkeypatch.setattr(reference, "_run_kallisto_index", index)
    monkeypatch.setattr(reference, "_kallisto_version", lambda: "kallisto 0.test")


def file_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_build_produces_manifest_and_runtime_files(tmp_path, fake_kallisto):
    source = make_imgt_source(tmp_path / "imgt")
    static = make_static_data(tmp_path / "static")
    output = tmp_path / "reference"
    source_before = {
        path.relative_to(source): file_digest(path)
        for path in source.rglob("*")
        if path.is_file()
    }

    manifest = reference.ReferenceBuilder(
        source,
        output,
        version="9.9.9",
        skip_customize=True,
        static_data_dir=static,
    ).build()

    assert manifest["imgt_version"] == "9.9.9"
    assert manifest["arcashla_ref_schema"] == 1
    assert all((output / relative).is_file() for relative in CORE_REFERENCE_FILES)
    for name in (
        "allele_groups.json",
        "cDNA.json",
        "cDNA.single.json",
        "hla_transcripts.json",
    ):
        assert (output / "ref" / name).is_file()
    for relative, metadata in manifest["files"].items():
        assert metadata["sha256"] == file_digest(output / relative)
    assert json.loads((output / "manifest.json").read_text()) == manifest
    assert source_before == {
        path.relative_to(source): file_digest(path)
        for path in source.rglob("*")
        if path.is_file()
    }


def test_build_refuses_existing_manifest(tmp_path, fake_kallisto):
    source = make_imgt_source(tmp_path / "imgt")
    static = make_static_data(tmp_path / "static")
    output = tmp_path / "reference"
    output.mkdir()
    (output / "manifest.json").write_text("{}", encoding="UTF-8")

    with pytest.raises(SystemExit, match="--force"):
        reference.ReferenceBuilder(
            source,
            output,
            version="9.9.9",
            skip_customize=True,
            static_data_dir=static,
        ).build()


def test_force_rebuild_is_deterministic(tmp_path, fake_kallisto):
    source = make_imgt_source(tmp_path / "imgt")
    static = make_static_data(tmp_path / "static")
    output = tmp_path / "reference"
    builder = reference.ReferenceBuilder(
        source,
        output,
        version="9.9.9",
        skip_customize=True,
        static_data_dir=static,
    )
    first = builder.build()["files"]

    second = reference.ReferenceBuilder(
        source,
        output,
        version="9.9.9",
        force=True,
        skip_customize=True,
        static_data_dir=static,
    ).build()["files"]

    assert first == second


@pytest.mark.parametrize(
    ("arguments", "checkout"),
    [
        (["--update"], "origin"),
        (["--rebuild"], None),
        (["--version", "3.24.0"], "c5acf7a4342869351b2382b1cc1d1b5763e7e04e"),
        (["--commit", "abc123"], "abc123"),
    ],
)
def test_legacy_modes_warn_and_still_run(monkeypatch, arguments, checkout):
    checked_out = []
    built = []
    monkeypatch.setattr(
        reference,
        "checkout_version",
        lambda value, verbose=True: checked_out.append(value),
    )
    monkeypatch.setattr(reference, "_legacy_build", lambda: built.append(True))

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        reference.main(arguments)

    assert checked_out == ([] if checkout is None else [checkout])
    assert built == [True]
    assert any(item.category is DeprecationWarning for item in caught)


@pytest.mark.parametrize("missing", ["directory", "hla.dat"])
def test_build_rejects_invalid_imgt_source(tmp_path, missing):
    source = tmp_path / "imgt"
    if missing == "hla.dat":
        source.mkdir()

    with pytest.raises(SystemExit, match="IMGT/HLA source"):
        reference.validate_imgt_source(source)
