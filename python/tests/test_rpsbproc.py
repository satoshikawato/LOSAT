"""Byte-parity tests for `pylosat.rpsbproc` against the native `losat rpsbproc` CLI."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pylosat
import pytest
from conftest import FASTA

RPSBPROC_DIR = FASTA.parent / "fixtures/rpsbproc"


@pytest.fixture(scope="session")
def losat_bin() -> str:
    executable = os.environ.get("LOSAT_BIN")
    if not executable:
        pytest.skip("LOSAT_BIN names no losat executable")
    return executable


def run_cli(binary: str, *words: str, stdin: bytes = b"") -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        [binary, "rpsbproc", *words], cwd=RPSBPROC_DIR, input=stdin, capture_output=True, check=False
    )


@pytest.mark.parametrize(
    "words",
    [
        ("-m", "rep", "-t", "doms"),
        ("-m", "std", "-t", "both"),
        ("-m", "full", "-t", "feats", "-f"),
        ("-q", "-e", "1e-10"),
    ],
)
def test_an_archive_in_a_file_and_in_memory_match_cli(words, losat_bin, monkeypatch):
    monkeypatch.chdir(RPSBPROC_DIR)
    words = ("-d", "data", *words)
    cli = run_cli(losat_bin, "-i", "arch/three.asn", *words)
    assert cli.returncode == 0, cli.stderr
    output = pylosat.rpsbproc("-i", "arch/three.asn", *words)
    assert output.bytes == cli.stdout != b""
    assert output.diagnostics_bytes == cli.stderr

    archive = (RPSBPROC_DIR / "arch/three.asn").read_bytes()
    cli = run_cli(losat_bin, *words, stdin=archive)
    for payload in (archive, archive.decode()):
        output = pylosat.rpsbproc(*words, input=payload)
        assert (output.bytes, output.diagnostics_bytes) == (cli.stdout, cli.stderr)


def test_the_output_file_matches_cli(tmp_path, losat_bin, monkeypatch):
    monkeypatch.chdir(tmp_path)
    archive, data = str(RPSBPROC_DIR / "arch/three.asn"), str(RPSBPROC_DIR / "data")
    words = ("-i", archive, "-d", data, "-o", "out.txt")
    cli = subprocess.run([losat_bin, "rpsbproc", *words], capture_output=True, check=True)
    expected = Path("out.txt").read_bytes()
    Path("out.txt").unlink()
    output = pylosat.rpsbproc(*words)
    assert Path("out.txt").read_bytes() == expected != b""
    assert (output.bytes, output.diagnostics_bytes) == (cli.stdout, cli.stderr)


@pytest.mark.parametrize(
    "words",
    [
        ("-i", "arch/no_such_file.asn", "-d", "data"),
        ("-d", "data"),
        ("-i", "arch/three.asn", "-d", "no_such_folder"),
        ("-i", "arch/three.asn", "-m", "neither"),
    ],
)
def test_failures_match_cli(words, losat_bin, monkeypatch):
    monkeypatch.chdir(RPSBPROC_DIR)
    cli = run_cli(losat_bin, *words)
    assert cli.returncode != 0
    with pytest.raises(pylosat.LosatError) as raised:
        pylosat.rpsbproc(*words)
    assert raised.value.message_bytes == cli.stderr.rstrip(b"\n")
    assert raised.value.output_bytes == cli.stdout
