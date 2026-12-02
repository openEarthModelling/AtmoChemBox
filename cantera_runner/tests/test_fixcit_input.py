"""The observation table is used as bundled and rebuilt only when it is missing."""

import io
from hashlib import sha256
from http.client import IncompleteRead

import pytest

from cantera_runner.examples.fixcit import prepare_input


def test_an_intact_observation_table_is_not_rebuilt(monkeypatch):
    monkeypatch.setattr(prepare_input, "cached_archive", lambda: pytest.fail("no download is needed"))

    prepare_input.prepare_input()


def test_a_broken_download_is_tried_again(monkeypatch, tmp_path):
    archive = b"the complete archive"
    sources = iter([IncompleteRead(b"the first half"), io.BytesIO(archive)])

    def serve(url, timeout):
        source = next(sources)
        if isinstance(source, Exception):
            raise source
        return source

    monkeypatch.setattr(prepare_input, "urlopen", serve)
    monkeypatch.setattr(prepare_input, "ARCHIVE_SHA256", sha256(archive).hexdigest())
    target = tmp_path / "archive.zip"

    prepare_input.download_archive(target)

    assert target.read_bytes() == archive


def test_a_table_that_cannot_be_rebuilt_ends_the_program(monkeypatch, tmp_path):
    def no_network():
        raise OSError("off the grid")

    monkeypatch.setattr(prepare_input, "WIDE_CSV", tmp_path / "absent.csv")
    monkeypatch.setattr(prepare_input, "cached_archive", no_network)

    with pytest.raises(SystemExit, match="FIXCIT input: off the grid"):
        prepare_input.prepare_input_or_exit()
