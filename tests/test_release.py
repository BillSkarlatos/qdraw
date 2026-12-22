"""Release hygiene: one version number, matched by the citation file and the changelog, and complete
package data. The release workflow also checks that the git tag is v<version>."""

import re
from importlib import resources
from pathlib import Path

import qdraw

ROOT = Path(__file__).resolve().parents[1]


def test_version_is_single_sourced_and_matched():
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert 'dynamic = ["version"]' in pyproject and 'version = {attr = "qdraw.__version__"}' in pyproject
    assert re.fullmatch(r"\d+\.\d+\.\d+", qdraw.__version__)
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert re.search(r"^version: *(\S+)$", cff, re.M).group(1) == qdraw.__version__
    first = re.search(r"^- \*\*(\d+\.\d+\.\d+)\.\*\*", (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), re.M)
    assert first.group(1) == qdraw.__version__                        # the newest entry is this version


def test_citation_file_has_what_zenodo_and_github_need():
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    for field in ("cff-version: 1.2.0", "type: software", "title:", "authors:", "family-names:", "orcid:",
                  "repository-code:", "license: MIT"):
        assert field in cff, field
    assert not (ROOT / ".zenodo.json").exists()                     # it would make Zenodo ignore CITATION.cff


def test_installed_package_carries_its_data_files():
    """Files the code loads at run time; the 'package' CI job runs this suite against the built wheel."""
    pkg = resources.files("qdraw")
    for rel in ("schema/simulation.schema.json", "data/eo_cz_sequence.json", "gui/static/index.html", "gui/static/app.js", "gui/static/model.js",
                "gui/static/katex/katex.min.js", "materials/data/GaAs.json", "materials/data/InAs.json",
                "materials/data/InGaAs.json", "materials/data/sources.json"):
        assert pkg.joinpath(rel).is_file(), rel
    assert any(p.name.endswith(".woff2") for p in pkg.joinpath("gui/static/katex/fonts").iterdir())
