import json
import importlib.util
from pathlib import Path
import re

import pytest

pytestmark = [pytest.mark.conformance, pytest.mark.unit]


def test_generated_reference_assigns_every_export_exactly_once():
    """The generated docs/python_api pages are exactly the generator's domains, and every
    export in the manifest appears on exactly one page, the one its domain says.
    """
    repository = Path(__file__).parents[2]
    manifest = json.loads(
        (repository / "python_bindings/api/public_api.json").read_text(encoding="utf-8")
    )
    generator_path = repository / "python_bindings/tools/generate_api_reference.py"
    spec = importlib.util.spec_from_file_location("api_reference_generator", generator_path)
    assert spec is not None and spec.loader is not None
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    pages = {
        page.stem: page for page in (repository / "docs/python_api").glob("*.md")
        if page.name != "index.md"
    }
    assert set(pages) == set(generator.DOMAINS)
    names = []
    assignments = {}
    for page_name, page in pages.items():
        page_names = re.findall(r"^## `([^`]+)`$", page.read_text(encoding="utf-8"), re.MULTILINE)
        names.extend(page_names)
        assignments.update((name, page_name) for name in page_names)
    assert sorted(names) == sorted(export["name"] for export in manifest["exports"])
    assert len(names) == len(set(names))
    assert all(assignments[name] == generator.domain(name) for name in names)


def _load_by_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_source_and_reference_share_one_topic_rule():
    """python_bindings/src/lsdtt3/_topics.py is the one domain rule: the API reference
    generator gives every export in the manifest the same domain as the package source,
    and every domain is a known one. Needs no built binding (the source file is loaded by
    path).
    """
    repository = Path(__file__).parents[2]
    generator = _load_by_path(
        "api_reference_generator", repository / "python_bindings/tools/generate_api_reference.py")
    topics = _load_by_path("lsdtt3_topics_source", repository / "python_bindings/src/lsdtt3/_topics.py")
    manifest = json.loads(
        (repository / "python_bindings/api/public_api.json").read_text(encoding="utf-8")
    )
    assert generator.DOMAINS == topics.DOMAINS
    for name in (export["name"] for export in manifest["exports"]):
        assert generator.domain(name) == topics.domain(name), name
        assert topics.domain(name) in topics.DOMAINS, name


def test_installed_package_shares_the_topic_rule():
    """The installed package's copy of _topics gives every export the same domain as the
    API reference generator (docs/developer_notes/python_bindings_architecture.md, "The
    guide for AI assistants"). Skipped where lsdtt3 is not installed (the binding-free
    CTest tier); the source-level check above runs there instead.
    """
    lsdtt3 = pytest.importorskip("lsdtt3")
    from lsdtt3 import _topics

    repository = Path(__file__).parents[2]
    generator = _load_by_path(
        "api_reference_generator", repository / "python_bindings/tools/generate_api_reference.py")
    assert generator.DOMAINS == _topics.DOMAINS
    for name in lsdtt3.__all__:
        assert generator.domain(name) == _topics.domain(name), name
        assert _topics.domain(name) in _topics.DOMAINS, name
