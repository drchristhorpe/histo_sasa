import pytest

from histo_sasa.selectors import QueryPart, SelectorError, parse_selector


def test_parse_selector_bare_chain():
    assert parse_selector("A") == [QueryPart(chain="A")]


def test_parse_selector_chain_residue():
    assert parse_selector("A:12") == [QueryPart(chain="A", start=12, end=12)]


def test_parse_selector_chain_range():
    assert parse_selector("A:1-180") == [QueryPart(chain="A", start=1, end=180)]


def test_parse_selector_multiple_tokens_union():
    parts = parse_selector("A:1-9,B:12")
    assert parts == [
        QueryPart(chain="A", start=1, end=9),
        QueryPart(chain="B", start=12, end=12),
    ]


def test_parse_selector_bare_residue_no_chain():
    assert parse_selector("1-9") == [QueryPart(chain=None, start=1, end=9)]
    assert parse_selector("12") == [QueryPart(chain=None, start=12, end=12)]


def test_parse_selector_invalid_range():
    with pytest.raises(SelectorError):
        parse_selector("A:9-1")


def test_parse_selector_empty():
    with pytest.raises(SelectorError):
        parse_selector("")


def test_parse_selector_non_string():
    with pytest.raises(SelectorError):
        parse_selector(["A"])


def test_parse_selector_malformed_token():
    with pytest.raises(SelectorError):
        parse_selector("A:abc")
