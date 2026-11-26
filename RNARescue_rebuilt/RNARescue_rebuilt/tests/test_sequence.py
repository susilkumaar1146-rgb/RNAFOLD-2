from core.sequence import composition, gc_content, parse_fasta, validate


def test_validate_cleans_case_whitespace_and_t():
    v = validate(" gggg aaaa\ncccc ")
    assert v.is_valid and v.sequence == "GGGGAAAACCCC"
    assert validate("ggTTaa").sequence == "GGUUAA"


def test_validate_rejects_bad_characters_and_empty():
    assert not validate("GGXAAA").is_valid
    assert not validate("").is_valid


def test_validate_enforces_max_length():
    assert not validate("A" * 50, max_length=10).is_valid


def test_gc_and_composition():
    assert gc_content("GGCC") == 100.0
    assert gc_content("AAUU") == 0.0
    comp = composition("GGAU")
    assert comp["G"] == 2 and comp["A"] == 1 and comp["U"] == 1


def test_parse_fasta_records():
    records = parse_fasta(">one\nGGGG\nAAAA\n>two\nCCCC\n")
    assert records == [("one", "GGGGAAAA"), ("two", "CCCC")]
