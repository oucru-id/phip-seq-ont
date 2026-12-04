"""Tests for bin/virus-score.py.

The k-mer implementation replaced a difflib one. These tests are what justify
that swap: they check the underlying equivalence directly, then check that the
two implementations agree on whole scoring runs.
"""

import difflib
import importlib.util
import random
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
COLUMNS = ["id", "Species", "Organism", "Entry", "peptide"]
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


virus_score = load_script("virus-score")


# --- the reference implementation, kept verbatim from calc_scores_nofilter.py ---

def difflib_is_novel(peptide, assigned_peptides, epitope_len):
    for assigned in assigned_peptides:
        matcher = difflib.SequenceMatcher(None, peptide, assigned)
        match = matcher.find_longest_match(0, len(peptide), 0, len(assigned))
        if match.size >= epitope_len:
            return False
    return True


def difflib_virus_scores(series, level, epitope_len):
    """The previous algorithm, with ties broken by name so it is comparable."""
    nhits = series.groupby(level=level).sum()
    scores = pd.Series(0, index=nhits.index, name=series.name, dtype=int)
    assigned = set()
    grouped = series[series].groupby(level=level)
    positive = nhits[nhits > 0]
    for virus in sorted(positive.index, key=lambda v: (-int(positive[v]), str(v))):
        score = 0
        for peptide in grouped.get_group(virus).index.get_level_values("peptide"):
            if difflib_is_novel(peptide, assigned, epitope_len):
                score += 1
                assigned.add(peptide)
        scores[virus] = score
    return scores


def longest_common_substring(a, b):
    matcher = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return matcher.find_longest_match(0, len(a), 0, len(b)).size


# --- the equivalence the whole change rests on ---

@pytest.mark.parametrize("k", [3, 5, 7, 9])
def test_shared_kmer_iff_common_substring_of_length_k(k):
    """Two strings share a common substring of length >= k iff they share a k-mer."""
    rng = random.Random(k)
    for _ in range(3000):
        # A small alphabet makes shared runs common enough to test both sides.
        alphabet = "ACDE"
        a = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 25)))
        b = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 25)))
        by_substring = longest_common_substring(a, b) >= k
        by_kmer = not virus_score.kmers(a, k).isdisjoint(virus_score.kmers(b, k))
        assert by_substring == by_kmer, (a, b, k)


def test_short_peptides_have_no_kmers_and_are_always_novel():
    assert virus_score.kmers("ACDE", 7) == frozenset()
    assert virus_score.kmers(float("nan"), 7) == frozenset()


# --- whole-run agreement with the previous implementation ---

def random_library(rng, n_peptides, n_viruses, overlap_rate):
    """Peptides grouped by virus, some deliberately overlapping like real tiles."""
    rows = []
    previous = None
    for pid in range(n_peptides):
        virus = f"virus{rng.randrange(n_viruses):02d}"
        if previous and rng.random() < overlap_rate:
            # Shift the previous tile, as a tiled library does.
            shift = rng.randint(3, 15)
            peptide = previous[shift:] + "".join(rng.choice(AMINO_ACIDS) for _ in range(shift))
        else:
            peptide = "".join(rng.choice(AMINO_ACIDS) for _ in range(39))
        previous = peptide
        rows.append({"id": pid, "Species": virus, "Organism": virus, "Entry": "E", "peptide": peptide})
    return pd.DataFrame(rows)


@pytest.mark.parametrize("seed", range(8))
def test_kmer_scores_match_difflib_scores(seed):
    rng = random.Random(seed)
    library = random_library(rng, n_peptides=300, n_viruses=12, overlap_rate=0.4)
    hits = pd.Series(
        [rng.random() < 0.3 for _ in range(len(library))], index=library["id"], name="sampleA"
    )
    merged = pd.merge(library, hits.reset_index(), on="id").set_index(COLUMNS)["sampleA"]

    expected = difflib_virus_scores(merged, "Species", 7)
    observed = virus_score.calc_virus_scores(merged, "Species", 7)
    pd.testing.assert_series_equal(observed, expected, check_names=False)


def test_overlapping_tiles_count_once():
    library = pd.DataFrame(
        [
            {"id": 0, "Species": "X", "Organism": "X", "Entry": "E", "peptide": "AAAAAAAACDEFGHIK"},
            {"id": 1, "Species": "X", "Organism": "X", "Entry": "E", "peptide": "CDEFGHIKLMNPQRST"},
            {"id": 2, "Species": "X", "Organism": "X", "Entry": "E", "peptide": "WYWYWYWYWYWYWYWY"},
        ]
    )
    hits = pd.Series([True, True, True], index=library["id"], name="s")
    merged = pd.merge(library, hits.reset_index(), on="id").set_index(COLUMNS)["s"]
    scores = virus_score.calc_virus_scores(merged, "Species", 7)
    # Peptides 0 and 1 share CDEFGHIK (8 residues), so they count once.
    assert scores["X"] == 2


def test_ties_are_broken_by_name_so_the_result_is_defined():
    """Equal hit counts used to be ordered by an unstable sort."""
    shared = "SHAREDPEPTIDESEQ"
    library = pd.DataFrame(
        [
            {"id": 0, "Species": "beta", "Organism": "b", "Entry": "E", "peptide": shared + "AAAA"},
            {"id": 1, "Species": "beta", "Organism": "b", "Entry": "E", "peptide": "WWWWWWWWWWWW"},
            {"id": 2, "Species": "alpha", "Organism": "a", "Entry": "E", "peptide": shared + "CCCC"},
            {"id": 3, "Species": "alpha", "Organism": "a", "Entry": "E", "peptide": "YYYYYYYYYYYY"},
        ]
    )
    hits = pd.Series([True] * 4, index=library["id"], name="s")
    merged = pd.merge(library, hits.reset_index(), on="id").set_index(COLUMNS)["s"]

    first = virus_score.calc_virus_scores(merged, "Species", 7)
    shuffled = merged.sample(frac=1.0, random_state=1)
    second = virus_score.calc_virus_scores(shuffled, "Species", 7)

    # Both have 2 hits; 'alpha' sorts first and claims the shared peptide.
    assert first["alpha"] == 2 and first["beta"] == 1
    pd.testing.assert_series_equal(first.sort_index(), second.sort_index())


def test_viruses_without_hits_score_zero():
    library = pd.DataFrame(
        [
            {"id": 0, "Species": "hit", "Organism": "h", "Entry": "E", "peptide": "ACDEFGHIKLMN"},
            {"id": 1, "Species": "nohit", "Organism": "n", "Entry": "E", "peptide": "PQRSTVWYACDE"},
        ]
    )
    hits = pd.Series([True, False], index=library["id"], name="s")
    merged = pd.merge(library, hits.reset_index(), on="id").set_index(COLUMNS)["s"]
    scores = virus_score.calc_virus_scores(merged, "Species", 7)
    assert scores["hit"] == 1
    assert scores["nohit"] == 0
