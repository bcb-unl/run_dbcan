"""Centralised HMM domain-resolution logic.

Two concepts are kept apart here:

``geometric overlap``
    How much two domain alignments of one protein share, measured on the
    continuous ``Target From``/``Target To`` span HMMER reports, with the 5.2.9
    arithmetic (see :func:`geometric_overlap`).

``domain conflict``
    Two models competing for the same region.  Substantial overlap is the
    evidence for a conflict; an explicit coexistence policy can still allow two
    overlapping models to be reported together, and hits from different
    annotation sources never compete.

Conflicts are resolved per protein, best i-Evalue first: a hit is kept unless it
conflicts with a hit that is already kept.
5.2.9 compared each hit only with the most recently kept one, so a domain split
by an insertion (e.g. a protein kinase with two Pkinase halves around an
insert) could lose a half that conflicts with nothing that is finally kept,
depending on row order.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import repeat
from typing import Iterable, Iterator, List, Optional, Set, Tuple

#: Default fraction of the shorter domain that must be covered before two hits
#: are treated as competitors.  The historical rule is a strict ``>``: an
#: overlap of exactly this fraction is *not* a conflict.
DEFAULT_OVERLAP_RATIO_THRESHOLD = 0.5


def base_hmm_family(value) -> str:
    """``"GH5_39.hmm"`` -> ``"GH5"``; coexistence policies are keyed on this."""
    name = str(value)
    if name.endswith(".hmm"):
        name = name[:-4]
    return name.split("_", 1)[0]


def _as_float(value, default: float) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError):
        return default
    if math.isnan(result):
        return default
    return result


# ---------------------------------------------------------------------------
# Domain hit
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class DomainHit:
    """One HMM domain alignment of one target protein.

    ``index`` is the stable identity of the row this hit came from.  It is used
    to restore input order in the output and as the last resort tie-break, so
    resolution never depends on the order hits are handed to the resolver.
    """

    hmm_name: str
    target_name: str
    source: str = ""

    hmm_from: int = 0
    hmm_to: int = 0

    ali_from: int = 0
    ali_to: int = 0

    i_evalue: float = math.inf
    bitscore: float = 0.0
    coverage: float = 0.0

    index: int = 0

    @property
    def base_family(self) -> str:
        return base_hmm_family(self.hmm_name)

    @property
    def evidence_rank(self) -> tuple:
        """Deterministic "better first" ordering.

        i-Evalue is the historical evidence measure and stays primary.  The
        remaining terms exist only to make ties total and therefore
        order-independent; they reproduce the legacy tie-break, which kept the
        earlier-starting hit when i-Evalues were equal.
        """
        return (
            self.i_evalue,
            self.ali_from,
            self.ali_to,
            str(self.hmm_name),
            self.index,
        )


# ---------------------------------------------------------------------------
# Conflict determination
# ---------------------------------------------------------------------------
def geometric_overlap(a: DomainHit, b: DomainHit) -> Tuple[int, int, int]:
    """Return ``(overlap, length_a, length_b)`` of two alignment spans.

    5.2.9 arithmetic, kept on purpose: neither the overlap nor the lengths add
    the +1 an inclusive span would need (historical off-by-one), so results stay
    comparable with 5.2.9.
    """
    overlap = min(a.ali_to, b.ali_to) - max(a.ali_from, b.ali_from)
    return (overlap, max(1, a.ali_to - a.ali_from), max(1, b.ali_to - b.ali_from))


def overlaps_substantially(
    a: DomainHit,
    b: DomainHit,
    overlap_ratio_threshold: float = DEFAULT_OVERLAP_RATIO_THRESHOLD,
) -> bool:
    """Pure geometry: does either hit lose more than the threshold fraction?

    The comparison is strict (``>``), so an overlap of exactly the threshold
    fraction is not substantial.  This is the historical dbCAN behaviour.
    """
    overlap, len_a, len_b = geometric_overlap(a, b)
    if overlap <= 0:
        return False
    return (overlap / len_a) > overlap_ratio_threshold or (overlap / len_b) > overlap_ratio_threshold


def may_coexist(a: DomainHit, b: DomainHit, coexistence_pairs: Optional[Set[frozenset]]) -> bool:
    """Policy: is this unordered base-family pair explicitly allowed to overlap?"""
    if not coexistence_pairs:
        return False
    return frozenset((a.base_family, b.base_family)) in coexistence_pairs


def competes(
    a: DomainHit,
    b: DomainHit,
    overlap_ratio_threshold: float = DEFAULT_OVERLAP_RATIO_THRESHOLD,
    coexistence_pairs: Optional[Set[frozenset]] = None,
    cross_source_conflicts: bool = False,
) -> bool:
    """True competition = substantial overlap AND no policy allowing both.

    Hits produced by different annotation sources do not compete by default.
    CGC signature classes (CAZyme, TC, TF, STP, sulfatase, peptidase) are not
    mutually exclusive, so a generic family-competition rule must not be
    applied across them.
    """
    if not cross_source_conflicts and a.source != b.source:
        return False
    if not overlaps_substantially(a, b, overlap_ratio_threshold):
        return False
    return not may_coexist(a, b, coexistence_pairs)


# ---------------------------------------------------------------------------
# Resolution
# ---------------------------------------------------------------------------
def resolve_domain_hits(
    hits: Iterable[DomainHit],
    overlap_ratio_threshold: float = DEFAULT_OVERLAP_RATIO_THRESHOLD,
    coexistence_pairs: Optional[Set[frozenset]] = None,
    cross_source_conflicts: bool = False,
) -> List[DomainHit]:
    """Resolve one target protein's domain architecture.

    Hits are walked best-evidence first and a hit is kept whenever it does not
    compete with something already kept.  That keeps a non-conflicting third hit
    that the old ``keep[-1]`` chain could drop or spare purely by row order, and
    the result depends only on the evidence ranking, never on input order.

    Each hit is compared only with the kept hits.  A protein can have thousands
    of dbCAN-sub hits but keeps a few, so comparing every pair of hits (to build
    a conflict graph) would give the same result hundreds of times more slowly.

    Returned hits are ordered by their original ``index``.
    """
    kept: List[DomainHit] = []
    for hit in sorted(hits, key=lambda h: h.evidence_rank):
        if not any(
            competes(
                hit,
                other,
                overlap_ratio_threshold=overlap_ratio_threshold,
                coexistence_pairs=coexistence_pairs,
                cross_source_conflicts=cross_source_conflicts,
            )
            for other in kept
        ):
            kept.append(hit)
    kept.sort(key=lambda h: h.index)
    return kept


def hits_from_frame(df, columns, source: str = "") -> Iterator[DomainHit]:
    """Yield one :class:`DomainHit` per row of ``df``; ``index`` is the row position.

    ``columns`` maps logical field names to the column names of ``df``; absent
    columns, missing values and non-numbers fall back to neutral values.
    Columns are iterated side by side (accessing a DataFrame row by row is slow)
    and lazily, so a table of millions of hits is not held twice in memory.
    """
    def _column(field_name, default, convert):
        name = columns.get(field_name, field_name)
        if name not in df.columns:
            return repeat(default, len(df))
        return (default if value is None else convert(value) for value in df[name])

    def _int(value):
        return int(_as_float(value, 0.0))

    def _float(value):
        return _as_float(value, 0.0)

    rows = zip(
        _column("hmm_name", "", str),
        _column("target_name", "", str),
        _column("hmm_from", 0, _int),
        _column("hmm_to", 0, _int),
        _column("ali_from", 0, _int),
        _column("ali_to", 0, _int),
        _column("i_evalue", math.inf, lambda value: _as_float(value, math.inf)),
        _column("bitscore", 0.0, _float),
        _column("coverage", 0.0, _float),
    )
    for index, (hmm_name, target_name, hmm_from, hmm_to, ali_from, ali_to, i_evalue, bitscore, coverage) \
            in enumerate(rows):
        yield DomainHit(
            hmm_name=hmm_name, target_name=target_name, source=source,
            hmm_from=hmm_from, hmm_to=hmm_to, ali_from=ali_from, ali_to=ali_to,
            i_evalue=i_evalue, bitscore=bitscore, coverage=coverage, index=index,
        )
