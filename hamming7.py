"""Enumerate and validate binary perfect length-seven radius-one codes."""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
import sys
from typing import Iterable

LENGTH = 7
SIZE = 1 << LENGTH


def _words(centers: Iterable[int]) -> tuple[int, ...]:
    """Materialize a roster, retaining repetitions and rejecting non-words."""
    result = tuple(centers)
    for index, word in enumerate(result):
        if type(word) is not int or not 0 <= word < SIZE:
            raise ValueError(f"center {index}: expected an integer from 0 through {SIZE - 1}")
    return result


def code_mask(centers: Iterable[int]) -> int:
    """Return a bitset whose bit numbered w marks the presence of word w."""
    mask = 0
    for word in _words(centers):
        mask |= 1 << word
    return mask


@dataclass(frozen=True)
class Validation:
    """Diagnostics for exact coverage; repetitions are counted as supplied."""

    center_count: int
    duplicate_centers: tuple[int, ...]
    uncovered_words: tuple[int, ...]
    overcovered_words: tuple[tuple[int, int], ...]

    @property
    def ok(self) -> bool:
        return not (self.duplicate_centers or self.uncovered_words or self.overcovered_words)

    def as_dict(self) -> dict:
        """Return JSON-ready diagnostics. Overcoverage rows are (word, count)."""
        return {
            "ok": self.ok,
            "center_count": self.center_count,
            "duplicate_centers": list(self.duplicate_centers),
            "uncovered_words": list(self.uncovered_words),
            "overcovered_words": [list(row) for row in self.overcovered_words],
        }


def validate_centers(centers: Iterable[int]) -> Validation:
    """Check every word's radius-one coverage. Raise ValueError for a bad center."""
    words = _words(centers)
    coverage = [0] * SIZE
    for word in words:
        coverage[word] += 1
        for bit in range(LENGTH):
            coverage[word ^ (1 << bit)] += 1
    repeats = tuple(sorted(word for word, count in Counter(words).items() if count > 1))
    uncovered = tuple(word for word, count in enumerate(coverage) if count == 0)
    overcovered = tuple((word, count) for word, count in enumerate(coverage) if count > 1)
    return Validation(len(words), repeats, uncovered, overcovered)


def _kernel(columns: tuple[int, ...]) -> tuple[int, ...]:
    words = []
    for word in range(SIZE):
        syndrome = 0
        for pos, column in enumerate(columns):
            if (word >> pos) & 1:
                syndrome ^= column
        if syndrome == 0:
            words.append(word)
    return tuple(words)


@lru_cache(maxsize=1)
def normalized_codes() -> tuple[tuple[int, ...], ...]:
    """Return all 30 distinct perfect codes containing the zero word."""
    # The first two distinct nonzero columns become 1, 2. The first
    # column outside their span becomes 4 under a syndrome basis change.
    columns = [(1, 2, 3, 4) + tail for tail in permutations((5, 6, 7))]
    columns += [(1, 2, 4) + tail for tail in permutations((3, 5, 6, 7))]
    return tuple(sorted(_kernel(cols) for cols in columns))


@lru_cache(maxsize=1)
def perfect_cosets() -> tuple[tuple[int, ...], ...]:
    """Return all 240 distinct (possibly nonzero) perfect cosets."""
    codes = set()
    for code in normalized_codes():
        unseen = set(range(SIZE))
        while unseen:
            shift = min(unseen)
            coset = tuple(sorted(word ^ shift for word in code))
            unseen.difference_update(coset)
            codes.add(coset)
    return tuple(sorted(codes))


def _load_json(path: str) -> list:
    if path == "-":
        data = json.load(sys.stdin)
    else:
        with Path(path).open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    if not isinstance(data, list):
        raise ValueError("expected a JSON array of integer centers")
    return data


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    cat = sub.add_parser("catalogue", help="print exact code rosters as JSON")
    cat.add_argument("--normalized", action="store_true", help="only rosters containing zero")
    cat.add_argument("--format", choices=("centers", "masks"), default="centers")
    check = sub.add_parser("validate", help="check a JSON array of integer centers")
    check.add_argument("path", nargs="?", default="-", help="file path, or - for standard input")
    args = parser.parse_args(argv)

    if args.command == "catalogue":
        codes = normalized_codes() if args.normalized else perfect_cosets()
        entries = codes if args.format == "centers" else [f"{code_mask(code):032x}" for code in codes]
        print(json.dumps({
            "length": LENGTH, "radius": 1, "normalized": args.normalized,
            "count": len(entries), args.format: entries,
        }, separators=(",", ":")))
        return 0

    try:
        report = validate_centers(_load_json(args.path))
    except (OSError, ValueError, UnicodeError) as exc:
        parser.exit(2, f"error: {exc}\n")
    print(json.dumps(report.as_dict(), separators=(",", ":")))
    return 0 if report.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
