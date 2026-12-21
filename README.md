# Hamming(7,4) perfect cosets

Enumerate all binary length-seven codes whose radius-one Hamming balls cover
every word exactly once, or verify a proposed roster. There are **30** codes
containing zero and **240** distinct cosets in total, in fixed coordinate
positions. No installation or third-party dependencies; use Python 3.10+.

## Command line

    python hamming7.py catalogue --normalized
    python hamming7.py catalogue --format masks
    python hamming7.py validate centers.json

A word is an integer from 0 to 127. Its bit at position 0 is the least
significant bit. The default catalogue contains sorted center rosters.
The masks format represents each roster as a 32-character hexadecimal
bitset whose bit numbered w is set exactly when word w is a center.

For validation, pass a JSON array of integer centers in a file or on stdin:

    python -c 'import json,hamming7; print(json.dumps(hamming7.normalized_codes()[0]))' | python hamming7.py validate

The JSON report lists duplicate centers, uncovered words, and overcovered
words as [word, count] pairs. Repeated centers count as repeated balls,
so validation never silently deduplicates. Exit status 0 means perfect
coverage, 1 means well-formed input with invalid coverage, and 2 means
malformed input or a CLI usage error.

## Library

    from hamming7 import code_mask, normalized_codes, perfect_cosets, validate_centers

    centers = normalized_codes()[0]
    assert validate_centers(centers).ok
    assert len(perfect_cosets()) == 240
    print(f"{code_mask(centers):032x}")

## Why the enumeration is complete at length seven

Each perfect roster has 16 centers, since each radius-one ball covers eight
words. XOR translation by a center puts zero in the roster. The other centers
then have weight at least three. Each pair of bit positions is covered by a
unique weight-three center, so the seven weight-three supports form the
seven lines of a Fano plane.

A weight-four center cannot contain a line. The seven possible weight-four
supports are exactly the line complements: a line intersects every other
line, whereas a non-line triple meets six of the seven lines. The 28 triples
that are not lines need weight-four centers, each covering four of them,
so all seven complements must occur. Every weight-five support contains
a line, and every weight-six support contains a line complement; both
are too close to existing centers. The remaining center is the all-ones
word. The resulting roster is the kernel of a parity-check map whose seven
columns are the distinct nonzero binary vectors of length three.

Changing the syndrome basis leaves the kernel unchanged. Normalize the first
two columns to 1 and 2, and the first column outside their span to 4.
There are 6 ways to complete the order if the third column is 3, and 24
if it is 4, giving 30 distinct normalized codes. Each has eight cosets.
This concerns length seven only.

## Tests

    python -B -m unittest -v

Tests independently enumerate Fano planes by all 7! coordinate permutations,
compare both catalogues, and directly count the 128 coverage multiplicities
of every coset. They also exercise JSON input, CLI output and failure modes.

MIT licensed.
