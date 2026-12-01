# Four-dimensional lattices with a common index-two sublattice and equal theta series

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24702441.svg)](https://zenodo.org/doi/10.5281/zenodo.24702441)

Preprint and exact-arithmetic verifier, version of 30 November 2026.
Author: bigjokker.

**Read the paper:** [paper/main.pdf](paper/main.pdf) (17 pages; LaTeX source [paper/main.tex](paper/main.tex)).

## The result in plain language

Take two lattices of rank four in a Euclidean space. Suppose their intersection has index two in each lattice.
The two lattices are then Kneser 2-neighbours. Suppose also that they have the same theta series,
that is, the same number of vectors of every length. The main theorem (Theorem 1.1) says that at least one of three
things is true.

1. The two lattices are isometric.
2. One linear change of coordinates turns the pair into a member pair of the four-parameter family of Conway and
   Sloane (1992).
3. One linear change of coordinates turns the pair into a member pair of an explicit two-parameter real pencil, the
   "105 pencil" of Section 3.2. Its determinant is 64(20s² + 5st − t²)², and the binary quadratic form
   20s² + 5st − t² has discriminant 105.

In cases 2 and 3 the same map also matches the common sublattice, the sum of the two lattices and the third lattice
between them. The metric may be any positive definite real form, so irrational parameters are included. Every pair in
case 2 or case 3 has equal theta series, and the paper proves both family identities in full. The three cases can
overlap.

The proof reduces every metric to 293 marked cones in Voronoi's two perfect domains of rank four. 127 of them are
excluded at the first shell, and every other cone is decided by an exact recursion on signed minima. The certificates
for this recursion are re-checked by the independent reader in [edition/](edition/README.md), which the paper calls
the package.

## One example

At (s, t) = (3, 17)/4 the 105 pencil gives two primitive even lattices of determinant 73² = 5,329. They are the
lattices ℤ⁴ and Rℤ⁴ of Section 3.2 under the same metric. They therefore meet in a common sublattice of index two, and
Theorem 3.2 gives them equal theta series. They are not isometric. The upper triangles of their Gram matrices, read row
by row, are

    (6, 10, 5, 2, 26, 8, -5, 12, 15, 42)
    (6, -3, 5, 10, 12, -15, 10, 26, -13, 52)

The script `paper/tools/check_paper_facts.py` (SymPy) recomputes both Gram matrices from the pencil. It checks the
determinant and primitivity and proves nonisometry by a complete search for integral isometries. It also rechecks the
other facts that the paper states by hand. It runs in under a second, and its output should equal
[paper/CHECKS.json](paper/CHECKS.json).

## Run the checks

The commands below were tested from a fresh extraction of this archive on Ubuntu 24.04 with CPython 3.12. The verifier
pins its dependencies in [edition/requirements.txt](edition/requirements.txt). pycddlib may compile from source, which
needs a C compiler and the cddlib and GMP development files.

```bash
sudo apt-get install build-essential python3-dev python3-venv libcdd-dev libgmp-dev
sha256sum -c SHA256SUMS
python3 -m venv .venv
.venv/bin/python -m pip install -r edition/requirements.txt
.venv/bin/python -I -B paper/tools/check_paper_facts.py --out fresh-CHECKS.json
cmp fresh-CHECKS.json paper/CHECKS.json
cd edition
../.venv/bin/python -I -B test_certificates.py
../.venv/bin/python -I -B verify.py --only c00_01_02 --report ../quick.json
../.venv/bin/python -I -B verify.py --workers 4 --report ../replay.json
cd ..
```

The full run re-derives the face cover, all 293 comparisons and 17,399 tree-node occurrences. With four workers it
took about 30 seconds on our machine. In `replay.json`, both entries under `verdict_coverage` should be 293, `cases`
(the whole-cell certificates) should be 157 and `totals.nodes` should be 12,261. The `nodes` entries of `strict_a4`
and `strict_d4` should sum to 1,483 and 3,655. The corruption tests reject nine damaged certificates. The reference
values are in [edition/reference_run.json](edition/reference_run.json), which uses a different layout: 157 appears
there as `cover.tree_roots` and 12,261 as `proper.nodes`. For Windows commands and the meaning of each output, see
[edition/README.md](edition/README.md).

The tables and the counts quoted in the paper are regenerated from the verifier's data by scripts that need only the
Python standard library.

```bash
python3 -I -B paper/tools/make_tables.py --out fresh-tables
cmp fresh-tables/cells.tex paper/tables/cells.tex
cmp fresh-tables/totals.tex paper/tables/totals.tex
python3 -I -B paper/tools/check_review_tables.py --write-flat-table fresh-flats.csv
cmp fresh-flats.csv paper/tables/d4_flats.csv
```

Two remarks in Section 9 (published pairs as index-two neighbours, and sample points of the 105 pencil) use PARI/GP
through cypari2 and lie outside the verifier. They are `paper/tools/published_pairs.py OUT.json` and
`paper/tools/pencil105_isometry.py OUT.json`. We ran them in a SageMath 10.9 Python, which includes cypari2.

To rebuild the PDF, run `tectonic -X compile main.tex` in a copy of `paper/`. With Tectonic 0.17.0 and
`SOURCE_DATE_EPOCH=1796056214`, our build reproduced `paper/main.pdf` byte for byte.

## Status, credit and attribution

- **AI assistance.** AI assistants helped develop the proof strategies and proofs, implement the search and the exact
  verifier, draft the manuscript and carry out the internal reviews. The verifier and its inputs are supplied so that
  each computer-assisted step can be checked independently.
- **Review status.** The proofs and computations have been reviewed internally, with AI assistance. Several checks were
  independently reimplemented, and the full verifier was replayed. No independent human peer review has been
  completed.
- **Earlier work.** The four-parameter family is due to Conway and Sloane (1992). The determinant-23,716 example and its
  order-three coset bijection (Example 2.4) appeared earlier in bigjokker, *Lattice Theta Functions with
  Half-Integral Characteristics*, version 1.0.0, 27 September 2026, Zenodo,
  [doi:10.5281/zenodo.23002465](https://doi.org/10.5281/zenodo.23002465).
- **No priority claim.** Conway and Sloane's remark (x) reports further two-parameter families with square determinants
  but prints only one of them. As a whole pencil, the 105 pencil differs from the printed one, which has a different
  discriminant square class (Section 1.5). Whether the 105 pencil is among the unprinted families or in Schiemann's
  unpublished list is open. We would welcome a reference.
- **Feedback.** Mathematical corrections are welcome, especially on Lemma 7.3 (the passage from tied shortest vectors
  to starting faces). Appendix C of the paper lists the other steps where an independent check would be welcome.
- **Licence.** The code is MIT-licensed. The paper, proof notes, documentation, certificates and data are available under CC BY 4.0. [Licence terms and scope](LICENSE.md)
- **Cite as.** bigjokker (2026). *Four-dimensional lattices with a common index-two sublattice and equal theta series*. Preprint, 30 November 2026 edition. Zenodo. [doi:10.5281/zenodo.24702442](https://doi.org/10.5281/zenodo.24702442). [Citation metadata](CITATION.cff)
  - The Zenodo record holds this edition's archive and PDF (release v2026-11-30). Cite the version DOI to pin this
    edition, or the concept DOI for all versions:
    - all versions: [10.5281/zenodo.24702441](https://zenodo.org/doi/10.5281/zenodo.24702441);
    - 30 November 2026 edition: [10.5281/zenodo.24702442](https://zenodo.org/doi/10.5281/zenodo.24702442).

## Files

| Path | Content |
| --- | --- |
| [paper/main.pdf](paper/main.pdf), [paper/main.tex](paper/main.tex) | the paper and its LaTeX source |
| [paper/tables/](paper/tables/cells.tex) | generated tables and counts (`cells.tex`, `totals.tex`), table sources, the 56 cancelling subspaces |
| [paper/tools/](paper/tools/check_paper_facts.py) | scripts behind the tables, the hand-stated facts and the PARI remarks |
| `paper/CHECKS.json`, `paper/PUBLISHED_PAIRS.json`, `paper/PENCIL105_ISOMETRY.json` | outputs of those scripts |
| [edition/](edition/README.md) | the frozen exact-arithmetic verifier (the paper's "package"), its certificates, proof notes, family proofs and examples |
| `SHA256SUMS` | SHA-256 of every other file in this archive; `edition/SHA256SUMS` covers the verifier edition alone |
