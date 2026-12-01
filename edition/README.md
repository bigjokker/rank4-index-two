# Rank-four lattices with a common index-two intersection

This local referee edition contains a theorem statement, proofs of the two family identities, and an exact-arithmetic verifier. It addresses the following question. Given full lattices \(C,F\) in a real Euclidean four-space, with \([C:C\cap F]=[F:C\cap F]=2\), when can their ordinary theta series agree?

**Result for review.** Equality implies that the members are isometric, or that one simultaneous marked identification carries them to a Conway–Sloane pair or to a member pair of the 105 pencil. The metric can be any positive definite real form. The conclusion allows a common positive scale and interchange of the two members. A marked family identification includes the two members, their intersection, their sum and the third index-two overlattice in that sum. Member isometry by itself has a weaker conclusion about the original parent. [Proof and assumptions](PROOF.md) · [Three worked examples](EXAMPLES.md)

### What the calculation covers

| Domain | Comparisons | Reproducible evidence |
| --- | ---: | --- |
| Proper faces of the two perfect domains | 284 | 127 immediate shortest-shell exclusions and 157 whole-cell certificates with 12,261 tree nodes |
| Interior of the \(A_4\) domain | 5 | Complete signed minimum and face coverage, followed by 1,483 tree nodes |
| Interior of the \(D_4\) domain | 4 | All mark orbits of sizes 18, 48, 36 and 3, followed by 3,655 tree nodes |
| **Total** | **293** | **17,399 tree-node occurrences** |

The code enumerates real regions using rational cone generators and exact inequalities. The node count includes repeated occurrences when different strict-chart presentations share a face. Among the 284 proper comparisons, 184 exclude equality throughout, 78 admit only member-isometry exits and 22 have an identified family exit. All 22 have a Conway–Sloane placement and five also have a 105 placement. [Conway–Sloane identity](families/CS_THEOREM_1.md) · [105 identity](families/PENCIL_105.md)

### Run the verifier

Use Python with assertions enabled. The tested environments are CPython 3.11 on Windows and CPython 3.12 on Ubuntu under WSL. On a system that builds pycddlib from source, its C compiler needs the cddlib and GMP development headers and libraries. The Linux replay used an existing installation of these libraries. All Python dependencies are pinned. [Requirements](requirements.txt)

On Windows, run the following from this directory.

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -I -B test_certificates.py
.\.venv\Scripts\python.exe -I -B verify.py --workers 4 --report replay.json
~~~

On Linux, use the following commands.

~~~bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I -B test_certificates.py
.venv/bin/python -I -B verify.py --workers 4 --report replay.json
~~~

The full report should give 293 for both entries under **verdict_coverage**, 157 whole-cell certificates under **cases**, and 12,261 under **totals.nodes**. The strict-chart nodes appear in their own two arrays. The corruption tests should reject nine altered inputs. For a short first run, use **verify.py --only c00_01_02** with the same interpreter. The optional **--cover-only**, **--strict-a4-only** and **--strict-d4-only** modes are independent entry points. Once the dependencies are installed, the verifier reads the files in this directory and runs locally.

### Guide to the files

- [Proof](PROOF.md) gives the reduction, the finite stopping argument and the role of the family identities.
- [Examples](EXAMPLES.md) follows a separating original parent, a nonisometric 105 pair and the original determinant-23,716 vanishing.
- [Case table](CASES.csv) lists each native mark and its conclusion. [Reference run](reference_run.json) gives the checked totals and the numerical values for the three examples.
- [Verifier](verify.py) checks each proposed certificate. The compressed JSON files under **data/** contain mathematical witnesses. The independent reader under **src/** reconstructs coverage, recomputes coefficients and validates maps.
- [Integrity list](SHA256SUMS) gives a SHA-256 for each distributed file. On systems with GNU coreutils, run **sha256sum -c SHA256SUMS** from this directory.

This edition records an internal computational result prepared for human refereeing. Author credits, the text of a public paper and public archival metadata are separate editorial decisions.
