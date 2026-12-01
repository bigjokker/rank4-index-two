# Three ways to read a verdict

The complete inputs below include the original Gram matrices, binary marks and integral basis changes. The full verifier reconstructs the physical members before locating each example. Counts in the examples refer to exclusive vectors. Common vectors contribute equally to both ordinary theta series. [Native inputs](data/examples.json) · [Walkthrough code](src/examples.py)

### Determinant 23,716 — a signed zero with a small parent automorphism group

Take \(P=\mathbb Z^4\), \(a=(0,1,0,0)\), \(b=(1,0,0,0)\) in the listed original basis. The reconstructed pair lies in the strict \(D_4\) chart with native mark orbit of size 48. Complete enumeration of columns of a parent automorphism gives exactly \(I_4,-I_4\). Complete enumeration in the member bases gives two isometries \(C\to F\), namely \(T,-T\), where

\[
T=\begin{pmatrix}
-2&-2&0&0\\
3/2&1&0&0\\
0&0&-1&1\\
0&0&-1&0
\end{pmatrix}.
\]

The matrix preserves the real quadratic form and takes one member onto the other. Its half-integral entry explains how the signed sum can vanish even though the parent has only \(\{\pm I_4\}\). The equality follows for every norm by reindexing with \(T\). In **walkthroughs.parent23716** the distinguishing outputs are two parent automorphisms, two member maps and zero member maps integral on the parent.

### A nonisometric point on the 105 pencil

Take \(C=\mathbb Z^4\), \(F=R\mathbb Z^4\), \(G=A+X/2\) in the native pencil. The positive weights in the proper cell 14 are \((18,4,2,6,18,1,1,8,6)\), and the actual marks are 9 and 13. Node 658 of **c14_09_13** contains this point in its relative interior and supplies a simultaneous marked 105 map. The member-isometry enumeration returns an empty list. The family bijection proves equality for all norms. As a check on the choice of members the joint coefficient at \((A[x],X[x])=(8,0)\) is two on each member and zero on the third lattice. [Family proof and matrices](families/PENCIL_105.md)

### Determinant 121 — the first unequal shell

Here \(a=(1,1,0,1)\) and \(b=(1,1,1,0)\). The reconstructed marks in cell 9 are 10 and 8, with positive weights \((8,1,1,3,3,1,2)\). The squared norm 10 of the doubled vector occurs zero times in the first exclusive class and twice in the second. This is the first difference, at member squared norm \(5/2\). It is recorded as **[10, 0, 2]** under **walkthroughs.parent121.first_difference**.
