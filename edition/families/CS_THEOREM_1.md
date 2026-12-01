# Conway–Sloane’s Theorem 1 in the native frame

J. H. Conway and N. J. A. Sloane published *Four-dimensional lattices with the same theta series* in *International Mathematics Research Notices*, 1992, issue 4, pp. 93–96. For the signs and normalization I read Section 2, Theorem 1 in Sloane’s author copy. That manuscript is dated January 25, 1994 and identifies the 1992 publication on its title page. The theorem is on **printed manuscript page 2, PDF page 4 of 5**. The five pages in that file run in reverse order. The journal record establishes the bibliographic details. The author copy supplies the visually checked theorem text. [Journal record](https://doi.org/10.1155/S1073792892000102) · [Author’s PDF, theorem page](https://neilsloane.com/doc/nipp.pdf#page=4)

**Identification.** In the paper’s ordered orthogonal axes \((e_\infty,e_0,e_1,e_2)\), set \(w=(a,b,c,d)>0\). The Gram matrix of the axes is \(\operatorname{diag}(w)/12\). The four generating vectors are the rows of \(B_\pm=\pm3I+S\), where

\[
S=\begin{pmatrix}
0&-1&-1&-1\\
1&0&1&-1\\
1&-1&0&1\\
1&1&-1&0
\end{pmatrix}.
\]

The native API represents lattices by columns. It returns \(B_+^T\mathbb Z^4\) as its first member, \(B_-^T\mathbb Z^4\) as its second, and the stated diagonal Gram matrix verbatim. The coordinate change on the ambient axes is the identity. The theorem therefore gives all-degree equality for every positive real quadruple. The project’s third parent has row basis \(2S\). That last statement is a separate native lattice calculation. At \(w=(1,2,8,24)\) the actual first member has Gram determinant \(384=abcd\).

### Direct proof in these coordinates

\(S^T=-S\) and \(S^2=-3I\) give \(B_\pm B_\pm^T=12I\). Thus an integer column \(x\) belongs to the member of sign \(\sigma\) exactly when \(B_\sigma x=0\bmod12\). Each generating row is odd in every coordinate, so any member vector has all four coordinates of the same parity.

Modulo three the two conditions coincide. The solutions of \(Sx=0\bmod3\) are \((v-u,u,v,-u-v)\) with \(u,v\in\mathbb F_3\). At least one coordinate is zero. For an integer member vector choose the first coordinate \(j\) divisible by three and change its sign, obtaining \(y=x-2x_je_j\). Its residue modulo three is unchanged. Modulo four,

\[
B_{-\sigma}y\equiv 2x-2x_j\mathbf1\equiv0.
\]

The first congruence uses \(B_\sigma x=0\bmod4\) and the odd column \(B_{-\sigma}e_j\). The second uses uniform coordinate parity. Hence \(y\) belongs to the other member. The same coordinate is selected on return, so this is an involution. Each squared coordinate is preserved. This proves the equality of theta series directly for every allowed choice of the four weights.

The [standard-library replay](identity_cs.py) checks every residue modulo 12. Each member occupies 144 of the 20,736 classes, with 72 in common. The involution exchanges the two full member sets. At absolute coordinates \((3,1,1,1)\) the counts on the two members and the third parent are \(2,2,0\). [Exact residue and parent checks](CHECK_CS.json)
