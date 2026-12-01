# The native 105 pencil has equal theta series

Write \(A[x]=x^TAx\), and similarly for \(X\). The two members are \(L_1=\mathbb Z^4\) and \(L_2=R\mathbb Z^4\). Here are the native matrices, with each line listing rows.

~~~text
A    (8,2,1,-3)   (2,12,5,-1)   (1,5,16,3)   (-3,-1,3,22)
X    (0,2,1,1)    (2,4,1,-1)    (1,1,0,3)    (1,-1,3,6)
2R   (0,2,0,-2)   (-1,-1,1,-2)  (1,-1,-1,0)  (-1,1,-1,0)
~~~

**Claim.** One bijection \(L_1\to L_2\) preserves both \(A[x]\) and \(X[x]\). It gives equality of the full theta series for every positive definite real \(sA+tX\). The region is exactly

\[
s>0,\qquad (5-\sqrt{105})/2<t/s<(5+\sqrt{105})/2.
\]

A common factor of one quarter on the two native metrics gives the same identity.

### 1. One field norm gives both forms

Take \(u^2=u-2,\ v^2=v-4\). Then \(E=\mathbb Q(u,v)=\mathbb Q(\sqrt{-7},\sqrt{-15})\) has degree four, with basis \(1,u,v,uv\). Conjugation sends \(u,v\) to \(1-u,1-v\). Put \(D=(2u-1)(2v-1)\), so \(D^2=105\). For \(z\in E\) write \(z\bar z=p+qD\). The following map takes its coefficient column to native coordinates.

~~~text
2B   (1,0,2,1)  (1,1,0,4)  (0,-1,0,-1)  (0,-1,2,1)
~~~

Multiplying in the displayed basis gives

\[
  A[Bz]=6p+50q,\qquad X[Bz]=2p+22q.
\]

These are identities of quadratic forms. Checking the four basis vectors and their six pairwise sums suffices. At the two real places \(p\pm q\sqrt{105}\) are squared complex absolute values. The coefficients of these squares in \(sA+tX\) are \(\bigl(6s+2t\pm(50s+22t)/\sqrt{105}\bigr)/2\). Requiring both positive gives the interval above.

### 2. Membership is a two-bit condition in four places

Put \(O=\mathbb Z[u,v]\), \(M=O+\mathbb Z(1-u)(1-v)/2\). Both defining polynomials have distinct roots 0 and 1 modulo two. They lift to roots in \(\mathbb Z_2\), so evaluation splits \(O\otimes\mathbb Z_2\) into four copies of \(\mathbb Z_2\). Label the evaluations by the residues of \((u,v)\), in order **11, 01, 00, 10**. For nonzero \(z\in O[1/2]\) form

\[
(a,b,c,d)=\bigl(v_2(z_{11}),\,v_2(z_{01}),\,v_2(z_{00})+1,\,v_2(z_{10})\bigr).
\]

Each valuation is finite since these are field embeddings. Membership in \(M\) is equivalent to all four being nonnegative. Indeed \(2z\) is then integral at two, and its residue is supported at 00. Dyadic rational coefficients integral at two are integers. The element \((1-u)(1-v)\) has exactly that residue. The converse follows by evaluating the two summands of \(M\).

For \(z\in M\) take the four residues \((z_{11},z_{01},2z_{00},z_{10})\bmod2\). Their value is one exactly where the corresponding valuation is zero. In field coordinates \(B^{-1}L_1\) allows the patterns \((h,h,k,k)\) and \(B^{-1}L_2\) allows \((h,k,k,h)\), for arbitrary bits \(h,k\). Here is the finite calculation behind that assertion.

~~~text
2B^-1     (3,1,4,-3)   (1,-1,-4,-1)   (1,-1,-2,1)   (-1,1,0,1)
2B^-1 R   (3,-1,0,-4)  (-1,3,2,0)     (-1,3,0,0)    (-1,-1,0,0)
~~~

The columns in each matrix have constant parity, so the half-columns belong to \(M\). Evaluate at the four root pairs modulo four, using \(u=2,3\) and \(v=0,1\) for labels 0,1 respectively. The resulting four rows on the integer member coefficients are \(0011,0011,1101,1101\) for \(L_1\), and \(0010,1100,1100,0010\) for \(L_2\). Each allowed pattern space has index four in \(M\). Also \(|\det B|=1/2\), \(M\) has coefficient covolume \(1/2\), and \(|\det R|=1\), so each actual member has that same index. This establishes both membership equivalences.

### 3. Match the two opposite pairs of corners

Fix the common vectors and zero. On either exclusive part, put \(m=a+c>0,\ n=b+d>0\). Record \(i=a,\ j=b\), which determine all four valuations at these fixed totals. The two possible source points are \((0,0),(m,n)\). The two possible target points are \((0,n),(m,0)\).

Choose \(\alpha=2+4u+3v-2uv\). Its product with its conjugate in \(u\) alone is \(-v\). Consequently \(u\) and \(\alpha\) both have absolute field norm four. Modulo two their zero places are respectively \(\{01,00\}\) and \(\{00,10\}\). In each case both local valuations are exactly one because their sum is two. Multiplication by \(u/\bar u\) and by \(\alpha/\bar\alpha\) therefore translates \((i,j)\) by \((-1,1)\) and \((-1,-1)\), respectively. Both totals are preserved. These translations generate **all** differences with even coordinate sum.

When \(m,n\) have different parity, each pair of corners has one corner of each parity. When both are even, all four corners have even coordinate sum. In either case match corners of the same parity and use a translation. When both are odd, conjugate first. On the two recorded coordinates it sends \((i,j)\) to \((m-i-1,n-j)\), because the normalization at 00 adds one. This changes the parity of the sum, so translations again match the two source corners bijectively to the two target corners.

Use a single chosen composition on each entire corner stratum. Each operation preserves \(z\bar z\), is invertible on \(O[1/2]\), and maps the source valuation tuple to the designated target tuple. The final nonnegative valuations give membership in \(M\). Applying the inverse to any vector in the target corner gives the prescribed nonnegative source tuple and hence lands back in the source member. Thus each stratum maps onto its partner, and the disjoint union is the required bijection. Positive definiteness permits reindexing the convergent theta sum. This proves the claim for every real parameter in its stated domain.

The [standalone checker](identity105.py) verifies the ten quadratic identities and the residue and shift calculations. As literal controls it also maps the complete \(A\le150\) ball in both directions, including all 703 vectors on each side, and tests four prescribed deeper valuation patterns. In the physical model the joint coefficient at \((A,X)=(8,0)\) is two on either member and zero on the third parent. [Arithmetic checks](CHECK_105.json)
