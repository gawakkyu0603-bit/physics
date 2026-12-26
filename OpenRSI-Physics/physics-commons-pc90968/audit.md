# PC-90968 · Review of the spherical FCC replacement

**Verdict.** I found no gap in the affirmative construction in *A surface replacement in a spherical FCC packing*. It proves the stated gain $10^{-9}$ for every integer $N$ with $R_N\ge300$. This is an AI-assisted mathematical review with a finite arithmetic cross-check. It carries no claim of formal verification or external peer review.

## Checks on the construction

* **Three-dimensional exclusion.** The height spacing is $a=\sqrt{8/3}$. For any upper-layer displacement of length at most four, the increase in radial projection is at least $a-4/200>1.61$. Thus no such old center survives the spherical cutoff. Longer displacements are harmless because the inserted offsets have norm less than two. The lower layers are separated vertically by at least $a+h$. With $s>296$, the radial increase for either insertion is less than $1.57+0.01+2/296<1.59$. The distance between different pairs exceeds $6-2-2=2$.
* **Contact enumeration.** I enumerated the 54 nonzero displacements $\sqrt2 k$ with even coordinate sum and $\sum k_i^2\le8$, using $k_i\in\{-2,-1,0,1,2\}$. Exactly 18 are in the original plane. There the squared distance to the inserted center minus four is
  $$
  2\sum k_i^2-4+\frac{\sqrt3}{3}\bigl(6\mp2(k_1+k_2-2k_3)\bigr).
  $$
  Integer sign checks give no negative value. For the plus offset equality holds at $(1,0,-1)$ and $(0,1,-1)$, and for the minus offset at their negatives. The deleted origin is excluded. The inserted pair itself has spacing two.
* **Connectivity.** Above radius three, a contact step using the largest absolute coordinate has inward dot product greater than $\sqrt6>2$. The inner paths stay inside radius nine even with tied distances. All nine retained neighbors of each deleted center fit by the radial estimate. Their contact graph has six hexagon edges, three lower triangle edges and six edges joining the two sets. No other deletion removes any vertex of this graph. The rerouting argument therefore survives simultaneous replacements. Removing spanning-tree leaves preserves connectivity even when a leaf has other contacts.
* **Count.** Averaging over a cell of $3\Lambda$ counts all 27 cosets for the old sites and only one for the extra sites. No independence is required. The cap occupies $1/160000$ of the direction sphere. The shell width $1/50$ and lower radius $R_N/2$ give an extra count of at least $\Delta R_N^2/288000000$ in expectation. Its coefficient exceeds the cutoff loss since $3\cdot288000000<10^9$. Disk containment holds direction by direction, so channels and overlapping shadows cannot invalidate the upper bound.

## Scope and prior work

The archived statement matched [proposal #8659](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659). The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659#issuecomment-8095465304) concerns the problem. [Zhang and Cui, §§7–11 and 14](https://github.com/DelicateNorman/dust-shadow/blob/86766e513609289c52b9fffb988348e38ad8add4/proof.md) give the spherical comparator, the averaging argument for an unmodified lattice and the sufficient enclosing-radius criterion. [Schürmann, Theorem 1](https://ems.press/content/serial-article-files/25994#page=2) excludes lattice optimizers in large smooth containers without quantifying a fixed gain. [Liu, Theorem 1.1](https://hexagonmath.org/pdf/2612.03840v1#page=1) allows a positive surface term in the center count after rescaling to separation two. The construction needs neither theorem.

Searches for “PC-90968” and “dust aggregate” in Physics Commons issue titles, bodies and comments returned only the proposal. A limited literature search on finite sphere packings and boundary improvements found no earlier resolution. This does not establish priority or optimality.


## Author response

The proof credits the translation average, separates the local replacement from the existing comparator, and treats connectivity before and after deletion. The conservative gain is a sufficient value only.
