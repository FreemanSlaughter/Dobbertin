# Dobbertin research inquiries

These drafts extend the [upstream results](../../RESULTS.md). All work here is provisional research with internal proof review and independent computational checks. Dobbertin’s general conjecture remains open.

| Result | Paper | Reproduction | Verified finite coverage |
| --- | --- | --- | --- |
| Odd offsets for every fractional Frobenius order, all derivative moments and rank comparison | [PDF](offset-all-odd/offset.pdf) | [Proof and checks](offset-all-odd/) | 346 witnesses and 28 APN cases |
| Positive odd moving coefficients at half Frobenius, including the two Welch components | [PDF](half-frobenius/half.pdf) | [Proof and checks](half-frobenius/) | 315 witnesses and 36 APN cases |

Both tables run through coefficient 31. The powers with offsets 7 and 11 and the half-Frobenius power with moving coefficient 5 are each APN in precisely the odd dimensions 5 and 7, starting at dimension 3.

The [initial synthesis](00-frontier-synthesis-and-attack-map.md) and [diagnostic code](code/) record the starting point. The proposed Poisson ceiling in that synthesis is false. In the odd-offset paper, the coefficient for offset 3 at order two is 77/240. The general comparison outside single runs, the full weight-four classification and the stable-component question for general binomials remain open.
