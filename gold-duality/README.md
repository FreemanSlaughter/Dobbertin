# Gold ratios over binary fields of odd degree

[Research draft](selfdual.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Corollary 2 of the draft classifies the APN exponents (2^b + 1)/(2^a + 1) modulo 2^n − 1, for every odd n at least 3. At least one index must be a unit modulo n. In addition one index must be zero or congruent to plus or minus three times the other. These cases are equivalent to Gold or Kasami powers.

The proof uses a spectral curve with an involution, preservation of the quadratic form on its radical, and the [classification with denominator 3](../cubic-ratios/). The nonunit case uses the three-edge lemma on [Hermitian surfaces](../cubic-ratios/large.pdf) and [Report III](../report-III/).

## Checks

Use Python 3.10 or later with assertions enabled.

```sh
python3 verify_pq.py
python3 check_spectra.py 17 > /tmp/gold-check.log
cmp /tmp/gold-check.log check_spectra.log
```

The first command checks all 43 residual prime pairs. The next two compare normalized squared Walsh spectra and APN classifications through degree 17. To regenerate the collision table, run `python3 generate_pq.py` and compare `regenerated.csv` with `pq.csv`. The 559 rows in the separate cubic-denominator argument have their own verifier.

Run `pdflatex selfdual.tex` twice with `composite.tex` alongside it.
