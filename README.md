# Global meromorphic first integrals of Berry's six planar forces

[Read the research draft](six-forces.pdf) · [LaTeX source](six-forces.tex) · Archived at [10.5281/zenodo.25142980](https://doi.org/10.5281/zenodo.25142980)

In 2025 M. V. Berry compared six planar curl-force systems through numerical sections ([Eur. J. Phys. 46, 065003](https://doi.org/10.1088/1361-6404/ae11e1)). For the fifth he reported evidence of a first integral and asked for its formula. This note gives that integral and counts the first integrals of all six systems.

## Results

- **Counts.** The maximum numbers of functionally independent, single-valued meromorphic first integrals on complex phase space are 2, 1, 1, 1, 1, 0.
- **The fifth force.** Its integral comes from a positive diagonal mass matrix, as the criterion of Berry and Shukla for Hamiltonian curl forces ([Proc. R. Soc. A 471, 20150002](https://doi.org/10.1098/rspa.2015.0002), eq. (2.6)) predicts. Its real level sets are compact.
- **The second force.** Berry presented it as an integrable Hamiltonian curl force. It has no second independent integral in this class. Numerically, 27 of 54 bounded orbits started on x = 0 have Lyapunov exponents between 0.057 and 0.17, although the orbit in Berry's plots looks regular.

## Checking the computations

~~~sh
python3 -I check.py       # sympy
python3 -I plot.py        # numpy and scipy, under a minute; rewrites section-data.tex
python3 -I lyapunov.py    # numpy and scipy, slowest of the three
~~~

`check.py` runs 42 symbolic checks: the table and Berry's curls, the first integrals, the mass-matrix calculation and the Berry–Shukla criterion for the fourth to sixth forces, the pole residues, the monodromy determinant and the brackets. The nonexistence proofs themselves are analytic.

`plot.py` integrates the fifth system from Berry's initial data and draws the section. The number of crossings depends on the integrator (451 to 464 over six settings), but every crossing lies on the section curve to the integration accuracy.

`lyapunov.py` computes the exponents for the second force quoted in §3 of the note.

Outputs are in `*-output.txt`, `SHA256SUMS` lists checksums of every file, and `CHANGES.md` lists the changes from the first draft. Build the PDF with `pdflatex six-forces.tex` (run twice).

## Status

This is a research draft prepared with AI assistance. Independent review is pending.
